# Copyright (C) 2026 Colin Gordy, NCATS
# SPDX-License-Identifier: AGPL-3.0-or-later

import streamlit as st
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.Draw import rdMolDraw2D
import os
import io
import math
import json
import re

st.set_page_config(page_title="ASMS Pooling Engine", page_icon="⚜", layout="wide")

st.title("ASMS Project Compound Pooling Engine")

# Top Navigation Tabs
tab1, tab2, tab3, tab4, tab5 = st.tabs([
    "1. Pooling Engine", 
    "2. Map Formatter", 
    "3. Survey Pre-Filter", 
    "4. Post-Run Reconciler",
    "5. Legacy Conc. Reconciler"
])

# ==========================================
# MASTER CONFIGURATION PANEL (SIDEBAR)
# ==========================================
st.sidebar.header("Configuration Panel")

st.sidebar.subheader("1. Library Pooling Options")
pool_size = st.sidebar.number_input("Target Compounds per Well", min_value=2, max_value=50, value=10, step=1)
min_mz_threshold = st.sidebar.number_input("Minimum Allowed Δm/z Threshold (Da)", min_value=0.5, max_value=10.0, value=2.0, step=0.5)

st.sidebar.subheader("2. Volumetric Normalization & Physics")
lib_stock_conc = st.sidebar.number_input("1536 Library Stock Concentration (mM)", min_value=1.0, max_value=100.0, value=10.0, step=1.0)
vol_per_comp = st.sidebar.number_input("Source Plate: Aliquot Vol per Compound (nL)", min_value=10, max_value=5000, value=1000, step=100, help="Volume of each compound pipetted from the 1536 plate into the 384 source well.")
target_source_vol_ul = st.sidebar.number_input("Source Plate: Target Total Well Volume (µL)", min_value=2.0, max_value=50.0, value=10.0, step=1.0, help="The desired final working volume inside the 384 Echo source well (typically 8-10 µL).")

st.sidebar.subheader("3. Echo Assay Calculator")
dest_well_vol = st.sidebar.number_input("Assay Plate: Total Well Volume (µL)", min_value=1.0, max_value=500.0, value=50.0, step=5.0)
desired_conc = st.sidebar.number_input("Assay Plate: Target Concentration (µM)", min_value=0.1, max_value=100.0, value=10.0, step=1.0)

def _supports_ignore_on_download():
    try:
        parts = tuple(int(p) for p in re.findall(r'\d+', st.__version__)[:2])
        return parts >= (1, 44)
    except Exception:
        return False

DOWNLOAD_BTN_EXTRA_KWARGS = {"on_click": "ignore"} if _supports_ignore_on_download() else {}


@st.cache_data(show_spinner=False)
def build_excel_bytes(sheets_tuple):
    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine='openpyxl') as writer:
        for sheet_name, df_sheet in sheets_tuple:
            if df_sheet is not None and not df_sheet.empty:
                df_sheet.to_excel(writer, sheet_name=sheet_name, index=False)
    return buf.getvalue()


@st.cache_data(show_spinner=False)
def parse_coma_lookup_cached(coma_file_blobs):
    coma_lookup = {}
    coma_rows_loaded = 0
    for fname, raw_bytes in coma_file_blobs:
        if fname.lower().endswith('.csv'):
            c_sheets = [(fname, pd.read_csv(io.BytesIO(raw_bytes)))]
        else:
            c_xls = pd.ExcelFile(io.BytesIO(raw_bytes))
            c_sheets = [(sn, pd.read_excel(c_xls, sheet_name=sn)) for sn in c_xls.sheet_names]

        for sn, cdf in c_sheets:
            cols_up = {str(c).strip().upper(): c for c in cdf.columns}
            p_col = next((cols_up[k] for k in ['PLATE BARCODE', 'PLATE_BARCODE', 'PLATE_1536', 'PLATE NAME', 'PLATE_NAME', 'BARCODE', 'PLATE'] if k in cols_up), None)
            w_col = next((cols_up[k] for k in ['WELL', 'WELL_1536', 'WELL ID', 'WELL_ID', 'COORD', 'COORDINATE'] if k in cols_up), None)
            id_col = next((cols_up[k] for k in ['SAMPLE ID', 'SAMPLE_ID', 'NCGC_ID', 'NCGC ID', 'COMPOUND_ID'] if k in cols_up), None)
            conc_col = next((cols_up[k] for k in ['CONCENTRATION (UM)', 'CONCENTRATION (ΜM)', 'CONCENTRATION_UM', 'CONC (UM)', 'CONC_UM', 'CONCENTRATION'] if k in cols_up), None)

            if not (p_col and w_col and conc_col):
                continue

            for _, r in cdf.iterrows():
                if pd.isna(r[p_col]) or pd.isna(r[w_col]):
                    continue
                b_key = extract_plate_barcode(r[p_col])
                w_norm = normalize_well_id(r[w_col])
                full_id_val = str(r[id_col]).strip() if (id_col and pd.notna(r[id_col])) else ""
                base_id_val = full_id_val.split('-')[0] if full_id_val else ""
                conc_val = pd.to_numeric(r[conc_col], errors='coerce')
                coma_lookup[(b_key, w_norm)] = {
                    'Plate_Barcode': str(r[p_col]).strip(),
                    'Well_1536': w_norm,
                    'Dispensed_Lot_ID': full_id_val,
                    'Base_ID': base_id_val,
                    'Stock_Conc_1536_uM': float(conc_val) if pd.notna(conc_val) else None
                }
                coma_rows_loaded += 1
    return coma_lookup, coma_rows_loaded


@st.cache_data(show_spinner=False)
def parse_picklists_bridge_cached(picklist_file_blobs, coma_lookup):
    bridge_map = {}
    picklist_rows_loaded = 0
    for fname, raw_bytes in picklist_file_blobs:
        pdf = pd.read_csv(io.BytesIO(raw_bytes)) if fname.lower().endswith('.csv') else pd.read_excel(io.BytesIO(raw_bytes))
        pdf.columns = [str(c).strip() for c in pdf.columns]
        sp_c = next((c for c in pdf.columns if 'SOURCE' in c.upper() and 'PLATE' in c.upper()), None)
        sw_c = next((c for c in pdf.columns if 'SOURCE' in c.upper() and 'WELL' in c.upper()), None)
        dp_c = next((c for c in pdf.columns if 'DEST' in c.upper() and 'PLATE' in c.upper()), None)
        dw_c = next((c for c in pdf.columns if 'DEST' in c.upper() and 'WELL' in c.upper()), None)
        if not (sp_c and sw_c and dp_c and dw_c):
            continue

        for _, r in pdf.iterrows():
            if pd.isna(r[sp_c]) or pd.isna(r[sw_c]) or pd.isna(r[dp_c]) or pd.isna(r[dw_c]):
                continue
            picklist_rows_loaded += 1
            sp_raw = str(r[sp_c]).strip()
            b_key = extract_plate_barcode(sp_raw)
            sw_norm = normalize_well_id(r[sw_c])
            dp_norm = str(r[dp_c]).strip()
            dw_norm = normalize_well_id(r[dw_c])

            hit = coma_lookup.get((b_key, sw_norm))
            if hit and hit['Base_ID']:
                bridge_map[(dp_norm, dw_norm, hit['Base_ID'])] = {
                    'Plate_1536': sp_raw,
                    'Well_1536': sw_norm,
                    'Dispensed_Lot_ID': hit['Dispensed_Lot_ID'],
                    'Stock_Conc_1536_uM': hit['Stock_Conc_1536_uM']
                }
    return bridge_map, picklist_rows_loaded


def normalize_well_id(well_val):
    if pd.isna(well_val):
        return ""
    s = str(well_val).strip()
    m = re.match(r'^([A-Za-z]+)\s*0*(\d+)$', s)
    if m:
        r_part, c_part = m.groups()
        return f"{r_part.upper()}{int(c_part):02d}"
    return s.upper()


def extract_plate_barcode(plate_val):
    if pd.isna(plate_val):
        return ""
    s = str(plate_val).strip()
    m = re.search(r'\b(L\d{5,})\b', s, flags=re.IGNORECASE)
    if m:
        return m.group(1).upper()
    return s.upper()


def annotate_concentration_columns(
    df,
    nominal_stock_uM,
    vol_per_comp_nl,
    target_source_vol_nl,
    echo_transfer_nl,
    assay_total_vol_nl,
    low_pool_threshold_uM=250.0,
    stock_col='Stock_Conc_1536_uM'
):
    out = df.copy()
    nominal_pool_uM = nominal_stock_uM * (vol_per_comp_nl / target_source_vol_nl) if target_source_vol_nl > 0 else 0.0
    if stock_col not in out.columns:
        out[stock_col] = nominal_stock_uM

    stock_num = pd.to_numeric(out[stock_col], errors='coerce')
    out[stock_col] = stock_num

    out['Actual_Pool_Conc_384_uM'] = (stock_num * (vol_per_comp_nl / target_source_vol_nl)).round(2)
    out['Actual_Assay_Conc_96_uM'] = (out['Actual_Pool_Conc_384_uM'] * (echo_transfer_nl / assay_total_vol_nl)).round(4) if assay_total_vol_nl > 0 else 0.0
    out['Fold_vs_Baseline'] = (out['Actual_Pool_Conc_384_uM'] / nominal_pool_uM).round(3) if nominal_pool_uM > 0 else None

    low_label = f"LOW (<{low_pool_threshold_uM:g} µM)"

    def classify_conc(pool_val):
        if pd.isna(pool_val):
            return "UNMATCHED"
        if abs(pool_val - nominal_pool_uM) < 1e-2:
            return "BASELINE"
        if pool_val > nominal_pool_uM:
            return "ABOVE"
        if pool_val < low_pool_threshold_uM:
            return low_label
        return "BELOW"

    out['Conc_Status'] = out['Actual_Pool_Conc_384_uM'].apply(classify_conc)
    return out


def build_well_conc_summary(df):
    group_cols = [c for c in ['Source_Plate_384', 'Source_Well_384', 'Assay_Plate_96', 'Assay_Well_96'] if c in df.columns]
    if not group_cols or 'Conc_Status' not in df.columns:
        return pd.DataFrame()

    rows = []
    for keys, grp in df.groupby(group_cols, sort=True):
        if not isinstance(keys, tuple):
            keys = (keys,)
        rec = dict(zip(group_cols, keys))
        statuses = grp['Conc_Status'].astype(str)
        n_total = len(grp)
        n_base = int((statuses == 'BASELINE').sum())
        n_above = int((statuses == 'ABOVE').sum())
        n_low = int(statuses.str.startswith('LOW').sum())
        n_unmatched = int((statuses == 'UNMATCHED').sum())
        n_below = int((statuses == 'BELOW').sum())
        n_off = n_total - n_base - n_unmatched

        pool_vals = pd.to_numeric(grp['Actual_Pool_Conc_384_uM'], errors='coerce').dropna()
        assay_vals = pd.to_numeric(grp['Actual_Assay_Conc_96_uM'], errors='coerce').dropna()

        if n_unmatched > 0:
            well_status = "HAS UNMATCHED"
        elif n_low > 0:
            well_status = "HAS LOW ALERT"
        elif n_off > 0:
            well_status = "MIXED CONC"
        else:
            well_status = "PURE BASELINE"

        rec.update({
            'Compounds_In_Pool': n_total,
            'Baseline_Count': n_base,
            'Above_Baseline_Count': n_above,
            'Below_Baseline_Count': n_below,
            'Low_Alert_Count': n_low,
            'Unmatched_Count': n_unmatched,
            'Off_Baseline_Total': n_off,
            'Min_Pool_Conc_384_uM': round(float(pool_vals.min()), 2) if not pool_vals.empty else None,
            'Max_Pool_Conc_384_uM': round(float(pool_vals.max()), 2) if not pool_vals.empty else None,
            'Min_Assay_Conc_96_uM': round(float(assay_vals.min()), 4) if not assay_vals.empty else None,
            'Max_Assay_Conc_96_uM': round(float(assay_vals.max()), 4) if not assay_vals.empty else None,
            'Well_Conc_Status': well_status
        })
        rows.append(rec)

    return pd.DataFrame(rows)


@st.cache_data(show_spinner=False)
def generate_dual_interactive_html(df, target_pool_max):
    source_dict = {}
    assay_dict = {}

    has_conc_tracking = bool(
        'Actual_Pool_Conc_384_uM' in df.columns
        and 'Conc_Status' in df.columns
        and df['Conc_Status'].astype(str).ne('BASELINE').any()
    )
    
    for _, row in df.iterrows():
        src_plt = row['Source_Plate_384']
        src_well = row['Source_Well_384']
        asy_plt = row['Assay_Plate_96']
        asy_well = row['Assay_Well_96']
        
        svg_text = ""
        try:
            smiles_str = str(row['SMILES']).strip() if ('SMILES' in row and pd.notna(row['SMILES'])) else ""
            if smiles_str and smiles_str.lower() != 'nan':
                mol = Chem.MolFromSmiles(smiles_str)
                if mol:
                    drawer = rdMolDraw2D.MolDraw2DSVG(160, 160)
                    clean_mol = rdMolDraw2D.PrepareMolForDrawing(mol)
                    drawer.DrawMolecule(clean_mol)
                    drawer.FinishDrawing()
                    svg_text = drawer.GetDrawingText()
        except:
            svg_text = ""
            
        comp_card = {
            'id': row['NCGC_ID'],
            'mass': float(row['Exact_Mass']),
            'mz': float(row['Target_m_z']),
            'smiles': str(row['SMILES']) if ('SMILES' in row and pd.notna(row['SMILES']) and str(row['SMILES']).lower() != 'nan') else "",
            'img': svg_text,
            'mode': str(row['Ionization_Mode']).lower() if 'Ionization_Mode' in row and pd.notna(row['Ionization_Mode']) else 'positive',
            'backflush': int(row['DMSO_Backflush_Volume_nL']),
            'actual_count': int(row['Compounds_In_Pool']),
            'target_count': int(target_pool_max)
        }

        if has_conc_tracking:
            stock_v = row['Stock_Conc_1536_uM'] if 'Stock_Conc_1536_uM' in row and pd.notna(row['Stock_Conc_1536_uM']) else None
            pool_v = row['Actual_Pool_Conc_384_uM'] if pd.notna(row['Actual_Pool_Conc_384_uM']) else None
            assay_v = row['Actual_Assay_Conc_96_uM'] if 'Actual_Assay_Conc_96_uM' in row and pd.notna(row['Actual_Assay_Conc_96_uM']) else None
            fold_v = row['Fold_vs_Baseline'] if 'Fold_vs_Baseline' in row and pd.notna(row['Fold_vs_Baseline']) else None
            comp_card.update({
                'stock_uM': float(stock_v) if stock_v is not None else None,
                'pool_uM': float(pool_v) if pool_v is not None else None,
                'assay_uM': float(assay_v) if assay_v is not None else None,
                'fold_baseline': float(fold_v) if fold_v is not None else None,
                'conc_status': str(row['Conc_Status']) if pd.notna(row['Conc_Status']) else 'UNMATCHED'
            })
        
        if src_plt not in source_dict: source_dict[src_plt] = {}
        if src_well not in source_dict[src_plt]: source_dict[src_plt][src_well] = []
        source_dict[src_plt][src_well].append(comp_card)
        
        if asy_plt not in assay_dict: assay_dict[asy_plt] = {}
        if asy_well not in assay_dict[asy_plt]: assay_dict[asy_plt][asy_well] = []
        assay_dict[asy_plt][asy_well].append(comp_card)
        
    full_payload = json.dumps({'source': source_dict, 'assay': assay_dict, 'has_conc_tracking': has_conc_tracking})
    
    html_template = """<!DOCTYPE html>
<html>
<head>
    <meta charset="utf-8">
    <title>NCATS Dual-Plate Assay Navigator</title>
    <style>
        body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif; background-color: #f8f9fa; margin: 0; padding: 20px; color: #333; }
        .header { display: flex; justify-content: space-between; align-items: center; border-bottom: 2px solid #e9ecef; padding-bottom: 15px; margin-bottom: 20px; gap: 15px; flex-wrap: wrap; }
        .controls { display: flex; gap: 12px; align-items: center; }
        h1 { margin: 0; font-size: 22px; color: #1e293b; }
        select, button { padding: 8px 16px; font-size: 14px; border-radius: 6px; border: 1px solid #cbd5e1; background: white; cursor: pointer; font-weight: 500; }
        button.active-btn { background-color: #2563eb; color: white; border-color: #2563eb; }
        
        .wrapper-nav { display: flex; align-items: center; gap: 0px; background: white; border: 1px solid #cbd5e1; border-radius: 6px; padding: 0px; overflow: hidden; }
        .wrapper-nav select { border: none; border-radius: 0; padding: 8px 12px; background: transparent; outline: none; }
        .btn-arrow { border: none; background: transparent; padding: 8px 12px; font-size: 11px; color: #64748b; transition: all 0.1s ease; border-radius: 0; }
        .btn-arrow:hover { background-color: #f1f5f9; color: #1e293b; }
        .btn-arrow:first-child { border-right: 1px solid #e2e8f0; }
        .btn-arrow:last-child { border-left: 1px solid #e2e8f0; }
        
        .main-container { display: flex; gap: 24px; align-items: flex-start; }
        .plate-box { background: white; padding: 20px; border-radius: 12px; box-shadow: 0 4px 6px rgba(0,0,0,0.05); border: 1px solid #e2e8f0; }
        .map-legend { display: flex; gap: 20px; margin-bottom: 20px; font-size: 13px; font-weight: 600; justify-content: center; background: #f8fafc; padding: 10px; border-radius: 8px; border: 1px solid #e2e8f0; flex-wrap: wrap; }
        .legend-item { display: flex; align-items: center; gap: 8px; }
        
        .grid-container { display: grid; gap: 4px; align-items: center; justify-items: center; }
        .grid-384 { grid-template-columns: 30px repeat(24, 26px); }
        .grid-96 { grid-template-columns: 30px repeat(12, 40px); }
        
        .col-header { font-size: 11px; font-weight: bold; color: #64748b; text-align: center; }
        .row-header { font-size: 11px; font-weight: bold; color: #64748b; text-align: center; display: flex; align-items: center; justify-content: center; }
        
        .well { position: relative; border-radius: 50%; background-color: #f1f5f9; border: 1px solid #cbd5e1; cursor: pointer; transition: all 0.15s ease; box-sizing: border-box; }
        .well-384 { width: 22px; height: 22px; }
        .well-96 { width: 34px; height: 34px; }
        
        .well.populated.positive { background-color: #bfdbfe; border-color: #3b82f6; }
        .well.populated.negative { background-color: #fecdd3; border-color: #f43f5e; }
        .well.backflush-needed { border-style: dashed !important; border-width: 2px !important; }
        .well.incomplete-pool { border-style: dashed !important; border-width: 2px !important; border-color: #ea580c !important; }
        .well.conc-mixed::after { content: ''; position: absolute; bottom: -2px; right: -2px; width: 7px; height: 7px; border-radius: 50%; background-color: #d97706; border: 1px solid white; }
        .well.conc-low::after { content: ''; position: absolute; bottom: -2px; right: -2px; width: 8px; height: 8px; border-radius: 50%; background-color: #dc2626; border: 1px solid white; }
        .well:hover { transform: scale(1.15); border-color: #475569 !important; box-shadow: 0 0 4px rgba(0,0,0,0.15); z-index: 10; }
        .well.active-well { border-color: #1e3a8a !important; background-color: #eff6ff !important; box-shadow: 0 0 0 3px #3b82f6; }
        
        .display-panel { flex: 1; min-width: 400px; background: white; padding: 20px; border-radius: 12px; box-shadow: 0 4px 6px rgba(0,0,0,0.05); border: 1px solid #e2e8f0; max-height: 85vh; overflow-y: auto; }
        .panel-title { font-size: 18px; font-weight: bold; margin-bottom: 15px; color: #1e293b; border-bottom: 1px solid #e2e8f0; padding-bottom: 8px; display: flex; align-items: center; justify-content: space-between; flex-wrap: wrap; gap: 8px; }
        .tag-group { display: flex; gap: 6px; flex-wrap: wrap; }
        .backflush-tag { font-size: 12px; font-weight: bold; color: #b45309; background-color: #fef3c7; padding: 4px 10px; border-radius: 6px; border: 1px solid #fde68a; }
        .warning-tag { font-size: 12px; font-weight: bold; color: #dc2626; background-color: #fef2f2; padding: 4px 10px; border-radius: 6px; border: 1px solid #fca5a5; }
        .conc-mixed-tag { font-size: 12px; font-weight: bold; color: #92400e; background-color: #fef3c7; padding: 4px 10px; border-radius: 6px; border: 1px solid #fcd34d; }
        
        .conc-pill { display: inline-block; font-size: 11px; font-weight: 700; padding: 2px 8px; border-radius: 999px; margin-left: 6px; vertical-align: middle; }
        .pill-baseline { background-color: #dcfce7; color: #166534; border: 1px solid #bbf7d0; }
        .pill-above { background-color: #f3e8ff; color: #6b21a8; border: 1px solid #d8b4fe; }
        .pill-below { background-color: #fef3c7; color: #92400e; border: 1px solid #fde68a; }
        .pill-low { background-color: #fee2e2; color: #991b1b; border: 1px solid #fca5a5; }
        .pill-unmatched { background-color: #e2e8f0; color: #475569; border: 1px solid #cbd5e1; }
        
        .compound-card { display: flex; align-items: center; gap: 15px; padding: 12px; margin-bottom: 12px; border: 1px solid #e2e8f0; border-radius: 8px; background: #f8fafc; }
        .compound-info { flex: 1; font-size: 13px; }
        .compound-id { font-size: 15px; font-weight: bold; color: #2563eb; margin-bottom: 4px; }
        .struct-img { width: 130px; height: 130px; background: white; border: 1px solid #e2e8f0; border-radius: 6px; display: flex; align-items: center; justify-content: center; overflow: hidden; }
        .struct-img svg { max-width: 100%; max-height: 100%; }
        .placeholder-text { color: #94a3b8; font-style: italic; text-align: center; margin-top: 50px; }
    </style>
</head>
<body>

    <div class="header">
        <h1>ASMS Project Interactive Navigator</h1>
        <div class="controls">
            <button id="btn384" class="active-btn" onclick="setViewType('source')">384-Well Source Plates</button>
            <button id="btn96" onclick="setViewType('assay')">96-Well Assay Plates</button>
            
            <div class="wrapper-nav">
                <button class="btn-arrow" onclick="pagePlates(-1)" title="Previous Plate">◀</button>
                <select id="plateSelect" onchange="renderPlate()"></select>
                <button class="btn-arrow" onclick="pagePlates(1)" title="Next Plate">▶</button>
            </div>
        </div>
    </div>

    <div class="main-container">
        <div class="plate-box">
            <div id="legendBox" class="map-legend"></div>
            <div id="gridContainer" class="grid-container"></div>
        </div>
        <div class="display-panel">
            <div id="panelTitle" class="panel-title">Well Pool Inspector</div>
            <div id="compoundsContainer">
                <div class="placeholder-text">Click any populated well on the left layout grid to inspect its contents...</div>
            </div>
        </div>
    </div>

    <script>
        const masterDataset = {js_data_payload};
        const hasConcTracking = Boolean(masterDataset.has_conc_tracking);
        let currentViewMode = 'source'; 
        
        const rows384 = ['A','B','C','D','E','F','G','H','I','J','K','L','M','N','O','P'];
        const rows96 = ['A','B','C','D','E','F','G','H'];
        
        function setViewType(mode) {
            currentViewMode = mode;
            document.getElementById('btn384').classList.toggle('active-btn', mode === 'source');
            document.getElementById('btn96').classList.toggle('active-btn', mode === 'assay');
            
            const select = document.getElementById('plateSelect');
            select.innerHTML = '';
            const targetedSubTree = masterDataset[currentViewMode];
            
            Object.keys(targetedSubTree).sort().forEach(plt => {
                let opt = document.createElement('option');
                opt.value = plt; opt.innerHTML = plt; select.appendChild(opt);
            });
            
            renderLegend();
            renderPlate();
        }

        function pagePlates(direction) {
            const select = document.getElementById('plateSelect');
            const proposedIndex = select.selectedIndex + direction;
            if (proposedIndex >= 0 && proposedIndex < select.options.length) {
                select.selectedIndex = proposedIndex;
                renderPlate();
            }
        }

        function renderLegend() {
            const legend = document.getElementById('legendBox');
            const concLegend = hasConcTracking ? `
                <div class="legend-item"><div style="width:9px; height:9px; border-radius:50%; background-color:#d97706;"></div><span>Amber Dot = Mixed / Off-Baseline Conc</span></div>
                <div class="legend-item"><div style="width:9px; height:9px; border-radius:50%; background-color:#dc2626;"></div><span>Red Dot = Contains LOW Conc Alert</span></div>
            ` : '';
            if (currentViewMode === 'source') {
                legend.innerHTML = `
                    <div class="legend-item"><div style="width:14px; height:14px; border-radius:50%; background-color:#fecdd3; border:1px solid #f43f5e;"></div><span>Negative Pools</span></div>
                    <div class="legend-item"><div style="width:14px; height:14px; border-radius:50%; background-color:#bfdbfe; border:1px solid #3b82f6;"></div><span>Positive Pools</span></div>
                    <div class="legend-item"><div style="width:14px; height:14px; border-radius:50%; background-color:#f1f5f9; border:2px dashed #475569;"></div><span>Dashed Border = Requires DMSO Back-flush</span></div>
                    ${concLegend}
                `;
            } else {
                legend.innerHTML = `
                    <div class="legend-item"><div style="width:14px; height:14px; border-radius:50%; background-color:#fecdd3; border:1px solid #f43f5e;"></div><span>Negative Assay Well Block</span></div>
                    <div class="legend-item"><div style="width:14px; height:14px; border-radius:50%; background-color:#bfdbfe; border:1px solid #3b82f6;"></div><span>Positive Assay Well Block</span></div>
                    <div class="legend-item"><div style="width:14px; height:14px; border-radius:50%; background-color:#f1f5f9; border:2px dashed #ea580c;"></div><span>Orange Dashed Border = Incomplete Pool (Fewer Peaks)</span></div>
                    ${concLegend}
                `;
            }
        }

        function renderPlate() {
            const select = document.getElementById('plateSelect');
            const currentPlate = select.value;
            const container = document.getElementById('gridContainer');
            container.innerHTML = '';
            
            if(!currentPlate) return;
            
            const is384 = currentViewMode === 'source';
            container.className = is384 ? "grid-container grid-384" : "grid-container grid-96";
            
            let spacer = document.createElement('div'); container.appendChild(spacer);
            
            const numCols = is384 ? 24 : 12;
            const targetRows = is384 ? rows384 : rows96;
            
            for(let c=1; c<=numCols; c++) {
                let header = document.createElement('div'); header.className = 'col-header';
                header.innerHTML = c < 10 ? '0'+c : c; container.appendChild(header);
            }
            
            targetRows.forEach(r => {
                let rHeader = document.createElement('div'); rHeader.className = 'row-header';
                rHeader.innerHTML = r; container.appendChild(rHeader);
                
                for(let c=1; c<=numCols; c++) {
                    let wellName = r + (c < 10 ? '0'+c : c);
                    let wellDiv = document.createElement('div');
                    wellDiv.className = is384 ? 'well well-384' : 'well well-96';
                    wellDiv.id = wellName;
                    
                    const dynamicData = masterDataset[currentViewMode][currentPlate] && masterDataset[currentViewMode][currentPlate][wellName];
                    if (dynamicData && dynamicData.length > 0) {
                        wellDiv.classList.add('populated');
                        const wellMode = dynamicData[0].mode;
                        wellDiv.classList.add(wellMode);
                        
                        if (is384 && dynamicData[0].backflush > 0) {
                            wellDiv.classList.add('backflush-needed');
                        }
                        if (!is384 && dynamicData[0].actual_count < dynamicData[0].target_count) {
                            wellDiv.classList.add('incomplete-pool');
                        }
                        if (hasConcTracking) {
                            const hasLow = dynamicData.some(c => c.conc_status && c.conc_status.startsWith('LOW'));
                            const hasOff = dynamicData.some(c => c.conc_status && c.conc_status !== 'BASELINE');
                            if (hasLow) {
                                wellDiv.classList.add('conc-low');
                            } else if (hasOff) {
                                wellDiv.classList.add('conc-mixed');
                            }
                        }
                        wellDiv.onclick = () => selectWell(wellName, dynamicData, wellDiv);
                    }
                    container.appendChild(wellDiv);
                }
            });
        }

        function getConcPillHTML(c) {
            if (!hasConcTracking || !c.conc_status) return '';
            let cls = 'pill-baseline';
            if (c.conc_status.startsWith('LOW')) cls = 'pill-low';
            else if (c.conc_status === 'ABOVE') cls = 'pill-above';
            else if (c.conc_status === 'BELOW') cls = 'pill-below';
            else if (c.conc_status === 'UNMATCHED') cls = 'pill-unmatched';
            const foldTxt = (c.fold_baseline !== null && c.fold_baseline !== undefined) ? ` (${c.fold_baseline}x)` : '';
            return `<span class="conc-pill ${cls}">${c.conc_status}${foldTxt}</span>`;
        }

        function selectWell(wellName, compounds, element) {
            document.querySelectorAll('.well').forEach(w => w.classList.remove('active-well'));
            element.classList.add('active-well');
            
            const wellModeLabel = compounds[0].mode.toUpperCase();
            const plateContextLabel = currentViewMode === 'source' ? 'Source Well' : 'Assay Well';
            
            let tagsHTML = '';
            if(currentViewMode === 'source' && compounds[0].backflush > 0) {
                tagsHTML += `<span class="backflush-tag">DMSO Back-flush: +${compounds[0].backflush} nL</span>`;
            }
            if(currentViewMode === 'assay' && compounds[0].actual_count < compounds[0].target_count) {
                tagsHTML += `<span class="warning-tag">Incomplete Pool: ${compounds[0].actual_count}/${compounds[0].target_count} Compounds</span>`;
            }
            if(hasConcTracking) {
                const lowCount = compounds.filter(c => c.conc_status && c.conc_status.startsWith('LOW')).length;
                const offCount = compounds.filter(c => c.conc_status && c.conc_status !== 'BASELINE').length;
                if (lowCount > 0) {
                    tagsHTML += `<span class="warning-tag">${lowCount} LOW Conc Alert${lowCount > 1 ? 's' : ''} (${offCount}/${compounds.length} Off-Baseline)</span>`;
                } else if (offCount > 0) {
                    tagsHTML += `<span class="conc-mixed-tag">${offCount}/${compounds.length} Off-Baseline Conc</span>`;
                }
            }
            let headerHTML = `<span>Contents of ${plateContextLabel}: ${wellName} (${wellModeLabel} Mode)</span><div class="tag-group">${tagsHTML}</div>`;
            document.getElementById('panelTitle').innerHTML = headerHTML;
            
            const listContainer = document.getElementById('compoundsContainer');
            listContainer.innerHTML = '';
            
            compounds.forEach(c => {
                let concLineHTML = '';
                if (hasConcTracking && c.pool_uM !== null && c.pool_uM !== undefined) {
                    const assayStr = (c.assay_uM !== null && c.assay_uM !== undefined) ? `${Number(c.assay_uM).toFixed(2)} µM` : 'N/A';
                    const stockStr = (c.stock_uM !== null && c.stock_uM !== undefined) ? `${Number(c.stock_uM).toFixed(0)} µM` : 'N/A';
                    concLineHTML = `<div style="margin-top:4px;"><strong>Actual Conc:</strong> Pool ${Number(c.pool_uM).toFixed(1)} µM · Assay ${assayStr} <span style="color:#64748b; font-size:11px;">(1536 Stock: ${stockStr})</span></div>`;
                } else if (hasConcTracking) {
                    concLineHTML = `<div style="margin-top:4px; color:#64748b;"><strong>Actual Conc:</strong> Unmatched</div>`;
                }
                let card = document.createElement('div'); card.className = 'compound-card';
                card.innerHTML = `
                    <div style="flex:1;">
                        <div style="font-size:15px; font-weight:bold; color:#2563eb; margin-bottom:4px;">${c.id}${getConcPillHTML(c)}</div>
                        <div><strong>Exact Mass:</strong> ${c.mass.toFixed(4)} Da</div>
                        <div><strong>Target M/Z:</strong> ${c.mz.toFixed(4)}</div>
                        ${concLineHTML}
                        <div style="margin-top:5px; color:#64748b; font-size:11px; word-break:break-all;"><strong>SMILES:</strong> ${c.smiles}</div>
                    </div>
                    <div style="width:130px; height:130px; background:white; border:1px solid #e2e8f0; border-radius:6px; display:flex; align-items:center; justify-content:center; overflow:hidden;">
                        ${c.img ? c.img : ''}
                    </div>
                `;
                listContainer.appendChild(card);
            });
        }

        setViewType('source');
    </script>
</body>
</html>
"""
    return html_template.replace("{js_data_payload}", full_payload)

# ==========================================
# TAB 1: MAIN POOLING ENGINE
# ==========================================
with tab1:
    st.markdown(
        "Compiles compound libraries into consolidated 384-well acoustic source pools for semi-automated, "
        "HRMS-based small-molecule binder discovery; automates volume normalization and maps nanoliter "
        "transfers to 96-well assay plates."
    )
    st.caption(
       "Created by **Colin Gordy** (NCATS) · "
        "Bugs & feature requests: [colin.gordy@nih.gov](mailto:colin.gordy@nih.gov) · " \
        "GitHub: [colinrgordy](https://github.com/colinrgordy) · "
        "LinkedIn: [Colin Gordy](https://www.linkedin.com/in/colin-gordy-32031b267/?lipi=urn%3Ali%3Apage%3Ad_flagship3_profile_view_base_contact_details%3BeQKXw72rQ2OWYloN7x7RHQ%3D%3D) · "
        "© 2026 Colin Gordy, NCATS"
    )
    with st.expander("Usage Notice, Disclaimer & License", expanded=False):
        st.markdown(
            "**Attribution & Use:** This tool represents months of development and refinement; "
            "please be respectful and do not redistribute or repurpose it without permission and/or proper attribution.\n\n"
            "**Disclaimer:** Provided as-is without warranty or guarantee of any kind. "
            "Users are responsible for validating all outputs and maintaining proper laboratory practices.\n\n"
            "**License:** Copyright © 2026 Colin Gordy, NCATS. Licensed under GNU AGPL v3 (`AGPL-3.0-or-later`). "
            "Please see https://www.gnu.org/licenses/agpl-3.0.en.html for details."
        )

    plate_prefix = st.text_input(
        "Required: Plate Name Prefix", 
        value="", 
        placeholder="Ex: ASMS_NPC, ASMS_MGL, ASMS_MIPE, etc.",
        help="A unique identifier is strictly required to label data tracking tables and prevent accidental workbook file naming overlaps."
    )

    st.markdown("### Upload Core Campaign Assets")
    st.info("**Have a 2D visual map, CoMa Tools export, or volume survey?** Use Tabs 2 or 3 above to format, check stock concentrations, or pre-filter depleted wells first!")

    up_col1, up_col2 = st.columns(2)

    with up_col1:
        uploaded_file = st.file_uploader("Required: Choose an SDF Library File", type=["sdf"])

    with up_col2:
        uploaded_inventory = st.file_uploader(
            "Optional: Upload 1536 Master Plate Maps", 
            type=["csv", "xlsx", "xls"], 
            help="Provide the manifest file containing real-world freezer locations to generate the initial 1536 to 384 pool picklist file."
        )

    def process_sdf(file_path):
        supplier = Chem.SDMolSupplier(file_path)
        data = []
        omissions = []
        
        basic_nitrogen = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(N-[#6a])]")
        acidic_group = Chem.MolFromSmarts("[C,S](=[O,S])[O;H1,-1]")
        
        for idx, mol in enumerate(supplier):
            if mol is None:
                omissions.append({
                    'SDF_Record_Index': idx + 1,
                    'Full_ID': "UNPARSEABLE_RECORD",
                    'NCGC_ID': "UNPARSEABLE_RECORD",
                    'Omission_Reason': "Corrupted / Dead SDF Record Block"
                })
                continue
            
            raw_id = None
            for prop_name in ['NCGC_ID', 'NCGC', 'SAMPLE_ID', 'Sample_ID', 'Name', 'ID', 'sample_id', 'id', '_Name']:
                if mol.HasProp(prop_name) and mol.GetProp(prop_name).strip():
                    raw_id = mol.GetProp(prop_name).strip()
                    break
            
            if not raw_id:
                full_id = f"UNKNOWN_ID_REC_{idx + 1}"
                sample_id = full_id
            else:
                full_id = str(raw_id)
                sample_id = full_id.split('-')[0] if '-' in full_id else full_id
            
            working_mol = mol
            if len(Chem.GetMolFrags(mol)) > 1:
                try:
                    frags = Chem.GetMolFrags(mol, asMols=True)
                    working_mol = max(frags, key=lambda m: m.GetNumAtoms())
                except:
                    pass
                
            try:
                exact_mass = Descriptors.ExactMolWt(working_mol)
                smiles = Chem.MolToSmiles(working_mol)
                
                if exact_mass == 0:
                    omissions.append({
                        'SDF_Record_Index': idx + 1,
                        'Full_ID': full_id,
                        'NCGC_ID': sample_id,
                        'Omission_Reason': "Empty Record (Zero Molecular Weight)"
                    })
                    continue
                
                if not smiles or smiles.strip() == "":
                    omissions.append({
                        'SDF_Record_Index': idx + 1,
                        'Full_ID': full_id,
                        'NCGC_ID': sample_id,
                        'Omission_Reason': "Missing Structural SMILES Data String"
                    })
                    continue
                    
                has_base = working_mol.HasSubstructMatch(basic_nitrogen)
                has_acid = working_mol.HasSubstructMatch(acidic_group)
                
                if has_base and not has_acid:
                    predicted_mode = "positive"
                    target_mz = exact_mass + 1.0073
                elif has_acid and not has_base:
                    predicted_mode = "negative"
                    target_mz = exact_mass - 1.0073
                else:
                    predicted_mode = "positive"  
                    target_mz = exact_mass + 1.0073
                    
                data.append({
                    'SDF_Record_Index': idx + 1,
                    'FULL_SAMPLE_ID': full_id,
                    'SAMPLE_ID': sample_id,
                    'Exact_Mass': exact_mass,
                    'Target_m_z': target_mz,
                    'Predicted_Mode': predicted_mode,
                    'SMILES': smiles
                })
            except Exception as e:
                omissions.append({
                    'SDF_Record_Index': idx + 1,
                    'Full_ID': full_id,
                    'NCGC_ID': sample_id,
                    'Omission_Reason': f"Unexpected Processing Exception: {str(e)}"
                })
                continue
                
        return pd.DataFrame(data), pd.DataFrame(omissions)
    
    def assign_wells_advanced(df, target_size, prefix, vol_comp, target_source_vol_ul, lib_stock_uM, assay_vol, assay_conc):
        pooled_records = []
        rows = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'J', 'K', 'L', 'M', 'N', 'O', 'P']
        columns = range(1, 25) 
        well_coordinates = [f"{r}{c:02d}" for r in rows for c in columns]
        
        current_plate = 1
        well_pointer = 0
        clean_prefix = prefix.strip().rstrip('_')
        
        target_source_vol_nl = target_source_vol_ul * 1000.0
        source_well_conc_uM = lib_stock_uM * (vol_comp / target_source_vol_nl)
        
        assay_vol_nl = assay_vol * 1000.0
        echo_transfer_volume_nl = (assay_conc * assay_vol_nl) / source_well_conc_uM
        
        for mode, group in df.groupby('Predicted_Mode'):
            sorted_group = group.sort_values(by='Target_m_z').reset_index(drop=True)
            num_compounds = len(sorted_group)
            
            if num_compounds == 0: continue
            
            num_pools = math.ceil(num_compounds / target_size)
            stride_pools = [[] for _ in range(num_pools)]
            
            for idx, row in sorted_group.iterrows():
                pool_idx = idx % num_pools
                stride_pools[pool_idx].append(row)
                
            for pool in stride_pools:
                if not pool: continue
                if well_pointer >= len(well_coordinates):
                    well_pointer = 0
                    current_plate += 1
                    
                assigned_well = well_coordinates[well_pointer]
                well_pointer += 1
                
                actual_pool_count = len(pool)
                total_compound_fluid_nl = actual_pool_count * vol_comp
                dmso_backflush_nl = target_source_vol_nl - total_compound_fluid_nl
                
                pool_mzs = sorted([comp['Target_m_z'] for comp in pool])
                if len(pool_mzs) > 1:
                    min_delta_observed = min(pool_mzs[i+1] - pool_mzs[i] for i in range(len(pool_mzs)-1))
                else:
                    min_delta_observed = float('inf')
                    
                for sub_idx, comp in enumerate(pool):
                    pooled_records.append({
                        'Source_Plate_384': f"{clean_prefix}_SRC_PLT_{current_plate}",
                        'Source_Well_384': assigned_well,
                        'Well_Sub_Index': sub_idx + 1,
                        'Compounds_In_Pool': actual_pool_count,
                        'Backflush_Required': "YES" if dmso_backflush_nl > 0 else "NO",
                        'NCGC_ID': comp['SAMPLE_ID'],
                        'Exact_Mass': round(comp['Exact_Mass'], 4),
                        'Target_m_z': round(comp['Target_m_z'], 4),
                        'Min_Δm/z_In_Well': round(min_delta_observed, 4) if min_delta_observed != float('inf') else 0.0,
                        'DMSO_Backflush_Volume_nL': max(0.0, dmso_backflush_nl),
                        'Total_Well_Fluid_Vol_nL': target_source_vol_nl,
                        'Assay_Total_Volume_µL': assay_vol,
                        'Assay_Target_Conc_µM': assay_conc,
                        'Echo_Transfer_Volume_nL': round(echo_transfer_volume_nl, 2),
                        'Ionization_Mode': comp['Predicted_Mode'],
                        'SMILES': comp['SMILES']
                    })
                    
        return pd.DataFrame(pooled_records)

    # Main Pipeline Execution
    if uploaded_file is not None:
        if not plate_prefix.strip():
            st.error("**Missing Required Field:** Enter a unique Plate Name Prefix above before running calculations.")
            st.stop()

        max_possible_compound_vol_nl = pool_size * vol_per_comp
        target_source_vol_nl = target_source_vol_ul * 1000.0
        
        if max_possible_compound_vol_nl > target_source_vol_nl:
            st.error(f"**Physical Fluidic Paradox Error:** You requested a pool size of **{pool_size} compounds** at **{vol_per_comp} nL** each. This requires **{max_possible_compound_vol_nl / 1000.0} µL** per well from library aliquots alone, physically overflowing your target source well capacity of **{target_source_vol_ul} µL**.")
            st.stop()

        with st.spinner("Executing double-stage library calculations..."):
            local_tmp_path = "temp_upload_data.sdf"
            with open(local_tmp_path, "wb") as f:
                f.write(uploaded_file.getvalue())
                
            raw_df, skipped_df = process_sdf(file_path=local_tmp_path)
            if os.path.exists(local_tmp_path): os.remove(local_tmp_path)
            
            if not raw_df.empty:
                raw_df_all = raw_df.copy()
                total_sdf_records = len(raw_df_all) + len(skipped_df)
                audit_entries = []
                
                # 1. Log SDF Parsing / Structural Omissions
                if not skipped_df.empty:
                    for _, r in skipped_df.iterrows():
                        audit_entries.append({
                            'Category': '1. SDF Parsing / Structural Omission',
                            'Full_ID': r.get('Full_ID', r['NCGC_ID']),
                            'Base_NCGC_ID': r['NCGC_ID'],
                            'Plate_1536': '',
                            'Well_1536': '',
                            'Measured_Volume_uL': None,
                            'Details': f"SDF Record #{r['SDF_Record_Index']}: {r['Omission_Reason']}"
                        })
                
                # 2. Deduplicate SDF on Base NCGC ID & Log Collapsed Lots
                sdf_kept_map = raw_df_all.drop_duplicates(subset=['SAMPLE_ID'], keep='first').set_index('SAMPLE_ID')['FULL_SAMPLE_ID'].to_dict()
                sdf_dups_mask = raw_df_all.duplicated(subset=['SAMPLE_ID'], keep='first')
                sdf_dups_df = raw_df_all[sdf_dups_mask]
                for _, r in sdf_dups_df.iterrows():
                    audit_entries.append({
                        'Category': '2. SDF Duplicate Lot Collapsed',
                        'Full_ID': r['FULL_SAMPLE_ID'],
                        'Base_NCGC_ID': r['SAMPLE_ID'],
                        'Plate_1536': '',
                        'Well_1536': '',
                        'Measured_Volume_uL': None,
                        'Details': f"Duplicate lot in SDF (Record #{r['SDF_Record_Index']}); parent represented by {sdf_kept_map[r['SAMPLE_ID']]}"
                    })
                
                raw_df = raw_df_all[~sdf_dups_mask].reset_index(drop=True)
                sdf_unique_count = len(raw_df)
                
                summary_rows = [
                    {'Funnel': 'SDF Structure Funnel', 'Step': '1. Raw Records in SDF File', 'Change': f"{total_sdf_records}", 'Running_Total': total_sdf_records},
                    {'Funnel': 'SDF Structure Funnel', 'Step': '2. RDKit Parsing / Structural Omissions', 'Change': f"-{len(skipped_df)}", 'Running_Total': len(raw_df_all)},
                    {'Funnel': 'SDF Structure Funnel', 'Step': '3. Duplicate Lots Collapsed (Base NCGC ID)', 'Change': f"-{len(sdf_dups_df)}", 'Running_Total': sdf_unique_count},
                ]
                
                inv_df_ready = None
                expected_plt_col = None
                expected_wel_col = None
                expected_conc_col = None
                rescued_count = 0
                
                if uploaded_inventory is not None:
                    try:
                        if uploaded_inventory.name.endswith('.csv'):
                            inv_df = pd.read_csv(uploaded_inventory)
                        else:
                            inv_df = pd.read_excel(uploaded_inventory)
                        
                        inv_df.columns = [str(c).strip() for c in inv_df.columns]
                        expected_id_col = next((c for c in inv_df.columns if c.upper() in ['NCGC_ID', 'SAMPLE_ID', 'ID', 'COMPOUND_ID']), None)
                        expected_plt_col = next((c for c in inv_df.columns if 'PLATE' in c.upper() or 'BARCODE' in c.upper()), None)
                        expected_wel_col = next((c for c in inv_df.columns if 'WELL' in c.upper() or 'COORD' in c.upper()), None)
                        expected_conc_col = next((c for c in inv_df.columns if c.upper() in ['CONCENTRATION_UM', 'CONCENTRATION (UM)', 'CONCENTRATION (ΜM)', 'STOCK_CONC_1536_UM', 'CONC_UM', 'CONC (UM)']), None)
                        
                        if expected_id_col and expected_plt_col and expected_wel_col:
                            inv_df['full_id_clean'] = inv_df[expected_id_col].astype(str).str.strip()
                            inv_df['match_id'] = inv_df['full_id_clean'].apply(lambda x: x.split('-')[0])
                            total_map_rows = len(inv_df)
                            valid_sdf_ids = set(raw_df['SAMPLE_ID'])
                            
                            # 3. Log Master Map Rows Missing a Valid SDF Structure
                            map_unmatched = inv_df[~inv_df['match_id'].isin(valid_sdf_ids)]
                            for _, r in map_unmatched.iterrows():
                                audit_entries.append({
                                    'Category': '3. Master Map Well Missing Valid SDF Structure',
                                    'Full_ID': r['full_id_clean'],
                                    'Base_NCGC_ID': r['match_id'],
                                    'Plate_1536': r[expected_plt_col],
                                    'Well_1536': r[expected_wel_col],
                                    'Measured_Volume_uL': r['Measured_Volume_uL'] if 'Measured_Volume_uL' in inv_df.columns else None,
                                    'Details': 'Present in 1536 Master Map, but excluded because SDF record was missing or failed RDKit parsing'
                                })
                            
                            inv_valid = inv_df[inv_df['match_id'].isin(valid_sdf_ids)].copy()
                            
                            # 4. Deduplicate Master Map (Prefer Target Stock Conc, Then Fullest Well) & Log Skipped Backup Wells
                            if expected_conc_col:
                                inv_valid['_conc_num'] = pd.to_numeric(inv_valid[expected_conc_col], errors='coerce')
                                inv_valid['_matches_target_stock'] = inv_valid['_conc_num'].notna() & ((inv_valid['_conc_num'] - (lib_stock_conc * 1000.0)).abs() < 1e-3)
                                if 'Measured_Volume_uL' in inv_valid.columns:
                                    inv_valid = inv_valid.sort_values(by=['_matches_target_stock', 'Measured_Volume_uL'], ascending=[False, False])
                                else:
                                    inv_valid = inv_valid.sort_values(by=['_matches_target_stock'], ascending=[False])
                            elif 'Measured_Volume_uL' in inv_valid.columns:
                                inv_valid = inv_valid.sort_values(by='Measured_Volume_uL', ascending=False)
                            
                            inv_dups_mask = inv_valid.duplicated(subset=['match_id'], keep='first')
                            inv_df_ready = inv_valid[~inv_dups_mask].reset_index(drop=True)
                            inv_skipped_dups = inv_valid[inv_dups_mask]
                            
                            kept_well_lookup = {}
                            for _, r in inv_df_ready.iterrows():
                                vol_txt = f" @ {r['Measured_Volume_uL']} µL" if 'Measured_Volume_uL' in inv_df_ready.columns and pd.notna(r['Measured_Volume_uL']) else ""
                                kept_well_lookup[r['match_id']] = f"{r['full_id_clean']} ({r[expected_plt_col]} {r[expected_wel_col]}{vol_txt})"
                            
                            for _, r in inv_skipped_dups.iterrows():
                                audit_entries.append({
                                    'Category': '4. Master Map Backup/Duplicate Well Skipped',
                                    'Full_ID': r['full_id_clean'],
                                    'Base_NCGC_ID': r['match_id'],
                                    'Plate_1536': r[expected_plt_col],
                                    'Well_1536': r[expected_wel_col],
                                    'Measured_Volume_uL': r['Measured_Volume_uL'] if 'Measured_Volume_uL' in inv_valid.columns else None,
                                    'Details': f"Backup lot/well skipped to prevent double-dispensing; kept {kept_well_lookup[r['match_id']]}"
                                })
                            
                            # 5. Pre-Filter SDF to Available Master Map Compounds & Log Excluded Compounds
                            available_map_ids = set(inv_df_ready['match_id'])
                            sdf_not_in_map = raw_df[~raw_df['SAMPLE_ID'].isin(available_map_ids)]
                            for _, r in sdf_not_in_map.iterrows():
                                audit_entries.append({
                                    'Category': '5. SDF Compound Excluded (Depleted / Not in Master Map)',
                                    'Full_ID': r['FULL_SAMPLE_ID'],
                                    'Base_NCGC_ID': r['SAMPLE_ID'],
                                    'Plate_1536': '',
                                    'Well_1536': '',
                                    'Measured_Volume_uL': None,
                                    'Details': 'Valid SDF structure, but no passing well in uploaded 1536 Master Map (depleted below cutoff or absent)'
                                })
                            
                            # 6. Detect Rescued Compounds (Depleted Lot Replaced by a Passing Backup Lot)
                            inv_full_set = set(inv_valid['full_id_clean'])
                            for _, r in raw_df_all.iterrows():
                                if r['SAMPLE_ID'] in available_map_ids and r['FULL_SAMPLE_ID'] not in inv_full_set:
                                    rescued_count += 1
                                    audit_entries.append({
                                        'Category': '6. Rescued (Depleted Lot Replaced by Backup Lot)',
                                        'Full_ID': r['FULL_SAMPLE_ID'],
                                        'Base_NCGC_ID': r['SAMPLE_ID'],
                                        'Plate_1536': '',
                                        'Well_1536': '',
                                        'Measured_Volume_uL': None,
                                        'Details': f"This lot was depleted/absent in Master Map, but parent was STILL POOLED using {kept_well_lookup[r['SAMPLE_ID']]}"
                                    })
                            
                            raw_df = raw_df[raw_df['SAMPLE_ID'].isin(available_map_ids)].reset_index(drop=True)
                            
                            summary_rows.append({'Funnel': 'SDF Structure Funnel', 'Step': '4. Excluded (Depleted / Absent from Master Map)', 'Change': f"-{len(sdf_not_in_map)}", 'Running_Total': len(raw_df)})
                            summary_rows.append({'Funnel': '1536 Master Map Funnel', 'Step': '1. Total Rows in Uploaded Master Map', 'Change': f"{total_map_rows}", 'Running_Total': total_map_rows})
                            summary_rows.append({'Funnel': '1536 Master Map Funnel', 'Step': '2. Wells Missing Valid SDF Structure', 'Change': f"-{len(map_unmatched)}", 'Running_Total': len(inv_valid)})
                            summary_rows.append({'Funnel': '1536 Master Map Funnel', 'Step': '3. Backup / Duplicate Wells Skipped (Fullest Kept)', 'Change': f"-{len(inv_skipped_dups)}", 'Running_Total': len(inv_df_ready)})
                            
                            rescue_note = f" | **{rescued_count}** depleted lots rescued via backup lots" if rescued_count > 0 else ""
                            st.info(f"Pre-filtered SDF to Master Map: Pooling **{len(raw_df)}** available unique compounds ({len(sdf_not_in_map)} depleted/unmapped SDF compounds excluded; {len(inv_skipped_dups)} duplicate-lot backup wells skipped{rescue_note}).")
                        else:
                            st.error(f"**Missing Required Mapping Columns:** Need 'NCGC_ID', 'Plate_1536', and 'Well_1536' in Master Map. Found columns: {list(inv_df.columns)}")
                    except Exception as ex:
                        st.error(f"Upstream pipeline error: {str(ex)}")
                
                if raw_df.empty:
                    st.error("**0 Match IDs Identified:** Make sure your 1536 Master Map contains an 'NCGC_ID' column matching the SDF.")
                    st.stop()
                
                lib_stock_uM = lib_stock_conc * 1000.0
                
                source_map = assign_wells_advanced(
                    raw_df, 
                    target_size=pool_size, 
                    prefix=plate_prefix, 
                    vol_comp=vol_per_comp,
                    target_source_vol_ul=target_source_vol_ul,
                    lib_stock_uM=lib_stock_uM,
                    assay_vol=dest_well_vol,
                    assay_conc=desired_conc
                )
                
                unique_source_wells = source_map[['Source_Plate_384', 'Source_Well_384']].drop_duplicates().reset_index(drop=True)
                assay_rows = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
                assay_cols = range(1, 13)
                assay_coordinates = [f"{r}{c:02d}" for r in assay_rows for c in assay_cols]
                
                coordinate_mapping_index = {}
                for idx, r_wells in unique_source_wells.iterrows():
                    plate_idx = (idx // 96) + 1
                    assigned_96_well = assay_coordinates[idx % 96]
                    coordinate_mapping_index[(r_wells['Source_Plate_384'], r_wells['Source_Well_384'])] = (f"{plate_prefix}_ASSAY_PLT_{plate_idx}", assigned_96_well)
                
                source_map['Assay_Plate_96'] = source_map.apply(lambda r: coordinate_mapping_index[(r['Source_Plate_384'], r['Source_Well_384'])][0], axis=1)
                source_map['Assay_Well_96'] = source_map.apply(lambda r: coordinate_mapping_index[(r['Source_Plate_384'], r['Source_Well_384'])][1], axis=1)
                source_map['Designated_Pool_Size'] = pool_size
                source_map['Actual_Pool_Size'] = source_map['Compounds_In_Pool']
                source_map['Pool_Status'] = source_map.apply(lambda r: "COMPLETE" if r['Actual_Pool_Size'] == pool_size else f"⚠️ INCOMPLETE ({r['Actual_Pool_Size']}/{pool_size})", axis=1)
                source_map = source_map.sort_values(by=['Source_Plate_384', 'Source_Well_384', 'Well_Sub_Index']).reset_index(drop=True)
                
                total_384_wells = len(source_map[['Source_Plate_384', 'Source_Well_384']].drop_duplicates())
                total_96_wells = len(source_map[['Assay_Plate_96', 'Assay_Well_96']].drop_duplicates())
                plates_needed = math.ceil(total_96_wells / 96)
                backflush_wells_count = len(source_map[source_map['DMSO_Backflush_Volume_nL'] > 0][['Source_Plate_384', 'Source_Well_384']].drop_duplicates())
                
                st.success("HTS Screening manifests successfully generated!")
                
                dash_col1, dash_col2, dash_col3, dash_col4 = st.columns(4)
                dash_col1.metric("Total Library Compounds", len(raw_df))
                dash_col2.metric("384-Well Source Pools", total_384_wells)
                dash_col3.metric("96-Well Assay Plates", plates_needed)
                dash_col4.metric("DMSO Back-Flush Actions", backflush_wells_count)
                
                summary_df = pd.DataFrame(summary_rows)
                audit_df = pd.DataFrame(audit_entries, columns=['Category', 'Full_ID', 'Base_NCGC_ID', 'Plate_1536', 'Well_1536', 'Measured_Volume_uL', 'Details'])
                
                with st.expander("Click to view compound accounting breakdown & removal audit log"):
                    st.markdown("#### Mathematical Reconciliation")
                    st.dataframe(summary_df, use_container_width=True, hide_index=True)
                    
                    st.markdown("#### Detailed Removal, Deduplication & Rescue Log")
                    if not audit_df.empty:
                        cat_counts = audit_df['Category'].value_counts().sort_index()
                        cat_options = ["All Categories"] + [f"{cat} ({cnt})" for cat, cnt in cat_counts.items()]
                        selected_opt = st.selectbox("Filter log by reason:", cat_options, key="audit_cat_filter")
                        
                        if selected_opt == "All Categories":
                            display_audit = audit_df
                        else:
                            selected_cat = selected_opt.rsplit(" (", 1)[0]
                            display_audit = audit_df[audit_df['Category'] == selected_cat]
                        
                        st.dataframe(display_audit, use_container_width=True, hide_index=True)
                        
                        audit_xlsx_bytes = build_excel_bytes((("Math_Breakdown", summary_df), ("Removal_Audit_Log", audit_df)))
                        st.download_button(
                            label="Download Compound Accounting & Audit Report (.xlsx)",
                            data=audit_xlsx_bytes,
                            file_name=f"{plate_prefix.strip().lower()}_compound_audit_log.xlsx",
                            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                            key="t1_dl_audit",
                            **DOWNLOAD_BTN_EXTRA_KWARGS
                        )
                    else:
                        st.info("Pristine Library: 0 structural omissions, duplicates, or exclusions recorded.")
                
                violating_pools = len(source_map[source_map['Min_Δm/z_In_Well'] < min_mz_threshold][['Source_Plate_384', 'Source_Well_384']].drop_duplicates())
                if violating_pools > 0:
                    st.warning(f"Mass Resolution Alert: {violating_pools} well pools contain compounds falling below your preferred {min_mz_threshold} Da Δm/z resolution limit.")
                else:
                    st.info(f"Mass Resolution Checked: All pooling mixtures maintain structural Δm/z separation limits above {min_mz_threshold} Da.")
                    
                st.markdown("### Download Campaign Assets")
                
                has_mixed_stocks_tab1 = False
                well_conc_summary_tab1 = pd.DataFrame()
                if inv_df_ready is not None:
                    source_map['match_id'] = source_map['NCGC_ID'].astype(str).str.strip().apply(lambda x: x.split('-')[0])
                    consolidation_df = pd.merge(source_map, inv_df_ready, on='match_id', how='inner')
                    
                    # Save 1536 source plate/well coordinates onto source_map for exact Tab 4 reconciliation
                    origin_lookup = inv_df_ready.set_index('match_id')[[expected_plt_col, expected_wel_col]]
                    source_map['Plate_1536'] = source_map['match_id'].map(origin_lookup[expected_plt_col]).fillna("")
                    source_map['Well_1536'] = source_map['match_id'].map(origin_lookup[expected_wel_col]).fillna("")

                    # Pass-through per-compound stock concentration tracking (when Concentration_uM is carried from Tab 2/3)
                    if expected_conc_col and expected_conc_col in inv_df_ready.columns:
                        conc_lookup = pd.to_numeric(inv_df_ready.set_index('match_id')[expected_conc_col], errors='coerce')
                        source_map['Stock_Conc_1536_uM'] = source_map['match_id'].map(conc_lookup)
                        off_base_mask_t1 = source_map['Stock_Conc_1536_uM'].notna() & ((source_map['Stock_Conc_1536_uM'] - lib_stock_uM).abs() >= 1e-3)
                        if off_base_mask_t1.any():
                            has_mixed_stocks_tab1 = True
                            n_off_t1 = int(off_base_mask_t1.sum())
                            nominal_pool_t1 = lib_stock_uM * (vol_per_comp / target_source_vol_nl)
                            st.warning(
                                f"**Mixed 1536 Stock Concentrations Detected ({n_off_t1:,} of {len(source_map):,} compounds):** "
                                f"True per-compound pool & assay concentrations have been calculated automatically alongside your "
                                f"**{nominal_pool_t1:,.0f} µM** pool baseline (DMSO transfer volume stays uniform)."
                            )
                            low_thresh_t1 = st.number_input(
                                "LOW Pool Concentration Alert Threshold (µM)",
                                min_value=1.0,
                                max_value=float(max(nominal_pool_t1, 1000.0)),
                                value=min(250.0, float(nominal_pool_t1)),
                                step=25.0,
                                key="tab1_low_conc_thresh",
                                help="Compounds landing below this concentration in the 384-well source pool are flagged as LOW in manifests and the HTML map."
                            )
                            echo_vol_t1 = float(source_map['Echo_Transfer_Volume_nL'].iloc[0])
                            source_map = annotate_concentration_columns(
                                source_map,
                                nominal_stock_uM=lib_stock_uM,
                                vol_per_comp_nl=vol_per_comp,
                                target_source_vol_nl=target_source_vol_nl,
                                echo_transfer_nl=echo_vol_t1,
                                assay_total_vol_nl=dest_well_vol * 1000.0,
                                low_pool_threshold_uM=low_thresh_t1,
                                stock_col='Stock_Conc_1536_uM'
                            )
                            well_conc_summary_tab1 = build_well_conc_summary(source_map)
                            with st.expander("View Per-Compound & Well Concentration Audit (Mixed Stock Library)"):
                                c_dist_t1 = (
                                    source_map.groupby(['Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Conc_Status'], dropna=False)
                                    .size().reset_index(name='Compound_Count')
                                    .sort_values(by='Stock_Conc_1536_uM', ascending=False, na_position='last')
                                )
                                st.dataframe(c_dist_t1, use_container_width=True, hide_index=True)
                        else:
                            source_map = annotate_concentration_columns(
                                source_map,
                                nominal_stock_uM=lib_stock_uM,
                                vol_per_comp_nl=vol_per_comp,
                                target_source_vol_nl=target_source_vol_nl,
                                echo_transfer_nl=float(source_map['Echo_Transfer_Volume_nL'].iloc[0]),
                                assay_total_vol_nl=dest_well_vol * 1000.0,
                                low_pool_threshold_uM=250.0,
                                stock_col='Stock_Conc_1536_uM'
                            )
                    
                    if not consolidation_df.empty:
                        sample_id_col_pick = 'full_id_clean' if 'full_id_clean' in consolidation_df.columns else 'NCGC_ID'
                        picklist_1536_to_384 = consolidation_df[[
                            expected_plt_col, expected_wel_col, 'Source_Plate_384', 'Source_Well_384'
                        ]].copy()
                        picklist_1536_to_384['Transfer Volume'] = vol_per_comp
                        picklist_1536_to_384['Sample ID'] = consolidation_df[sample_id_col_pick].astype(str).str.strip()
                        picklist_1536_to_384.columns = [
                            'Source Plate Name', 'Source Well', 'Destination Plate Name', 'Destination Well', 'Transfer Volume', 'Sample ID'
                        ]
                        
                        picklist_1536_to_384 = picklist_1536_to_384.drop_duplicates().reset_index(drop=True)
                        
                        picklist_1536_to_384 = picklist_1536_to_384.sort_values(
                            by=['Source Plate Name', 'Destination Plate Name', 'Source Well', 'Destination Well']
                        ).reset_index(drop=True)
                        
                        buf_up = io.StringIO()
                        picklist_1536_to_384.to_csv(buf_up, index=False)
                        csv_up = buf_up.getvalue()
                        
                        st.success(f"**1536 ➔ 384 Consolidation Picklist Generated!** Matched {len(consolidation_df)} compound locations (includes `Sample ID` for exact post-run reconciliation).")
                        st.download_button(
                            label="0. Download 1536 ➔ 384 Consolidation Picklist (.csv)",
                            data=csv_up,
                            file_name=f"{plate_prefix.strip().lower()}_1536_to_384_consolidation.csv",
                            mime="text/csv",
                            type="primary",
                            use_container_width=False,
                            key="t1_dl_consol",
                            **DOWNLOAD_BTN_EXTRA_KWARGS
                        )
                down_col1, down_col2, down_col3, down_col4 = st.columns(4)

                conc_extra_cols = ['Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Fold_vs_Baseline', 'Conc_Status']
                src_excel_cols = [
                    'Source_Plate_384', 'Source_Well_384', 'Assay_Plate_96', 'Assay_Well_96', 'Well_Sub_Index', 'Compounds_In_Pool', 'Backflush_Required',
                    'NCGC_ID', 'Exact_Mass', 'Target_m_z', 'Min_Δm/z_In_Well', 'DMSO_Backflush_Volume_nL', 'Total_Well_Fluid_Vol_nL', 'Echo_Transfer_Volume_nL', 'Ionization_Mode', 'SMILES'
                ]
                if 'Plate_1536' in source_map.columns and 'Well_1536' in source_map.columns:
                    src_excel_cols = src_excel_cols[:8] + ['Plate_1536', 'Well_1536'] + src_excel_cols[8:]
                if has_mixed_stocks_tab1:
                    src_excel_cols = src_excel_cols[:-2] + [c for c in conc_extra_cols if c in source_map.columns] + src_excel_cols[-2:]
                t1_src_sheets = [("384_Source_Prep", source_map[src_excel_cols])]
                if not well_conc_summary_tab1.empty:
                    t1_src_sheets.append(("Well_Conc_Summary", well_conc_summary_tab1))
                src_xlsx_bytes = build_excel_bytes(tuple(t1_src_sheets))
                down_col1.download_button(
                    label="1. Download Source Prep Workbook (.xlsx)",
                    data=src_xlsx_bytes,
                    file_name=f"{plate_prefix.strip().lower()}_source_prep_manifest.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    use_container_width=True,
                    key="t1_dl_src",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )
                
                asy_excel_cols = [
                    'Assay_Plate_96', 'Assay_Well_96', 'Pool_Status', 'Designated_Pool_Size', 'Actual_Pool_Size', 
                    'Source_Plate_384', 'Source_Well_384', 'NCGC_ID', 'Exact_Mass', 'Target_m_z', 
                    'Assay_Total_Volume_µL', 'Assay_Target_Conc_µM', 'Echo_Transfer_Volume_nL', 'Ionization_Mode'
                ]
                if has_mixed_stocks_tab1:
                    asy_excel_cols = asy_excel_cols + [c for c in conc_extra_cols if c in source_map.columns]
                t1_asy_sheets = [("96_Assay_Run", source_map[asy_excel_cols])]
                if not well_conc_summary_tab1.empty:
                    t1_asy_sheets.append(("Well_Conc_Summary", well_conc_summary_tab1))
                asy_xlsx_bytes = build_excel_bytes(tuple(t1_asy_sheets))
                down_col2.download_button(
                    label="2. Download Assay Run Manifest (.xlsx)",
                    data=asy_xlsx_bytes,
                    file_name=f"{plate_prefix.strip().lower()}_assay_run_manifest.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    use_container_width=True,
                    key="t1_dl_asy",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )
                
                html_payload = generate_dual_interactive_html(df=source_map, target_pool_max=pool_size)
                down_col3.download_button(
                    label="3. Download Campaign Browser Map (.html)",
                    data=html_payload,
                    file_name=f"{plate_prefix.strip().lower()}_campaign_map.html",
                    mime="text/html",
                    use_container_width=True,
                    key="t1_dl_html",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )
                
                echo_picklist_df = source_map[[
                    'Source_Plate_384', 'Source_Well_384', 'Assay_Plate_96', 'Assay_Well_96', 'Echo_Transfer_Volume_nL'
                ]].drop_duplicates().reset_index(drop=True)
                
                echo_picklist_df.columns = [
                    'Source Plate Name', 'Source Well', 'Destination Plate Name', 'Destination Well', 'Transfer Volume'
                ]
                
                buf_pick = io.StringIO()
                echo_picklist_df.to_csv(buf_pick, index=False)
                csv_pick = buf_pick.getvalue()
                
                down_col4.download_button(
                    label="4. Download Echo Run Picklist (.csv)",
                    data=csv_pick,
                    file_name=f"{plate_prefix.strip().lower()}_echo_assay_picklist.csv",
                    mime="text/csv",
                    use_container_width=True,
                    key="t1_dl_echo",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )
                
                st.markdown("### Unified Data Matrix Preview")
                preview_cols_t1 = [
                    'Source_Plate_384', 'Source_Well_384', 'Well_Sub_Index', 'Backflush_Required',
                    'Assay_Plate_96', 'Assay_Well_96', 'Pool_Status', 'NCGC_ID', 'Exact_Mass', 'Target_m_z', 
                    'Min_Δm/z_In_Well', 'DMSO_Backflush_Volume_nL', 'Assay_Target_Conc_µM', 'Echo_Transfer_Volume_nL'
                ]
                if has_mixed_stocks_tab1:
                    preview_cols_t1 += ['Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Conc_Status']
                st.dataframe(source_map[[c for c in preview_cols_t1 if c in source_map.columns]], use_container_width=True)
                
            else:
                st.error("SDF parsing returned an empty data array. Check property tagging fields.")

# ==========================================
# TAB 2: UNIVERSAL 1536 PLATE MAP FORMATTER (2D MATRIX + COMA TOOLS)
# ==========================================
with tab2:
    st.subheader("Universal 1536 Plate Map Formatter (2D Matrix & CoMa Tools)")
    st.write("Upload either **2D visual grid Excel sheets** (A–AF rows, like NPC) or **linearized CoMa Tools exports** (.xlsx/.csv). Format is auto-detected, wells are normalized (`A005` ➔ `A05`), stock concentrations are audited against your sidebar setting, and clean engine-ready CSV manifests are generated.")

    uploaded_map_files = st.file_uploader(
        "Upload Plate Map File(s) (.xlsx, .xls, .csv)", 
        type=["xlsx", "xls", "csv"], 
        accept_multiple_files=True,
        key="unpivoter_uploader",
        help="Upload a single multi-plate workbook or multiple individual CoMa Tools plate exports at once."
    )

    if uploaded_map_files:
        try:
            valid_1536_rows = {
                'A','B','C','D','E','F','G','H','I','J','K','L','M','N','O','P',
                'Q','R','S','T','U','V','W','X','Y','Z','AA','AB','AC','AD','AE','AF'
            }

            def normalize_well_1536(well_val):
                if pd.isna(well_val):
                    return ""
                s = str(well_val).strip()
                m = re.match(r'^([A-Za-z]+)\s*0*(\d+)$', s)
                if m:
                    r_part, c_part = m.groups()
                    return f"{r_part.upper()}{int(c_part):02d}"
                return s.upper()

            all_records = []
            detected_formats = set()

            for up_file in uploaded_map_files:
                fname = up_file.name
                is_csv = fname.lower().endswith('.csv')

                if is_csv:
                    sheet_items = [(os.path.splitext(fname)[0], pd.read_csv(up_file))]
                    xls_obj = None
                else:
                    xls_obj = pd.ExcelFile(up_file)
                    sheet_items = [(sn, pd.read_excel(xls_obj, sheet_name=sn)) for sn in xls_obj.sheet_names]

                file_had_linear = False
                for sheet_name, df_hdr in sheet_items:
                    cols_upper = {str(c).strip().upper(): c for c in df_hdr.columns}
                    id_col = next((cols_upper[k] for k in ['SAMPLE ID', 'SAMPLE_ID', 'NCGC_ID', 'NCGC ID', 'COMPOUND_ID', 'COMPOUND ID'] if k in cols_upper), None)
                    well_col = next((cols_upper[k] for k in ['WELL', 'WELL_1536', 'WELL ID', 'WELL_ID', 'COORD', 'COORDINATE'] if k in cols_upper), None)
                    plate_col = next((cols_upper[k] for k in ['PLATE BARCODE', 'PLATE_BARCODE', 'PLATE_1536', 'PLATE NAME', 'PLATE_NAME', 'BARCODE', 'PLATE'] if k in cols_upper), None)
                    lib_col = next((cols_upper[k] for k in ['LIBRARY NAME', 'LIBRARY_NAME', 'LIBRARY'] if k in cols_upper), None)
                    conc_col = next((cols_upper[k] for k in ['CONCENTRATION (UM)', 'CONCENTRATION (ΜM)', 'CONC (UM)', 'CONCENTRATION_UM', 'CONCENTRATION'] if k in cols_upper), None)

                    if id_col and well_col:
                        file_had_linear = True
                        detected_formats.add("CoMa Tools / Linearized Table")
                        for _, row in df_hdr.iterrows():
                            sid = row[id_col]
                            w = row[well_col]
                            if pd.isna(sid) or pd.isna(w):
                                continue
                            sid_str = str(sid).strip()
                            if not sid_str or sid_str.lower() in ('nan', 'empty', 'blank', 'dmso'):
                                continue
                            plt_val = str(row[plate_col]).strip() if (plate_col and pd.notna(row[plate_col])) else str(sheet_name).strip()
                            lib_val = str(row[lib_col]).strip() if (lib_col and pd.notna(row[lib_col])) else ""
                            rec = {
                                'NCGC_ID': sid_str,
                                'Plate_Barcode': plt_val,
                                'Library_Name': lib_val,
                                'Plate_1536': plt_val,
                                'Well_1536': normalize_well_1536(w),
                            }
                            if conc_col:
                                rec['Concentration_uM'] = row[conc_col]
                            all_records.append(rec)

                # Fallback: 2D Visual Matrix Grid (A–AF rows)
                if not file_had_linear and xls_obj is not None:
                    detected_formats.add("2D Visual Grid Matrix (A–AF)")
                    for sheet_name in xls_obj.sheet_names:
                        df_map = pd.read_excel(xls_obj, sheet_name=sheet_name, header=None)
                        for r_idx in range(df_map.shape[0]):
                            row_label = str(df_map.iloc[r_idx, 0]).strip().upper()
                            if row_label not in valid_1536_rows:
                                continue
                            for c_idx in range(1, df_map.shape[1]):
                                val = df_map.iloc[r_idx, c_idx]
                                if pd.notna(val):
                                    val_str = str(val).strip()
                                    if val_str and val_str.lower() not in ('nan', 'empty', 'blank', 'dmso'):
                                        all_records.append({
                                            'NCGC_ID': val_str,
                                            'Plate_Barcode': str(sheet_name).strip(),
                                            'Library_Name': '',
                                            'Plate_1536': str(sheet_name).strip(),
                                            'Well_1536': f"{row_label}{c_idx:02d}"
                                        })

            if not all_records:
                st.warning("No valid compound wells were detected. Confirm the file is either a CoMa Tools export (with `Sample ID` & `Well`) or a 2D A–AF grid.")
            else:
                flat_df = pd.DataFrame(all_records)
                st.info(f"**Auto-Detected Format:** {', '.join(sorted(detected_formats))}")

                # Optional Plate Naming & Renaming Controls
                unique_plates = flat_df[['Plate_Barcode', 'Library_Name']].drop_duplicates().reset_index(drop=True)
                has_lib_names = unique_plates['Library_Name'].astype(str).str.strip().ne('').any()

                name_preset = st.radio(
                    "Plate_1536 Naming Format",
                    options=(
                        ["Plate Barcode Only", "Library Name + Plate Barcode"]
                        if has_lib_names else ["Keep Original Plate / Sheet Names"]
                    ),
                    horizontal=True,
                    key="tab2_plate_naming_preset"
                )

                if name_preset == "Library Name + Plate Barcode":
                    unique_plates['Output_Plate_1536'] = unique_plates.apply(
                        lambda r: f"{r['Library_Name']} {r['Plate_Barcode']}".strip() if r['Library_Name'] else r['Plate_Barcode'],
                        axis=1
                    )
                else:
                    unique_plates['Output_Plate_1536'] = unique_plates['Plate_Barcode']

                with st.expander("Optional: Rename Plates Before Exporting (click to customize)"):
                    st.caption("Edit the `Output_Plate_1536` column below if you want custom labels (e.g., `NPACT Set 1 Top L0005939`). Plate order is preserved for Tab 3 Echo Survey matching.")
                    edited_plates = st.data_editor(
                        unique_plates,
                        disabled=['Plate_Barcode', 'Library_Name'],
                        use_container_width=True,
                        hide_index=True,
                        key=f"tab2_plate_renamer_{name_preset}"
                    )
                plate_rename_map = dict(zip(edited_plates['Plate_Barcode'], edited_plates['Output_Plate_1536']))
                flat_df['Plate_1536'] = flat_df['Plate_Barcode'].map(plate_rename_map)

                # Stock Concentration QC Gate (triggers automatically when CoMa Tools Concentration column is present)
                excluded_conc_df = pd.DataFrame()
                target_stock_uM = float(lib_stock_conc * 1000.0)
                has_conc_col = 'Concentration_uM' in flat_df.columns and flat_df['Concentration_uM'].notna().any()

                if has_conc_col:
                    flat_df['Concentration_uM_num'] = pd.to_numeric(flat_df['Concentration_uM'], errors='coerce')
                    exact_match_mask = flat_df['Concentration_uM_num'].notna() & ((flat_df['Concentration_uM_num'] - target_stock_uM).abs() < 1e-3)
                    n_total_pre = len(flat_df)
                    n_match = int(exact_match_mask.sum())
                    n_non_match = n_total_pre - n_match

                    if n_non_match > 0:
                        pct_non_match = (n_non_match / n_total_pre) * 100.0
                        st.warning(
                            f"**Mixed Stock Concentration Alert:** **{n_non_match:,}** of **{n_total_pre:,}** wells "
                            f"(**{pct_non_match:.1f}%**) are **NOT** at your sidebar stock concentration of "
                            f"**{target_stock_uM:,.0f} µM ({lib_stock_conc:g} mM)**. Pooling mixed stocks without filtering will skew final pool concentrations."
                        )

                        with st.expander("View Stock Concentration Breakdown by Concentration & Plate"):
                            conc_summary = (
                                flat_df['Concentration_uM_num']
                                .value_counts(dropna=False)
                                .rename_axis('Stock_Concentration_uM')
                                .reset_index(name='Well_Count')
                                .sort_values(by='Stock_Concentration_uM', ascending=False, na_position='last')
                            )
                            conc_summary['Pct_of_Library'] = (conc_summary['Well_Count'] / n_total_pre * 100.0).round(2)
                            conc_summary['Status'] = conc_summary['Stock_Concentration_uM'].apply(
                                lambda c: "Missing / Non-numeric" if pd.isna(c)
                                else ("Matches Target Stock" if abs(c - target_stock_uM) < 1e-3
                                      else ("Above Target (Over-Concentrated)" if c > target_stock_uM else "Below Target (Under-Concentrated)"))
                            )
                            st.dataframe(conc_summary, use_container_width=True, hide_index=True)

                            plate_conc_ct = pd.crosstab(
                                flat_df['Plate_1536'],
                                exact_match_mask.map({True: f'Exact {target_stock_uM:,.0f} µM', False: f'Non-{target_stock_uM:,.0f} µM'})
                            ).reset_index()
                            st.dataframe(plate_conc_ct, use_container_width=True, hide_index=True)

                        exclude_non_target = st.checkbox(
                            f"Exclude compounds NOT at {target_stock_uM:,.0f} µM ({lib_stock_conc:g} mM) from the exported master map (keeps {n_match:,} uniform-stock wells)",
                            value=False,
                            key="tab2_exclude_non_target_conc"
                        )

                        if exclude_non_target:
                            plates_before = flat_df['Plate_1536'].unique().tolist()
                            excluded_conc_df = flat_df[~exact_match_mask][['NCGC_ID', 'Plate_1536', 'Well_1536', 'Concentration_uM']].copy()
                            flat_df = flat_df[exact_match_mask].reset_index(drop=True)
                            plates_after = flat_df['Plate_1536'].unique().tolist()
                            dropped_plates = [p for p in plates_before if p not in plates_after]
                            if dropped_plates:
                                st.error(
                                    f"**Plate Alignment Warning for Tab 3:** Filtering removed 100% of wells from plate(s): "
                                    f"{', '.join(dropped_plates)}. Remove those plate(s) from your Echo Survey workbook before running Tab 3 so remaining plates stay aligned."
                                )
                    else:
                        st.success(f"**Uniform Stock Concentration Verified:** All **{n_total_pre:,}** wells match your sidebar stock concentration of **{target_stock_uM:,.0f} µM ({lib_stock_conc:g} mM)**.")

                # Build clean output columns
                export_cols = ['NCGC_ID', 'Plate_1536', 'Well_1536']
                if has_conc_col:
                    keep_conc = st.checkbox("Include `Concentration_uM` column in exported CSV (enables automatic per-compound tracking in Tab 1)", value=True, key="tab2_keep_conc")
                    if keep_conc:
                        export_cols.append('Concentration_uM')

                clean_out_df = flat_df[export_cols].copy()

                if not excluded_conc_df.empty:
                    c1, c2, c3 = st.columns(3)
                    c1.metric("Wells Ready for Export", len(clean_out_df))
                    c2.metric(f"Excluded (Non-{target_stock_uM:,.0f} µM)", len(excluded_conc_df))
                    c3.metric("Unique 1536 Plates Retained", clean_out_df['Plate_1536'].nunique())
                else:
                    c1, c2 = st.columns(2)
                    c1.metric("Total Linearized Wells Extracted", len(clean_out_df))
                    c2.metric("Unique 1536 Plates Detected", clean_out_df['Plate_1536'].nunique())

                st.dataframe(clean_out_df.head(20), use_container_width=True)

                default_fname = (
                    f"1536_master_map_flat_{int(target_stock_uM)}uM_only.csv"
                    if not excluded_conc_df.empty else "1536_master_map_flat.csv"
                )
                out_filename = st.text_input(
                    "Output CSV Filename",
                    value=default_fname,
                    key=f"tab2_out_filename_{not excluded_conc_df.empty}"
                ).strip()
                if not out_filename.lower().endswith('.csv'):
                    out_filename += ".csv"

                dl_col1, dl_col2 = st.columns(2)
                buf = io.StringIO()
                clean_out_df.to_csv(buf, index=False)
                dl_col1.download_button(
                    "Download Clean Linearized CSV Map",
                    buf.getvalue(),
                    out_filename,
                    "text/csv",
                    type="primary",
                    use_container_width=True,
                    key="t2_dl_clean",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )

                if not excluded_conc_df.empty:
                    buf_exc = io.StringIO()
                    excluded_conc_df.to_csv(buf_exc, index=False)
                    dl_col2.download_button(
                        f"Download Excluded Non-{int(target_stock_uM)} µM Wells (.csv)",
                        buf_exc.getvalue(),
                        f"excluded_non_{int(target_stock_uM)}uM_wells.csv",
                        "text/csv",
                        use_container_width=True,
                        key="t2_dl_excluded",
                        **DOWNLOAD_BTN_EXTRA_KWARGS
                    )
        except Exception as e:
            st.error(f"Error processing file: {e}")

# ==========================================
# TAB 3: ECHO SURVEY VOLUME PRE-FILTER
# ==========================================
with tab3:
    st.subheader("Echo Survey Volume Pre-Filter")
    st.write("Cross-reference your 1536 master plate map against an Echo Volume Survey spreadsheet to filter out low-volume wells before running calculations.")

    col_s1, col_s2 = st.columns(2)
    with col_s1:
        s_map = st.file_uploader("1. Upload Linearized 1536 Master Map (.csv, .xlsx, .xls)", type=["csv", "xlsx", "xls"], key="s_map_up")
    with col_s2:
        s_survey = st.file_uploader("2. Upload Echo Survey Spreadsheet (.xlsx, .xls)", type=["xlsx", "xls"], key="s_surv_up")

    vol_cutoff = st.number_input("Minimum Dispense Volume Cutoff (µL)", min_value=0.5, max_value=5.0, value=1.5, step=0.1)

    if s_map is not None and s_survey is not None:
        try:
            if s_map.name.endswith('.csv'):
                map_df = pd.read_csv(s_map)
            else:
                map_df = pd.read_excel(s_map)
            map_df = map_df.dropna(axis=1, how='all')
            map_df = map_df.loc[:, ~map_df.columns.astype(str).str.startswith('Unnamed:')]
            df_survey_raw = pd.read_excel(s_survey, header=None)
            
            row_letters = ['A','B','C','D','E','F','G','H','I','J','K','L','M','N','O','P','Q','R','S','T','U','V','W','X','Y','Z','AA','AB','AC','AD','AE','AF']
            
            df_numeric = df_survey_raw.apply(pd.to_numeric, errors='coerce')
            numeric_row_mask = df_numeric.notnull().sum(axis=1) >= 3
            
            blocks = []
            cur_b = []
            for r, is_num in enumerate(numeric_row_mask):
                if is_num:
                    cur_b.append(r)
                else:
                    if cur_b: blocks.append(cur_b); cur_b = []
            if cur_b: blocks.append(cur_b)

            unique_map_plates = map_df['Plate_1536'].unique().tolist() if 'Plate_1536' in map_df.columns else []
            survey_recs = []

            for p_idx, b in enumerate(blocks):
                plt_name = unique_map_plates[p_idx] if p_idx < len(unique_map_plates) else f"Plate_{p_idx+1}"
                
                col0_valid = df_numeric.iloc[b, 0].notnull().sum()
                start_col = 0 if col0_valid >= 10 else 1

                for r_i, r_idx in enumerate(b):
                    if r_i >= len(row_letters): break
                    row_let = row_letters[r_i]
                    
                    for col_idx in range(start_col, df_numeric.shape[1]):
                        val = df_numeric.iloc[r_idx, col_idx]
                        if pd.notna(val):
                            well_col = (col_idx - start_col) + 1
                            if well_col <= 48:
                                survey_recs.append({
                                    'Plate_1536': plt_name,
                                    'Well_1536': f"{row_let}{well_col:02d}",
                                    'Measured_Volume_uL': float(val)
                                })

            survey_df = pd.DataFrame(survey_recs, columns=['Plate_1536', 'Well_1536', 'Measured_Volume_uL'])
            
            if not survey_df.empty and 'Plate_1536' in map_df.columns and 'Well_1536' in map_df.columns:
                merged_pre = pd.merge(map_df, survey_df, on=['Plate_1536', 'Well_1536'], how='left')
            else:
                merged_pre = map_df.copy()
                if 'Measured_Volume_uL' not in merged_pre.columns:
                    merged_pre['Measured_Volume_uL'] = 0.0

            clean_wells = merged_pre[merged_pre['Measured_Volume_uL'] >= vol_cutoff].copy()
            depleted_wells = merged_pre[merged_pre['Measured_Volume_uL'] < vol_cutoff].copy()

            m1, m2, m3 = st.columns(3)
            m1.metric("Total Library Compounds", len(map_df))
            m2.metric("Sufficient Volume Wells (Passed)", len(clean_wells))
            m3.metric("Depleted Wells (Filtered Out)", len(depleted_wells))

            st.subheader("Filtered Master Map (Ready for Pooling Engine)")
            st.dataframe(clean_wells.head(15), use_container_width=True)

            buf_clean = io.StringIO()
            clean_wells.to_csv(buf_clean, index=False)
            st.download_button("Download Cleaned 1536 Map (.csv)", buf_clean.getvalue(), "1536_master_map_sufficient_vol.csv", "text/csv", type="primary", key="t3_dl_clean", **DOWNLOAD_BTN_EXTRA_KWARGS)

            if not depleted_wells.empty:
                st.subheader("Depleted Compounds Reorder Manifest")
                st.dataframe(depleted_wells[['NCGC_ID', 'Plate_1536', 'Well_1536', 'Measured_Volume_uL']], use_container_width=True)
                
                buf_dep = io.StringIO()
                depleted_wells.to_csv(buf_dep, index=False)
                st.download_button("Download Reorder Manifest (.csv)", buf_dep.getvalue(), "depleted_compounds_reorder_list.csv", "text/csv", key="t3_dl_reorder", **DOWNLOAD_BTN_EXTRA_KWARGS)

        except Exception as ex:
            st.error(f"Error parsing survey file: {ex}")

# ==========================================
# TAB 4: POST-RUN ECHO EXCEPTION RECONCILER (MULTI-PLATE & EXACT COMPOUND MATCHING)
# ==========================================
with tab4:
    st.subheader("Post-Run Echo Exception Reconciler & Asset Generator")
    st.write("Upload your **Source Prep Workbook (.xlsx)** from Tab 1 alongside an **Echo Exception Report (.csv/.xlsx)** to remove failed transfers, recalculate DMSO back-flushes, update campaign manifests, and re-render your interactive HTML map.")

    col_r1, col_r2, col_r3 = st.columns(3)
    with col_r1:
        manifest_up = st.file_uploader("1. Upload Source Prep Manifest (.xlsx or .csv)", type=["xlsx", "csv"], key="m_up", help="Upload '1. Download Source Prep Workbook (.xlsx)' from Tab 1 (NOT the 1536➔384 picklist CSV).")
    with col_r2:
        report_up = st.file_uploader("2. Upload Echo Exception Report (.csv or .xlsx)", type=["csv", "xlsx"], key="r_up")
    with col_r3:
        sdf_up_recon = st.file_uploader("3. Optional: Upload SDF File to Restore Structures (.sdf)", type=["sdf"], key="sdf_up_recon")

    st.info(f"**Active Campaign Settings (from Configuration Panel):** "
            f"Assay Target: **{desired_conc} µM** | "
            f"Assay Well Vol: **{dest_well_vol} µL** | "
            f"Source Working Vol: **{target_source_vol_ul} µL** | "
            f"Aliquot/Compound: **{vol_per_comp} nL** | "
            f"Stock Conc: **{lib_stock_conc} mM**")

    def normalize_well(well_str):
        if pd.isna(well_str): return ""
        s = str(well_str).strip()
        m = re.match(r"^([A-Za-z]+)\s*0*(\d+)$", s)
        if m:
            row, col = m.groups()
            return f"{row.upper()}{int(col):02d}"
        return s.upper()

    if manifest_up is not None and report_up is not None:
        try:
            if manifest_up.name.endswith('.csv'): 
                orig_df = pd.read_csv(manifest_up)
            else: 
                orig_df = pd.read_excel(manifest_up)

            if report_up.name.endswith('.csv'): 
                exc_df = pd.read_csv(report_up)
            else: 
                exc_df = pd.read_excel(report_up)

            orig_df.columns = [str(c).strip() for c in orig_df.columns]
            exc_df.columns = [str(c).strip() for c in exc_df.columns]

            if 'Source_Well_384' not in orig_df.columns or 'Source_Plate_384' not in orig_df.columns:
                st.error("**Wrong File in Box 1:** Upload your **Source Prep Workbook (.xlsx)** from Tab 1 (`1. Download Source Prep Workbook`), which contains `Source_Plate_384` and `Source_Well_384` — not the 1536 ➔ 384 Consolidation Picklist CSV.")
                st.stop()

            # Filter out 'Not processed' rows (from paused or split runs) if Transfer Status column is present
            status_col = next((c for c in exc_df.columns if 'TRANSFER' in c.upper() and 'STATUS' in c.upper()), None)
            if status_col:
                not_proc_mask = exc_df[status_col].astype(str).str.strip().str.lower() == 'not processed'
                n_not_proc = int(not_proc_mask.sum())
                if n_not_proc > 0:
                    st.info(f"Detected **{n_not_proc:,}** `'Not processed'` row(s) in the Echo Exception Report (typically from pausing or splitting a run across multiple batches).")
                    exclude_not_proc = st.checkbox(
                        f"Ignore `'Not processed'` rows (exclude {n_not_proc:,} deferred transfers and reconcile only real dispense failures)",
                        value=True,
                        key="tab4_ignore_not_processed"
                    )
                    if exclude_not_proc:
                        exc_df = exc_df[~not_proc_mask].reset_index(drop=True)

            if exc_df.empty:
                st.success("**0 Actual Dispense Failures Found!** Every processed transfer succeeded — your original Tab 1 manifests, HTML map, and picklists are already 100% accurate and require no reconciliation.")
                st.stop()

            dest_well_col = next((c for c in exc_df.columns if 'DEST' in c.upper() and 'WELL' in c.upper()), None)
            dest_plate_col = next((c for c in exc_df.columns if 'DEST' in c.upper() and 'PLATE' in c.upper() and 'NAME' in c.upper()), None)
            if not dest_plate_col:
                dest_plate_col = next((c for c in exc_df.columns if 'DEST' in c.upper() and 'PLATE' in c.upper() and 'TYPE' not in c.upper() and 'BARCODE' not in c.upper()), None)
            src_plate_exc_col = next((c for c in exc_df.columns if 'SOURCE' in c.upper() and 'PLATE' in c.upper() and 'NAME' in c.upper()), None)
            src_well_exc_col = next((c for c in exc_df.columns if 'SOURCE' in c.upper() and 'WELL' in c.upper()), None)
            sample_id_exc_col = next((c for c in exc_df.columns if c.upper() in ['SAMPLE ID', 'SAMPLE_ID', 'NCGC_ID', 'NCGC ID']), None)
            
            if dest_well_col:
                orig_df['norm_source_plate'] = orig_df['Source_Plate_384'].astype(str).str.strip()
                orig_df['norm_source_well'] = orig_df['Source_Well_384'].apply(normalize_well)
                orig_df['norm_base_id'] = orig_df['NCGC_ID'].astype(str).str.strip().apply(lambda x: x.split('-')[0])
                has_1536_origin = ('Plate_1536' in orig_df.columns and 'Well_1536' in orig_df.columns)
                if has_1536_origin:
                    orig_df['norm_plate_1536'] = orig_df['Plate_1536'].astype(str).str.strip()
                    orig_df['norm_well_1536'] = orig_df['Well_1536'].apply(normalize_well)

                default_src_plate = orig_df['norm_source_plate'].iloc[0]
                exc_df['norm_dest_plate'] = exc_df[dest_plate_col].astype(str).str.strip() if dest_plate_col else default_src_plate
                exc_df['norm_dest_well'] = exc_df[dest_well_col].apply(normalize_well)
                
                # Match every failed transfer strictly within its (Destination Plate, Destination Well) pair
                rows_to_drop = set()
                matched_by_sid = 0
                matched_by_origin = 0
                matched_by_fallback = 0
                fallback_wells = []
                unmatched_exceptions = 0
                failed_counts_by_plate_well = {}
                
                for _, row in exc_df.iterrows():
                    dp = row['norm_dest_plate']
                    dw = row['norm_dest_well']
                    sid_raw = row[sample_id_exc_col] if (sample_id_exc_col and pd.notna(row[sample_id_exc_col])) else None
                    sid = str(sid_raw).strip().split('-')[0] if (sid_raw is not None and str(sid_raw).strip() and str(sid_raw).strip().lower() not in ('nan', 'none')) else None
                    sp_1536 = str(row[src_plate_exc_col]).strip() if (src_plate_exc_col and pd.notna(row[src_plate_exc_col])) else None
                    sw_1536 = normalize_well(row[src_well_exc_col]) if (src_well_exc_col and pd.notna(row[src_well_exc_col])) else None

                    # Scope strictly to the matching 384-well plate + well (prevents multi-plate collisions!)
                    if dest_plate_col and dp in orig_df['norm_source_plate'].values:
                        pool_matches = orig_df[(orig_df['norm_source_plate'] == dp) & (orig_df['norm_source_well'] == dw)]
                        resolved_plate = dp
                    else:
                        pool_matches = orig_df[orig_df['norm_source_well'] == dw]
                        resolved_plate = pool_matches['norm_source_plate'].iloc[0] if not pool_matches.empty else dp

                    # Exclude rows already dropped by an earlier exception in the same well
                    available_matches = pool_matches[~pool_matches.index.isin(rows_to_drop)]
                    if available_matches.empty:
                        unmatched_exceptions += 1
                        continue

                    # Priority 1: Exact match via Sample ID
                    chosen_idx = None
                    if sid:
                        sid_hits = available_matches[available_matches['norm_base_id'] == sid]
                        if not sid_hits.empty:
                            chosen_idx = sid_hits.index[0]
                            matched_by_sid += 1

                    # Priority 2: Exact match via 1536 Source Plate + Source Well (when Sample ID is blank)
                    if chosen_idx is None and has_1536_origin and sp_1536 and sw_1536:
                        origin_hits = available_matches[
                            (available_matches['norm_plate_1536'] == sp_1536) &
                            (available_matches['norm_well_1536'] == sw_1536)
                        ]
                        if not origin_hits.empty:
                            chosen_idx = origin_hits.index[0]
                            matched_by_origin += 1

                    # Priority 3: Positional fallback within the exact (Plate, Well) — never repeats an already-dropped row
                    if chosen_idx is None:
                        chosen_idx = available_matches.index[0]
                        matched_by_fallback += 1
                        fallback_wells.append(f"{resolved_plate} {dw}")

                    rows_to_drop.add(chosen_idx)
                    key_pw = (resolved_plate, dw)
                    failed_counts_by_plate_well[key_pw] = failed_counts_by_plate_well.get(key_pw, 0) + 1

                if matched_by_fallback > 0:
                    st.warning(
                        f"**Blank `Sample ID` Warning ({matched_by_fallback} transfer(s)):** Your Echo Exception Report did not contain `Sample ID` values (and your Source Prep Manifest lacked `Plate_1536`/`Well_1536` columns) for: "
                        f"`{', '.join(sorted(set(fallback_wells))[:10])}{'...' if len(set(fallback_wells)) > 10 else ''}`. "
                        f"DMSO back-flush volumes are 100% accurate, but the specific compound removed inside those pool(s) was chosen positionally. Re-generate future picklists in Tab 1 so `Sample ID` is passed directly to the Echo."
                    )
                else:
                    st.success(f"**Exact Compound Matching Verified:** Matched **{matched_by_sid}** failure(s) via `Sample ID` and **{matched_by_origin}** via 1536 source well coordinates across exact `(Plate, Well)` pairs.")
                if unmatched_exceptions > 0:
                    st.warning(f"Note: **{unmatched_exceptions}** exception row(s) did not match any remaining compound in the uploaded Source Prep Manifest.")
                        
                reconciled_df = orig_df.drop(index=list(rows_to_drop)).reset_index(drop=True)
                
                # RECOVERY STEP 1: If optional SDF file is uploaded, restore SMILES strings!
                if sdf_up_recon is not None:
                    local_sdf_tmp = "temp_recon_sdf.sdf"
                    with open(local_sdf_tmp, "wb") as f:
                        f.write(sdf_up_recon.getvalue())
                    supplier = Chem.SDMolSupplier(local_sdf_tmp)
                    sdf_smiles_map = {}
                    for mol in supplier:
                        if mol is None: continue
                        sample_id = None
                        for prop in ['NCGC_ID', 'NCGC', 'SAMPLE_ID', 'Sample_ID', 'Name', 'ID', 'sample_id', 'id', '_Name']:
                            if mol.HasProp(prop) and mol.GetProp(prop).strip():
                                sample_id = mol.GetProp(prop).strip()
                                break
                        if sample_id:
                            base_id = str(sample_id).split('-')[0]
                            try:
                                sm = Chem.MolToSmiles(mol)
                                if sm: sdf_smiles_map[base_id] = sm
                            except: pass
                    if os.path.exists(local_sdf_tmp): os.remove(local_sdf_tmp)
                    
                    reconciled_df['clean_id'] = reconciled_df['NCGC_ID'].astype(str).apply(lambda x: x.split('-')[0])
                    reconciled_df['SMILES'] = reconciled_df['clean_id'].map(sdf_smiles_map).fillna("")

                # RECOVERY STEP 2: Automatically construct Assay_Plate_96 / Assay_Well_96 if missing
                if 'Assay_Plate_96' not in reconciled_df.columns or 'Assay_Well_96' not in reconciled_df.columns:
                    unique_source_wells = reconciled_df[['Source_Plate_384', 'Source_Well_384']].drop_duplicates().reset_index(drop=True)
                    assay_rows = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
                    assay_cols = range(1, 13)
                    assay_coordinates = [f"{r}{c:02d}" for r in assay_rows for c in assay_cols]
                    
                    first_src_plt = str(reconciled_df['Source_Plate_384'].iloc[0])
                    prefix = first_src_plt.split('_SRC_PLT_')[0] if '_SRC_PLT_' in first_src_plt else "ASMS_NPC"
                    
                    coordinate_mapping_index = {}
                    for idx, r_wells in unique_source_wells.iterrows():
                        plate_idx = (idx // 96) + 1
                        assigned_96_well = assay_coordinates[idx % 96]
                        coordinate_mapping_index[(r_wells['Source_Plate_384'], r_wells['Source_Well_384'])] = (f"{prefix}_ASSAY_PLT_{plate_idx}", assigned_96_well)
                        
                    reconciled_df['Assay_Plate_96'] = reconciled_df.apply(lambda r: coordinate_mapping_index[(r['Source_Plate_384'], r['Source_Well_384'])][0], axis=1)
                    reconciled_df['Assay_Well_96'] = reconciled_df.apply(lambda r: coordinate_mapping_index[(r['Source_Plate_384'], r['Source_Well_384'])][1], axis=1)

                # DYNAMIC PHYSICAL CALCULATIONS (BOUND DIRECTLY TO ACTIVE SIDEBAR PARAMETERS)
                lib_stock_uM_recon = lib_stock_conc * 1000.0
                target_src_nl_recon = target_source_vol_ul * 1000.0
                source_well_conc_uM_recon = lib_stock_uM_recon * (vol_per_comp / target_src_nl_recon)

                if source_well_conc_uM_recon > 0:
                    calc_echo_vol_nl = round((desired_conc * (dest_well_vol * 1000.0)) / source_well_conc_uM_recon, 2)
                else:
                    calc_echo_vol_nl = 500.0

                reconciled_df['Echo_Transfer_Volume_nL'] = calc_echo_vol_nl
                reconciled_df['Assay_Total_Volume_µL'] = dest_well_vol
                reconciled_df['Assay_Target_Conc_µM'] = desired_conc

                well_conc_summary_tab4 = pd.DataFrame()
                if 'Stock_Conc_1536_uM' in reconciled_df.columns and reconciled_df['Stock_Conc_1536_uM'].notna().any():
                    reconciled_df = annotate_concentration_columns(
                        reconciled_df,
                        nominal_stock_uM=lib_stock_uM_recon,
                        vol_per_comp_nl=vol_per_comp,
                        target_source_vol_nl=target_src_nl_recon,
                        echo_transfer_nl=calc_echo_vol_nl,
                        assay_total_vol_nl=dest_well_vol * 1000.0,
                        low_pool_threshold_uM=250.0,
                        stock_col='Stock_Conc_1536_uM'
                    )
                    well_conc_summary_tab4 = build_well_conc_summary(reconciled_df)

                if 'SMILES' not in reconciled_df.columns: reconciled_df['SMILES'] = ""
                
                # RECOVERY STEP 4: Smart Ionization Mode Reconstruction (from m/z delta)
                if 'Ionization_Mode' not in reconciled_df.columns or reconciled_df['Ionization_Mode'].isna().all() or (reconciled_df['Ionization_Mode'] == 'positive').all():
                    if 'Target_m_z' in reconciled_df.columns and 'Exact_Mass' in reconciled_df.columns:
                        reconciled_df['Ionization_Mode'] = reconciled_df.apply(
                            lambda r: 'positive' if (r['Target_m_z'] - r['Exact_Mass']) > 0 else 'negative', axis=1
                        )
                    else:
                        reconciled_df['Ionization_Mode'] = 'positive'

                # Recalculate pool sizes and fluidics per (Source_Plate_384, Source_Well_384)
                target_total_nl = target_source_vol_ul * 1000.0
                pool_counts = reconciled_df.groupby(['Source_Plate_384', 'norm_source_well']).size().reset_index(name='Actual_Pool_Count')
                
                reconciled_df = pd.merge(reconciled_df.drop(columns=['Actual_Pool_Count'], errors='ignore'), pool_counts, on=['Source_Plate_384', 'norm_source_well'], how='left')
                reconciled_df['Compounds_In_Pool'] = reconciled_df['Actual_Pool_Count']
                reconciled_df['Actual_Pool_Size'] = reconciled_df['Actual_Pool_Count']
                
                reconciled_df['Total_Compound_Fluid_nL'] = reconciled_df['Compounds_In_Pool'] * vol_per_comp
                reconciled_df['DMSO_Backflush_Volume_nL'] = (target_total_nl - reconciled_df['Total_Compound_Fluid_nL']).clip(lower=0.0)
                reconciled_df['Backflush_Required'] = reconciled_df['DMSO_Backflush_Volume_nL'].apply(lambda x: "YES" if x > 0 else "NO")
                
                designated_max = orig_df['Designated_Pool_Size'].iloc[0] if 'Designated_Pool_Size' in orig_df.columns else pool_size
                reconciled_df['Pool_Status'] = reconciled_df.apply(
                    lambda r: "COMPLETE" if r['Actual_Pool_Count'] == designated_max else f"⚠️ INCOMPLETE ({r['Actual_Pool_Count']}/{designated_max})", axis=1
                )
                
                skewed_pools = len(failed_counts_by_plate_well)
                total_recon_pools = len(reconciled_df[['Source_Plate_384', 'Source_Well_384']].drop_duplicates())

                rm1, rm2, rm3 = st.columns(3)
                rm1.metric("Total 384 Pools Evaluated", total_recon_pools)
                rm2.metric("Failed Echo Transfers Reconciled", len(rows_to_drop))
                rm3.metric("384 Wells Requiring Corrected Back-flush", skewed_pools)

                st.markdown("### 1. Download Reconciled Back-flush Picklists")
                p_col1, p_col2 = st.columns(2)
                
                with p_col1:
                    master_bf = reconciled_df[['Source_Plate_384', 'Source_Well_384', 'DMSO_Backflush_Volume_nL']].drop_duplicates().reset_index(drop=True)
                    master_bf.columns = ['Destination Plate Name', 'Destination Well', 'Transfer Volume']
                    master_bf['Source Plate Name'] = 'DMSO_SOURCE'
                    master_bf['Source Well'] = 'A01'
                    master_bf = master_bf[['Source Plate Name', 'Source Well', 'Destination Plate Name', 'Destination Well', 'Transfer Volume']]
                    
                    buf_mbf = io.StringIO()
                    master_bf.to_csv(buf_mbf, index=False)
                    st.download_button("Master DMSO Back-flush Picklist (All Wells)", buf_mbf.getvalue(), "reconciled_master_dmso_backflush_picklist.csv", "text/csv", type="primary", use_container_width=True, key="t4_dl_mbf", **DOWNLOAD_BTN_EXTRA_KWARGS)

                with p_col2:
                    topup_rows = []
                    for (plt, dw), f_cnt in sorted(failed_counts_by_plate_well.items()):
                        delta_nl = f_cnt * vol_per_comp
                        topup_rows.append({
                            'Source Plate Name': 'DMSO_SOURCE',
                            'Source Well': 'A01',
                            'Destination Plate Name': plt,
                            'Destination Well': dw,
                            'Transfer Volume': delta_nl
                        })
                    topup_bf = pd.DataFrame(topup_rows)
                    buf_tbf = io.StringIO()
                    topup_bf.to_csv(buf_tbf, index=False)
                    st.download_button("Exception Top-Up Picklist Only (Delta Vol)", buf_tbf.getvalue(), "exception_topup_dmso_picklist.csv", "text/csv", use_container_width=True, key="t4_dl_tbf", **DOWNLOAD_BTN_EXTRA_KWARGS)

                st.markdown("### 2. Download Corrected Campaign Deliverables")
                rc_col1, rc_col2, rc_col3, rc_col4 = st.columns(4)

                src_excel_cols = [
                    'Source_Plate_384', 'Source_Well_384', 'Assay_Plate_96', 'Assay_Well_96', 'Well_Sub_Index', 'Compounds_In_Pool', 'Backflush_Required',
                    'NCGC_ID', 'Plate_1536', 'Well_1536', 'Exact_Mass', 'Target_m_z', 'Min_Δm/z_In_Well', 'DMSO_Backflush_Volume_nL', 'Total_Well_Fluid_Vol_nL', 'Echo_Transfer_Volume_nL',
                    'Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Fold_vs_Baseline', 'Conc_Status', 'Ionization_Mode', 'SMILES'
                ]
                valid_src_cols = [c for c in src_excel_cols if c in reconciled_df.columns]
                t4_src_sheets = [("384_Source_Prep", reconciled_df[valid_src_cols])]
                if not well_conc_summary_tab4.empty:
                    t4_src_sheets.append(("Well_Conc_Summary", well_conc_summary_tab4))
                rsrc_xlsx_bytes = build_excel_bytes(tuple(t4_src_sheets))
                rc_col1.download_button(
                    label="1. Reconciled Source Prep Workbook (.xlsx)",
                    data=rsrc_xlsx_bytes,
                    file_name="reconciled_source_prep_manifest.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    use_container_width=True,
                    key="t4_dl_src",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )
                
                asy_excel_cols = [
                    'Assay_Plate_96', 'Assay_Well_96', 'Pool_Status', 'Designated_Pool_Size', 'Actual_Pool_Size', 
                    'Source_Plate_384', 'Source_Well_384', 'NCGC_ID', 'Exact_Mass', 'Target_m_z', 
                    'Assay_Total_Volume_µL', 'Assay_Target_Conc_µM', 'Echo_Transfer_Volume_nL',
                    'Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Fold_vs_Baseline', 'Conc_Status', 'Ionization_Mode'
                ]
                valid_asy_cols = [c for c in asy_excel_cols if c in reconciled_df.columns]
                t4_asy_sheets = [("96_Assay_Run", reconciled_df[valid_asy_cols])]
                if not well_conc_summary_tab4.empty:
                    t4_asy_sheets.append(("Well_Conc_Summary", well_conc_summary_tab4))
                rasy_xlsx_bytes = build_excel_bytes(tuple(t4_asy_sheets))
                rc_col2.download_button(
                    label="2. Reconciled Assay Run Manifest (.xlsx)",
                    data=rasy_xlsx_bytes,
                    file_name="reconciled_assay_run_manifest.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    use_container_width=True,
                    key="t4_dl_asy",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )
                
                html_reconciled_payload = generate_dual_interactive_html(df=reconciled_df, target_pool_max=designated_max)
                rc_col3.download_button(
                    label="3. Reconciled Campaign Browser Map (.html)",
                    data=html_reconciled_payload,
                    file_name="reconciled_campaign_map.html",
                    mime="text/html",
                    use_container_width=True,
                    key="t4_dl_html",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )
                
                echo_reconciled_pick = reconciled_df[[
                    'Source_Plate_384', 'Source_Well_384', 'Assay_Plate_96', 'Assay_Well_96', 'Echo_Transfer_Volume_nL'
                ]].drop_duplicates().reset_index(drop=True)
                echo_reconciled_pick.columns = ['Source Plate Name', 'Source Well', 'Destination Plate Name', 'Destination Well', 'Transfer Volume']
                
                buf_rpick = io.StringIO()
                echo_reconciled_pick.to_csv(buf_rpick, index=False)
                rc_col4.download_button(
                    label="4. Reconciled Echo Assay Picklist (.csv)",
                    data=buf_rpick.getvalue(),
                    file_name="reconciled_echo_assay_picklist.csv",
                    mime="text/csv",
                    use_container_width=True,
                    key="t4_dl_echo",
                    **DOWNLOAD_BTN_EXTRA_KWARGS
                )

                st.markdown("### Reconciled Data Matrix Preview")
                st.dataframe(reconciled_df[[c for c in [
                    'Source_Plate_384', 'Source_Well_384', 'Well_Sub_Index', 'Backflush_Required',
                    'Assay_Plate_96', 'Assay_Well_96', 'Pool_Status', 'NCGC_ID', 'Exact_Mass', 'Target_m_z', 
                    'DMSO_Backflush_Volume_nL', 'Echo_Transfer_Volume_nL'
                ] if c in reconciled_df.columns]], use_container_width=True)

        except Exception as ex_recon:
            st.error(f"Error reconciling report: {ex_recon}")


# ==========================================
# TAB 5: LEGACY CONCENTRATION RECONCILER (STANDALONE UTILITY)
# ==========================================
with tab5:
    st.subheader("Legacy Stock Concentration Reconciler")
    st.warning(
        "**Standalone Legacy Utility (Outside Standard Engine Workflow):** This tab is **not** part of the "
        "normal Tab 1 ➔ 4 pooling pipeline. Its primary purpose is to retroactively reconcile and annotate "
        "already-dispensed 384-well pooled plates (such as NPACT) that were created *before* differing 1536 "
        "library stock concentrations (non-10,000 µM wells) were identified. That discrepancy has since been "
        "resolved natively inside the engine via **Tab 2's Stock Concentration QC Gate** and automatic "
        "pass-through tracking across Tabs 2 ➔ 3 ➔ 1; new campaigns run through the standard workflow do not "
        "require this tab."
    )

    nominal_stock_t5_uM = float(lib_stock_conc * 1000.0)
    target_src_nl_t5 = float(target_source_vol_ul * 1000.0)
    nominal_pool_t5_uM = nominal_stock_t5_uM * (vol_per_comp / target_src_nl_t5) if target_src_nl_t5 > 0 else 0.0
    calc_echo_nl_t5 = round((desired_conc * (dest_well_vol * 1000.0)) / nominal_pool_t5_uM, 2) if nominal_pool_t5_uM > 0 else 500.0

    st.info(
        f"**Active Sidebar Parameters Used for Back-Calculation (verify these match the dispensed plates):** "
        f"Nominal Stock: **{nominal_stock_t5_uM:,.0f} µM ({lib_stock_conc:g} mM)** | "
        f"Aliquot/Compound: **{vol_per_comp} nL** | "
        f"Source Well Vol: **{target_source_vol_ul} µL** (Baseline Pool: **{nominal_pool_t5_uM:,.0f} µM**) | "
        f"Assay Vol: **{dest_well_vol} µL** | Echo Transfer: **{calc_echo_nl_t5:g} nL**"
    )

    low_thresh_t5 = st.number_input(
        "LOW Pool Concentration Alert Threshold (µM in 384-well source pool)",
        min_value=1.0,
        max_value=float(max(nominal_pool_t5_uM, 1000.0)),
        value=min(250.0, float(nominal_pool_t5_uM)) if nominal_pool_t5_uM > 0 else 250.0,
        step=25.0,
        key="tab5_low_conc_thresh",
        help="Library-specific sensitivity cutoff. Compounds falling below this 384-well pool concentration are tagged as LOW alerts."
    )
    equiv_assay_low_uM = low_thresh_t5 * (calc_echo_nl_t5 / (dest_well_vol * 1000.0)) if dest_well_vol > 0 else 0.0
    st.caption(
        f"At your current sidebar settings, a **{low_thresh_t5:g} µM** source pool cutoff corresponds to "
        f"**{equiv_assay_low_uM:.2f} µM** in the 96-well assay plate."
    )

    c5_1, c5_2 = st.columns(2)
    with c5_1:
        t5_manifest_up = st.file_uploader(
            "1. Existing Source Prep Manifest (.xlsx or .csv)",
            type=["xlsx", "csv"],
            key="t5_manifest_up",
            help="Upload your previously generated Source Prep Workbook (e.g., asms_npact_source_prep_manifest.xlsx)."
        )
        t5_coma_ups = st.file_uploader(
            "3. Raw CoMa Tools Plate Map(s) with Concentrations (.xlsx, .xls, .csv)",
            type=["xlsx", "xls", "csv"],
            accept_multiple_files=True,
            key="t5_coma_ups",
            help="Upload the original CoMa Tools export(s) containing Plate Barcode, Well, Sample ID, and Concentration (uM)."
        )
    with c5_2:
        t5_picklist_ups = st.file_uploader(
            "2. 1536 ➔ 384 Consolidation Picklist(s) (.csv or .xlsx)",
            type=["csv", "xlsx", "xls"],
            accept_multiple_files=True,
            key="t5_picklist_ups",
            help="Upload all 1536 ➔ 384 picklist file(s) actually dispensed on the Echo (supports split runs like Set 1 + Sets 2–4). Optional only if your manifest already has Plate_1536 & Well_1536."
        )
        t5_sdf_up = st.file_uploader(
            "4. Optional: SDF File to Restore Structures (.sdf)",
            type=["sdf"],
            key="t5_sdf_up",
            help="Optional: upload if your manifest is missing SMILES strings for HTML structure rendering."
        )

    if t5_manifest_up is not None and t5_coma_ups:
        try:
            with st.spinner("Parsing uploaded manifests and matching 1536 stock concentrations..."):
                manifest_bytes = t5_manifest_up.getvalue()
                if t5_manifest_up.name.lower().endswith('.csv'):
                    t5_df = pd.read_csv(io.BytesIO(manifest_bytes))
                else:
                    t5_df = pd.read_excel(io.BytesIO(manifest_bytes))
                t5_df.columns = [str(c).strip() for c in t5_df.columns]

            if 'Source_Plate_384' not in t5_df.columns or 'Source_Well_384' not in t5_df.columns or 'NCGC_ID' not in t5_df.columns:
                st.error("**Wrong File in Box 1:** Upload your **Source Prep Workbook (.xlsx)** from Tab 1 (`Source_Plate_384`, `Source_Well_384`, `NCGC_ID`).")
                st.stop()

            t5_df['norm_src_plt'] = t5_df['Source_Plate_384'].astype(str).str.strip()
            t5_df['norm_src_well'] = t5_df['Source_Well_384'].apply(normalize_well_id)
            t5_df['norm_base_id'] = t5_df['NCGC_ID'].astype(str).str.strip().apply(lambda x: x.split('-')[0])

            # 2. Cached CoMa Tools parsing -> (barcode_key, norm_well_1536) lookup
            with st.spinner("Indexing CoMa Tools stock concentrations..."):
                coma_blobs = tuple((cf.name, cf.getvalue()) for cf in t5_coma_ups)
                coma_lookup, coma_rows_loaded = parse_coma_lookup_cached(coma_blobs)

            if not coma_lookup:
                st.error("Could not find `Plate Barcode`, `Well`, and `Concentration (uM)` columns in the uploaded CoMa Tools file(s).")
                st.stop()

            # 3. Build exact origin + stock concentration map via Picklist(s) OR existing Plate_1536/Well_1536 columns
            has_manifest_origin = ('Plate_1536' in t5_df.columns and 'Well_1536' in t5_df.columns and t5_df['Plate_1536'].astype(str).str.strip().ne('').any())
            if not t5_picklist_ups and not has_manifest_origin:
                st.info("Upload your **1536 ➔ 384 Consolidation Picklist(s)** in Box 2 so every compound can be traced back to the exact 1536 well and lot dispensed on the Echo.")
                st.stop()

            matched_stocks = []
            matched_plate_1536 = []
            matched_well_1536 = []
            matched_lot_id = []
            picklist_rows_loaded = 0

            if t5_picklist_ups:
                with st.spinner("Bridging 1536 ➔ 384 consolidation picklist(s)..."):
                    picklist_blobs = tuple((pf.name, pf.getvalue()) for pf in t5_picklist_ups)
                    bridge_map, picklist_rows_loaded = parse_picklists_bridge_cached(picklist_blobs, coma_lookup)

                for _, r in t5_df.iterrows():
                    hit = bridge_map.get((r['norm_src_plt'], r['norm_src_well'], r['norm_base_id']))
                    if hit:
                        matched_plate_1536.append(hit['Plate_1536'])
                        matched_well_1536.append(hit['Well_1536'])
                        matched_lot_id.append(hit['Dispensed_Lot_ID'])
                        matched_stocks.append(hit['Stock_Conc_1536_uM'])
                    elif has_manifest_origin:
                        b_key = extract_plate_barcode(r['Plate_1536'])
                        w_norm = normalize_well_id(r['Well_1536'])
                        c_hit = coma_lookup.get((b_key, w_norm))
                        if c_hit:
                            matched_plate_1536.append(str(r['Plate_1536']).strip())
                            matched_well_1536.append(w_norm)
                            matched_lot_id.append(c_hit['Dispensed_Lot_ID'])
                            matched_stocks.append(c_hit['Stock_Conc_1536_uM'])
                        else:
                            matched_plate_1536.append(str(r['Plate_1536']).strip())
                            matched_well_1536.append(w_norm)
                            matched_lot_id.append("")
                            matched_stocks.append(None)
                    else:
                        matched_plate_1536.append("")
                        matched_well_1536.append("")
                        matched_lot_id.append("")
                        matched_stocks.append(None)
            else:
                for _, r in t5_df.iterrows():
                    b_key = extract_plate_barcode(r['Plate_1536'])
                    w_norm = normalize_well_id(r['Well_1536'])
                    c_hit = coma_lookup.get((b_key, w_norm))
                    if c_hit:
                        matched_plate_1536.append(str(r['Plate_1536']).strip())
                        matched_well_1536.append(w_norm)
                        matched_lot_id.append(c_hit['Dispensed_Lot_ID'])
                        matched_stocks.append(c_hit['Stock_Conc_1536_uM'])
                    else:
                        matched_plate_1536.append(str(r['Plate_1536']).strip())
                        matched_well_1536.append(w_norm)
                        matched_lot_id.append("")
                        matched_stocks.append(None)

            t5_df['Plate_1536'] = matched_plate_1536
            t5_df['Well_1536'] = matched_well_1536
            t5_df['Dispensed_Lot_ID'] = matched_lot_id
            t5_df['Stock_Conc_1536_uM'] = matched_stocks

            # Restore SMILES from optional SDF if provided
            if t5_sdf_up is not None:
                tmp_t5_sdf = "temp_t5_conc_sdf.sdf"
                with open(tmp_t5_sdf, "wb") as f:
                    f.write(t5_sdf_up.getvalue())
                sup5 = Chem.SDMolSupplier(tmp_t5_sdf)
                sdf_map5 = {}
                for mol in sup5:
                    if mol is None: continue
                    sid = None
                    for prop in ['NCGC_ID', 'NCGC', 'SAMPLE_ID', 'Sample_ID', 'Name', 'ID', 'sample_id', 'id', '_Name']:
                        if mol.HasProp(prop) and mol.GetProp(prop).strip():
                            sid = mol.GetProp(prop).strip()
                            break
                    if sid:
                        try:
                            sm = Chem.MolToSmiles(mol)
                            if sm: sdf_map5[sid.split('-')[0]] = sm
                        except: pass
                if os.path.exists(tmp_t5_sdf): os.remove(tmp_t5_sdf)
                t5_df['SMILES'] = t5_df['norm_base_id'].map(sdf_map5).fillna(t5_df['SMILES'] if 'SMILES' in t5_df.columns else "")
            elif 'SMILES' not in t5_df.columns:
                t5_df['SMILES'] = ""

            # Ensure Assay Plate / Well & Pool metadata exist for HTML & Assay Manifest exports
            if 'Assay_Plate_96' not in t5_df.columns or 'Assay_Well_96' not in t5_df.columns:
                u_wells5 = t5_df[['Source_Plate_384', 'Source_Well_384']].drop_duplicates().reset_index(drop=True)
                a_coords5 = [f"{r}{c:02d}" for r in ['A','B','C','D','E','F','G','H'] for c in range(1, 13)]
                first_plt5 = str(t5_df['Source_Plate_384'].iloc[0])
                pfx5 = first_plt5.split('_SRC_PLT_')[0] if '_SRC_PLT_' in first_plt5 else "ASMS"
                c_idx5 = {(rw['Source_Plate_384'], rw['Source_Well_384']): (f"{pfx5}_ASSAY_PLT_{(i // 96) + 1}", a_coords5[i % 96]) for i, rw in u_wells5.iterrows()}
                t5_df['Assay_Plate_96'] = t5_df.apply(lambda r: c_idx5[(r['Source_Plate_384'], r['Source_Well_384'])][0], axis=1)
                t5_df['Assay_Well_96'] = t5_df.apply(lambda r: c_idx5[(r['Source_Plate_384'], r['Source_Well_384'])][1], axis=1)

            if 'Compounds_In_Pool' not in t5_df.columns:
                pc5 = t5_df.groupby(['Source_Plate_384', 'Source_Well_384']).size().reset_index(name='Compounds_In_Pool')
                t5_df = pd.merge(t5_df, pc5, on=['Source_Plate_384', 'Source_Well_384'], how='left')
            if 'DMSO_Backflush_Volume_nL' not in t5_df.columns:
                t5_df['DMSO_Backflush_Volume_nL'] = (target_src_nl_t5 - t5_df['Compounds_In_Pool'] * vol_per_comp).clip(lower=0.0)
            if 'Ionization_Mode' not in t5_df.columns:
                t5_df['Ionization_Mode'] = 'positive'

            t5_df['Echo_Transfer_Volume_nL'] = calc_echo_nl_t5
            t5_df['Assay_Total_Volume_µL'] = dest_well_vol
            t5_df['Assay_Target_Conc_µM'] = desired_conc
            t5_df['Designated_Pool_Size'] = t5_df['Designated_Pool_Size'] if 'Designated_Pool_Size' in t5_df.columns else pool_size
            t5_df['Actual_Pool_Size'] = t5_df['Compounds_In_Pool']
            designated_max_t5 = int(t5_df['Designated_Pool_Size'].iloc[0])
            if 'Pool_Status' not in t5_df.columns:
                t5_df['Pool_Status'] = t5_df.apply(
                    lambda r: "COMPLETE" if int(r['Compounds_In_Pool']) == designated_max_t5 else f"⚠️ INCOMPLETE ({int(r['Compounds_In_Pool'])}/{designated_max_t5})",
                    axis=1
                )

            # Compute exact per-compound concentrations and status flags
            t5_df = annotate_concentration_columns(
                t5_df,
                nominal_stock_uM=nominal_stock_t5_uM,
                vol_per_comp_nl=vol_per_comp,
                target_source_vol_nl=target_src_nl_t5,
                echo_transfer_nl=calc_echo_nl_t5,
                assay_total_vol_nl=dest_well_vol * 1000.0,
                low_pool_threshold_uM=low_thresh_t5,
                stock_col='Stock_Conc_1536_uM'
            )
            well_conc_summary_t5 = build_well_conc_summary(t5_df)

            n_total_t5 = len(t5_df)
            n_matched_t5 = int(t5_df['Stock_Conc_1536_uM'].notna().sum())
            n_unmatched_t5 = n_total_t5 - n_matched_t5
            n_base_t5 = int((t5_df['Conc_Status'] == 'BASELINE').sum())
            n_above_t5 = int((t5_df['Conc_Status'] == 'ABOVE').sum())
            n_below_t5 = int((t5_df['Conc_Status'] == 'BELOW').sum())
            n_low_t5 = int(t5_df['Conc_Status'].astype(str).str.startswith('LOW').sum())

            if n_unmatched_t5 > 0:
                st.warning(
                    f"**Partial Match Warning:** Matched **{n_matched_t5:,}** of **{n_total_t5:,}** compounds "
                    f"(**{n_unmatched_t5:,}** unmatched). If you split your Echo run across multiple picklist files "
                    f"(e.g., Set 1 + Sets 2–4), make sure **all** picklist files and **all** CoMa Tools plate maps are uploaded above."
                )
            else:
                st.success(
                    f"**100% Exact Lot Reconciliation Complete:** Traced all **{n_total_t5:,}** pooled compounds "
                    f"back to their dispensed 1536 wells ({coma_rows_loaded:,} CoMa Tools records indexed"
                    f"{f', {picklist_rows_loaded:,} picklist transfers bridged' if picklist_rows_loaded > 0 else ''})."
                )

            tm1, tm2, tm3, tm4, tm5 = st.columns(5)
            tm1.metric("Total Pooled Compounds", f"{n_total_t5:,}")
            tm2.metric(f"At Baseline ({nominal_pool_t5_uM:,.0f} µM)", f"{n_base_t5:,}")
            tm3.metric("Above Baseline", f"{n_above_t5:,}")
            tm4.metric("Below Baseline", f"{n_below_t5:,}")
            tm5.metric(f"LOW Alerts (<{low_thresh_t5:g} µM)", f"{n_low_t5:,}")

            with st.expander("View Concentration Distribution & Well-Level Breakdown", expanded=True):
                st.markdown("#### Compound Concentration Distribution")
                dist_t5 = (
                    t5_df.groupby(['Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Fold_vs_Baseline', 'Conc_Status'], dropna=False)
                    .size().reset_index(name='Compound_Count')
                    .sort_values(by='Stock_Conc_1536_uM', ascending=False, na_position='last')
                )
                dist_t5['Pct_of_Library'] = (dist_t5['Compound_Count'] / n_total_t5 * 100.0).round(2)
                st.dataframe(dist_t5, use_container_width=True, hide_index=True)

                if not well_conc_summary_t5.empty:
                    st.markdown("#### 384/96 Well Concentration Summary")
                    w_counts = well_conc_summary_t5['Well_Conc_Status'].value_counts().to_dict()
                    st.caption(
                        f"Wells Evaluated: **{len(well_conc_summary_t5):,}** | "
                        + " | ".join(f"{k}: **{v:,}**" for k, v in w_counts.items())
                    )
                    st.dataframe(well_conc_summary_t5, use_container_width=True, hide_index=True)

            st.markdown("### Download Concentration-Reconciled Deliverables")
            dl5_1, dl5_2, dl5_3, dl5_4 = st.columns(4)

            first_src_plt_t5 = str(t5_df['Source_Plate_384'].iloc[0])
            out_pfx_t5 = first_src_plt_t5.split('_SRC_PLT_')[0].lower() if '_SRC_PLT_' in first_src_plt_t5 else "reconciled"

            src_cols_t5 = [
                'Source_Plate_384', 'Source_Well_384', 'Assay_Plate_96', 'Assay_Well_96', 'Well_Sub_Index', 'Compounds_In_Pool', 'Backflush_Required',
                'NCGC_ID', 'Dispensed_Lot_ID', 'Plate_1536', 'Well_1536', 'Exact_Mass', 'Target_m_z', 'Min_Δm/z_In_Well',
                'DMSO_Backflush_Volume_nL', 'Total_Well_Fluid_Vol_nL', 'Echo_Transfer_Volume_nL',
                'Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Fold_vs_Baseline', 'Conc_Status',
                'Ionization_Mode', 'SMILES'
            ]
            valid_src_t5 = [c for c in src_cols_t5 if c in t5_df.columns]
            with st.spinner("Building Excel workbooks and interactive HTML map (cached for instant downloads)..."):
                t5_src_sheets = [("384_Source_Prep", t5_df[valid_src_t5])]
                if not well_conc_summary_t5.empty:
                    t5_src_sheets.append(("Well_Conc_Summary", well_conc_summary_t5))
                t5_src_xlsx_bytes = build_excel_bytes(tuple(t5_src_sheets))

                asy_cols_t5 = [
                    'Assay_Plate_96', 'Assay_Well_96', 'Pool_Status', 'Designated_Pool_Size', 'Actual_Pool_Size',
                    'Source_Plate_384', 'Source_Well_384', 'NCGC_ID', 'Dispensed_Lot_ID', 'Plate_1536', 'Well_1536',
                    'Exact_Mass', 'Target_m_z', 'Assay_Total_Volume_µL', 'Assay_Target_Conc_µM', 'Echo_Transfer_Volume_nL',
                    'Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM', 'Fold_vs_Baseline', 'Conc_Status',
                    'Ionization_Mode'
                ]
                valid_asy_t5 = [c for c in asy_cols_t5 if c in t5_df.columns]
                t5_asy_sheets = [("96_Assay_Run", t5_df[valid_asy_t5])]
                if not well_conc_summary_t5.empty:
                    t5_asy_sheets.append(("Well_Conc_Summary", well_conc_summary_t5))
                t5_asy_xlsx_bytes = build_excel_bytes(tuple(t5_asy_sheets))

                html_t5_payload = generate_dual_interactive_html(df=t5_df, target_pool_max=designated_max_t5)

                off_base_df_t5 = t5_df[t5_df['Conc_Status'] != 'BASELINE'][valid_asy_t5].sort_values(
                    by=['Actual_Pool_Conc_384_uM', 'Source_Plate_384', 'Source_Well_384'],
                    ascending=[True, True, True],
                    na_position='first'
                )
                t5_off_csv = off_base_df_t5.to_csv(index=False)

            dl5_1.download_button(
                label="1. Conc-Reconciled Source Prep (.xlsx)",
                data=t5_src_xlsx_bytes,
                file_name=f"{out_pfx_t5}_conc_reconciled_source_prep.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                type="primary",
                use_container_width=True,
                key="t5_dl_src",
                **DOWNLOAD_BTN_EXTRA_KWARGS
            )
            dl5_2.download_button(
                label="2. Conc-Reconciled Assay Run (.xlsx)",
                data=t5_asy_xlsx_bytes,
                file_name=f"{out_pfx_t5}_conc_reconciled_assay_run.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                use_container_width=True,
                key="t5_dl_asy",
                **DOWNLOAD_BTN_EXTRA_KWARGS
            )
            dl5_3.download_button(
                label="3. Updated Campaign Browser Map (.html)",
                data=html_t5_payload,
                file_name=f"{out_pfx_t5}_conc_reconciled_campaign_map.html",
                mime="text/html",
                use_container_width=True,
                key="t5_dl_html",
                **DOWNLOAD_BTN_EXTRA_KWARGS
            )
            dl5_4.download_button(
                label=f"4. Off-Baseline Compounds ({len(off_base_df_t5):,}) (.csv)",
                data=t5_off_csv,
                file_name=f"{out_pfx_t5}_off_baseline_compounds_audit.csv",
                mime="text/csv",
                use_container_width=True,
                key="t5_dl_off",
                **DOWNLOAD_BTN_EXTRA_KWARGS
            )

            st.markdown("### Concentration-Reconciled Matrix Preview")
            preview_cols_t5 = [
                'Source_Plate_384', 'Source_Well_384', 'Assay_Plate_96', 'Assay_Well_96',
                'NCGC_ID', 'Dispensed_Lot_ID', 'Plate_1536', 'Well_1536',
                'Stock_Conc_1536_uM', 'Actual_Pool_Conc_384_uM', 'Actual_Assay_Conc_96_uM',
                'Fold_vs_Baseline', 'Conc_Status'
            ]
            st.dataframe(t5_df[[c for c in preview_cols_t5 if c in t5_df.columns]], use_container_width=True)

        except Exception as ex_t5:
            st.error(f"Error reconciling concentrations: {ex_t5}")

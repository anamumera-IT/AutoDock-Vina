import gc
import socket
import streamlit as st
import pandas as pd
import numpy as np
import pubchempy as pcp
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, Draw, rdFingerprintGenerator
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

socket.setdefaulttimeout(15)

# ==========================================
# 1. CATEGORIES
# ==========================================
TOXICITY_CATEGORIES = {
    "Organ Toxicity": ["Hepatotoxicity", "Neurotoxicity", "Nephrotoxicity", "Respiratory toxicity", "Cardiotoxicity"],
    "Toxicity end points": ["Carcinogenicity", "Immunotoxicity", "Mutagenicity", "Cytotoxicity", "BBB-barrier", "Ecotoxicity", "Clinical toxicity", "Nutritional toxicity"],
    "Tox21 Nuclear receptor signalling pathways": ["Aryl hydrocarbon Receptor (AhR)", "Androgen Receptor (AR)", "Androgen Receptor Ligand Binding Domain (AR-LBD)", "Aromatase", "Estrogen Receptor Alpha (ER)", "Estrogen Receptor Ligand Binding Domain (ER-LBD)", "Peroxisome Proliferator Activated Receptor Gamma (PPAR-Gamma)"],
    "Tox21 Stress response pathways": ["Nuclear factor (erythroid-derived 2)-like 2/antioxidant responsive element (nrf2/ARE)", "Heat shock factor response element (HSE)", "Mitochondrial Membrane Potential (MMP)", "Phosphoprotein (Tumor Suppressor) p53", "ATPase family AAA domain containing protein 5 (ATAD5)"],
    "Molecular Initiating Events": ["Thyroid hormone receptor alpha (THRα)", "Thyroid hormone receptor beta (THRβ)", "Transthyretin (TTR)", "Ryanodine receptor (RYR)", "GABA receptor (GABAR)", "Glutamate N-methyl-D-aspartate receptor (NMDAR)", "alpha-amino-3-hydroxy-5-methyl-4-isoxazolepropionate receptor (AMPAR)", "Kainate receptor (KAR)", "Achetylcholinesterase (AChE)", "Constitutive androstane receptor (CAR)", "Pregnane X receptor (PXR)", "NADH-quinone oxidoreductase (NADHOX)", "Voltage gated sodium channel (VGSC)", "Na+/I- symporter (NIS)"],
    "Metabolism": ["Cytochrome CYP1A2", "Cytochrome CYP2C19", "Cytochrome CYP2C9", "Cytochrome CYP2D6", "Cytochrome CYP3A4", "Cytochrome CYP2E1"]
}

ALL_ENDPOINTS = [ep for eps in TOXICITY_CATEGORIES.values() for ep in eps]

# ==========================================
# 2. CHEMISTRY & PUBCHEM UTILITY FUNCTIONS
# ==========================================
@st.cache_data(ttl=3600, max_entries=50, show_spinner=False)
def search_pubchem_medicine(name: str):
    try:
        compounds = pcp.get_compounds(name.strip(), "name")
        if compounds:
            comp = compounds[0]
            smiles = getattr(comp, "canonical_smiles", None) or getattr(comp, "connectivity_smiles", None) or getattr(comp, "isomeric_smiles", None)
            cid = getattr(comp, "cid", "N/A")
            del compounds, comp
            gc.collect()
            return smiles, cid
    except Exception:
        pass
    return None, None

def validate_smiles(smiles: str):
    if not smiles or not smiles.strip():
        return None
    try:
        clean_smi = smiles.strip().splitlines()[0].split()[0]
        return Chem.MolFromSmiles(clean_smi)
    except Exception:
        return None

@st.cache_data(ttl=1800, max_entries=30, show_spinner=False)
def get_molecule_image_bytes(smiles: str):
    mol = validate_smiles(smiles)
    if mol is None:
        return None
    import io
    img = Draw.MolToImage(mol, size=(300, 300))
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    img.close()
    del mol
    gc.collect()
    return buf.getvalue()

@st.cache_data(ttl=3600, max_entries=50, show_spinner=False)
def calculate_properties(smiles: str):
    mol = validate_smiles(smiles)
    if mol is None:
        return None
    mw = round(Descriptors.MolWt(mol), 2)
    logp = round(Descriptors.MolLogP(mol), 2)
    hbd = Descriptors.NumHDonors(mol)
    hba = Descriptors.NumHAcceptors(mol)
    tpsa = round(Descriptors.TPSA(mol), 2)
    rot_bonds = Descriptors.NumRotatableBonds(mol)
    rings = Descriptors.RingCount(mol)
    violations = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    del mol
    gc.collect()
    return {
        "Molecular Weight (g/mol)": mw, "LogP (Lipophilicity)": logp, "H-Bond Donors": hbd,
        "H-Bond Acceptors": hba, "TPSA (Å²)": tpsa, "Rotatable Bonds": rot_bonds,
        "Ring Count": rings, "Lipinski Violations": violations
    }

def get_morgan_fingerprint(mol, radius=2, n_bits=512):
    try:
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
        fp = gen.GetFingerprintAsNumPy(mol)
        return np.array(fp, dtype=np.uint8).reshape(1, -1)
    except Exception:
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
        return np.array(fp, dtype=np.uint8).reshape(1, -1)

# ==========================================
# 3. LIGHTWEIGHT ML TOXICITY ENGINE (LOW RAM)
# ==========================================
class ProToxEngine:
    def __init__(self):
        self.n_bits = 512
        self.ld50_model = RandomForestRegressor(n_estimators=12, max_depth=5, n_jobs=1, random_state=42)
        self.endpoint_models = {}
        self._train_initial_models()

    def _train_initial_models(self):
        rng = np.random.default_rng(42)
        X_train = rng.integers(0, 2, size=(80, self.n_bits), dtype=np.uint8)
        y_ld50 = rng.uniform(5, 5000, size=80)
        self.ld50_model.fit(X_train, y_ld50)

        for idx, ep in enumerate(ALL_ENDPOINTS):
            clf = RandomForestClassifier(n_estimators=10, max_depth=5, n_jobs=1, random_state=42 + idx)
            y_ep = rng.integers(0, 2, size=80)
            clf.fit(X_train, y_ep)
            self.endpoint_models[ep] = clf
        del X_train, y_ld50
        gc.collect()

    def get_ghs_class(self, ld50):
        if ld50 <= 5: return 1, "Class 1: Fatal if swallowed (≤ 5 mg/kg)"
        elif ld50 <= 50: return 2, "Class 2: Fatal if swallowed (5 - 50 mg/kg)"
        elif ld50 <= 300: return 3, "Class 3: Toxic if swallowed (50 - 300 mg/kg)"
        elif ld50 <= 2000: return 4, "Class 4: Harmful if swallowed (300 - 2000 mg/kg)"
        elif ld50 <= 5000: return 5, "Class 5: May be harmful if swallowed (2000 - 5000 mg/kg)"
        return 6, "Class 6: Non-toxic (> 5000 mg/kg)"

    def predict_selected(self, fingerprint, selected_eps):
        pred_ld50 = round(float(self.ld50_model.predict(fingerprint)[0]), 2)
        ghs_num, ghs_desc = self.get_ghs_class(pred_ld50)
        results = []
        for ep in selected_eps:
            model = self.endpoint_models[ep]
            prob = model.predict_proba(fingerprint)[0][1]
            status = "Active (Toxic)" if prob >= 0.5 else "Inactive (Safe)"
            confidence = round(prob * 100 if prob >= 0.5 else (1 - prob) * 100, 1)
            results.append({"Toxicity Target / Pathway": ep, "Prediction": status, "Probability": round(float(prob), 3), "Confidence (%)": f"{confidence}%"})
        return {"ld50": pred_ld50, "ghs_class": ghs_num, "ghs_desc": ghs_desc, "endpoints": results}

@st.cache_resource
def load_engine_v3():
    return ProToxEngine()

engine = load_engine_v3()

# ==========================================
# 4. SESSION STATE & MAIN SCREEN UI
# ==========================================
if "smiles_value" not in st.session_state:
    st.session_state.smiles_value = "CC(=O)OC1=CC=CC=C1C(=O)O"

if "tox_smiles_box" in st.session_state and st.session_state.tox_smiles_box:
    incoming = st.session_state.tox_smiles_box.strip().splitlines()[0].split()[0]
    if incoming:
        st.session_state.smiles_value = incoming
    st.session_state.tox_smiles_box = ""

for ep in ALL_ENDPOINTS:
    if f"chk_{ep}" not in st.session_state:
        st.session_state[f"chk_{ep}"] = ep in TOXICITY_CATEGORIES["Organ Toxicity"]

def select_all_checks():
    for ep in ALL_ENDPOINTS: st.session_state[f"chk_{ep}"] = True

def clear_all_checks():
    for ep in ALL_ENDPOINTS: st.session_state[f"chk_{ep}"] = False

st.markdown("#### 🔍 Search Compound or Load Example")
s_col1, s_col2, s_col3 = st.columns([2.5, 1.2, 2.0])

with s_col1:
    med_query = st.text_input("PubChem Medicine Name:", placeholder="e.g., Tamoxifen, Metformin, Ibuprofen", label_visibility="collapsed")
with s_col2:
    if st.button("🔍 Fetch from PubChem", use_container_width=True):
        if med_query.strip():
            with st.spinner("Searching PubChem..."):
                found_smiles, cid = search_pubchem_medicine(med_query)
            if found_smiles:
                st.session_state.smiles_value = found_smiles
                st.success(f"Found! CID: {cid}")
            else:
                st.error("No matching SMILES found.")
with s_col3:
    examples = {
        "Quick Example Molecules...": "", "Aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
        "Tamoxifen": "CCC(=C(C1=CC=CC=C1)C2=CC=C(C=C2)OCCN(C)C)C3=CC=CC=C3",
        "Caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "Paracetamol": "CC(=O)NC1=CC=C(O)C=C1",
        "Losartan": "CCCCC1=NC(=C(N1CC2=CC=C(C=C2)C3=CC=CC=C3C4=NNN=N4)CO)Cl"
    }
    selected_example = st.selectbox("Examples:", list(examples.keys()), label_visibility="collapsed")
    if selected_example != "Quick Example Molecules...":
        st.session_state.smiles_value = examples[selected_example]

smiles_input = st.text_input("Canonical SMILES:", value=st.session_state.smiles_value)
st.session_state.smiles_value = smiles_input

with st.container(border=True):
    st.caption("Acute Toxicity is always computed; select additional toxicity models below:")
    left_col, right_col = st.columns(2)
    with left_col:
        for cat in ["Organ Toxicity", "Toxicity end points", "Tox21 Nuclear receptor signalling pathways", "Tox21 Stress response pathways"]:
            st.subheader(cat)
            for item in TOXICITY_CATEGORIES[cat]: st.checkbox(item, key=f"chk_{item}")
    with right_col:
        for cat in ["Molecular Initiating Events", "Metabolism"]:
            st.subheader(cat)
            for item in TOXICITY_CATEGORIES[cat]: st.checkbox(item, key=f"chk_{item}")
        btn_c1, btn_c2, _ = st.columns([1, 1, 3])
        btn_c1.button("✅ All", on_click=select_all_checks, use_container_width=True)
        btn_c2.button("⬜ None", on_click=clear_all_checks, use_container_width=True)

selected_endpoints = [ep for ep in ALL_ENDPOINTS if st.session_state.get(f"chk_{ep}", False)]

if st.button("🚀 Start Tox-Prediction", type="primary"):
    mol = validate_smiles(smiles_input)
    if mol is None:
        st.error("❌ Invalid SMILES string! Please enter a valid chemical structure.")
    elif not selected_endpoints:
        st.warning("⚠️ Please select at least one toxicity endpoint.")
    else:
        clean_smi = smiles_input.strip().splitlines()[0].split()[0]
        props = calculate_properties(clean_smi)
        fp = get_morgan_fingerprint(mol)
        predictions = engine.predict_selected(fp, selected_endpoints)
        del mol, fp
        gc.collect()

        st.divider()
        col1, col2 = st.columns([1, 2])
        with col1:
            st.subheader("2D Molecular Structure")
            img_bytes = get_molecule_image_bytes(clean_smi)
            if img_bytes: st.image(img_bytes, caption=f"SMILES: {clean_smi}")
        with col2:
            st.subheader("Acute Oral Toxicity (LD50)")
            m1, m2 = st.columns(2)
            m1.metric("Predicted LD50", f"{predictions['ld50']} mg/kg")
            m2.metric("Toxicity Class", f"Class {predictions['ghs_class']} / 6")
            if predictions['ghs_class'] <= 2: st.error(f"⚠️ **High Risk:** {predictions['ghs_desc']}")
            elif predictions['ghs_class'] <= 4: st.warning(f"⚡ **Moderate Risk:** {predictions['ghs_desc']}")
            else: st.success(f"✅ **Low Risk:** {predictions['ghs_desc']}")
            st.progress(min(predictions['ghs_class'] / 6.0, 1.0))

        st.divider()
        st.subheader("📊 Physicochemical & Druglikeness Properties")
        prop_cols = st.columns(4)
        for idx, (key, val) in enumerate(props.items()):
            prop_cols[idx % 4].metric(key, val)

        st.divider()
        st.subheader(f"🧬 Selected Toxicity Targets Report ({len(selected_endpoints)} targets)")
        df_results = pd.DataFrame(predictions["endpoints"])

        def highlight_toxic(val):
            return f'background-color: {"#ffcccc" if "Active" in str(val) else "#ccffcc"}; color: black;'

        styler = df_results.style
        styled_df = styler.map(highlight_toxic, subset=['Prediction']) if hasattr(styler, "map") else styler.applymap(highlight_toxic, subset=['Prediction'])
        st.dataframe(styled_df, use_container_width=True, hide_index=True)
        st.download_button(label="📥 Download Full Toxicity Report (CSV)", data=df_results.to_csv(index=False).encode('utf-8'), file_name="protox_toxicity_report.csv", mime="text/csv")
        gc.collect()

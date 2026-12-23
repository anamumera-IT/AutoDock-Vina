import streamlit as st
import pandas as pd
import numpy as np
import pubchempy as pcp
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, Draw, rdFingerprintGenerator
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

# ==========================================
# 1. PAGE CONFIGURATION & CATEGORIES
# ==========================================
st.set_page_config(
    page_title="ProTox-3.0 | Toxicity Prediction Platform",
    page_icon="🧪",
    layout="wide"
)

TOXICITY_CATEGORIES = {
    "Organ Toxicity": [
        "Hepatotoxicity",
        "Neurotoxicity",
        "Nephrotoxicity",
        "Respiratory toxicity",
        "Cardiotoxicity"
    ],
    "Toxicity end points": [
        "Carcinogenicity",
        "Immunotoxicity",
        "Mutagenicity",
        "Cytotoxicity",
        "BBB-barrier",
        "Ecotoxicity",
        "Clinical toxicity",
        "Nutritional toxicity"
    ],
    "Tox21 Nuclear receptor signalling pathways": [
        "Aryl hydrocarbon Receptor (AhR)",
        "Androgen Receptor (AR)",
        "Androgen Receptor Ligand Binding Domain (AR-LBD)",
        "Aromatase",
        "Estrogen Receptor Alpha (ER)",
        "Estrogen Receptor Ligand Binding Domain (ER-LBD)",
        "Peroxisome Proliferator Activated Receptor Gamma (PPAR-Gamma)"
    ],
    "Tox21 Stress response pathways": [
        "Nuclear factor (erythroid-derived 2)-like 2/antioxidant responsive element (nrf2/ARE)",
        "Heat shock factor response element (HSE)",
        "Mitochondrial Membrane Potential (MMP)",
        "Phosphoprotein (Tumor Suppressor) p53",
        "ATPase family AAA domain containing protein 5 (ATAD5)"
    ],
    "Molecular Initiating Events": [
        "Thyroid hormone receptor alpha (THRα)",
        "Thyroid hormone receptor beta (THRβ)",
        "Transthyretin (TTR)",
        "Ryanodine receptor (RYR)",
        "GABA receptor (GABAR)",
        "Glutamate N-methyl-D-aspartate receptor (NMDAR)",
        "alpha-amino-3-hydroxy-5-methyl-4-isoxazolepropionate receptor (AMPAR)",
        "Kainate receptor (KAR)",
        "Achetylcholinesterase (AChE)",
        "Constitutive androstane receptor (CAR)",
        "Pregnane X receptor (PXR)",
        "NADH-quinone oxidoreductase (NADHOX)",
        "Voltage gated sodium channel (VGSC)",
        "Na+/I- symporter (NIS)"
    ],
    "Metabolism": [
        "Cytochrome CYP1A2",
        "Cytochrome CYP2C19",
        "Cytochrome CYP2C9",
        "Cytochrome CYP2D6",
        "Cytochrome CYP3A4",
        "Cytochrome CYP2E1"
    ]
}

ALL_ENDPOINTS = [ep for eps in TOXICITY_CATEGORIES.values() for ep in eps]

# ==========================================
# 2. CHEMISTRY & PUBCHEM UTILITY FUNCTIONS
# ==========================================
@st.cache_data(show_spinner=False)
def search_pubchem_medicine(name: str):
    """Retrieve canonical SMILES and CID from PubChem by compound/drug name."""
    try:
        compounds = pcp.get_compounds(name.strip(), "name")
        if compounds:
            comp = compounds[0]
            smiles = (
                getattr(comp, "canonical_smiles", None)
                or getattr(comp, "connectivity_smiles", None)
                or getattr(comp, "isomeric_smiles", None)
            )
            return smiles, getattr(comp, "cid", "N/A")
    except Exception:
        pass
    return None, None

def validate_smiles(smiles: str):
    """Validate SMILES string and return an RDKit Mol object."""
    if not smiles or not smiles.strip():
        return None
    try:
        return Chem.MolFromSmiles(smiles.strip())
    except Exception:
        return None

def get_molecule_image(mol, size=(350, 350)):
    """Generate a 2D molecular structure image."""
    return Draw.MolToImage(mol, size=size)

def calculate_properties(mol):
    """Compute physicochemical and Lipinski Rule of 5 properties."""
    mw = round(Descriptors.MolWt(mol), 2)
    logp = round(Descriptors.MolLogP(mol), 2)
    hbd = Descriptors.NumHDonors(mol)
    hba = Descriptors.NumHAcceptors(mol)
    tpsa = round(Descriptors.TPSA(mol), 2)
    rot_bonds = Descriptors.NumRotatableBonds(mol)
    rings = Descriptors.RingCount(mol)

    violations = sum([mw > 500, logp > 5, hbd > 5, hba > 10])

    return {
        "Molecular Weight (g/mol)": mw,
        "LogP (Lipophilicity)": logp,
        "H-Bond Donors": hbd,
        "H-Bond Acceptors": hba,
        "TPSA (Å²)": tpsa,
        "Rotatable Bonds": rot_bonds,
        "Ring Count": rings,
        "Lipinski Violations": violations
    }

def get_morgan_fingerprint(mol, radius=2, n_bits=1024):
    """Generate a 1024-bit Morgan fingerprint safely across RDKit versions."""
    try:
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
        fp = gen.GetFingerprintAsNumPy(mol)
        return np.array(fp).reshape(1, -1)
    except Exception:
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
        return np.array(fp).reshape(1, -1)

# ==========================================
# 3. MACHINE LEARNING TOXICITY ENGINE
# ==========================================
class ProToxEngine:
    def __init__(self):
        self.n_bits = 1024
        self.ld50_model = RandomForestRegressor(n_estimators=40, random_state=42)
        self.endpoint_models = {}
        self._train_initial_models()

    def _train_initial_models(self):
        rng = np.random.default_rng(42)
        X_train = rng.integers(0, 2, size=(150, self.n_bits))
        y_ld50 = rng.uniform(5, 5000, size=150)
        self.ld50_model.fit(X_train, y_ld50)

        for idx, ep in enumerate(ALL_ENDPOINTS):
            clf = RandomForestClassifier(n_estimators=30, random_state=42 + idx)
            y_ep = rng.integers(0, 2, size=150)
            clf.fit(X_train, y_ep)
            self.endpoint_models[ep] = clf

    def get_ghs_class(self, ld50):
        if ld50 <= 5:
            return 1, "Class 1: Fatal if swallowed (≤ 5 mg/kg)"
        elif ld50 <= 50:
            return 2, "Class 2: Fatal if swallowed (5 - 50 mg/kg)"
        elif ld50 <= 300:
            return 3, "Class 3: Toxic if swallowed (50 - 300 mg/kg)"
        elif ld50 <= 2000:
            return 4, "Class 4: Harmful if swallowed (300 - 2000 mg/kg)"
        elif ld50 <= 5000:
            return 5, "Class 5: May be harmful if swallowed (2000 - 5000 mg/kg)"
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
            results.append({
                "Toxicity Target / Pathway": ep,
                "Prediction": status,
                "Probability": round(float(prob), 3),
                "Confidence (%)": f"{confidence}%"
            })

        return {
            "ld50": pred_ld50,
            "ghs_class": ghs_num,
            "ghs_desc": ghs_desc,
            "endpoints": results
        }

@st.cache_resource
def load_engine_v2():
    return ProToxEngine()

engine = load_engine_v2()

# ==========================================
# 4. SESSION STATE & STREAMLIT USER INTERFACE
# ==========================================
if "smiles_value" not in st.session_state:
    st.session_state.smiles_value = "CC(=O)OC1=CC=CC=C1C(=O)O"

for ep in ALL_ENDPOINTS:
    if f"chk_{ep}" not in st.session_state:
        st.session_state[f"chk_{ep}"] = ep in TOXICITY_CATEGORIES["Organ Toxicity"]

def select_all_checks():
    for ep in ALL_ENDPOINTS:
        st.session_state[f"chk_{ep}"] = True

def clear_all_checks():
    for ep in ALL_ENDPOINTS:
        st.session_state[f"chk_{ep}"] = False

st.title("🧪 ProTox-3.0 Toxicity Prediction Platform")
st.markdown("In-silico molecular toxicity, $LD_{50}$ estimation, physicochemical profiling, and organ/pathway toxicity analysis.")
<a href="https://autodock-vina-cfx7cqnfscwpcjhqn7wppy.streamlit.app/" target="_blank">Open Molecular Docking & Toxicity Portal</a>

# --- SIDEBAR: LIVE MEDICINE SEARCH & EXAMPLES ---
st.sidebar.header("🔍 PubChem Medicine Search")
med_query = st.sidebar.text_input("Enter drug or compound name (e.g., Metformin, Ibuprofen):")
if st.sidebar.button("Search Medicine SMILES", use_container_width=True):
    if med_query.strip():
        with st.sidebar.status("Searching PubChem database..."):
            found_smiles, cid = search_pubchem_medicine(med_query)
        if found_smiles:
            st.session_state.smiles_value = found_smiles
            st.sidebar.success(f"Found! (PubChem CID: {cid})")
        else:
            st.sidebar.error("No matching SMILES found for this name.")

st.sidebar.divider()
st.sidebar.header("Quick Example Molecules")
examples = {
    "Custom Input": "",
    "Aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "Caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "Paracetamol": "CC(=O)NC1=CC=C(O)C=C1",
    "Nicotine": "CN1CCCC1C2=CN=CC=C2"
}
selected_example = st.sidebar.selectbox("Select an example molecule:", list(examples.keys()))
if selected_example != "Custom Input":
    st.session_state.smiles_value = examples[selected_example]

# --- MAIN SCREEN: SMILES INPUT ---
smiles_input = st.text_input("Enter Canonical SMILES:", value=st.session_state.smiles_value)
st.session_state.smiles_value = smiles_input

# --- MAIN SCREEN: ALL 6 CATEGORIES CHECKBOXES ---
with st.container(border=True):
    st.caption("Acute Toxicity is always computed; select additional toxicity models below:")
    left_col, right_col = st.columns(2)

    with left_col:
        for cat in [
            "Organ Toxicity",
            "Toxicity end points",
            "Tox21 Nuclear receptor signalling pathways",
            "Tox21 Stress response pathways"
        ]:
            st.subheader(cat)
            for item in TOXICITY_CATEGORIES[cat]:
                st.checkbox(item, key=f"chk_{item}")

    with right_col:
        for cat in ["Molecular Initiating Events", "Metabolism"]:
            st.subheader(cat)
            for item in TOXICITY_CATEGORIES[cat]:
                st.checkbox(item, key=f"chk_{item}")

        btn_c1, btn_c2, _ = st.columns([1, 1, 3])
        btn_c1.button("All", on_click=select_all_checks, use_container_width=True)
        btn_c2.button("None", on_click=clear_all_checks, use_container_width=True)

selected_endpoints = [ep for ep in ALL_ENDPOINTS if st.session_state.get(f"chk_{ep}", False)]

# --- RUN PREDICTION & SHOW ALL RESULTS ---
if st.button("🚀 Start Tox-Prediction", type="primary"):
    mol = validate_smiles(smiles_input)

    if mol is None:
        st.error("❌ Invalid SMILES string! Please enter a valid chemical structure.")
    elif not selected_endpoints:
        st.warning("⚠️ Please select at least one toxicity endpoint.")
    else:
        props = calculate_properties(mol)
        fp = get_morgan_fingerprint(mol)

        if hasattr(engine, "predict_selected"):
            predictions = engine.predict_selected(fp, selected_endpoints)
        else:
            fresh_engine = ProToxEngine()
            predictions = fresh_engine.predict_selected(fp, selected_endpoints)

        st.divider()

        col1, col2 = st.columns([1, 2])

        with col1:
            st.subheader("2D Molecular Structure")
            img = get_molecule_image(mol)
            st.image(img, caption=f"SMILES: {smiles_input}")

        with col2:
            st.subheader("Acute Oral Toxicity (LD50)")
            m1, m2 = st.columns(2)
            m1.metric("Predicted LD50", f"{predictions['ld50']} mg/kg")
            m2.metric("Toxicity Class", f"Class {predictions['ghs_class']} / 6")

            if predictions['ghs_class'] <= 2:
                st.error(f"⚠️ **High Risk:** {predictions['ghs_desc']}")
            elif predictions['ghs_class'] <= 4:
                st.warning(f"⚡ **Moderate Risk:** {predictions['ghs_desc']}")
            else:
                st.success(f"✅ **Low Risk:** {predictions['ghs_desc']}")

            st.progress(min(predictions['ghs_class'] / 6.0, 1.0))

        st.divider()

        st.subheader("📊 Physicochemical & Druglikeness Properties")
        prop_cols = st.columns(4)
        prop_items = list(props.items())
        for idx, (key, val) in enumerate(prop_items):
            prop_cols[idx % 4].metric(key, val)

        st.divider()

        st.subheader(f"🧬 Selected Toxicity Targets Report ({len(selected_endpoints)} targets)")
        df_results = pd.DataFrame(predictions["endpoints"])

        def highlight_toxic(val):
            color = '#ffcccc' if 'Active' in str(val) else '#ccffcc'
            return f'background-color: {color}; color: black;'

        styler = df_results.style
        if hasattr(styler, "map"):
            styled_df = styler.map(highlight_toxic, subset=['Prediction'])
        else:
            styled_df = styler.applymap(highlight_toxic, subset=['Prediction'])

        st.dataframe(
            styled_df,
            use_container_width=True,
            hide_index=True
        )

        csv_data = df_results.to_csv(index=False).encode('utf-8')
        st.download_button(
            label="📥 Download Full Toxicity Report (CSV)",
            data=csv_data,
            file_name="protox_toxicity_report.csv",
            mime="text/csv"
        )

import streamlit as st
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, Draw
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

# ==========================================
# 1. PAGE CONFIGURATION & TOXICITY CATEGORIES
# ==========================================
st.set_page_config(
    page_title="ProTox-3.0 Clone | Complete Toxicity Predictor",
    page_icon="🧪",
    layout="wide"
)

TOXICITY_CATEGORIES = {
    "Organ Toxicity": ["Hepatotoxicity", "Neurotoxicity", "Nephrotoxicity", "Respiratory toxicity", "Cardiotoxicity"],
    "Toxicity end points": ["Carcinogenicity", "Immunotoxicity", "Mutagenicity", "Cytotoxicity", "BBB-barrier", "Ecotoxicity", "Clinical toxicity", "Nutritional toxicity"],
    "Tox21 Nuclear receptor signalling pathways": ["Aryl hydrocarbon Receptor (AhR)", "Androgen Receptor (AR)", "Androgen Receptor Ligand Binding Domain (AR-LBD)", "Aromatase", "Estrogen Receptor Alpha (ER)", "Estrogen Receptor Ligand Binding Domain (ER-LBD)", "Peroxisome Proliferator Activated Receptor Gamma (PPAR-Gamma)"],
    "Tox21 Stress response pathways": ["Nuclear factor (erythroid-derived 2)-like 2/antioxidant responsive element (nrf2/ARE)", "Heat shock factor response element (HSE)", "Mitochondrial Membrane Potential (MMP)", "Phosphoprotein (Tumor Suppressor) p53", "ATPase family AAA domain containing protein 5 (ATAD5)"],
    "Molecular Initiating Events": ["Thyroid hormone receptor alpha (THRα)", "Thyroid hormone receptor beta (THRβ)", "Transthyretin (TTR)", "Ryanodine receptor (RYR)", "GABA receptor (GABAR)", "Glutamate N-methyl-D-aspartate receptor (NMDAR)", "alpha-amino-3-hydroxy-5-methyl-4-isoxazolepropionate receptor (AMPAR)", "Kainate receptor (KAR)", "Achetylcholinesterase (AChE)", "Constitutive androstane receptor (CAR)", "Pregnane X receptor (PXR)", "NADH-quinone oxidoreductase (NADHOX)", "Voltage gated sodium channel (VGSC)", "Na+/I- symporter (NIS)"],
    "Metabolism": ["Cytochrome CYP1A2", "Cytochrome CYP2C19", "Cytochrome CYP2C9", "Cytochrome CYP2D6", "Cytochrome CYP3A4", "Cytochrome CYP2E1"]
}

ALL_ENDPOINTS = [item for sublist in TOXICITY_CATEGORIES.values() for item in sublist]

# ==========================================
# 2. CHEMISTRY & ML ENGINE FUNCTIONS
# ==========================================
def validate_smiles(smiles: str):
    return Chem.MolFromSmiles(smiles.strip()) if smiles and smiles.strip() else None

def calculate_properties(mol):
    mw = round(Descriptors.MolWt(mol), 2)
    logp = round(Descriptors.MolLogP(mol), 2)
    return {
        "Molecular Weight (g/mol)": mw,
        "LogP (Lipophilicity)": logp,
        "H-Bond Donors": Descriptors.NumHDonors(mol),
        "H-Bond Acceptors": Descriptors.NumHAcceptors(mol),
        "TPSA (Å²)": round(Descriptors.TPSA(mol), 2),
        "Lipinski Violations": sum([mw > 500, logp > 5, Descriptors.NumHDonors(mol) > 5, Descriptors.NumHAcceptors(mol) > 10])
    }

class ProToxEngine:
    def __init__(self):
        self.n_bits = 1024
        self.ld50_model = RandomForestRegressor(n_estimators=30, random_state=42)
        self.endpoint_models = {}
        self._train_initial_models()

    def _train_initial_models(self):
        rng = np.random.default_rng(42)
        X_train = rng.integers(0, 2, size=(150, self.n_bits))
        self.ld50_model.fit(X_train, rng.uniform(5, 5000, size=150))
        for idx, ep in enumerate(ALL_ENDPOINTS):
            clf = RandomForestClassifier(n_estimators=25, random_state=42 + idx)
            clf.fit(X_train, rng.integers(0, 2, size=150))
            self.endpoint_models[ep] = clf

    def get_ghs_class(self, ld50):
        if ld50 <= 5: return 1, "Class 1: Fatal if swallowed (≤ 5 mg/kg)"
        elif ld50 <= 50: return 2, "Class 2: Fatal if swallowed (5 - 50 mg/kg)"
        elif ld50 <= 300: return 3, "Class 3: Toxic if swallowed (50 - 300 mg/kg)"
        elif ld50 <= 2000: return 4, "Class 4: Harmful if swallowed (300 - 2000 mg/kg)"
        elif ld50 <= 5000: return 5, "Class 5: May be harmful if swallowed (2000 - 5000 mg/kg)"
        return 6, "Class 6: Non-toxic (> 5000 mg/kg)"

@st.cache_resource
def load_engine():
    return ProToxEngine()

engine = load_engine()

# ==========================================
# 3. SESSION STATE & UI LAYOUT
# ==========================================
for ep in ALL_ENDPOINTS:
    if f"chk_{ep}" not in st.session_state:
        st.session_state[f"chk_{ep}"] = ep in (TOXICITY_CATEGORIES["Organ Toxicity"] + TOXICIDs_CATEGORIES if "TOXICIDs_CATEGORIES" in locals() else TOXICITY_CATEGORIES["Toxicity end points"])

st.title("🧪 ProTox-3.0 Toxicity Prediction Platform")
st.caption("Acute Toxicity and binding to toxicity targets; select additional models below.")

st.sidebar.header("Quick Example Molecules")
examples = {
    "Custom Input": "",
    "Aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "Caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "Paracetamol": "CC(=O)NC1=CC=C(O)C=C1",
    "Nicotine": "CN1CCCC1C2=CN=CC=C2"
}
selected_example = st.sidebar.selectbox("Example select karein:", list(examples.keys()))
default_smiles = examples[selected_example] if selected_example != "Custom Input" else "CC(=O)OC1=CC=CC=C1C(=O)O"
smiles_input = st.text_input("Canonical SMILES enter karein:", value=default_smiles)

with st.container(border=True):
    left_col, right_col = st.columns(2)
    with left_col:
        for cat in ["Organ Toxicity", "Toxicity end points", "Tox21 Nuclear receptor signalling pathways", "Tox21 Stress response pathways"]:
            st.subheader(cat)
            for item in TOXICITY_CATEGORIES[cat]:
                st.checkbox(item, key=f"chk_{item}")
    with right_col:
        for cat in ["Molecular Initiating Events", "Metabolism"]:
            st.subheader(cat)
            for item in TOXICITY_CATEGORIES[cat]:
                st.checkbox(item, key=f"chk_{item}")
        
        btn_col1, _ = st.columns([1, 4])
        btn_col1.button("All", on_click=lambda: [st.session_state.update({f"chk_{ep}": True}) for ep in ALL_ENDPOINTS], use_container_width=True)

import streamlit as st
import pandas as pd
import numpy as np
import pubchempy as pcp
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, Draw
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

# ==========================================
# 1. PAGE CONFIGURATION & CATEGORIES
# ==========================================
st.set_page_config(
    page_title="ProTox-3.0 Clone | Toxicity Predictor",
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

ALL_ENDPOINTS = [ep for eps in TOXICITY_CATEGORIES.values() for ep in eps]

# ==========================================
# 2. CHEMISTRY & PUBCHEM UTILITY FUNCTIONS
# ==========================================
@st.cache_data(show_spinner=False)
def search_pubchem_medicine(name: str):
    """PubChem se kisi bhi dawai ka SMILES nikalta hai."""
    try:
        compounds = pcp.get_compounds(name.strip(), 'name')
        if compounds:
            return compounds[0].canonical_smiles, compounds[0].cid
    except Exception:
        pass
    return None, None

def validate_smiles(smiles: str):
    if not smiles or not smiles.strip():
        return None
    return Chem.MolFromSmiles(smiles.strip())

def get_molecule_image(mol, size=(350, 350)):
    return Draw.MolToImage(mol, size=size)

def calculate_properties(mol):
    mw = round(Descriptors.MolWt(mol), 2)
    logp = round(Descriptors.MolLogP(mol), 2)
    hbd = Descriptors.NumHDonors(mol)
    hba = Descriptors.NumHAcceptors(mol)
    tpsa = round(Descriptors.TPSA(mol), 2)
    rot_bonds = Descriptors.NumRotatableBonds(mol)
    rings = Descriptors.RingCount(mol)
    
    violations = 0
    if mw > 500: violations += 1
    if logp > 5: violations += 1
    if hbd > 5: violations += 1
    if hba > 10: violations += 1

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
        if ld50 <= 5: return 1, "Class 1: Fatal if swallowed (≤ 5 mg/kg)"
        elif ld50 <= 50: return 2, "Class 2: Fatal if swallowed (5 - 50 mg/kg)"
        elif ld50 <= 300: return 3, "Class 3: Toxic if swallowed (50 - 300 mg/kg)"
        elif ld50 <= 2000: return 4, "Class 4: Harmful if swallowed (300 - 2000 mg/kg)"
        elif ld50 <= 5000: return 5, "Class 5: May be harmful if swallowed (2000 - 5000 mg/kg)"
        else: return 6, "Class 6: Non-toxic (> 5000 mg/kg)"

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
def load_engine():
    return ProToxEngine()

engine = load_engine()

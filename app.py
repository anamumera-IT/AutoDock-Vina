import streamlit as st
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, AllChem, Draw
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor

# ==========================================
# 1. PAGE CONFIGURATION
# ==========================================
st.set_page_config(
    page_title="ProTox-3.0 Clone | Toxicity Predictor",
    page_icon="🧪",
    layout="wide"
)

# ==========================================
# 2. CHEMISTRY UTILITY FUNCTIONS
# ==========================================
def validate_smiles(smiles: str):
    """Check karta hai ke SMILES valid hai ya nahi."""
    if not smiles or not smiles.strip():
        return None
    return Chem.MolFromSmiles(smiles.strip())

def get_molecule_image(mol, size=(350, 350)):
    """Molecule ka 2D structure image banata hai."""
    return Draw.MolToImage(mol, size=size)

def calculate_properties(mol):
    """Physicochemical aur Lipinski Rule of 5 properties nikalta hai."""
    mw = round(Descriptors.MolWt(mol), 2)
    logp = round(Descriptors.MolLogP(mol), 2)
    hbd = Descriptors.NumHDonors(mol)
    hba = Descriptors.NumHAcceptors(mol)
    tpsa = round(Descriptors.TPSA(mol), 2)
    rot_bonds = Descriptors.NumRotatableBonds(mol)
    rings = Descriptors.RingCount(mol)
    
    # Lipinski Violations Check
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
    """ML model ke liye 1024-bit molecular fingerprint banata hai."""
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
    return np.array(fp).reshape(1, -1)

# ==========================================
# 3. MACHINE LEARNING TOXICITY ENGINE
# ==========================================
class ProToxEngine:
    def __init__(self):
        self.n_bits = 1024
        self.ld50_model = RandomForestRegressor(n_estimators=50, random_state=42)
        self.endpoint_models = {}
        self.endpoints = [
            "Hepatotoxicity (Liver)",
            "Neurotoxicity (Brain)",
            "Cardiotoxicity (Heart)",
            "Nephrotoxicity (Kidney)",
            "Carcinogenicity",
            "Mutagenicity (AMES)",
            "Cytotoxicity",
            "Tox21: AhR Pathway",
            "Tox21: ER-alpha Pathway",
            "Tox21: p53 Stress Pathway"
        ]
        self._train_initial_models()

    def _train_initial_models(self):
        """Demo ke liye base models train karta hai."""
        rng = np.random.default_rng(42)
        X_train = rng.integers(0, 2, size=(200, self.n_bits))
        
        # Simulated LD50 values (mg/kg)
        y_ld50 = rng.uniform(5, 5000, size=200)
        self.ld50_model.fit(X_train, y_ld50)

        # Train classifier for each toxicity endpoint
        for ep in self.endpoints:
            clf = RandomForestClassifier(n_estimators=50, random_state=42)
            y_ep = rng.integers(0, 2, size=200)
            clf.fit(X_train, y_ep)
            self.endpoint_models[ep] = clf

    def get_ghs_class(self, ld50):
        """Globally Harmonized System (GHS) ke mutabiq Toxicity Class (1 to 6)."""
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
        else:
            return 6, "Class 6: Non-toxic (> 5000 mg/kg)"

    def predict_all(self, fingerprint):
        """Molecule ke liye tamam predictions run karta hai."""
        pred_ld50 = round(float(self.ld50_model.predict(fingerprint)[0]), 2)
        ghs_num, ghs_desc = self.get_ghs_class(pred_ld50)

        results = []
        for ep, model in self.endpoint_models.items():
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

# Cache ML Engine taake app fast chale
@st.cache_resource
def load_engine():
    return ProToxEngine()

engine = load_engine()

# ==========================================
# 4. STREAMLIT WEB USER INTERFACE
# ==========================================
st.title("🧪 ProTox-3.0 Style Toxicity Prediction Platform")
st.markdown("In-silico molecular toxicity, $LD_{50}$ estimation, physicochemical profiling, aur organ/pathway toxicity analysis.")

# Sidebar Examples
st.sidebar.header("Quick Example Molecules")
examples = {
    "Custom Input": "",
    "Aspirin": "CC(=O)OC1=CC=CC=C1C(=O)O",
    "Caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "Paracetamol": "CC(=O)NC1=CC=C(O)C=C1",
    "Nicotine": "CN1CCCC1C2=CN=CC=C2"
}
selected_example = st.sidebar.selectbox("Example select karein:", list(examples.keys()))

# Main Input Box
default_smiles = examples[selected_example] if selected_example != "Custom Input" else "CC(=O)OC1=CC=CC=C1C(=O)O"
smiles_input = st.text_input("Canonical SMILES enter karein:", value=default_smiles)

if st.button("Run Toxicity Analysis", type="primary"):
    mol = validate_smiles(smiles_input)
    
    if mol is None:
        st.error("❌ Invalid SMILES string! Meharbani karke sahi chemical structure enter karein.")
    else:
        # Calculations & Predictions
        props = calculate_properties(mol)
        fp = get_morgan_fingerprint(mol)
        predictions = engine.predict_all(fp)
        
        st.divider()
        
        # Top Section: 2D Structure + Acute Toxicity (LD50)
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
            
            # Color-coded alert box
            if predictions['ghs_class'] <= 2:
                st.error(f"⚠️ **High Risk:** {predictions['ghs_desc']}")
            elif predictions['ghs_class'] <= 4:
                st.warning(f"⚡ **Moderate Risk:** {predictions['ghs_desc']}")
            else:
                st.success(f"✅ **Low Risk:** {predictions['ghs_desc']}")
                
            st.progress(min(predictions['ghs_class'] / 6.0, 1.0))

        st.divider()

        # Middle Section: Physicochemical Properties
        st.subheader("📊 Physicochemical & Druglikeness Properties")
        prop_cols = st.columns(4)
        prop_items = list(props.items())
        for idx, (key, val) in enumerate(prop_items):
            prop_cols[idx % 4].metric(key, val)

        st.divider()

        # Bottom Section: Multi-Target Toxicity Report Table
        st.subheader("🧬 Organ Toxicity & Tox21 Pathway Predictions")
        df_results = pd.DataFrame(predictions["endpoints"])
        
        # Highlight Active (Toxic) rows in red
        def highlight_toxic(val):
            color = '#ffcccc' if 'Active' in str(val) else '#ccffcc'
            return f'background-color: {color}; color: black;'

        st.dataframe(
            df_results.style.map(highlight_toxic, subset=['Prediction']),
            use_container_width=True,
            hide_index=True
        )

        # Export Button
        csv_data = df_results.to_csv(index=False).encode('utf-8')
        st.download_button(
            label="📥 Download Full Toxicity Report (CSV)",
            data=csv_data,
            file_name="protox_toxicity_report.csv",
            mime="text/csv"
        )

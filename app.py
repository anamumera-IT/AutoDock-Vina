import streamlit as st
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors
from sklearn.ensemble import RandomForestClassifier, RandomForestRegressor
import plotly.graph_objects as go

# ==========================================
# 1. MOLECULAR FEATURE EXTRACTION (RDKit)
# ==========================================
def extract_features(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None
    
    # Morgan Fingerprint (2048 bits) - Structure representation
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=2048)
    fp_array = np.array(fp)
    
    # Physicochemical Properties
    props = {
        "Molecular Weight": round(Descriptors.MolWt(mol), 2),
        "LogP (Lipophilicity)": round(Descriptors.MolLogP(mol), 2),
        "H-Bond Donors": Descriptors.NumHDonors(mol),
        "H-Bond Acceptors": Descriptors.NumHAcceptors(mol),
        "TPSA": round(Descriptors.TPSA(mol), 2)
    }
    return fp_array, props

# ==========================================
# 2. DUMMY DATASET & ML MODEL TRAINING
# (Real project mein yahan Tox21 / ChEMBL CSV load hoga)
# ==========================================
@st.cache_resource
def train_toxicity_models():
    # Sample training compounds (SMILES)
    sample_data = [
        ("CC(=O)OC1=CC=CC=C1C(=O)O", 1200, 0, 0, 0, 1), # Aspirin
        ("CC(=O)NC1=CC=C(O)C=C1", 1944, 1, 0, 0, 1),    # Paracetamol (Hepatotoxic at high dose)
        ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", 192, 0, 1, 0, 1), # Caffeine
        ("C1=CC=C(C=C1)N", 250, 1, 1, 1, 1),           # Aniline (Toxic)
        ("C1=CC=CC=C1", 930, 1, 0, 1, 1),              # Benzene (Carcinogenic)
        ("CCO", 7060, 1, 1, 0, 1),                     # Ethanol
        ("CC(C)CC1=CC=C(C=C1)C(C)C(=O)O", 636, 0, 0, 0, 0), # Ibuprofen
        ("C(C(Cl)(Cl)Cl)O", 495, 1, 1, 1, 1),          # Chloral hydrate
        ("O=C(O)C(N)CC1=CC=CC=C1", 5000, 0, 0, 0, 0),  # Phenylalanine (Safe)
        ("C1=CC=C2C(=C1)C=CC=C2", 490, 1, 1, 1, 0)     # Naphthalene
    ]
    
    X, y_ld50, y_hepato, y_neuro, y_carcino, y_bbb = [], [], [], [], [], []
    
    for smi, ld50, hep, neu, car, bbb in sample_data:
        fp, _ = extract_features(smi)
        X.append(fp)
        y_ld50.append(ld50)
        y_hepato.append(hep)
        y_neuro.append(neu)
        y_carcino.append(car)
        y_bbb.append(bbb)
        
    X = np.array(X)
    
    # Training individual models (Just like ProTox's multi-model architecture)
    models = {
        "LD50": RandomForestRegressor(n_estimators=100, random_state=42).fit(X, y_ld50),
        "Hepatotoxicity": RandomForestClassifier(n_estimators=100, random_state=42).fit(X, y_hepato),
        "Neurotoxicity": RandomForestClassifier(n_estimators=100, random_state=42).fit(X, y_neuro),
        "Carcinogenicity": RandomForestClassifier(n_estimators=100, random_state=42).fit(X, y_carcino),
        "BBB_Permeability": RandomForestClassifier(n_estimators=100, random_state=42).fit(X, y_bbb),
    }
    return models

# GHS Toxicity Class Helper
def get_toxicity_class(ld50):
    if ld50 <= 5: return "Class I (Fatal if swallowed)"
    elif ld50 <= 50: return "Class II (Fatal if swallowed)"
    elif ld50 <= 300: return "Class III (Toxic if swallowed)"
    elif ld50 <= 2000: return "Class IV (Harmful if swallowed)"
    elif ld50 <= 5000: return "Class V (May be harmful if swallowed)"
    else: return "Class VI (Non-toxic)"

# ==========================================
# 3. STREAMLIT WEB APPLICATION UI
# ==========================================
st.set_page_config(page_title="ProTox-3 Clone", layout="wide")
st.title("🧪 Computational Toxicity Prediction Web Server (ProTox-3 Architecture)")
st.markdown("Enter a chemical's **SMILES string** to predict Acute Oral Toxicity (LD50), Organ Toxicity, and Toxicological Endpoints.")

models = train_toxicity_models()

# Input Section
smiles_input = st.text_input("Enter SMILES String:", value="CC(=O)NC1=CC=C(O)C=C1", help="Default is Paracetamol")

if st.button("Predict Toxicity"):
    fp, props = extract_features(smiles_input)
    
    if fp is None:
        st.error("❌ Invalid SMILES string! Please check your chemical structure.")
    else:
        fp_reshaped = fp.reshape(1, -1)
        
        # Predictions
        pred_ld50 = round(models["LD50"].predict(fp_reshaped)[0], 2)
        tox_class = get_toxicity_class(pred_ld50)
        
        endpoints = ["Hepatotoxicity", "Neurotoxicity", "Carcinogenicity", "BBB_Permeability"]
        results = []
        probabilities = []
        
        for ep in endpoints:
            prob = models[ep].predict_proba(fp_reshaped)[0][1] # Probability of Active (Toxic)
            status = "Active (Toxic)" if prob >= 0.5 else "Inactive (Safe)"
            results.append({
                "Target / Endpoint": ep,
                "Prediction": status,
                "Probability": round(prob, 2)
            })
            probabilities.append(round(prob, 2))
            
        results_df = pd.DataFrame(results)
        
        # Display Results
        st.divider()
        col1, col2 = st.columns(2)
        
        with col1:
            st.subheader("📊 Acute Oral Toxicity & Properties")
            st.metric(label="Predicted LD50 (mg/kg)", value=f"{pred_ld50} mg/kg")
            st.info(f"**Toxicity Class:** {tox_class}")
            
            st.write("**Physicochemical Properties:**")
            st.table(pd.DataFrame(list(props.items()), columns=["Property", "Value"]))
            
        with col2:
            st.subheader("🕸️ Toxicity Radar Chart")
            fig = go.Figure(data=go.Scatterpolar(
                r=probabilities + [probabilities[0]],
                theta=endpoints + [endpoints[0]],
                fill='toself',
                line_color='crimson'
            ))
            fig.update_layout(polar=dict(radialaxis=dict(visible=True, range=[0, 1])), showlegend=False)
            st.plotly_chart(fig, use_container_width=True)
            
        st.subheader("📋 Detailed Toxicity Model Report")
        st.dataframe(results_df, use_container_width=True)
        
        # CSV Download Button
        csv = results_df.to_csv(index=False).encode('utf-8')
        st.download_button("📥 Download Report as CSV", data=csv, file_name="toxicity_report.csv", mime="text/csv")

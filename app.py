import os
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, Draw, FilterCatalog

# ==========================================
# TOP HEADER, PAGE PADDING & NAVIGATION BAR
# ==========================================
st.markdown("""
    <style>
    /* Default sidebar hide karein */
    [data-testid="stSidebar"] { display: none; }
    [data-testid="collapsedControl"] { display: none; }

    /* Page ki top aur side padding set karein taake upar se kuch na kate */
    .block-container {
        padding-top: 2.5rem !important;
        padding-bottom: 2rem !important;
        padding-left: 2rem !important;
        padding-right: 2rem !important;
        max-width: 100% !important;
    }

    /* Blue Header Banner */
    .top-header {
        background: linear-gradient(90deg, #1e3c72 0%, #2a5298 100%);
        padding: 20px 28px;
        border-radius: 12px;
        color: white;
        margin-top: 10px;
        margin-bottom: 18px;
        box-shadow: 0 4px 10px rgba(0,0,0,0.1);
    }
    .top-header h1 {
        margin: 0 !important;
        padding: 0 !important;
        font-size: 26px !important;
        color: white !important;
        line-height: 1.3 !important;
    }
    .top-header p {
        margin: 6px 0 0 0 !important;
        font-size: 14px !important;
        color: #e0e8f5 !important;
    }

    /* Buttons ka text katne se bachane ke liye */
    div.stButton > button {
        white-space: nowrap !important;
        padding: 0.45rem 0.6rem !important;
        font-size: 14px !important;
    }
    </style>
    <div class="top-header">
        <h1>🧬 Molecular Docking & Drug Discovery Portal</h1>
        <p>Select a module from the top menu to extract SMILES, run AutoDock Vina, or perform SwissADME analysis</p>
    </div>
""", unsafe_allow_html=True)

menu_items = [
    ("🏠 Home", "app.py"),
    ("🔍 Compound Search", "compound_search.py"),
    ("🧬 AutoDock Vina", "autodock_vina.py"),
    ("💊 SwissADME", "swissadme.py"),
    ("📖 User Guide", "user_guide.py"),
]

cols = st.columns(len(menu_items))
for idx, (label, file_path) in enumerate(menu_items):
    with cols[idx]:
        btn_type = "primary" if label == "💊 SwissADME" else "secondary"
        if st.button(label, type=btn_type, use_container_width=True, key=f"nav_adme_{idx}"):
            if label != "💊 SwissADME":
                if os.path.exists(file_path):
                    st.switch_page(file_path)
                else:
                    st.warning(f"⚠️ `{file_path}` abhi tak upload nahi hui.")

st.divider()

# ==========================================
# MODULE 3: SWISSADME (EXACT MODELS & UI)
# ==========================================
st.subheader("💊 SwissADME — Pharmacokinetics, Drug-Likeness & Medicinal Chemistry")
st.caption("Powered by RDKit using official SwissADME / BOILED-Egg physicochemical thresholds.")

EXAMPLE_SMILES = (
    "CC(=O)Oc1ccccc1C(=O)O Aspirin\n"
    "CC(C)Cc1ccc(cc1)C(C)C(=O)O Ibuprofen\n"
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C Caffeine\n"
    "CC1=C(C(=O)N(N1C)c2ccccc2)N(C)CS(=O)(=O)[O-] Metamizole"
)

if "smiles_box" not in st.session_state:
    st.session_state.smiles_box = EXAMPLE_SMILES

# SwissADME-style Action Buttons
b_col1, b_col2, b_col3, b_col4 = st.columns([1.3, 0.8, 0.9, 2])
with b_col1:
    if st.button("📋 Fill with an example"):
        st.session_state.smiles_box = EXAMPLE_SMILES
        st.rerun()
with b_col2:
    if st.button("🧹 Clear"):
        st.session_state.smiles_box = ""
        st.rerun()
with b_col3:
    run_clicked = st.button("🔴 Run!", type="primary")

smiles_input = st.text_area(
    "Enter a list of SMILES here (one per line, optional name after space):",
    key="smiles_box",
    height=160
)

if run_clicked:
    lines = [line.strip() for line in smiles_input.strip().split("\n") if line.strip()]
    if not lines:
        st.warning("Please enter at least one SMILES string or click 'Fill with an example'.")
    else:
        # Initialize PAINS & Brenk Filter Catalogs (same as SwissADME)
        params_pains = FilterCatalog.FilterCatalogParams()
        params_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
        catalog_pains = FilterCatalog.FilterCatalog(params_pains)

        params_brenk = FilterCatalog.FilterCatalogParams()
        params_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
        catalog_brenk = FilterCatalog.FilterCatalog(params_brenk)

        results = []
        valid_mols = []

        for idx, line in enumerate(lines, start=1):
            parts = line.split(maxsplit=1)
            smi = parts[0]
            mol_name = parts[1] if len(parts) > 1 else f"Molecule {idx}"

            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                st.error(f"❌ Invalid SMILES skipped: `{smi}`")
                continue

            # 1. Physicochemical Properties
            formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
            mw = round(Descriptors.MolWt(mol), 2)
            heavy_atoms = mol.GetNumHeavyAtoms()
            rot_bonds = Lipinski.NumRotatableBonds(mol)
            hba = Lipinski.NumHAcceptors(mol)
            hbd = Lipinski.NumHDonors(mol)
            mr = round(Crippen.MolMR(mol), 2)
            tpsa = round(Descriptors.TPSA(mol), 2)

            # 2. Lipophilicity (WLOGP - Wildman & Crippen used in BOILED-Egg)
            wlogp = round(Crippen.MolLogP(mol), 2)

            # 3. Pharmacokinetics (Official BOILED-Egg Ellipse Rules)
            gi_high = (tpsa < 142.0) and (-2.3 <= wlogp <= 6.8)
            bbb_yes = (tpsa < 79.0) and (0.4 <= wlogp <= 6.0)

            gi_absorption = "High" if gi_high else "Low"
            bbb_permeant = "Yes" if bbb_yes else "No"

            # 4. Drug-Likeness Rules (Exact SwissADME Criteria)
            lipinski_v = sum([mw > 500, wlogp > 4.15, hba > 10, hbd > 5])
            lipinski_res = f"Yes ({lipinski_v} violation)" if lipinski_v <= 1 else f"No ({lipinski_v} violations)"

            ghose_ok = (160 <= mw <= 480) and (-0.4 <= wlogp <= 5.6) and (40 <= mr <= 130) and (20 <= mol.GetNumAtoms() <= 70)
            veber_ok = (rot_bonds <= 10) and (tpsa <= 140)
            egan_ok = (wlogp <= 5.88) and (tpsa <= 131.6)
            muegge_ok = (200 <= mw <= 600) and (-2 <= wlogp <= 5) and (tpsa <= 150) and (rot_bonds <= 15) and (hba <= 10) and (hbd <= 5)

            # Abbott Bioavailability Score
            if lipinski_v > 1:
                bio_score = 0.17
            elif tpsa <= 75:
                bio_score = 0.85
            elif tpsa <= 150:
                bio_score = 0.55
            else:
                bio_score = 0.11

            # 5. Medicinal Chemistry (PAINS & Brenk Alerts)
            pains_match = catalog_pains.GetFirstMatch(mol)
            pains_alert = f"1 alert: {pains_match.GetDescription()}" if pains_match else "0 alert"

            brenk_match = catalog_brenk.GetFirstMatch(mol)
            brenk_alert = f"1 alert: {brenk_match.GetDescription()}" if brenk_match else "0 alert"

            valid_mols.append((mol_name, mol, tpsa, wlogp))
            results.append({
                "Molecule": mol_name,
                "Formula": formula,
                "MW (g/mol)": mw,
                "Heavy Atoms": heavy_atoms,
                "Rotatable Bonds": rot_bonds,
                "H-Bond Acceptors": hba,
                "H-Bond Donors": hbd,
                "Molar Refractivity": mr,
                "TPSA (Å²)": tpsa,
                "WLOGP": wlogp,
                "GI Absorption": gi_absorption,
                "BBB Permeant": bbb_permeant,
                "Lipinski": lipinski_res,
                "Ghose": "Yes" if ghose_ok else "No",
                "Veber": "Yes" if veber_ok else "No",
                "Egan": "Yes" if egan_ok else "No",
                "Muegge": "Yes" if muegge_ok else "No",
                "Bioavailability Score": bio_score,
                "PAINS": pains_alert,
                "Brenk": brenk_alert,
                "SMILES": smi
            })

        if results:
            df_adme = pd.DataFrame(results)
            st.success(f"✅ SwissADME Profile Generated for {len(df_adme)} Molecule(s)!")

            # 2D Chemical Structure Cards
            st.markdown("#### 🧪 2D Chemical Structures")
            img_cols = st.columns(min(len(valid_mols), 4))
            for i, (m_name, m_obj, _, _) in enumerate(valid_mols):
                with img_cols[i % 4]:
                    img = Draw.MolToImage(m_obj, size=(240, 180))
                    st.image(img, caption=m_name, use_container_width=True)

            # Full SwissADME Data Table
            st.markdown("#### 📊 Complete Physicochemical, Pharmacokinetics & Drug-Likeness Table")
            st.dataframe(df_adme, use_container_width=True)

            # Download CSV Button
            csv_data = df_adme.to_csv(index=False).encode("utf-8")
            st.download_button(
                label="📥 Download SwissADME Report (.csv)",
                data=csv_data,
                file_name="swissadme_report.csv",
                mime="text/csv"
            )

            # BOILED-Egg Graphical Plot
            with st.expander("🥚 Show BOILED-Egg Graphical Plot (GI vs. BBB Permeation)", expanded=True):
                fig, ax = plt.subplots(figsize=(7, 4.5))
                white_egg = patches.Ellipse((71, 2.25), width=142, height=9.1, facecolor="#f8f9fa", edgecolor="#adb5bd", lw=1.5, label="HIA (GI Absorption)")
                yellow_yolk = patches.Ellipse((39.5, 3.2), width=79, height=5.6, facecolor="#ffd43b", edgecolor="#fab005", lw=1.5, alpha=0.85, label="BBB Permeant (Yolk)")
                ax.add_patch(white_egg)
                ax.add_patch(yellow_yolk)

                for m_name, _, t_val, w_val in valid_mols:
                    ax.scatter(t_val, w_val, s=70, zorder=5, color="#1864ab")
                    ax.annotate(m_name, (t_val + 2, w_val + 0.15), fontsize=9, fontweight="bold")

                ax.set_xlim(-10, 180)
                ax.set_ylim(-4, 9)
                ax.set_xlabel("TPSA (Å²)")
                ax.set_ylabel("WLOGP")
                ax.set_title("BOILED-Egg Predictive Model")
                ax.grid(True, linestyle="--", alpha=0.4)
                ax.legend(loc="upper right")
                st.pyplot(fig)

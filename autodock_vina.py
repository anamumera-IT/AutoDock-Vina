import os
import re
import subprocess
import tempfile
import pandas as pd
import streamlit as st
from vina import Vina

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
        btn_type = "primary" if label == "🧬 AutoDock Vina" else "secondary"
        if st.button(label, type=btn_type, use_container_width=True, key=f"nav_vina_{idx}"):
            if label != "🧬 AutoDock Vina":
                if os.path.exists(file_path):
                    st.switch_page(file_path)
                else:
                    st.warning(f"⚠️ `{file_path}` abhi tak upload nahi hui.")

st.divider()

# ==========================================
# MODULE 2: AUTODOCK VINA WEB APP
# ==========================================
st.subheader("🧬 AutoDock Vina Web App")
st.write("Perform online molecular docking using the official Scripps AutoDock Vina.")

# File Uploader Section
col_up1, col_up2 = st.columns(2)
with col_up1:
    receptor_file = st.file_uploader("1. Upload Receptor PDBQT File (.pdbqt)", type=["pdbqt"])
with col_up2:
    ligand_file = st.file_uploader("2. Upload Ligand PDBQT File (.pdbqt)", type=["pdbqt"])

st.markdown("#### Grid Box Settings (Binding Pocket)")
col1, col2, col3 = st.columns(3)

with col1:
    cx = st.number_input("Center X", value=0.0)
    sx = st.number_input("Size X", value=15.0)
with col2:
    cy = st.number_input("Center Y", value=0.0)
    sy = st.number_input("Size Y", value=15.0)
with col3:
    cz = st.number_input("Center Z", value=0.0)
    sz = st.number_input("Size Z", value=15.0)

exhaustiveness = st.slider("Exhaustiveness (Accuracy)", min_value=4, max_value=16, value=8)

if st.button("🚀 Start Docking", type="primary"):
    if receptor_file and ligand_file:
        with st.spinner("Docking in progress... Please wait a moment..."):
            try:
                # Save uploaded files temporarily
                with open("receptor.pdbqt", "wb") as f:
                    f.write(receptor_file.getbuffer())
                with open("ligand.pdbqt", "wb") as f:
                    f.write(ligand_file.getbuffer())

                # Initialize AutoDock Vina Engine
                v = Vina(sf_name='vina')
                v.set_receptor('receptor.pdbqt')
                v.set_ligand_from_file('ligand.pdbqt')

                # Setup Grid Box Maps
                v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])

                # Execute Docking
                v.dock(exhaustiveness=exhaustiveness, n_poses=9)

                # Save Poses to File
                v.write_poses('output_poses.pdbqt', n_poses=9, overwrite=True)

                st.success("🎉 Docking Completed Successfully!")

                # Download Button for Results
                with open("output_poses.pdbqt", "rb") as f:
                    st.download_button(
                        label="📥 Download Docking Results (.pdbqt)",
                        data=f,
                        file_name="docking_results.pdbqt",
                        mime="text/plain"
                    )
            except Exception as e:
                st.error(f"An error occurred: {str(e)}")
    else:
        st.warning("Please upload both Receptor and Ligand files to proceed.")

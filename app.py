import os
import re
import subprocess
import tempfile
import pandas as pd
import streamlit as st
from vina import Vina

# 1. Page Config (Yeh hamesha sab se pehle hona chahiye)
st.set_page_config(
    page_title="Molecular Docking & Drug Discovery Portal",
    page_icon="🧬",
    layout="wide"
)

# ==========================================
# 2. TOP HEADER & NAVIGATION MENU BAR
# ==========================================
st.markdown("""
    <style>
    .top-header {
        background: linear-gradient(90deg, #1e3c72 0%, #2a5298 100%);
        padding: 18px 25px;
        border-radius: 10px;
        color: white;
        margin-bottom: 15px;
    }
    .top-header h1 { margin: 0; font-size: 28px; color: white; }
    .top-header p { margin: 4px 0 0 0; font-size: 14px; opacity: 0.9; }
    </style>
    <div class="top-header">
        <h1>🧬 Molecular Docking & Drug Discovery Portal</h1>
        <p>Select a module from the top menu to extract SMILES, run AutoDock Vina, or perform SwissADME analysis</p>
    </div>
""", unsafe_allow_html=True)

selected_menu = st.radio(
    "Navigation Menu",
    options=["🔍 Compound Search", "🧬 AutoDock Vina", "💊 SwissADME", "📖 User Guide"],
    horizontal=True,
    label_visibility="collapsed"
)

st.divider()

# ==========================================
# 3. MODULE ROUTING (Har Menu ka Code)
# ==========================================

if selected_menu == "🔍 Compound Search":
    st.subheader("🔍 Compound Search & SMILES Extraction")
    st.info("Yahan aap apni Compound Search wali file ka code ya function call kar sakte hain.")

elif selected_menu == "🧬 AutoDock Vina":
    st.subheader("🧬 AutoDock Vina Web App")
    st.write("Perform online molecular docking using the official Scripps AutoDock Vina.")

    # File Uploader Section
    col_up1, col_up2 = st.columns(2)
    with col_up1:
        receptor_file = st.file_uploader("1. Upload Receptor PDBQT File (.pdbqt)", type=["pdbqt"])
    with col_up2:
        ligand_file = st.file_uploader("2. Upload Ligand PDBQT File (.pdbqt)", type=["pdbqt"])

    st.subheader("Grid Box Settings (Binding Pocket)")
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

    if st.button("🚀 Start Docking"):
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

elif selected_menu == "💊 SwissADME":
    st.subheader("💊 SwissADME Analysis")
    st.info("Yahan aap apni SwissADME wali file ka code ya function call kar sakte hain.")

elif selected_menu == "📖 User Guide":
    st.subheader("📖 Portal User Guide")
    st.info("Yahan aap apni User Guide wali file ka code ya instructions likh sakte hain.")

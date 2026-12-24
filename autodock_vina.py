import gc
import os
import tempfile
import streamlit as st
from vina import Vina

# --- OPTIMIZED CACHED DOCKING FUNCTION ---
@st.cache_data(ttl=600, max_entries=2, show_spinner=False)
def run_vina_docking(receptor_bytes, ligand_bytes, cx, cy, cz, sx, sy, sz, exhaustiveness):
    with tempfile.TemporaryDirectory() as tmpdir:
        rec_path = os.path.join(tmpdir, "receptor.pdbqt")
        lig_path = os.path.join(tmpdir, "ligand.pdbqt")
        out_path = os.path.join(tmpdir, "output_poses.pdbqt")

        with open(rec_path, "wb") as f:
            f.write(receptor_bytes)
        with open(lig_path, "wb") as f:
            f.write(ligand_bytes)

        v = Vina(sf_name='vina', cpu=2, verbosity=0)
        try:
            v.set_receptor(rec_path)
            v.set_ligand_from_file(lig_path)
            v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])
            v.dock(exhaustiveness=exhaustiveness, n_poses=9)
            v.write_poses(out_path, n_poses=9, overwrite=True)

            with open(out_path, "rb") as f:
                result_bytes = f.read()
        finally:
            del v
            gc.collect()

        return result_bytes
# -----------------------------------------

# ==========================================
# MODULE 2: AUTODOCK VINA WEB APP
# ==========================================
# st.subheader("🧬 AutoDock Vina Web App")
# st.write("Perform online molecular docking using the official Scripps AutoDock Vina.")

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
    sx = st.number_input("Size X", min_value=5.0, max_value=30.0, value=15.0)
with col2:
    cy = st.number_input("Center Y", value=0.0)
    sy = st.number_input("Size Y", min_value=5.0, max_value=30.0, value=15.0)
with col3:
    cz = st.number_input("Center Z", value=0.0)
    sz = st.number_input("Size Z", min_value=5.0, max_value=30.0, value=15.0)

exhaustiveness = st.slider("Exhaustiveness (Accuracy)", min_value=4, max_value=12, value=8)

if st.button("🚀 Start Docking", type="primary"):
    if receptor_file and ligand_file:
        with st.spinner("Docking in progress... Please wait a moment..."):
            try:
                poses_data = run_vina_docking(
                    receptor_file.getvalue(),
                    ligand_file.getvalue(),
                    cx, cy, cz, sx, sy, sz,
                    exhaustiveness
                )

                st.success("🎉 Docking Completed Successfully!")

                # Download Button for Results
                st.download_button(
                    label="📥 Download Docking Results (.pdbqt)",
                    data=poses_data,
                    file_name="docking_results.pdbqt",
                    mime="text/plain"
                )
            except Exception as e:
                st.error(f"An error occurred: {str(e)}")
            finally:
                gc.collect()
    else:
        st.warning("Please upload both Receptor and Ligand files to proceed.")

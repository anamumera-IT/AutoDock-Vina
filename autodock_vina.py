import gc
import os
import subprocess
import tempfile
import streamlit as st

def sanitize_pdbqt(raw_bytes, is_receptor=True):
    """Cleans and formats PDBQT files using OpenBabel so Vina never crashes."""
    with tempfile.TemporaryDirectory() as tmpdir:
        in_path = os.path.join(tmpdir, "input.pdbqt")
        out_path = os.path.join(tmpdir, "clean.pdbqt")

        with open(in_path, "wb") as f:
            f.write(raw_bytes)

        # -xr creates a rigid receptor (strips ROOT/BRANCH); ligand keeps torsion tree
        cmd = ["obabel", "-ipdbqt", in_path, "-opdbqt", "-O", out_path]
        if is_receptor:
            cmd.append("-xr")

        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0 or not os.path.exists(out_path):
            raise RuntimeError(f"File format error: {res.stderr}")

        with open(out_path, "rb") as f:
            return f.read()

# --- OPTIMIZED CRASH-PROOF DOCKING FUNCTION ---
@st.cache_data(ttl=600, max_entries=2, show_spinner=False)
def run_vina_docking(receptor_bytes, ligand_bytes, cx, cy, cz, sx, sy, sz, exhaustiveness):
    clean_rec = sanitize_pdbqt(receptor_bytes, is_receptor=True)
    clean_lig = sanitize_pdbqt(ligand_bytes, is_receptor=False)

    with tempfile.TemporaryDirectory() as tmpdir:
        rec_path = os.path.join(tmpdir, "receptor.pdbqt")
        lig_path = os.path.join(tmpdir, "ligand.pdbqt")
        out_path = os.path.join(tmpdir, "output_poses.pdbqt")

        with open(rec_path, "wb") as f:
            f.write(clean_rec)
        with open(lig_path, "wb") as f:
            f.write(clean_lig)

        cmd = [
            "vina",
            "--receptor", rec_path,
            "--ligand", lig_path,
            "--center_x", str(cx),
            "--center_y", str(cy),
            "--center_z", str(cz),
            "--size_x", str(sx),
            "--size_y", str(sy),
            "--size_z", str(sz),
            "--exhaustiveness", str(exhaustiveness),
            "--cpu", "4",
            "--out", out_path
        ]

        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            clean_err = res.stderr.split("Please report bugs")[0].strip()
            raise RuntimeError(f"Docking failed: {clean_err}")

        with open(out_path, "rb") as f:
            result_bytes = f.read()

        gc.collect()
        return result_bytes
# ----------------------------------------------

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
        with st.spinner("Cleaning files & running docking... Please wait..."):
            try:
                poses_data = run_vina_docking(
                    receptor_file.getvalue(),
                    ligand_file.getvalue(),
                    cx, cy, cz, sx, sy, sz,
                    exhaustiveness
                )

                st.success("🎉 Docking Completed Successfully!")

                st.download_button(
                    label="📥 Download Docking Results (.pdbqt)",
                    data=poses_data,
                    file_name="docking_results.pdbqt",
                    mime="text/plain"
                )
            except Exception as e:
                st.error(str(e))
            finally:
                gc.collect()
    else:
        st.warning("Please upload both Receptor and Ligand files to proceed.")

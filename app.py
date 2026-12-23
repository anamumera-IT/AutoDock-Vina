import streamlit as st
import subprocess
import tempfile
import os
import re
import pandas as pd


import streamlit as st from vina import Vina import os
st.set_page_config(page_title="AutoDock Vina Web App", page_icon="🧬") st.title("🧬 AutoDock Vina Web App") st.write("Perform online molecular docking using the official Scripps AutoDock Vina.")
File Uploader Section
receptor_file = st.file_uploader("1. Upload Receptor PDBQT File (.pdbqt)", type=["pdbqt"]) ligand_file = st.file_uploader("2. Upload Ligand PDBQT File (.pdbqt)", type=["pdbqt"])
st.subheader("Grid Box Settings (Binding Pocket)") col1, col2, col3 = st.columns(3) with col1: cx = st.number_input("Center X", value=0.0) sx = st.number_input("Size X", value=15.0) with col2: cy = st.number_input("Center Y", value=0.0) sy = st.number_input("Size Y", value=15.0) with col3: cz = st.number_input("Center Z", value=0.0) sz = st.number_input("Size Z", value=15.0)
exhaustiveness = st.slider("Exhaustiveness (Accuracy)", min_value=4, max_value=16, value=8)
if st.button("🚀 Start Docking"): if receptor_file and ligand_file: with st.spinner("Docking in progress... Please wait a moment..."): try: # Save uploaded files temporarily with open("receptor.pdbqt", "wb") as f: f.write(receptor_file.getbuffer()) with open("ligand.pdbqt", "wb") as f: f.write(ligand_file.getbuffer())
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



#######--------------------------------------------------##########---------------------------------------------------------------########

st.set_page_config(page_title="AutoDock Vina Online", page_icon="🧬", layout="centered")

st.title("🧬 AutoDock Vina Molecular Docking App")
st.write("Upload your Receptor (.pdb, .pdbqt) and Ligand (.sdf, .pdb, .mol2, .pdbqt). Raw files will be automatically converted to PDBQT using Open Babel.")

col1, col2 = st.columns(2)
with col1:
    receptor_file = st.file_uploader("Upload Receptor (.pdb, .pdbqt)", type=["pdb", "pdbqt"])
with col2:
    ligand_file = st.file_uploader("Upload Ligand (.sdf, .pdb, .mol2, .pdbqt)", type=["sdf", "pdb", "mol2", "pdbqt"])

st.subheader("Grid Box Coordinates")
c1, c2, c3 = st.columns(3)
cx = c1.number_input("Center X", value=0.0, format="%.3f")
cy = c2.number_input("Center Y", value=0.0, format="%.3f")
cz = c3.number_input("Center Z", value=0.0, format="%.3f")

s1, s2, s3 = st.columns(3)
sx = s1.number_input("Size X", value=20, min_value=1)
sy = s2.number_input("Size Y", value=20, min_value=1)
sz = s3.number_input("Size Z", value=20, min_value=1)

exhaustiveness = st.slider("Exhaustiveness", min_value=1, max_value=16, value=8)

def prepare_receptor(input_path, output_path):
    # Receptor ko rigid (-xr) rakhte hue hydrogens add karke PDBQT banata hai
    cmd = ["obabel", input_path, "-O", output_path, "-xr", "-h"]
    return subprocess.run(cmd, capture_output=True, text=True)

def prepare_ligand(input_path, output_path):
    # Ligand ke 3D coordinates generate karke, hydrogens add karke flexible PDBQT banata hai
    cmd = ["obabel", input_path, "-O", output_path, "--gen3d", "-h"]
    return subprocess.run(cmd, capture_output=True, text=True)

if st.button("🚀 Run Docking", type="primary"):
    if not receptor_file or not ligand_file:
        st.error("Please upload both Receptor and Ligand files first.")
    else:
        with st.spinner("Preparing molecules & running AutoDock Vina... Please wait."):
            with tempfile.TemporaryDirectory() as tmpdir:
                rec_ext = os.path.splitext(receptor_file.name)[1].lower()
                lig_ext = os.path.splitext(ligand_file.name)[1].lower()

                raw_rec_path = os.path.join(tmpdir, f"raw_rec{rec_ext}")
                raw_lig_path = os.path.join(tmpdir, f"raw_lig{lig_ext}")
                rec_path = os.path.join(tmpdir, "receptor.pdbqt")
                lig_path = os.path.join(tmpdir, "ligand.pdbqt")
                out_path = os.path.join(tmpdir, "docked_output.pdbqt")

                with open(raw_rec_path, "wb") as f:
                    f.write(receptor_file.getbuffer())
                with open(raw_lig_path, "wb") as f:
                    f.write(ligand_file.getbuffer())

                # 1. Receptor Conversion (agar .pdbqt nahi hai)
                if rec_ext != ".pdbqt":
                    conv_rec = prepare_receptor(raw_rec_path, rec_path)
                    if conv_rec.returncode != 0 or not os.path.exists(rec_path):
                        st.error("Receptor conversion to PDBQT failed.")
                        st.text(conv_rec.stderr)
                        st.stop()
                else:
                    rec_path = raw_rec_path

                # 2. Ligand Conversion (agar .pdbqt nahi hai)
                if lig_ext != ".pdbqt":
                    conv_lig = prepare_ligand(raw_lig_path, lig_path)
                    if conv_lig.returncode != 0 or not os.path.exists(lig_path):
                        st.error("Ligand conversion to PDBQT failed.")
                        st.text(conv_lig.stderr)
                        st.stop()
                else:
                    lig_path = raw_lig_path

                # 3. Run AutoDock Vina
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
                    "--out", out_path
                ]

                result = subprocess.run(cmd, capture_output=True, text=True)

                if result.returncode == 0 and os.path.exists(out_path):
                    st.success("Docking completed successfully!")

                    rows = []
                    for line in result.stdout.splitlines():
                        match = re.match(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)", line)
                        if match:
                            rows.append({
                                "Mode": int(match.group(1)),
                                "Affinity (kcal/mol)": float(match.group(2)),
                                "RMSD l.b.": float(match.group(3)),
                                "RMSD u.b.": float(match.group(4)),
                            })

                    if rows:
                        st.subheader("Binding Affinity Results")
                        st.dataframe(pd.DataFrame(rows), use_container_width=True)

                    c_dl1, c_dl2, c_dl3 = st.columns(3)
                    with open(out_path, "rb") as f:
                        c_dl1.download_button("📥 Docked Output (.pdbqt)", f.read(), "docked_output.pdbqt")
                    with open(rec_path, "rb") as f:
                        c_dl2.download_button("📥 Prepared Receptor", f.read(), "receptor_prepared.pdbqt")
                    with open(lig_path, "rb") as f:
                        c_dl3.download_button("📥 Prepared Ligand", f.read(), "ligand_prepared.pdbqt")

                    with st.expander("View Raw Vina Log"):
                        st.text(result.stdout)
                else:
                    st.error("Docking failed. Check input files or coordinates.")
                    st.text(result.stderr)

import gc
import os
import subprocess
import tempfile
import streamlit as st

def convert_to_pdbqt(input_bytes=None, filename=None, smiles_text=None, mol_type="Ligand (Small Molecule)", add_h=True, ph_val=7.4):
    """Converts any molecular file format or SMILES string to valid AutoDock Vina PDBQT."""
    with tempfile.TemporaryDirectory() as tmpdir:
        out_path = os.path.join(tmpdir, "converted.pdbqt")

        if smiles_text:
            cmd = ["obabel", f"-:{smiles_text.strip()}", "-opdbqt", "-O", out_path, "--gen3d"]
        else:
            ext = os.path.splitext(filename)[1].lower().lstrip(".")
            in_path = os.path.join(tmpdir, f"input.{ext}")
            with open(in_path, "wb") as f:
                f.write(input_bytes)

            cmd = ["obabel", f"-i{ext}", in_path, "-opdbqt", "-O", out_path]

            if mol_type == "Receptor (Protein)":
                cmd.append("-xr")
            else:
                # Generate 3D coordinates if input is 2D (like SDF/MOL without 3D coords)
                cmd.append("--gen3d")

        if add_h:
            cmd.extend(["-p", str(ph_val)])

        # Compute Gasteiger partial charges required by AutoDock Vina
        cmd.extend(["--partialcharge", "gasteiger"])

        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0 or not os.path.exists(out_path):
            raise RuntimeError(f"Conversion failed:\n{res.stderr or res.stdout}")

        with open(out_path, "rb") as f:
            pdbqt_data = f.read()

        if b"ATOM" not in pdbqt_data and b"HETATM" not in pdbqt_data:
            raise ValueError("Converted file mein koi atoms nahi mile. Input file check karein.")

        gc.collect()
        return pdbqt_data

# ==========================================
# MODULE: UNIVERSAL PDBQT CONVERTER
# ==========================================
st.subheader("🔄 Universal Molecule to PDBQT Converter")
st.write("Convert Protein or Ligand files (`.pdb`, `.sdf`, `.mol`, `.mol2`, `.cif`, `.xyz`) or SMILES into AutoDock Vina ready `.pdbqt` format.")

mol_type = st.radio(
    "Select Molecule Type:",
    ["Ligand (Small Molecule)", "Receptor (Protein)"],
    horizontal=True
)

input_mode = st.radio(
    "Input Source:",
    ["Upload File", "Paste SMILES String (Ligand Only)"],
    horizontal=True
)

col1, col2 = st.columns(2)
with col1:
    add_h = st.checkbox("Add Hydrogens (Recommended for Docking)", value=True)
with col2:
    ph_val = st.number_input("Physiological pH", min_value=1.0, max_value=14.0, value=7.4, step=0.1, disabled=not add_h)

uploaded_file = None
smiles_input = ""

if input_mode == "Upload File":
    uploaded_file = st.file_uploader(
        "Upload Molecule File",
        type=["pdb", "sdf", "mol", "mol2", "cif", "mmcif", "xyz", "pdbqt"]
    )
else:
    if mol_type == "Receptor (Protein)":
        st.warning("SMILES sirf Ligand (small molecules) ke liye hota hai. Receptor ke liye file upload karein.")
    else:
        smiles_input = st.text_input("Enter SMILES String", placeholder="e.g., CCOC(=O)C1=C(COCCN)NC(C)=C(C1C2=CC=CC=C2Cl)C(=O)OC")

if st.button("⚙️ Convert to PDBQT", type="primary"):
    if input_mode == "Upload File" and uploaded_file is not None:
        with st.spinner("Converting to PDBQT..."):
            try:
                pdbqt_bytes = convert_to_pdbqt(
                    input_bytes=uploaded_file.getvalue(),
                    filename=uploaded_file.name,
                    mol_type=mol_type,
                    add_h=add_h,
                    ph_val=ph_val
                )
                base_name = os.path.splitext(uploaded_file.name)[0]
                st.success(f"✅ Successfully converted `{uploaded_file.name}` to `{base_name}.pdbqt`!")

                with st.expander("Preview PDBQT Output (First 20 lines)"):
                    preview = "\n".join(pdbqt_bytes.decode("utf-8", errors="ignore").splitlines()[:20])
                    st.code(preview, language="text")

                st.download_button(
                    label=f"📥 Download {base_name}.pdbqt",
                    data=pdbqt_bytes,
                    file_name=f"{base_name}.pdbqt",
                    mime="text/plain"
                )
            except Exception as e:
                st.error(str(e))

    elif input_mode == "Paste SMILES String (Ligand Only)" and smiles_input.strip():
        if mol_type == "Receptor (Protein)":
            st.error("Please select 'Ligand (Small Molecule)' when using SMILES.")
        else:
            with st.spinner("Generating 3D structure & converting to PDBQT..."):
                try:
                    pdbqt_bytes = convert_to_pdbqt(
                        smiles_text=smiles_input,
                        mol_type="Ligand (Small Molecule)",
                        add_h=add_h,
                        ph_val=ph_val
                    )
                    st.success("✅ Successfully generated `ligand.pdbqt` from SMILES!")

                    with st.expander("Preview PDBQT Output (First 20 lines)"):
                        preview = "\n".join(pdbqt_bytes.decode("utf-8", errors="ignore").splitlines()[:20])
                        st.code(preview, language="text")

                    st.download_button(
                        label="📥 Download ligand.pdbqt",
                        data=pdbqt_bytes,
                        file_name="ligand.pdbqt",
                        mime="text/plain"
                    )
                except Exception as e:
                    st.error(str(e))
    else:
        st.warning("Please upload a file or enter a SMILES string first.")

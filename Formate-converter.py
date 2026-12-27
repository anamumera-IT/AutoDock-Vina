import gc
import os
import subprocess
import tempfile
import streamlit as st

def clean_pdb_content(raw_bytes, remove_water=Trimport gc
import os
import subprocess
import tempfile
import streamlit as st

def clean_pdb_content(raw_bytes, remove_water=True, remove_hetatm=True):
    """Remove water molecules (HOH) and non-protein HETATM ligands from a raw PDB file."""
    lines = raw_bytes.decode("utf-8", errors="ignore").splitlines()
    cleaned = []
    het_coords = []

    for line in lines:
        rec_type = line[:6].strip()
        res_name = line[17:20].strip() if len(line) >= 20 else ""

        # Collect coordinates of the bound ligand (excluding water and modified residues) for Grid Box estimation
        if rec_type == "HETATM" and res_name not in ("HOH", "WAT", "TPO"):
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                het_coords.append((x, y, z))
            except ValueError:
                pass

        if remove_water and rec_type == "HETATM" and res_name in ("HOH", "WAT"):
            continue
        if remove_hetatm and rec_type == "HETATM" and res_name not in ("HOH", "WAT"):
            continue

        cleaned.append(line)

    # Calculate the geometric center of the co-crystallized ligand
    center = None
    if het_coords:
        cx = round(sum(c[0] for c in het_coords) / len(het_coords), 2)
        cy = round(sum(c[1] for c in het_coords) / len(het_coords), 2)
        cz = round(sum(c[2] for c in het_coords) / len(het_coords), 2)
        center = (cx, cy, cz)

    return "\n".join(cleaned).encode("utf-8"), center

def convert_to_pdbqt(input_bytes=None, filename=None, smiles_text=None, mol_type="Ligand (Small Molecule)", add_h=True, ph_val=7.4):
    """Convert any molecular file format or SMILES string into a valid AutoDock Vina PDBQT file."""
    with tempfile.TemporaryDirectory() as tmpdir:
        out_path = os.path.join(tmpdir, "converted.pdbqt")

        if smiles_text:
            # Generate 3D coordinates directly from the SMILES string
            cmd = ["obabel", f"-:{smiles_text.strip()}", "-opdbqt", "-O", out_path, "--gen3d"]
        else:
            ext = os.path.splitext(filename)[1].lower().lstrip(".")

            # Handle flat PDBQT files missing ROOT/ENDROOT tags (e.g., exported from PyRx)
            if ext == "pdbqt" and b"ROOT" not in input_bytes:
                ext = "pdb"
                clean_lines = []
                for line in input_bytes.decode("utf-8", errors="ignore").splitlines():
                    if line.startswith(("ATOM", "HETATM")):
                        clean_lines.append(line[:54])
                    elif line.startswith(("COMPND", "REMARK", "TER")):
                        clean_lines.append(line)
                clean_lines.append("END")
                input_bytes = "\n".join(clean_lines).encode("utf-8")

            in_path = os.path.join(tmpdir, f"input.{ext}")
            with open(in_path, "wb") as f:
                f.write(input_bytes)

            cmd = ["obabel", f"-i{ext}", in_path, "-opdbqt", "-O", out_path]

            if mol_type == "Receptor (Protein)":
                # Export as a rigid receptor without torsion trees
                cmd.append("-xr")
            elif ext not in ("pdb", "pdbqt", "mol2"):
                # Generate 3D coordinates for 2D chemical formats such as SDF or MOL
                cmd.append("--gen3d")

        # Add polar hydrogens according to the specified physiological pH
        if add_h:
            cmd.extend(["-p", str(ph_val)])

        # Compute Gasteiger partial charges required for AutoDock Vina scoring
        cmd.extend(["--partialcharge", "gasteiger"])

        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0 or not os.path.exists(out_path):
            raise RuntimeError(f"Conversion failed:\n{res.stderr or res.stdout}")

        with open(out_path, "rb") as f:
            pdbqt_data = f.read()

        if b"ATOM" not in pdbqt_data and b"HETATM" not in pdbqt_data:
            raise ValueError("No valid atoms were found in the converted file. Please verify your input file.")

        gc.collect()
        return pdbqt_data

# ==========================================
# MODULE: UNIVERSAL PDBQT CONVERTER
# ==========================================
st.subheader("🔄 Universal Molecule to PDBQT Converter")
st.write("Convert Protein or Ligand files (`.pdb`, `.sdf`, `.mol`, `.mol2`, `.cif`, `.xyz`) or SMILES into AutoDock Vina ready `.pdbqt` format.")

mol_type = st.radio(
    "Select Molecule Type:",
    ["Receptor (Protein)", "Ligand (Small Molecule)"],
    horizontal=True
)

input_mode = st.radio(
    "Input Source:",
    ["Upload File", "Paste SMILES String (Ligand Only)"],
    horizontal=True
)

col1, col2 = st.columns(2)
with col1:
    add_h = st.checkbox("Add Polar Hydrogens (Recommended)", value=True)
with col2:
    ph_val = st.number_input("Physiological pH", min_value=1.0, max_value=14.0, value=7.4, step=0.1, disabled=not add_h)

remove_water = True
remove_hetatm = True

# Display protein cleanup options when Receptor is selected
if mol_type == "Receptor (Protein)":
    c1, c2 = st.columns(2)
    with c1:
        remove_water = st.checkbox("Remove Water Molecules (HOH)", value=True)
    with c2:
        remove_hetatm = st.checkbox("Remove Bound Ligands (HETATM)", value=True)

uploaded_file = None
smiles_input = ""

if input_mode == "Upload File":
    uploaded_file = st.file_uploader(
        "Upload Molecule File",
        type=["pdb", "sdf", "mol", "mol2", "cif", "mmcif", "xyz", "pdbqt"]
    )
else:
    if mol_type == "Receptor (Protein)":
        st.warning("SMILES input is only supported for Ligands (small molecules). Please upload a structure file for a Receptor.")
    else:
        smiles_input = st.text_input("Enter SMILES String", placeholder="e.g., CCOC(=O)C1=C(COCCN)NC(C)=C(C1C2=CC=CC=C2Cl)C(=O)OC")

if st.button("⚙️ Convert to PDBQT", type="primary"):
    if input_mode == "Upload File" and uploaded_file is not None:
        with st.spinner("Processing and converting to PDBQT..."):
            try:
                raw_data = uploaded_file.getvalue()
                ext = os.path.splitext(uploaded_file.name)[1].lower()
                base_name = os.path.splitext(uploaded_file.name)[0]
                pocket_center = None

                # Clean raw PDB protein structures before conversion
                if mol_type == "Receptor (Protein)" and ext == ".pdb":
                    raw_data, pocket_center = clean_pdb_content(
                        raw_data,
                        remove_water=remove_water,
                        remove_hetatm=remove_hetatm
                    )

                pdbqt_bytes = convert_to_pdbqt(
                    input_bytes=raw_data,
                    filename=uploaded_file.name,
                    mol_type=mol_type,
                    add_h=add_h,
                    ph_val=ph_val
                )

                st.success(f"✅ Successfully converted `{uploaded_file.name}` to `{base_name}.pdbqt`!")

                if pocket_center:
                    st.info(
                        f"🎯 **Detected Binding Pocket Center (from co-crystallized ligand):** "
                        f"`Center X = {pocket_center[0]}`, `Center Y = {pocket_center[1]}`, `Center Z = {pocket_center[2]}` "
                        f"(Recommended Box Size: `20 x 20 x 20`)"
                    )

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
            st.error("Please select 'Ligand (Small Molecule)' when using SMILES input.")
        else:
            with st.spinner("Generating 3D structure and converting to PDBQT..."):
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
ue, remove_hetatm=True):
    """Remove water molecules (HOH) and non-protein HETATM ligands from a raw PDB file."""
    lines = raw_bytes.decode("utf-8", errors="ignore").splitlines()
    cleaned = []
    het_coords = []

    for line in lines:
        rec_type = line[:6].strip()
        res_name = line[17:20].strip() if len(line) >= 20 else ""

        # Collect coordinates of the bound ligand (excluding water and modified residues) for Grid Box estimation
        if rec_type == "HETATM" and res_name not in ("HOH", "WAT", "TPO"):
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                het_coords.append((x, y, z))
            except ValueError:
                pass

        if remove_water and rec_type == "HETATM" and res_name in ("HOH", "WAT"):
            continue
        if remove_hetatm and rec_type == "HETATM" and res_name not in ("HOH", "WAT"):
            continue

        cleaned.append(line)

    # Calculate the geometric center of the co-crystallized ligand
    center = None
    if het_coords:
        cx = round(sum(c[0] for c in het_coords) / len(het_coords), 2)
        cy = round(sum(c[1] for c in het_coords) / len(het_coords), 2)
        cz = round(sum(c[2] for c in het_coords) / len(het_coords), 2)
        center = (cx, cy, cz)

    return "\n".join(cleaned).encode("utf-8"), center

def convert_to_pdbqt(input_bytes=None, filename=None, smiles_text=None, mol_type="Ligand (Small Molecule)", add_h=True, ph_val=7.4):
    """Convert any molecular file format or SMILES string into a valid AutoDock Vina PDBQT file."""
    with tempfile.TemporaryDirectory() as tmpdir:
        out_path = os.path.join(tmpdir, "converted.pdbqt")

        if smiles_text:
            # Generate 3D coordinates directly from the SMILES string
            cmd = ["obabel", f"-:{smiles_text.strip()}", "-opdbqt", "-O", out_path, "--gen3d"]
        else:
            ext = os.path.splitext(filename)[1].lower().lstrip(".")

            # Handle flat PDBQT files missing ROOT/ENDROOT tags (e.g., exported from PyRx)
            if ext == "pdbqt" and b"ROOT" not in input_bytes:
                ext = "pdb"
                clean_lines = []
                for line in input_bytes.decode("utf-8", errors="ignore").splitlines():
                    if line.startswith(("ATOM", "HETATM")):
                        clean_lines.append(line[:54])
                    elif line.startswith(("COMPND", "REMARK", "TER")):
                        clean_lines.append(line)
                clean_lines.append("END")
                input_bytes = "\n".join(clean_lines).encode("utf-8")

            in_path = os.path.join(tmpdir, f"input.{ext}")
            with open(in_path, "wb") as f:
                f.write(input_bytes)

            cmd = ["obabel", f"-i{ext}", in_path, "-opdbqt", "-O", out_path]

            if mol_type == "Receptor (Protein)":
                # Export as a rigid receptor without torsion trees
                cmd.append("-xr")
            elif ext not in ("pdb", "pdbqt", "mol2"):
                # Generate 3D coordinates for 2D chemical formats such as SDF or MOL
                cmd.append("--gen3d")

        # Add polar hydrogens according to the specified physiological pH
        if add_h:
            cmd.extend(["-p", str(ph_val)])

        # Compute Gasteiger partial charges required for AutoDock Vina scoring
        cmd.extend(["--partialcharge", "gasteiger"])

        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0 or not os.path.exists(out_path):
            raise RuntimeError(f"Conversion failed:\n{res.stderr or res.stdout}")

        with open(out_path, "rb") as f:
            pdbqt_data = f.read()

        if b"ATOM" not in pdbqt_data and b"HETATM" not in pdbqt_data:
            raise ValueError("No valid atoms were found in the converted file. Please verify your input file.")

        gc.collect()
        return pdbqt_data

# ==========================================
# MODULE: UNIVERSAL PDBQT CONVERTER
# ==========================================
st.subheader("🔄 Universal Molecule to PDBQT Converter")
st.write("Convert Protein or Ligand files (`.pdb`, `.sdf`, `.mol`, `.mol2`, `.cif`, `.xyz`) or SMILES into AutoDock Vina ready `.pdbqt` format.")

mol_type = st.radio(
    "Select Molecule Type:",
    ["Receptor (Protein)", "Ligand (Small Molecule)"],
    horizontal=True
)

input_mode = st.radio(
    "Input Source:",
    ["Upload File", "Paste SMILES String (Ligand Only)"],
    horizontal=True
)

col1, col2 = st.columns(2)
with col1:
    add_h = st.checkbox("Add Polar Hydrogens (Recommended)", value=True)
with col2:
    ph_val = st.number_input("Physiological pH", min_value=1.0, max_value=14.0, value=7.4, step=0.1, disabled=not add_h)

remove_water = True
remove_hetatm = True

# Display protein cleanup options when Receptor is selected
if mol_type == "Receptor (Protein)":
    c1, c2 = st.columns(2)
    with c1:
        remove_water = st.checkbox("Remove Water Molecules (HOH)", value=True)
    with c2:
        remove_hetatm = st.checkbox("Remove Bound Ligands (HETATM)", value=True)

uploaded_file = None
smiles_input = ""

if input_mode == "Upload File":
    uploaded_file = st.file_uploader(
        "Upload Molecule File",
        type=["pdb", "sdf", "mol", "mol2", "cif", "mmcif", "xyz", "pdbqt"]
    )
else:
    if mol_type == "Receptor (Protein)":
        st.warning("SMILES input is only supported for Ligands (small molecules). Please upload a structure file for a Receptor.")
    else:
        smiles_input = st.text_input("Enter SMILES String", placeholder="e.g., CCOC(=O)C1=C(COCCN)NC(C)=C(C1C2=CC=CC=C2Cl)C(=O)OC")

if st.button("⚙️ Convert to PDBQT", type="primary"):
    if input_mode == "Upload File" and uploaded_file is not None:
        with st.spinner("Processing and converting to PDBQT..."):
            try:
                raw_data = uploaded_file.getvalue()
                ext = os.path.splitext(uploaded_file.name)[1].lower()
                base_name = os.path.splitext(uploaded_file.name)[0]
                pocket_center = None

                # Clean raw PDB protein structures before conversion
                if mol_type == "Receptor (Protein)" and ext == ".pdb":
                    raw_data, pocket_center = clean_pdb_content(
                        raw_data,
                        remove_water=remove_water,
                        remove_hetatm=remove_hetatm
                    )

                pdbqt_bytes = convert_to_pdbqt(
                    input_bytes=raw_data,
                    filename=uploaded_file.name,
                    mol_type=mol_type,
                    add_h=add_h,
                    ph_val=ph_val
                )

                st.success(f"✅ Successfully converted `{uploaded_file.name}` to `{base_name}.pdbqt`!")

                if pocket_center:
                    st.info(
                        f"🎯 **Detected Binding Pocket Center (from co-crystallized ligand):** "
                        f"`Center X = {pocket_center[0]}`, `Center Y = {pocket_center[1]}`, `Center Z = {pocket_center[2]}` "
                        f"(Recommended Box Size: `20 x 20 x 20`)"
                    )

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
            st.error("Please select 'Ligand (Small Molecule)' when using SMILES input.")
        else:
            with st.spinner("Generating 3D structure and converting to PDBQT..."):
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

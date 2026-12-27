import gc
import os
import streamlit as st

# Page configuration (must always be the first Streamlit command)
st.set_page_config(
    page_title="Molecular Docking & Drug Discovery Portal",
    page_icon="🧬",
    layout="wide"
)

# ==========================================
# PLACEHOLDER FOR NOT-YET-UPLOADED FILES
# ==========================================
def missing_page(file_name):
    def _render():
        st.warning(f"⚠️ `{file_name}` has not been uploaded to the GitHub repository yet.")
        st.info(f"Please upload `{file_name}` to the root directory of your repository (alongside `app.py`) to activate this tab.")
    return _render

def get_page(file_name, title, icon):
    if os.path.exists(file_name):
        return st.Page(file_name, title=title, icon=icon)
    return st.Page(missing_page(file_name), title=title, icon=icon, url_path=file_name.replace(".py", ""))

# ==========================================
# HOME PAGE CONTENT
# ==========================================
def home_page():
    st.markdown("### 👋 Welcome to the Computational Drug Discovery Suite")
    st.write(
        "This integrated bioinformatics platform streamlines structure-based and ligand-based drug design. "
        "Fetch chemical structures from PubChem, convert files to PDBQT format, evaluate binding affinities using "
        "AutoDock Vina, and predict pharmacokinetic, drug-likeness, and toxicity properties in one unified workflow."
    )

    st.markdown("---")

    col1, col2, col3, col4, col5 = st.columns(5)

    card_style = (
        "background-color:#f0f4f8; padding:18px; border-radius:10px; "
        "height:255px; display:flex; flex-direction:column; justify-content:flex-start; "
        "margin-bottom:10px; box-sizing:border-box;"
    )
    title_style = "margin-top:0; margin-bottom:10px; font-size:16px; white-space:nowrap;"
    text_style = "font-size:13px; color:#333; line-height:1.45; margin:0;"

    with col1:
        st.markdown(f"""
        <div style="{card_style} border-left:5px solid #1e3c72;">
            <h4 style="{title_style} color:#1e3c72;">🔍 1. Compound Search</h4>
            <p style="{text_style}">
                Search over 300+ FDA-approved medicines and bioactive compounds directly from PubChem. 
                Extract Canonical SMILES, Molecular Formula, Molecular Weight, and IUPAC names in one click.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open Search ➔", use_container_width=True):
            gc.collect()
            st.switch_page(p_search)

    with col2:
        st.markdown(f"""
        <div style="{card_style} border-left:5px solid #2b8a3e;">
            <h4 style="{title_style} color:#2b8a3e;">🔄 2. PDBQT Converter</h4>
            <p style="{text_style}">
                Convert any protein or ligand format (.pdb, .sdf, .mol2, .cif, .xyz) or SMILES string into 
                AutoDock Vina ready .pdbqt files with automatic 3D generation and Gasteiger charges.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open Converter ➔", use_container_width=True):
            gc.collect()
            st.switch_page(p_converter)

    with col3:
        st.markdown(f"""
        <div style="{card_style} border-left:5px solid #2a5298;">
            <h4 style="{title_style} color:#2a5298;">🧬 3. AutoDock Vina</h4>
            <p style="{text_style}">
                Perform high-precision receptor-ligand molecular docking powered by the official Scripps Vina engine. 
                Customize binding pocket Grid Box coordinates and export top 9 docked conformations (.pdbqt).
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open Vina ➔", use_container_width=True):
            gc.collect()
            st.switch_page(p_vina)

    with col4:
        st.markdown(f"""
        <div style="{card_style} border-left:5px solid #0b7285;">
            <h4 style="{title_style} color:#0b7285;">💊 4. SwissADME</h4>
            <p style="{text_style}">
                Evaluate ADME parameters, 2D structures, Lipinski/Ghose/Veber/Egan/Muegge drug-likeness rules, 
                PAINS/Brenk alerts, and generate interactive BOILED-Egg GI vs. BBB permeation plots.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open SwissADME ➔", use_container_width=True):
            gc.collect()
            st.switch_page(p_adme)

    with col5:
        st.markdown(f"""
        <div style="{card_style} border-left:5px solid #c92a2a;">
            <h4 style="{title_style} color:#c92a2a;">☠️ 5. ProTox-3.0</h4>
            <p style="{text_style}">
                Predict acute oral toxicity (LD50 & GHS Class 1–6), hepatotoxicity, carcinogenicity, 
                mutagenicity, cytotoxicity, and Tox21 endpoints directly from SMILES or medicine names.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open ProTox-3.0 ➔", use_container_width=True):
            gc.collect()
            st.switch_page(p_protox)

    st.markdown("---")

    st.markdown("#### 🔄 Recommended Drug Discovery Workflow")
    w1, w2, w3, w4 = st.columns(4)
    w1.info("**Step 1:** Search compound & extract SMILES")
    w2.info("**Step 2:** Convert structures to PDBQT format")
    w3.info("**Step 3:** Dock ligand into target protein")
    w4.info("**Step 4:** Screen ADME & ProTox-3.0 toxicity")


# ==========================================
# REGISTER ALL PAGES
# ==========================================
p_home = st.Page(home_page, title="Home", icon="🏠", default=True)
p_search = get_page("compound_search.py", "Compound Search", "🔍")
p_converter = get_page("Formate-converter.py", "PDBQT Converter", "🔄")
p_vina = get_page("autodock_vina.py", "AutoDock Vina", "🧬")
p_adme = get_page("swissadme.py", "SwissADME", "💊")
p_protox = get_page("protox.py", "ProTox-3.0", "☠️")
p_guide = get_page("user_guide.py", "User Guide", "📖")

pg = st.navigation(
    [p_home, p_search, p_converter, p_vina, p_adme, p_protox, p_guide],
    position="hidden"
)

# ==========================================
# DYNAMIC TOP HEADER & MENU (PAGE-SPECIFIC HEADER)
# ==========================================
page_headers = {
    p_home: (
        "🧬 Molecular Docking & Drug Discovery Portal",
        "Select a module from the top menu to extract SMILES, convert files to PDBQT, run AutoDock Vina, SwissADME, or ProTox-3.0"
    ),
    p_search: (
        "🔍 Compound Search & SMILES Extractor",
        "Search 300+ medicines and bioactive compounds from PubChem to extract Canonical SMILES and chemical metadata"
    ),
    p_converter: (
        "🔄 Universal Molecule to PDBQT Converter",
        "Convert .pdb, .sdf, .mol, .mol2, .cif, .xyz files or SMILES strings into AutoDock Vina ready .pdbqt format"
    ),
    p_vina: (
        "🧬 AutoDock Vina — Molecular Docking Engine",
        "Upload receptor and ligand PDBQT files, configure Grid Box coordinates, and run online molecular docking"
    ),
    p_adme: (
        "💊 SwissADME — Pharmacokinetics & Drug-Likeness",
        "Evaluate physicochemical properties, BOILED-Egg permeability, CYP450 inhibition, and drug-likeness rules"
    ),
    p_protox: (
        "☠️ ProTox-3.0 — Chemical & Organ Toxicity Analysis",
        "Predict acute oral toxicity (LD50 & GHS Class 1–6), organ toxicity, and Tox21 stress/nuclear receptor endpoints"
    ),
    p_guide: (
        "📖 Portal User Guide & Documentation",
        "Step-by-step instructions and workflow guidelines for using all computational drug discovery modules"
    ),
}

current_title, current_subtitle = page_headers.get(
    pg,
    ("🧬 Molecular Docking & Drug Discovery Portal", "Select a module from the top menu")
)

st.markdown(f"""
    <style>
    [data-testid="stSidebar"] {{ display: none; }}
    [data-testid="collapsedControl"] {{ display: none; }}
    .block-container {{
        padding-top: 2.5rem !important;
        padding-bottom: 2rem !important;
        padding-left: 2rem !important;
        padding-right: 2rem !important;
        max-width: 100% !important;
    }}
    .top-header {{
        background: linear-gradient(90deg, #1e3c72 0%, #2a5298 100%);
        padding: 20px 28px;
        border-radius: 12px;
        color: white;
        margin-top: 10px;
        margin-bottom: 18px;
        box-shadow: 0 4px 10px rgba(0,0,0,0.1);
    }}
    .top-header h1 {{
        margin: 0 !important;
        padding: 0 !important;
        font-size: 26px !important;
        color: white !important;
        line-height: 1.3 !important;
    }}
    .top-header p {{
        margin: 6px 0 0 0 !important;
        font-size: 14px !important;
        color: #e0e8f5 !important;
    }}
    div.stButton > button {{
        white-space: nowrap !important;
        padding: 0.45rem 0.4rem !important;
        font-size: 13px !important;
    }}
    </style>
    <div class="top-header">
        <h1>{current_title}</h1>
        <p>{current_subtitle}</p>
    </div>
""", unsafe_allow_html=True)

menu_items = [
    ("🏠 Home", p_home),
    ("🔍 Compound Search", p_search),
    ("🔄 PDBQT Converter", p_converter),
    ("🧬 AutoDock Vina", p_vina),
    ("💊 SwissADME", p_adme),
    ("☠️ ProTox-3.0", p_protox),
    ("📖 User Guide", p_guide),
]

cols = st.columns(len(menu_items))
for idx, (label, target_page) in enumerate(menu_items):
    with cols[idx]:
        btn_type = "primary" if pg == target_page else "secondary"
        if st.button(label, type=btn_type, use_container_width=True, key=f"global_nav_{idx}"):
            if pg != target_page:
                gc.collect()
                st.switch_page(target_page)

st.divider()

# Run active page
pg.run()
gc.collect()

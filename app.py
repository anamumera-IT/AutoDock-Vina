import os
import streamlit as st

# Page configuration (hamesha sab se pehle)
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
        st.warning(f"⚠️ `{file_name}` abhi tak GitHub repository mein upload nahi hui hai.")
        st.info(f"Apne repo ke root folder (jahan `app.py` hai) mein `{file_name}` upload karein, yeh tab khud chalne lagega.")
    return _render

def get_page(file_name, title, icon):
    if os.path.exists(file_name):
        return st.Page(file_name, title=title, icon=icon)
    return st.Page(missing_page(file_name), title=title, icon=icon, url_path=file_name.replace(".py", ""))

# ==========================================
# HOME PAGE CONTENT FUNCTION
# ==========================================
def home_page():
    # Top Header & Navigation Menu (Sirf Home Page par, kyunki baaki files mein apna header hai)
    st.markdown("""
        <style>
        [data-testid="stSidebar"] { display: none; }
        [data-testid="collapsedControl"] { display: none; }
        .block-container {
            padding-top: 2.5rem !important;
            padding-bottom: 2rem !important;
            padding-left: 2rem !important;
            padding-right: 2rem !important;
            max-width: 100% !important;
        }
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
        div.stButton > button {
            white-space: nowrap !important;
            padding: 0.45rem 0.5rem !important;
            font-size: 13.5px !important;
        }
        </style>
        <div class="top-header">
            <h1>🧬 Molecular Docking & Drug Discovery Portal</h1>
            <p>Select a module from the top menu to extract SMILES, run AutoDock Vina, SwissADME, or ProTox-3.0 analysis</p>
        </div>
    """, unsafe_allow_html=True)

    menu_items = [
        ("🏠 Home", p_home),
        ("🔍 Compound Search", p_search),
        ("🧬 AutoDock Vina", p_vina),
        ("💊 SwissADME", p_adme),
        ("☠️ ProTox-3.0", p_protox),
        ("📖 User Guide", p_guide),
    ]

    cols = st.columns(len(menu_items))
    for idx, (label, target_page) in enumerate(menu_items):
        with cols[idx]:
            btn_type = "primary" if label == "🏠 Home" else "secondary"
            if st.button(label, type=btn_type, use_container_width=True, key=f"nav_home_{idx}"):
                if label != "🏠 Home":
                    st.switch_page(target_page)

    st.divider()

    st.markdown("### 👋 Welcome to the Computational Drug Discovery Suite")
    st.write(
        "This integrated bioinformatics platform streamlines structure-based and ligand-based drug design. "
        "Fetch chemical structures from PubChem, evaluate binding affinities using AutoDock Vina, and predict "
        "pharmacokinetic, drug-likeness, and toxicity properties in one unified workflow."
    )

    st.markdown("---")

    # 4 Core Module Cards
    col1, col2, col3, col4 = st.columns(4)

    with col1:
        st.markdown("""
        <div style="background-color:#f0f4f8; padding:20px; border-radius:10px; border-left:5px solid #1e3c72; min-height:220px;">
            <h4 style="margin-top:0; color:#1e3c72;">🔍 1. Compound Search</h4>
            <p style="font-size:13.5px; color:#333;">
                Search over 300+ FDA-approved medicines and bioactive compounds directly from PubChem. 
                Extract Canonical SMILES, Molecular Formula, Molecular Weight, and IUPAC names in one click.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open Compound Search ➔", use_container_width=True):
            st.switch_page(p_search)

    with col2:
        st.markdown("""
        <div style="background-color:#f0f4f8; padding:20px; border-radius:10px; border-left:5px solid #2a5298; min-height:220px;">
            <h4 style="margin-top:0; color:#2a5298;">🧬 2. AutoDock Vina</h4>
            <p style="font-size:13.5px; color:#333;">
                Perform high-precision receptor-ligand molecular docking powered by the official Scripps Vina engine. 
                Customize binding pocket Grid Box coordinates and export top 9 docked conformations (.pdbqt).
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open AutoDock Vina ➔", use_container_width=True):
            st.switch_page(p_vina)

    with col3:
        st.markdown("""
        <div style="background-color:#f0f4f8; padding:20px; border-radius:10px; border-left:5px solid #0b7285; min-height:220px;">
            <h4 style="margin-top:0; color:#0b7285;">💊 3. SwissADME</h4>
            <p style="font-size:13.5px; color:#333;">
                Evaluate ADME parameters, 2D structures, Lipinski/Ghose/Veber/Egan/Muegge drug-likeness rules, 
                PAINS/Brenk alerts, and generate interactive BOILED-Egg GI vs. BBB permeation plots.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open SwissADME ➔", use_container_width=True):
            st.switch_page(p_adme)

    with col4:
        st.markdown("""
        <div style="background-color:#f0f4f8; padding:20px; border-radius:10px; border-left:5px solid #c92a2a; min-height:220px;">
            <h4 style="margin-top:0; color:#c92a2a;">☠️ 4. ProTox-3.0</h4>
            <p style="font-size:13.5px; color:#333;">
                Predict acute oral toxicity (LD50 & GHS Class 1–6), hepatotoxicity, carcinogenicity, 
                mutagenicity, cytotoxicity, and Tox21 endpoints directly from SMILES or medicine names.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open ProTox-3.0 ➔", use_container_width=True):
            st.switch_page(p_protox)

    st.markdown("---")

    # Quick Workflow Steps
    st.markdown("#### 🔄 Recommended Drug Discovery Workflow")
    w1, w2, w3, w4 = st.columns(4)
    w1.info("**Step 1:** Search compound & extract SMILES")
    w2.info("**Step 2:** Screen ADME & ProTox-3.0 toxicity")
    w3.info("**Step 3:** Dock ligand into target protein")
    w4.info("**Step 4:** Export CSV & PDBQT reports")


# ==========================================
# REGISTER ALL PAGES (IMPORTANT FOR ROUTING)
# ==========================================
p_home = st.Page(home_page, title="Home", icon="🏠", default=True)
p_search = get_page("compound_search.py", "Compound Search", "🔍")
p_vina = get_page("autodock_vina.py", "AutoDock Vina", "🧬")
p_adme = get_page("swissadme.py", "SwissADME", "💊")
p_protox = get_page("protox.py", "ProTox-3.0", "☠️")
p_guide = get_page("user_guide.py", "User Guide", "📖")

pg = st.navigation(
    [p_home, p_search, p_vina, p_adme, p_protox, p_guide],
    position="hidden"
)

# Run active page
pg.run()

import streamlit as st

# Page configuration (hamesha sab se pehle)
st.set_page_config(
    page_title="Molecular Docking & Drug Discovery Portal",
    page_icon="🧬",
    layout="wide"
)

# ==========================================
# HOME PAGE CONTENT FUNCTION
# ==========================================
def home_page():
    from header import render_header
    render_header("🏠 Home")

    st.markdown("### 👋 Welcome to the Computational Drug Discovery Suite")
    st.write(
        "This integrated bioinformatics platform streamlines structure-based and ligand-based drug design. "
        "Fetch chemical structures from PubChem, evaluate binding affinities using AutoDock Vina, and predict "
        "pharmacokinetic & drug-likeness properties in one unified workflow."
    )

    st.markdown("---")

    # 3 Core Module Cards
    col1, col2, col3 = st.columns(3)

    with col1:
        st.markdown("""
        <div style="background-color:#f0f4f8; padding:20px; border-radius:10px; border-left:5px solid #1e3c72; min-height:210px;">
            <h4 style="margin-top:0; color:#1e3c72;">🔍 1. Compound Search</h4>
            <p style="font-size:14px; color:#333;">
                Search over 300+ FDA-approved medicines and bioactive compounds directly from PubChem. 
                Extract Canonical SMILES, Molecular Formula, Molecular Weight, and IUPAC names in one click.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open Compound Search ➔", use_container_width=True):
            st.switch_page("compound_search.py")

    with col2:
        st.markdown("""
        <div style="background-color:#f0f4f8; padding:20px; border-radius:10px; border-left:5px solid #2a5298; min-height:210px;">
            <h4 style="margin-top:0; color:#2a5298;">🧬 2. AutoDock Vina</h4>
            <p style="font-size:14px; color:#333;">
                Perform high-precision receptor-ligand molecular docking powered by the official Scripps Vina engine. 
                Customize binding pocket Grid Box coordinates and export top 9 docked conformations (.pdbqt).
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open AutoDock Vina ➔", use_container_width=True):
            st.switch_page("autodock_vina.py")

    with col3:
        st.markdown("""
        <div style="background-color:#f0f4f8; padding:20px; border-radius:10px; border-left:5px solid #0b7285; min-height:210px;">
            <h4 style="margin-top:0; color:#0b7285;">💊 3. SwissADME Profiler</h4>
            <p style="font-size:14px; color:#333;">
                Evaluate ADME parameters, 2D structures, Lipinski/Ghose/Veber/Egan/Muegge drug-likeness rules, 
                PAINS/Brenk alerts, and generate interactive BOILED-Egg GI vs. BBB permeation plots.
            </p>
        </div>
        """, unsafe_allow_html=True)
        if st.button("Open SwissADME ➔", use_container_width=True):
            st.switch_page("swissadme.py")

    st.markdown("---")

    # Quick Workflow Steps
    st.markdown("#### 🔄 Recommended Drug Discovery Workflow")
    w1, w2, w3, w4 = st.columns(4)
    w1.info("**Step 1:** Search compound & extract SMILES")
    w2.info("**Step 2:** Screen ADME & drug-likeness")
    w3.info("**Step 3:** Dock ligand into target protein")
    w4.info("**Step 4:** Export CSV & PDBQT reports")


# ==========================================
# REGISTER ALL PAGES (IMPORTANT FOR ROUTING)
# ==========================================
pg = st.navigation(
    [
        st.Page(home_page, title="Home", icon="🏠", default=True),
        st.Page("compound_search.py", title="Compound Search", icon="🔍"),
        st.Page("autodock_vina.py", title="AutoDock Vina", icon="🧬"),
        st.Page("swissadme.py", title="SwissADME", icon="💊"),
        st.Page("user_guide.py", title="User Guide", icon="📖"),
    ],
    position="hidden"  # Default sidebar ko chhupa kar hamara apna top header dikhayega
)

pg.run()

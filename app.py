import streamlit as st

def render_header(active_page):
    # Hide default Streamlit sidebar so only our top header menu shows
    st.markdown("""
        <style>
        [data-testid="stSidebar"] { display: none; }
        [data-testid="collapsedControl"] { display: none; }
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

    # Top Navigation Buttons
    pages = {
        "🔍 Compound Search": "app.py",
        "🧬 AutoDock Vina": "autodock_vina.py",
        "💊 SwissADME": "swissadme.py",
        "📖 User Guide": "user_guide.py"
    }

    cols = st.columns(len(pages))
    for idx, (label, file_path) in enumerate(pages.items()):
        with cols[idx]:
            btn_type = "primary" if label == active_page else "secondary"
            if st.button(label, type=btn_type, use_container_width=True):
                if label != active_page:
                    st.switch_page(file_path)

    st.divider()

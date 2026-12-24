import os
import pubchempy as pcp
import pandas as pd
import streamlit as st

# ==========================================
# TOP HEADER, PAGE PADDING & NAVIGATION BAR
# ==========================================
st.markdown("""
    <style>
    /* Default sidebar hide karein */
    [data-testid="stSidebar"] { display: none; }
    [data-testid="collapsedControl"] { display: none; }

    /* Page ki top aur side padding set karein taake upar se kuch na kate */
    .block-container {
        padding-top: 2.5rem !important;
        padding-bottom: 2rem !important;
        padding-left: 2rem !important;
        padding-right: 2rem !important;
        max-width: 100% !important;
    }

    /* Blue Header Banner */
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

    /* Buttons ka text katne se bachane ke liye */
    div.stButton > button {
        white-space: nowrap !important;
        padding: 0.45rem 0.6rem !important;
        font-size: 14px !important;
    }
    </style>
    <div class="top-header">
        <h1>🧬 Molecular Docking & Drug Discovery Portal</h1>
        <p>Select a module from the top menu to extract SMILES, run AutoDock Vina, or perform SwissADME analysis</p>
    </div>
""", unsafe_allow_html=True)

menu_items = [
    ("🏠 Home", "app.py"),
    ("🔍 Compound Search", "compound_search.py"),
    ("🧬 AutoDock Vina", "autodock_vina.py"),
    ("💊 SwissADME", "swissadme.py"),
    ("📖 User Guide", "user_guide.py"),
]

cols = st.columns(len(menu_items))
for idx, (label, file_path) in enumerate(menu_items):
    with cols[idx]:
        btn_type = "primary" if label == "🔍 Compound Search" else "secondary"
        if st.button(label, type=btn_type, use_container_width=True, key=f"nav_cs_{idx}"):
            if label != "🔍 Compound Search":
                if os.path.exists(file_path):
                    st.switch_page(file_path)
                else:
                    st.warning(f"⚠️ `{file_path}` abhi tak upload nahi hui.")

st.divider()

# ==========================================
# COMPREHENSIVE MEDICINE & COMPOUND DICTIONARY
# ==========================================
MEDICINE_LIST = sorted(list(set([
    "Abacavir", "Acarbose", "Acebutolol", "Acetaminophen", "Acetazolamide", "Acetylsalicylic acid",
    "Acyclovir", "Adapalene", "Adenosine", "Albendazole", "Albuterol", "Alendronate", "Alfuzosin",
    "Allopurinol", "Alprazolam", "Amantadine", "Ambrisentan", "Amikacin", "Amiloride", "Amiodarone",
    "Amitriptyline", "Amlodipine", "Amoxicillin", "Ampicillin", "Anastrozole", "Apixaban",
    "Aripiprazole", "Ascorbic acid", "Aspirin", "Atenolol", "Atomoxetine", "Atorvastatin", "Atropine",
    "Azathioprine", "Azithromycin", "Baclofen", "Benazepril", "Benzocaine", "Betahistine",
    "Betamethasone", "Betaxolol", "Bisacodyl", "Bisoprolol", "Bosentan", "Brimonidine",
    "Bromocriptine", "Budesonide", "Bumetanide", "Bupivacaine", "Buprenorphine", "Bupropion",
    "Buspirone", "Caffeine", "Calcitriol", "Candesartan", "Capecitabine", "Captopril",
    "Carbamazepine", "Carbidopa", "Carbimazole", "Carboplatin", "Carvedilol", "Cefaclor",
    "Cefadroxil", "Cefazolin", "Cefdinir", "Cefepime", "Cefixime", "Cefotaxime", "Ceftazidime",
    "Ceftriaxone", "Cefuroxime", "Celecoxib", "Cephalexin", "Cetirizine", "Chloramphenicol",
    "Chlordiazepoxide", "Chloroquine", "Chlorpheniramine", "Chlorpromazine", "Chlorthalidone",
    "Cimetidine", "Ciprofloxacin", "Cisplatin", "Citalopram", "Clarithromycin", "Clindamycin",
    "Clobetasol", "Clomiphene", "Clonazepam", "Clonidine", "Clopidogrel", "Clotrimazole",
    "Clozapine", "Codeine", "Colchicine", "Cyclobenzaprine", "Cyclophosphamide", "Cyclosporine",
    "Dabigatran", "Dapagliflozin", "Dapsone", "Dexamethasone", "Dextromethorphan", "Diazepam",
    "Diclofenac", "Dicyclomine", "Digoxin", "Diltiazem", "Diphenhydramine", "Dipyridamole",
    "Dobutamine", "Domperidone", "Donepezil", "Dopamine", "Dorzolamide", "Doxazosin",
    "Doxepin", "Doxorubicin", "Doxycycline", "Duloxetine", "Empagliflozin", "Enalapril",
    "Epinephrine", "Eplerenone", "Eprosartan", "Erythromycin", "Escitalopram", "Esomeprazole",
    "Estradiol", "Ethambutol", "Etoricoxib", "Ezetimibe", "Famotidine", "Febuxostat",
    "Felodipine", "Fenofibrate", "Fentanyl", "Fexofenadine", "Finasteride", "Flecainide",
    "Fluconazole", "Fluoxetine", "Fluticasone", "Fluvastatin", "Folic acid", "Fosinopril",
    "Furosemide", "Gabapentin", "Galantamine", "Gemfibrozil", "Gentamicin", "Glimepiride",
    "Glipizide", "Glyburide", "Haloperidol", "Heparin", "Hydralazine", "Hydrochlorothiazide",
    "Hydrocortisone", "Hydroxychloroquine", "Hydroxyzine", "Ibuprofen", "Imatinib", "Indapamide",
    "Indomethacin", "Irbesartan", "Isoniazid", "Isosorbide dinitrate", "Isosorbide mononitrate",
    "Isotretinoin", "Isradipine", "Itraconazole", "Ivabradine", "Ivermectin", "Ketoconazole",
    "Ketoprofen", "Ketorolac", "Labetalol", "Lactulose", "Lamivudine", "Lamotrigine",
    "Lansoprazole", "Latanoprost", "Letrozole", "Levetiracetam", "Levocetirizine", "Levodopa",
    "Levofloxacin", "Levothyroxine", "Lidocaine", "Linagliptin", "Linezolid", "Lisinopril",
    "Lithium", "Loperamide", "Loratadine", "Lorazepam", "Losartan", "Lovastatin", "Macitentan",
    "Mannitol", "Mebendazole", "Meclizine", "Mefenamic acid", "Meloxicam", "Memantine",
    "Metamizole", "Metformin", "Methadone", "Methimazole", "Methotrexate", "Methyldopa",
    "Methylphenidate", "Methylprednisolone", "Metoclopramide", "Metolazone", "Metoprolol",
    "Metronidazole", "Miconazole", "Midazolam", "Minoxidil", "Mirtazapine", "Misoprostol",
    "Moexipril", "Montelukast", "Morphine", "Moxifloxacin", "Nabumetone", "Nadolol", "Naloxone",
    "Naltrexone", "Naproxen", "Nebivolol", "Neomycin", "Niacin", "Nicardipine", "Nicotine",
    "Nifedipine", "Nimodipine", "Nisoldipine", "Nitrofurantoin", "Nitroglycerin", "Nitroprusside",
    "Norepinephrine", "Norfloxacin", "Nortriptyline", "Nystatin", "Ofloxacin", "Olanzapine",
    "Olmesartan", "Omeprazole", "Ondansetron", "Orlistat", "Oseltamivir", "Oxybutynin",
    "Oxycodone", "Oxymetazoline", "Paclitaxel", "Palbociclib", "Paliperidone", "Panadol",
    "Pantoprazole", "Papaverine", "Paracetamol", "Paroxetine", "Penicillin G", "Penicillin V",
    "Pentoxifylline", "Perindopril", "Phenobarbital", "Phenylephrine", "Phenytoin", "Pilocarpine",
    "Pindolol", "Pioglitazone", "Piroxicam", "Pitavastatin", "Pravastatin", "Prazosin",
    "Prednisolone", "Prednisone", "Pregabalin", "Primidone", "Probenecid", "Procainamide",
    "Progesterone", "Promethazine", "Propafenone", "Propranolol", "Pseudoephedrine",
    "Quetiapine", "Quinapril", "Quinidine", "Quinine", "Rabeprazole", "Ramipril", "Ranitidine",
    "Ranolazine", "Reserpine", "Ribavirin", "Rifampin", "Risperidone", "Rivaroxaban",
    "Rosiglitazone", "Rosuvastatin", "Sacubitril", "Salbutamol", "Salicylic acid", "Salmeterol",
    "Sertraline", "Sildenafil", "Simvastatin", "Sitagliptin", "Sodium nitroprusside", "Sotalol",
    "Spironolactone", "Sucralfate", "Sulfamethoxazole", "Sulfasalazine", "Sumatriptan",
    "Tacrolimus", "Tadalafil", "Tamoxifen", "Tamsulosin", "Telmisartan", "Terazosin",
    "Terbinafine", "Testosterone", "Tetracycline", "Theophylline", "Thiamine", "Timolol",
    "Tizanidine", "Topiramate", "Torsemide", "Tramadol", "Trandolapril", "Tranexamic acid",
    "Trazodone", "Tretinoin", "Triamcinolone", "Triamterene", "Trimethoprim", "Valacyclovir",
    "Valproic acid", "Valsartan", "Vancomycin", "Venlafaxine", "Verapamil", "Warfarin", "Zolpidem"
])))

# ==========================================
# MODULE 1: COMPOUND SEARCH (AUTO-SEARCH ON SELECT)
# ==========================================
def clear_search_and_table():
    st.session_state.history_compounds = []
    st.session_state["on_type_dropdown"] = None
    st.session_state["last_auto_searched"] = None

st.subheader("🔍 Compound Search & SMILES Extractor")
st.caption("Click the box below and start typing (e.g., 'pa', 'ca', 'lo') — selecting any suggestion automatically fetches its data.")

if "history_compounds" not in st.session_state:
    st.session_state.history_compounds = []
if "last_auto_searched" not in st.session_state:
    st.session_state.last_auto_searched = None

col_box, col_btn, col_clr = st.columns([4.0, 0.9, 0.9])

with col_box:
    selected_med = st.selectbox(
        "🔎 Medicine Name:",
        options=MEDICINE_LIST,
        index=None,
        placeholder="Type medicine name (e.g. pa, cap, los)...",
        label_visibility="collapsed",
        key="on_type_dropdown"
    )

with col_btn:
    search_clicked = st.button("🔎 Search", type="primary", use_container_width=True)

with col_clr:
    st.button("🧹 Clear", on_click=clear_search_and_table, use_container_width=True)

# Trigger automatically when a new option is selected OR when Search button is clicked
auto_triggered = bool(selected_med and selected_med != st.session_state.last_auto_searched)

if auto_triggered or search_clicked:
    if not selected_med:
        st.warning("Please type and select a medicine from the dropdown list first.")
    else:
        q = selected_med.strip()
        st.session_state.last_auto_searched = selected_med
        lookup_name = "Paracetamol" if q.lower() == "panadol" else q

        with st.spinner(f"Fetching SMILES & chemical data for '{q}'..."):
            try:
                compounds = pcp.get_compounds(lookup_name, "name")
                if compounds:
                    comp = compounds[0]
                    cid = comp.cid or "N/A"
                    smi = comp.canonical_smiles or comp.isomeric_smiles or ""
                    mf = comp.molecular_formula or "N/A"
                    mw = comp.molecular_weight or "N/A"
                    iupac = comp.iupac_name or "N/A"

                    st.session_state.history_compounds = [
                        row for row in st.session_state.history_compounds
                        if row["Medicine / Query"].lower() != q.lower()
                    ]
                    st.session_state.history_compounds.append({
                        "Medicine / Query": q,
                        "Compound CID": cid,
                        "Molecular Formula": mf,
                        "MW (g/mol)": mw,
                        "Canonical SMILES": smi,
                        "IUPAC Name": iupac
                    })
                    st.success(f"✅ `{q}` extracted successfully!")
                else:
                    st.error(f"❌ No exact chemical record found for `{q}`.")
            except Exception as e:
                st.error(f"⚠️ Error fetching `{q}`: {str(e)}")

if st.session_state.history_compounds:
    st.divider()
    df_compounds = pd.DataFrame(st.session_state.history_compounds)
    st.markdown("#### 📋 Extracted Compound Results")
    st.dataframe(df_compounds, use_container_width=True)

    p_col1, p_col2, _ = st.columns([1.6, 1.2, 2.5])
    with p_col1:
        if st.button("💊 Send SMILES to SwissADME Tab", type="primary"):
            batch = "\n".join([
                f"{r['Canonical SMILES']} {r['Medicine / Query'].replace(' ', '_')}"
                for r in st.session_state.history_compounds if r["Canonical SMILES"]
            ])
            st.session_state.smiles_box = batch
            if os.path.exists("swissadme.py"):
                st.switch_page("swissadme.py")
            else:
                st.success("✅ SMILES loaded! Click on '💊 SwissADME' tab at the top and press 'Run!'.")
    with p_col2:
        compound_csv = df_compounds.to_csv(index=False).encode("utf-8")
        st.download_button(
            label="📥 Download CSV",
            data=compound_csv,
            file_name="extracted_compounds.csv",
            mime="text/csv"
        )

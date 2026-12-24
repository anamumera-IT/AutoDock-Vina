import gc
import os
import socket
import pubchempy as pcp
import pandas as pd
import streamlit as st

# Prevent PubChem network calls from hanging indefinitely
socket.setdefaulttimeout(15)

# ==========================================
# COMPREHENSIVE MEDICINE & COMPOUND DICTIONARY
# ==========================================
@st.cache_resource
def get_medicine_list():
    return sorted(list(set([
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

MEDICINE_LIST = get_medicine_list()

@st.cache_data(ttl=3600, max_entries=50, show_spinner=False)
def fetch_pubchem_compound(lookup_name):
    compounds = pcp.get_compounds(lookup_name, "name")
    if not compounds:
        return None
    comp = compounds[0]
    data = {
        "cid": comp.cid or "N/A",
        "smiles": comp.canonical_smiles or comp.isomeric_smiles or "",
        "formula": comp.molecular_formula or "N/A",
        "mw": comp.molecular_weight or "N/A",
        "iupac": comp.iupac_name or "N/A",
    }
    del compounds, comp
    gc.collect()
    return data

# ==========================================
# MODULE 1: COMPOUND SEARCH (AUTO-SEARCH ON SELECT / ENTER)
# ==========================================
def clear_search_and_table():
    st.session_state.history_compounds = []
    st.session_state["on_type_dropdown"] = None
    st.session_state["last_auto_searched"] = None
    gc.collect()

st.caption("Click the box below and start typing (e.g., 'pa', 'ca', 'lo') — selecting any suggestion or pressing Enter automatically fetches its data.")

if "history_compounds" not in st.session_state:
    st.session_state.history_compounds = []
if "last_auto_searched" not in st.session_state:
    st.session_state.last_auto_searched = None

col_box, col_clr = st.columns([5.0, 1.0])

with col_box:
    try:
        selected_med = st.selectbox(
            "🔎 Medicine Name:",
            options=MEDICINE_LIST,
            index=None,
            placeholder="Type medicine name (e.g. pa, cap, los) and select or press Enter...",
            label_visibility="collapsed",
            accept_new_options=True,
            key="on_type_dropdown"
        )
    except TypeError:
        selected_med = st.selectbox(
            "🔎 Medicine Name:",
            options=MEDICINE_LIST,
            index=None,
            placeholder="Type medicine name (e.g. pa, cap, los) and select...",
            label_visibility="collapsed",
            key="on_type_dropdown"
        )

with col_clr:
    st.button("🧹 Clear", on_click=clear_search_and_table, use_container_width=True)

if selected_med and selected_med != st.session_state.last_auto_searched:
    q = selected_med.strip()
    st.session_state.last_auto_searched = selected_med
    lookup_name = "Paracetamol" if q.lower() == "panadol" else q

    with st.spinner(f"Fetching SMILES & chemical data for '{q}'..."):
        try:
            comp_data = fetch_pubchem_compound(lookup_name)
            if comp_data:
                st.session_state.history_compounds = [
                    row for row in st.session_state.history_compounds
                    if row["Medicine / Query"].lower() != q.lower()
                ]
                st.session_state.history_compounds.append({
                    "Medicine / Query": q,
                    "Compound CID": comp_data["cid"],
                    "Molecular Formula": comp_data["formula"],
                    "MW (g/mol)": comp_data["mw"],
                    "Canonical SMILES": comp_data["smiles"],
                    "IUPAC Name": comp_data["iupac"]
                })
                if len(st.session_state.history_compounds) > 30:
                    st.session_state.history_compounds = st.session_state.history_compounds[-30:]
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

    p_col1, p_col2, p_col3, _ = st.columns([1.6, 1.6, 1.2, 1.8])
    with p_col1:
        if st.button("💊 Send to SwissADME", type="primary", use_container_width=True):
            batch = "\n".join([
                f"{r['Canonical SMILES']} {r['Medicine / Query'].replace(' ', '_')}"
                for r in st.session_state.history_compounds if r["Canonical SMILES"]
            ])
            st.session_state.smiles_box = batch
            gc.collect()
            if os.path.exists("swissadme.py"):
                st.switch_page("swissadme.py")
            else:
                st.success("✅ SMILES loaded into SwissADME!")
    with p_col2:
        if st.button("☠️ Send to ProTox-3.0", use_container_width=True):
            batch = "\n".join([
                f"{r['Canonical SMILES']} {r['Medicine / Query'].replace(' ', '_')}"
                for r in st.session_state.history_compounds if r["Canonical SMILES"]
            ])
            st.session_state.tox_smiles_box = batch
            gc.collect()
            if os.path.exists("protox.py"):
                st.switch_page("protox.py")
            else:
                st.success("✅ SMILES loaded into ProTox-3.0!")
    with p_col3:
        compound_csv = df_compounds.to_csv(index=False).encode("utf-8")
        st.download_button(
            label="📥 Download CSV",
            data=compound_csv,
            file_name="extracted_compounds.csv",
            mime="text/csv",
            use_container_width=True
        )

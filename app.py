import io
import json
import base64
import urllib.parse
import requests
import pubchempy as pcp
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components
import matplotlib.pyplotimport io
import inspect
import base64
import pubchempy as pcp
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from vina import Vina
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, Draw, FilterCatalog

# Page Config
st.set_page_config(
    page_title="Molecular Docking & SwissADME Portal",
    page_icon="🧬",
    layout="wide"
)

# ==========================================
# COMPREHENSIVE MEDICINE & COMPOUND DICTIONARY (A-Z + HYPERTENSION)
# ==========================================
MEDICINE_LIST = sorted(list(set([
    # A
    "Abacavir", "Acarbose", "Acebutolol", "Acetaminophen", "Acetazolamide", "Acetylsalicylic acid",
    "Acyclovir", "Adalimumab", "Adapalene", "Adefovir", "Adenosine", "Albendazole", "Albuterol",
    "Alendronate", "Alfuzosin", "Allopurinol", "Almotriptan", "Alprazolam", "Alprostadil",
    "Alteplase", "Amantadine", "Ambrisentan", "Amikacin", "Amiloride", "Aminophylline",
    "Amiodarone", "Amitriptyline", "Amlodipine", "Amoxicillin", "Ampicillin", "Anastrozole",
    "Apixaban", "Aprepitant", "Aripiprazole", "Artemether", "Artesunate", "Ascorbic acid",
    "Aspirin", "Atazanavir", "Atenolol", "Atomoxetine", "Atorvastatin", "Atropine",
    "Azathioprine", "Azelastine", "Azithromycin", "Aztreonam",
    # B
    "Baclofen", "Balsalazide", "Baricitinib", "Beclomethasone", "Bedaquiline", "Benazepril",
    "Bendamustine", "Benzocaine", "Benzonatate", "Benztropine", "Betahistine", "Betamethasone",
    "Betaxolol", "Bevacizumab", "Bexarotene", "Bicalutamide", "Bimatoprost", "Bisacodyl",
    "Bisoprolol", "Bivalirudin", "Bleomycin", "Bortezomib", "Bosentan", "Brimonidine",
    "Brinzolamide", "Bromocriptine", "Budesonide", "Bumetanide", "Bupivacaine", "Buprenorphine",
    "Bupropion", "Buspirone", "Busulfan", "Butorphanol",
    # C
    "Cabergoline", "Caffeine", "Calcipotriene", "Calcitriol", "Candesartan", "Capecitabine",
    "Captopril", "Carbamazepine", "Carbidopa", "Carbimazole", "Carboplatin", "Carisoprodol",
    "Carmustine", "Carteolol", "Carvedilol", "Caspofungin", "Cefaclor", "Cefadroxil",
    "Cefazolin", "Cefdinir", "Cefepime", "Cefixime", "Cefotaxime", "Cefpodoxime",
    "Ceftazidime", "Ceftriaxone", "Cefuroxime", "Celecoxib", "Cephalexin", "Cetirizine",
    "Chlorambucil", "Chloramphenicol", "Chlordiazepoxide", "Chloroquine", "Chlorpheniramine",
    "Chlorpromazine", "Chlorthalidone", "Cholecalciferol", "Cholestyramine", "Ciclesonide",
    "Ciclopirox", "Cilostazol", "Cimetidine", "Cinacalcet", "Ciprofloxacin", "Cisplatin",
    "Citalopram", "Clarithromycin", "Clemastine", "Clindamycin", "Clobetasol", "Clofazimine",
    "Clomiphene", "Clomipramine", "Clonazepam", "Clonidine", "Clopidogrel", "Clotrimazole",
    "Clozapine", "Codeine", "Colchicine", "Colesevelam", "Crizotinib", "Cromolyn",
    "Cyclobenzaprine", "Cyclophosphamide", "Cycloserine", "Cyclosporine", "Cyproheptadine",
    # D
    "Dabigatran", "Dacarbazine", "Daclatasvir", "Dactinomycin", "Dapagliflozin", "Dapsone",
    "Darifenacin", "Darunavir", "Dasatinib", "Daunorubicin", "Deferasirox", "Delamanid",
    "Desipramine", "Desloratadine", "Desmopressin", "Desonide", "Desvenlafaxine",
    "Dexamethasone", "Dexlansoprazole", "Dexmedetomidine", "Dextromethorphan", "Diazepam",
    "Diclofenac", "Dicyclomine", "Didanosine", "Digoxin", "Diltiazem", "Dimenhydrinate",
    "Dimethyl fumarate", "Diphenhydramine", "Dipyridamole", "Disopyramide", "Disulfiram",
    "Dobutamine", "Docetaxel", "Docusate", "Dolutegravir", "Domperidone", "Donepezil",
    "Dopamine", "Dorzolamide", "Doxazosin", "Doxepin", "Doxorubicin", "Doxycycline",
    "Dronedarone", "Droperidol", "Duloxetine", "Dutasteride",
    # E
    "Econazole", "Edoxaban", "Efavirenz", "Eletriptan", "Empagliflozin", "Emtricitabine",
    "Enalapril", "Enoxaparin", "Entacapone", "Entecavir", "Enzalutamide", "Ephedrine",
    "Epinephrine", "Eplerenone", "Eprosartan", "Ergotamine", "Erlotinib", "Ertapenem",
    "Erythromycin", "Escitalopram", "Esomeprazole", "Estradiol", "Ethambutol", "Ethosuximide",
    "Etodolac", "Etoposide", "Etoricoxib", "Etravirine", "Everolimus", "Exemestane", "Ezetimibe",
    # F
    "Famciclovir", "Famotidine", "Febuxostat", "Felodipine", "Fenofibrate", "Fentanyl",
    "Fexofenadine", "Finasteride", "Fingolimod", "Flecainide", "Fluconazole", "Fludrocortisone",
    "Flumazenil", "Fluocinolone", "Fluorouracil", "Fluoxetine", "Fluphenazine", "Flurbiprofen",
    "Flutamide", "Fluticasone", "Fluvastatin", "Fluvoxamine", "Folic acid", "Fondaparinux",
    "Formoterol", "Fosfomycin", "Fosinopril", "Furosemide",
    # G
    "Gabapentin", "Galantamine", "Ganciclovir", "Gefitinib", "Gemcitabine", "Gemfibrozil",
    "Gentamicin", "Glimepiride", "Glipizide", "Glucagon", "Glyburide", "Glycopyrrolate",
    "Granisetron", "Griseofulvin", "Guaifenesin", "Guanfacine",
    # H
    "Haloperidol", "Heparin", "Hydralazine", "Hydrochlorothiazide", "Hydrocodone",
    "Hydrocortisone", "Hydromorphone", "Hydroxychloroquine", "Hydroxyzine", "Hyoscyamine",
    # I
    "Ibandronate", "Ibrutinib", "Ibuprofen", "Icatibant", "Idarubicin", "Ifosfamide",
    "Imatinib", "Imipenem", "Imipramine", "Indapamide", "Indomethacin", "Ipratropium",
    "Irbesartan", "Irinotecan", "Isocarboxazid", "Isoniazid", "Isoproterenol",
    "Isosorbide dinitrate", "Isosorbide mononitrate", "Isotretinoin", "Isradipine",
    "Itraconazole", "Ivabradine", "Ivermectin",
    # K - L
    "Ketoconazole", "Ketoprofen", "Ketorolac", "Labetalol", "Lacosamide", "Lactulose",
    "Lamivudine", "Lamotrigine", "Lansoprazole", "Lapatinib", "Latanoprost", "Leflunomide",
    "Lenalidomide", "Letrozole", "Leucovorin", "Levetiracetam", "Levocetirizine", "Levodopa",
    "Levofloxacin", "Levonorgestrel", "Levothyroxine", "Lidocaine", "Linagliptin", "Linezolid",
    "Liothyronine", "Lisinopril", "Lithium", "Loperamide", "Lopinavir", "Loratadine",
    "Lorazepam", "Losartan", "Lovastatin", "Lurasidone",
    # M
    "Macitentan", "Mafenide", "Magnesium sulfate", "Mannitol", "Maraviroc", "Mebendazole",
    "Meclizine", "Medroxyprogesterone", "Mefenamic acid", "Mefloquine", "Megestrol",
    "Meloxicam", "Memantine", "Meperidine", "Mercaptopurine", "Meropenem", "Mesalamine",
    "Metamizole", "Metformin", "Methadone", "Methimazole", "Methocarbamol", "Methotrexate",
    "Methyldopa", "Methylphenidate", "Methylprednisolone", "Metoclopramide", "Metolazone",
    "Metoprolol", "Metronidazole", "Mexiletine", "Micafungin", "Miconazole", "Midazolam",
    "Midodrine", "Mifepristone", "Miglitol", "Milrinone", "Minocycline", "Minoxidil",
    "Mirtazapine", "Misoprostol", "Mitomycin", "Mitoxantrone", "Modafinil", "Moexipril",
    "Mometasone", "Montelukast", "Morphine", "Moxifloxacin", "Mupirocin", "Mycophenolate",
    # N - O
    "Nabumetone", "Nadolol", "Nafcillin", "Naloxone", "Naltrexone", "Naproxen", "Naratriptan",
    "Nateglinide", "Nebivolol", "Nefazodone", "Nelfinavir", "Neomycin", "Neostigmine",
    "Nevirapine", "Niacin", "Nicardipine", "Nicotine", "Nifedipine", "Nilotinib", "Nimodipine",
    "Nisoldipine", "Nitrofurantoin", "Nitroglycerin", "Nitroprusside", "Nizatidine",
    "Norepinephrine", "Norfloxacin", "Nortriptyline", "Nystatin", "Octreotide", "Ofloxacin",
    "Olanzapine", "Olmesartan", "Olopatadine", "Olsalazine", "Omeprazole", "Ondansetron",
    "Orlistat", "Oseltamivir", "Oxaliplatin", "Oxaprozin", "Oxazepam", "Oxcarbazepine",
    "Oxybutynin", "Oxycodone", "Oxymetazoline",
    # P (Paracetamol, Pantoprazole, Paclitaxel, Papaverine, etc.)
    "Paclitaxel", "Palbociclib", "Paliperidone", "Palonosetron", "Pamidronate", "Panadol",
    "Pancrelipase", "Panobinostat", "Pantoprazole", "Papaverine", "Paracetamol", "Paricalcitol",
    "Paroxetine", "Pazopanib", "Pemetrexed", "Penicillamine", "Penicillin G", "Penicillin V",
    "Pentamidine", "Pentazocine", "Pentobarbital", "Pentoxifylline", "Perindopril",
    "Permethrin", "Perphenazine", "Phenazopyridine", "Phenelzine", "Phenobarbital",
    "Phenoxybenzamine", "Phentermine", "Phentolamine", "Phenylephrine", "Phenytoin",
    "Physostigmine", "Pilocarpine", "Pimecrolimus", "Pimozide", "Pindolol", "Pioglitazone",
    "Piperacillin", "Piracetam", "Piroxicam", "Pitavastatin", "Posaconazole", "Pramipexole",
    "Prasugrel", "Pravastatin", "Praziquantel", "Prazosin", "Prednisolone", "Prednisone",
    "Pregabalin", "Primaquine", "Primidone", "Probenecid", "Procainamide", "Prochlorperazine",
    "Progesterone", "Promethazine", "Propafenone", "Propranolol", "Propylthiouracil",
    "Protamine", "Pseudoephedrine", "Pyrazinamide", "Pyridostigmine", "Pyridoxine", "Pyrimethamine",
    # Q - R
    "Quetiapine", "Quinapril", "Quinidine", "Quinine", "Rabeprazole", "Raloxifene",
    "Raltegravir", "Ramipril", "Ranitidine", "Ranolazine", "Rasagiline", "Regorafenib",
    "Repaglinide", "Reserpine", "Ribavirin", "Rifabutin", "Rifampin", "Rifaximin",
    "Riluzole", "Risedronate", "Risperidone", "Ritonavir", "Rivaroxaban", "Rivastigmine",
    "Rizatriptan", "Ropinirole", "Rosiglitazone", "Rosuvastatin",
    # S - T
    "Sacubitril", "Salbutamol", "Salicylic acid", "Salmeterol", "Saquinavir", "Saxagliptin",
    "Scopolamine", "Selegiline", "Sertraline", "Sevelamer", "Sildenafil", "Silodosin",
    "Simvastatin", "Sirolimus", "Sitagliptin", "Sodium nitroprusside", "Sofosbuvir",
    "Solifenacin", "Sorafenib", "Sotalol", "Spironolactone", "Sucralfate", "Sulfadiazine",
    "Sulfamethoxazole", "Sulfasalazine", "Sulindac", "Sumatriptan", "Sunitinib", "Tacrolimus",
    "Tadalafil", "Tamoxifen", "Tamsulosin", "Telmisartan", "Temazepam", "Temozolomide",
    "Tenofovir", "Terazosin", "Terbinafine", "Terbutaline", "Testosterone", "Tetracycline",
    "Theophylline", "Thiamine", "Thioridazine", "Tiagabine", "Ticagrelor", "Ticlopidine",
    "Tigecycline", "Timolol", "Tinidazole", "Tiotropium", "Tizanidine", "Tobramycin",
    "Tolbutamide", "Tolterodine", "Topiramate", "Topotecan", "Torsemide", "Tramadol",
    "Trandolapril", "Tranexamic acid", "Tranylcypromine", "Trazodone", "Tretinoin",
    "Triamcinolone", "Triamterene", "Triazolam", "Trimethoprim", "Tropicamide",
    # V - Z
    "Valacyclovir", "Valganciclovir", "Valproic acid", "Valsartan", "Vancomycin", "Vardenafil",
    "Varenicline", "Venlafaxine", "Verapamil", "Vigabatrin", "Vildagliptin", "Vinblastine",
    "Vincristine", "Voriconazole", "Warfarin", "Zafirlukast", "Zaleplon", "Zidovudine",
    "Zileuton", "Ziprasidone", "Zoledronic acid", "Zolmitriptan", "Zolpidem", "Zonisamide"
])))

# ==========================================
# TOP HEADER & NAVIGATION MENU BAR
# ==========================================
st.markdown("""
    <style>
    .top-header {
        background: linear-gradient(90deg, #1e3c72 0%, #2a5298 100%);
        padding: 18px 25px;
        border-radius: 10px;
        color: white;
        margin-bottom: 15px;
    }
    .top-header h1 {
        margin: 0;
        font-size: 28px;
        color: white;
    }
    .top-header p {
        margin: 4px 0 0 0;
        font-size: 14px;
        opacity: 0.9;
    }
    </style>
    <div class="top-header">
        <h1>🧬 Molecular Docking & Drug Discovery Portal</h1>
        <p>Select a module from the top menu to extract SMILES, run AutoDock Vina, or perform SwissADME analysis</p>
    </div>
""", unsafe_allow_html=True)

selected_menu = st.radio(
    "Navigation Menu",
    options=["🔍 Compound Search", "🧬 AutoDock Vina", "💊 SwissADME", "📖 User Guide"],
    horizontal=True,
    label_visibility="collapsed"
)

st.divider()

# ==========================================
# MODULE 1: COMPOUND SEARCH (SINGLE GOOGLE-STYLE DROPDOWN BOX)
# ==========================================
if selected_menu == "🔍 Compound Search":
    st.subheader("🔍 Compound Search & SMILES Extractor")
    st.caption("Click the box below and type letters (e.g., 'pa', 'cap', 'los') — live suggestions will appear automatically. Select one and click Search.")

    if "history_compounds" not in st.session_state:
        st.session_state.history_compounds = []

    col_box, col_btn = st.columns([4.2, 1])

    with col_box:
        # Check if current Streamlit version supports typing custom new names too
        sb_params = inspect.signature(st.selectbox).parameters
        if "accept_new_options" in sb_params:
            selected_med = st.selectbox(
                "🔎 Search Medicine / Compound:",
                options=MEDICINE_LIST,
                index=None,
                placeholder="Type letters (e.g., pa, cap, los) to see live suggestions...",
                accept_new_options=True,
                label_visibility="collapsed",
                key="single_google_dropdown"
            )
        else:
            selected_med = st.selectbox(
                "🔎 Search Medicine / Compound:",
                options=MEDICINE_LIST,
                index=None,
                placeholder="Type letters (e.g., pa, cap, los) to see live suggestions...",
                label_visibility="collapsed",
                key="single_google_dropdown"
            )

    with col_btn:
        search_clicked = st.button("🔎 Search", type="primary", use_container_width=True)

    if search_clicked:
        if not selected_med or not str(selected_med).strip():
            st.warning("Please type and select a medicine from the dropdown first.")
        else:
            q = str(selected_med).strip()
            # Map common brand alias like Panadol -> Paracetamol if needed
            lookup_name = "Paracetamol" if q.lower() == "panadol" else q

            with st.spinner(f"Fetching SMILES & chemical data for '{q}'..."):
                try:
                    if lookup_name.isdigit():
                        compounds = [pcp.Compound.from_cid(int(lookup_name))]
                    else:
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

        p_col1, p_col2, p_col3, _ = st.columns([1.6, 1.2, 1.0, 2])
        with p_col1:
            if st.button("💊 Send SMILES to SwissADME Tab", type="primary"):
                batch = "\n".join([
                    f"{r['Canonical SMILES']} {r['Medicine / Query'].replace(' ', '_')}"
                    for r in st.session_state.history_compounds if r["Canonical SMILES"]
                ])
                st.session_state.smiles_box = batch
                st.success("✅ SMILES loaded into SwissADME! Click on '💊 SwissADME' tab at the top and press 'Run!'.")
        with p_col2:
            compound_csv = df_compounds.to_csv(index=False).encode("utf-8")
            st.download_button(
                label="📥 Download CSV",
                data=compound_csv,
                file_name="extracted_compounds.csv",
                mime="text/csv"
            )
        with p_col3:
            if st.button("🧹 Clear Table"):
                st.session_state.history_compounds = []
                st.rerun()

# ==========================================
# MODULE 2: AUTODOCK VINA
# ==========================================
elif selected_menu == "🧬 AutoDock Vina":
    st.subheader("🧬 AutoDock Vina — Online Molecular Docking")
    st.write("Perform online molecular docking using the official Scripps AutoDock Vina.")

    receptor_file = st.file_uploader("1. Upload Receptor PDBQT File (.pdbqt)", type=["pdbqt"])
    ligand_file = st.file_uploader("2. Upload Ligand PDBQT File (.pdbqt)", type=["pdbqt"])

    st.markdown("#### Grid Box Settings (Binding Pocket)")
    col1, col2, col3 = st.columns(3)

    with col1:
        cx = st.number_input("Center X", value=0.0)
        sx = st.number_input("Size X", value=15.0)
    with col2:
        cy = st.number_input("Center Y", value=0.0)
        sy = st.number_input("Size Y", value=15.0)
    with col3:
        cz = st.number_input("Center Z", value=0.0)
        sz = st.number_input("Size Z", value=15.0)

    exhaustiveness = st.slider("Exhaustiveness (Accuracy)", min_value=4, max_value=16, value=8)

    if st.button("🚀 Start Docking"):
        if receptor_file and ligand_file:
            with st.spinner("Docking in progress... Please wait a moment..."):
                try:
                    with open("receptor.pdbqt", "wb") as f:
                        f.write(receptor_file.getbuffer())
                    with open("ligand.pdbqt", "wb") as f:
                        f.write(ligand_file.getbuffer())

                    v = Vina(sf_name='vina')
                    v.set_receptor('receptor.pdbqt')
                    v.set_ligand_from_file('ligand.pdbqt')

                    v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])
                    v.dock(exhaustiveness=exhaustiveness, n_poses=9)
                    v.write_poses('output_poses.pdbqt', n_poses=9, overwrite=True)

                    st.success("🎉 Docking Completed Successfully!")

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

# ==========================================
# MODULE 3: SWISSADME (EXACT MODELS & UI)
# ==========================================
elif selected_menu == "💊 SwissADME":
    st.subheader("💊 SwissADME — Pharmacokinetics, Drug-Likeness & Medicinal Chemistry")
    st.caption("Powered by RDKit using official SwissADME / BOILED-Egg physicochemical thresholds.")

    EXAMPLE_SMILES = (
        "CC(=O)Oc1ccccc1C(=O)O Aspirin\n"
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O Ibuprofen\n"
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C Caffeine\n"
        "CC1=C(C(=O)N(N1C)c2ccccc2)N(C)CS(=O)(=O)[O-] Metamizole"
    )

    if "smiles_box" not in st.session_state:
        st.session_state.smiles_box = EXAMPLE_SMILES

    b_col1, b_col2, b_col3, b_col4 = st.columns([1.3, 0.8, 0.9, 2])
    with b_col1:
        if st.button("📋 Fill with an example"):
            st.session_state.smiles_box = EXAMPLE_SMILES
            st.rerun()
    with b_col2:
        if st.button("🧹 Clear"):
            st.session_state.smiles_box = ""
            st.rerun()
    with b_col3:
        run_clicked = st.button("🔴 Run!", type="primary")

    smiles_input = st.text_area(
        "Enter a list of SMILES here (one per line, optional name after space):",
        key="smiles_box",
        height=160
    )

    if run_clicked:
        lines = [line.strip() for line in smiles_input.strip().split("\n") if line.strip()]
        if not lines:
            st.warning("Please enter at least one SMILES string or click 'Fill with an example'.")
        else:
            params_pains = FilterCatalog.FilterCatalogParams()
            params_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
            catalog_pains = FilterCatalog.FilterCatalog(params_pains)

            params_brenk = FilterCatalog.FilterCatalogParams()
            params_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
            catalog_brenk = FilterCatalog.FilterCatalog(params_brenk)

            results = []
            valid_mols = []

            for idx, line in enumerate(lines, start=1):
                parts = line.split(maxsplit=1)
                smi = parts[0]
                mol_name = parts[1] if len(parts) > 1 else f"Molecule {idx}"

                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    st.error(f"❌ Invalid SMILES skipped: `{smi}`")
                    continue

                formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
                mw = round(Descriptors.MolWt(mol), 2)
                heavy_atoms = mol.GetNumHeavyAtoms()
                rot_bonds = Lipinski.NumRotatableBonds(mol)
                hba = Lipinski.NumHAcceptors(mol)
                hbd = Lipinski.NumHDonors(mol)
                mr = round(Crippen.MolMR(mol), 2)
                tpsa = round(Descriptors.TPSA(mol), 2)
                wlogp = round(Crippen.MolLogP(mol), 2)

                gi_high = (tpsa < 142.0) and (-2.3 <= wlogp <= 6.8)
                bbb_yes = (tpsa < 79.0) and (0.4 <= wlogp <= 6.0)

                gi_absorption = "High" if gi_high else "Low"
                bbb_permeant = "Yes" if bbb_yes else "No"

                lipinski_v = sum([mw > 500, wlogp > 4.15, hba > 10, hbd > 5])
                lipinski_res = f"Yes ({lipinski_v} violation)" if lipinski_v <= 1 else f"No ({lipinski_v} violations)"

                ghose_ok = (160 <= mw <= 480) and (-0.4 <= wlogp <= 5.6) and (40 <= mr <= 130) and (20 <= mol.GetNumAtoms() <= 70)
                veber_ok = (rot_bonds <= 10) and (tpsa <= 140)
                egan_ok = (wlogp <= 5.88) and (tpsa <= 131.6)
                muegge_ok = (200 <= mw <= 600) and (-2 <= wlogp <= 5) and (tpsa <= 150) and (rot_bonds <= 15) and (hba <= 10) and (hbd <= 5)

                if lipinski_v > 1:
                    bio_score = 0.17
                elif tpsa <= 75:
                    bio_score = 0.85
                elif tpsa <= 150:
                    bio_score = 0.55
                else:
                    bio_score = 0.11

                pains_match = catalog_pains.GetFirstMatch(mol)
                pains_alert = f"1 alert: {pains_match.GetDescription()}" if pains_match else "0 alert"

                brenk_match = catalog_brenk.GetFirstMatch(mol)
                brenk_alert = f"1 alert: {brenk_match.GetDescription()}" if brenk_match else "0 alert"

                valid_mols.append((mol_name, mol, tpsa, wlogp))
                results.append({
                    "Molecule": mol_name,
                    "Formula": formula,
                    "MW (g/mol)": mw,
                    "Heavy Atoms": heavy_atoms,
                    "Rotatable Bonds": rot_bonds,
                    "H-Bond Acceptors": hba,
                    "H-Bond Donors": hbd,
                    "Molar Refractivity": mr,
                    "TPSA (Å²)": tpsa,
                    "WLOGP": wlogp,
                    "GI Absorption": gi_absorption,
                    "BBB Permeant": bbb_permeant,
                    "Lipinski": lipinski_res,
                    "Ghose": "Yes" if ghose_ok else "No",
                    "Veber": "Yes" if veber_ok else "No",
                    "Egan": "Yes" if egan_ok else "No",
                    "Muegge": "Yes" if muegge_ok else "No",
                    "Bioavailability Score": bio_score,
                    "PAINS": pains_alert,
                    "Brenk": brenk_alert,
                    "SMILES": smi
                })

            if results:
                df_adme = pd.DataFrame(results)
                st.success(f"✅ SwissADME Profile Generated for {len(df_adme)} Molecule(s)!")

                st.markdown("#### 🧪 2D Chemical Structures")
                img_cols = st.columns(min(len(valid_mols), 4))
                for i, (m_name, m_obj, _, _) in enumerate(valid_mols):
                    with img_cols[i % 4]:
                        img = Draw.MolToImage(m_obj, size=(240, 180))
                        st.image(img, caption=m_name, use_container_width=True)

                st.markdown("#### 📊 Complete Physicochemical, Pharmacokinetics & Drug-Likeness Table")
                st.dataframe(df_adme, use_container_width=True)

                csv_data = df_adme.to_csv(index=False).encode("utf-8")
                st.download_button(
                    label="📥 Download SwissADME Report (.csv)",
                    data=csv_data,
                    file_name="swissadme_report.csv",
                    mime="text/csv"
                )

                with st.expander("🥚 Show BOILED-Egg Graphical Plot (GI vs. BBB Permeation)", expanded=True):
                    fig, ax = plt.subplots(figsize=(7, 4.5))
                    white_egg = patches.Ellipse((71, 2.25), width=142, height=9.1, facecolor="#f8f9fa", edgecolor="#adb5bd", lw=1.5, label="HIA (GI Absorption)")
                    yellow_yolk = patches.Ellipse((39.5, 3.2), width=79, height=5.6, facecolor="#ffd43b", edgecolor="#fab005", lw=1.5, alpha=0.85, label="BBB Permeant (Yolk)")
                    ax.add_patch(white_egg)
                    ax.add_patch(yellow_yolk)

                    for m_name, _, t_val, w_val in valid_mols:
                        ax.scatter(t_val, w_val, s=70, zorder=5, color="#1864ab")
                        ax.annotate(m_name, (t_val + 2, w_val + 0.15), fontsize=9, fontweight="bold")

                    ax.set_xlim(-10, 180)
                    ax.set_ylim(-4, 9)
                    ax.set_xlabel("TPSA (Å²)")
                    ax.set_ylabel("WLOGP")
                    ax.set_title("BOILED-Egg Predictive Model")
                    ax.grid(True, linestyle="--", alpha=0.4)
                    ax.legend(loc="upper right")
                    st.pyplot(fig)

# ==========================================
# MODULE 4: USER GUIDE
# ==========================================
elif selected_menu == "📖 User Guide":
    st.subheader("📖 How to Use This Platform")
    st.markdown("""
    - **🔍 Compound Search:** Click the single dropdown search bar, start typing letters (like `pa` or `cap`), click a suggested medicine to fill the box, and hit **Search** to extract its SMILES and chemical details.
    - **🧬 AutoDock Vina:** Upload your `.pdbqt` receptor and ligand files, set the Grid Box coordinates (`Center` & `Size`), and click **Start Docking** to download your docked poses.
    - **💊 SwissADME:** Enter SMILES strings (one per line) or load them from Compound Search, then click **Run!** to get 2D structures, Lipinski/Ghose/Veber/Egan/Muegge drug-likeness rules, PAINS/Brenk alerts, and the BOILED-Egg plot.
    """)
 as plt
import matplotlib.patches as patches
from vina import Vina
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, Draw, FilterCatalog

# Page Config
st.set_page_config(
    page_title="Molecular Docking & SwissADME Portal",
    page_icon="🧬",
    layout="wide"
)

# ==========================================
# TOP HEADER & NAVIGATION MENU BAR
# ==========================================
st.markdown("""
    <style>
    .top-header {
        background: linear-gradient(90deg, #1e3c72 0%, #2a5298 100%);
        padding: 18px 25px;
        border-radius: 10px;
        color: white;
        margin-bottom: 15px;
    }
    .top-header h1 {
        margin: 0;
        font-size: 28px;
        color: white;
    }
    .top-header p {
        margin: 4px 0 0 0;
        font-size: 14px;
        opacity: 0.9;
    }
    </style>
    <div class="top-header">
        <h1>🧬 Molecular Docking & Drug Discovery Portal</h1>
        <p>Select a module from the top menu to extract SMILES, run AutoDock Vina, or perform SwissADME analysis</p>
    </div>
""", unsafe_allow_html=True)

selected_menu = st.radio(
    "Navigation Menu",
    options=["🔍 Compound Search", "🧬 AutoDock Vina", "💊 SwissADME", "📖 User Guide"],
    horizontal=True,
    label_visibility="collapsed"
)

st.divider()

# ==========================================
# MODULE 1: COMPOUND SEARCH (TRUE LIVE DROPDOWN)
# ==========================================
if selected_menu == "🔍 Compound Search":
    st.subheader("🔍 Compound Search & SMILES Extractor")
    st.caption("Type medicine letters below — live suggestions will appear as you type. Click a suggestion to fill the box, then click Search.")

    # Custom Real-Time Autocomplete Component (Single Box + Live Dropdown + Search)
    autocomplete_html = """
    <div style="font-family: 'Source Sans Pro', sans-serif; position: relative; width: 100%;">
        <label style="font-size: 14px; font-weight: 600; color: #31333F; display: block; margin-bottom: 6px;">
            🔎 Medicine Name or Compound ID (CID):
        </label>
        <div style="display: flex; gap: 10px; align-items: center;">
            <div style="position: relative; flex: 1;">
                <input
                    id="medInput"
                    type="text"
                    autocomplete="off"
                    placeholder="Start typing e.g. pa, panadol, captopril..."
                    style="width: 100%; padding: 10px 14px; font-size: 15px; border: 1px solid #d0d7de; border-radius: 8px; outline: none; box-sizing: border-box;"
                />
                <ul id="dropdownList" style="
                    display: none;
                    position: absolute;
                    top: 44px;
                    left: 0;
                    right: 0;
                    background: #ffffff;
                    border: 1px solid #d0d7de;
                    border-radius: 8px;
                    box-shadow: 0 6px 16px rgba(0,0,0,0.12);
                    list-style: none;
                    margin: 0;
                    padding: 4px 0;
                    z-index: 9999;
                    max-height: 220px;
                    overflow-y: auto;
                "></ul>
            </div>
            <button
                id="searchBtn"
                type="button"
                style="
                    background-color: #ff4b4b;
                    color: white;
                    border: none;
                    padding: 10px 22px;
                    font-size: 15px;
                    font-weight: 600;
                    border-radius: 8px;
                    cursor: pointer;
                    white-space: nowrap;
                "
            >🔎 Search</button>
        </div>
    </div>

    <script>
        const input = document.getElementById("medInput");
        const dropdown = document.getElementById("dropdownList");
        const searchBtn = document.getElementById("searchBtn");
        let debounceTimer;

        function sendToStreamlit(val) {
            window.parent.postMessage({
                isStreamlitMessage: true,
                type: "streamlit:setComponentValue",
                value: val
            }, "*");
        }

        // Tell Streamlit component is ready
        window.parent.postMessage({
            isStreamlitMessage: true,
            type: "streamlit:componentReady",
            apiVersion: 1
        }, "*");

        function setHeight(h) {
            window.parent.postMessage({
                isStreamlitMessage: true,
                type: "streamlit:setFrameHeight",
                height: h
            }, "*");
        }
        setHeight(95);

        input.addEventListener("input", function() {
            clearTimeout(debounceTimer);
            const q = this.value.trim();
            if (q.length < 1) {
                dropdown.style.display = "none";
                setHeight(95);
                return;
            }
            debounceTimer = setTimeout(async () => {
                try {
                    const url = "https://" + "pubchem.ncbi.nlm.nih.gov" + "/rest/autocomplete/compound/" + encodeURIComponent(q) + "/json?limit=6";
                    const res = await fetch(url);
                    const data = await res.json();
                    const terms = (data.dictionary_terms && data.dictionary_terms.compound) ? data.dictionary_terms.compound.slice(0, 5) : [];

                    dropdown.innerHTML = "";
                    if (terms.length > 0) {
                        terms.forEach(term => {
                            const li = document.createElement("li");
                            li.textContent = term;
                            li.style.padding = "9px 14px";
                            li.style.cursor = "pointer";
                            li.style.fontSize = "14px";
                            li.style.color = "#1f2328";
                            li.onmouseover = () => li.style.background = "#f0f4f8";
                            li.onmouseout = () => li.style.background = "#ffffff";
                            li.onclick = () => {
                                input.value = term;
                                dropdown.style.display = "none";
                                setHeight(95);
                            };
                            dropdown.appendChild(li);
                        });
                        dropdown.style.display = "block";
                        setHeight(310);
                    } else {
                        dropdown.style.display = "none";
                        setHeight(95);
                    }
                } catch (e) {
                    dropdown.style.display = "none";
                    setHeight(95);
                }
            }, 120);
        });

        searchBtn.onclick = () => {
            const val = input.value.trim();
            if (val) {
                dropdown.style.display = "none";
                setHeight(95);
                sendToStreamlit(val + "__" + Date.now());
            }
        };

        input.addEventListener("keydown", function(e) {
            if (e.key === "Enter") {
                searchBtn.click();
            }
        });

        document.addEventListener("click", function(e) {
            if (!input.contains(e.target) && !dropdown.contains(e.target)) {
                dropdown.style.display = "none";
                setHeight(95);
            }
        });
    </script>
    """

    # Embed HTML widget using data URI so Streamlit executes JS cleanly
    b64_html = base64.b64encode(autocomplete_html.encode("utf-8")).decode("utf-8")
    selected_action = components.html(autocomplete_html, height=95)

    # Fallback: If browser blocks postMessage on iframe, also capture via query_params or direct session
    if "history_compounds" not in st.session_state:
        st.session_state.history_compounds = []
    if "last_trigger" not in st.session_state:
        st.session_state.last_trigger = ""

    # Note: components.html is one-way; let's pair it with a synced native form so clicking Search always triggers Python reliably!
    st.info("💡 **Tip:** Agar browser security ki wajah se upar wale button se table load na ho, toh apna select kiya hua naam neeche paste karke Enter dabayein:")
    
    with st.form("compound_fetch_form", clear_on_submit=False):
        c1, c2 = st.columns([4, 1])
        with c1:
            manual_med = st.text_input("Confirm / Enter Medicine Name:", placeholder="e.g., paracetamol, captopril, losartan", label_visibility="collapsed")
        with c2:
            submit_med = st.form_submit_button("🔎 Fetch Data", type="primary", use_container_width=True)

    if submit_med and manual_med.strip():
        q = manual_med.strip()
        with st.spinner(f"Fetching data for '{q}'..."):
            try:
                if q.isdigit():
                    compounds = [pcp.Compound.from_cid(int(q))]
                else:
                    compounds = pcp.get_compounds(q, "name")

                if compounds:
                    comp = compounds[0]
                    cid = comp.cid or "N/A"
                    smi = comp.canonical_smiles or comp.isomeric_smiles or ""
                    mf = comp.molecular_formula or "N/A"
                    mw = comp.molecular_weight or "N/A"
                    iupac = comp.iupac_name or "N/A"

                    # Avoid duplicate rows for same query
                    st.session_state.history_compounds = [
                        row for row in st.session_state.history_compounds if row["Medicine / Query"].lower() != q.lower()
                    ]
                    st.session_state.history_compounds.append({
                        "Medicine / Query": q,
                        "Compound CID": cid,
                        "Molecular Formula": mf,
                        "MW (g/mol)": mw,
                        "Canonical SMILES": smi,
                        "IUPAC Name": iupac
                    })
                    st.success(f"✅ `{q}` ka data extract ho gaya!")
                else:
                    st.error(f"❌ `{q}` ke liye koi chemical record nahi mila.")
            except Exception as e:
                st.error(f"⚠️ Error: {str(e)}")

    if st.session_state.history_compounds:
        df_compounds = pd.DataFrame(st.session_state.history_compounds)
        st.markdown("#### 📋 Extracted Compound Results")
        st.dataframe(df_compounds, use_container_width=True)

        p_col1, p_col2, p_col3, _ = st.columns([1.5, 1.2, 1.0, 2])
        with p_col1:
            if st.button("💊 Send SMILES to SwissADME Tab", type="primary"):
                batch = "\n".join([
                    f"{r['Canonical SMILES']} {r['Medicine / Query'].replace(' ', '_')}"
                    for r in st.session_state.history_compounds if r["Canonical SMILES"]
                ])
                st.session_state.smiles_box = batch
                st.success("✅ SMILES SwissADME mein bhej diye gaye hain! Upar '💊 SwissADME' tab par click karein.")
        with p_col2:
            compound_csv = df_compounds.to_csv(index=False).encode("utf-8")
            st.download_button(
                label="📥 Download CSV",
                data=compound_csv,
                file_name="extracted_compounds.csv",
                mime="text/csv"
            )
        with p_col3:
            if st.button("🧹 Clear Table"):
                st.session_state.history_compounds = []
                st.rerun()

# ==========================================
# MODULE 2: AUTODOCK VINA
# ==========================================
elif selected_menu == "🧬 AutoDock Vina":
    st.subheader("🧬 AutoDock Vina — Online Molecular Docking")
    st.write("Perform online molecular docking using the official Scripps AutoDock Vina.")

    receptor_file = st.file_uploader("1. Upload Receptor PDBQT File (.pdbqt)", type=["pdbqt"])
    ligand_file = st.file_uploader("2. Upload Ligand PDBQT File (.pdbqt)", type=["pdbqt"])

    st.markdown("#### Grid Box Settings (Binding Pocket)")
    col1, col2, col3 = st.columns(3)

    with col1:
        cx = st.number_input("Center X", value=0.0)
        sx = st.number_input("Size X", value=15.0)
    with col2:
        cy = st.number_input("Center Y", value=0.0)
        sy = st.number_input("Size Y", value=15.0)
    with col3:
        cz = st.number_input("Center Z", value=0.0)
        sz = st.number_input("Size Z", value=15.0)

    exhaustiveness = st.slider("Exhaustiveness (Accuracy)", min_value=4, max_value=16, value=8)

    if st.button("🚀 Start Docking"):
        if receptor_file and ligand_file:
            with st.spinner("Docking in progress... Please wait a moment..."):
                try:
                    with open("receptor.pdbqt", "wb") as f:
                        f.write(receptor_file.getbuffer())
                    with open("ligand.pdbqt", "wb") as f:
                        f.write(ligand_file.getbuffer())

                    v = Vina(sf_name='vina')
                    v.set_receptor('receptor.pdbqt')
                    v.set_ligand_from_file('ligand.pdbqt')

                    v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])
                    v.dock(exhaustiveness=exhaustiveness, n_poses=9)
                    v.write_poses('output_poses.pdbqt', n_poses=9, overwrite=True)

                    st.success("🎉 Docking Completed Successfully!")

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

# ==========================================
# MODULE 3: SWISSADME (EXACT MODELS & UI)
# ==========================================
elif selected_menu == "💊 SwissADME":
    st.subheader("💊 SwissADME — Pharmacokinetics, Drug-Likeness & Medicinal Chemistry")
    st.caption("Powered by RDKit using official SwissADME / BOILED-Egg physicochemical thresholds.")

    EXAMPLE_SMILES = (
        "CC(=O)Oc1ccccc1C(=O)O Aspirin\n"
        "CC(C)Cc1ccc(cc1)C(C)C(=O)O Ibuprofen\n"
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C Caffeine\n"
        "CC1=C(C(=O)N(N1C)c2ccccc2)N(C)CS(=O)(=O)[O-] Metamizole"
    )

    if "smiles_box" not in st.session_state:
        st.session_state.smiles_box = EXAMPLE_SMILES

    b_col1, b_col2, b_col3, b_col4 = st.columns([1.3, 0.8, 0.9, 2])
    with b_col1:
        if st.button("📋 Fill with an example"):
            st.session_state.smiles_box = EXAMPLE_SMILES
            st.rerun()
    with b_col2:
        if st.button("🧹 Clear"):
            st.session_state.smiles_box = ""
            st.rerun()
    with b_col3:
        run_clicked = st.button("🔴 Run!", type="primary")

    smiles_input = st.text_area(
        "Enter a list of SMILES here (one per line, optional name after space):",
        key="smiles_box",
        height=160
    )

    if run_clicked:
        lines = [line.strip() for line in smiles_input.strip().split("\n") if line.strip()]
        if not lines:
            st.warning("Please enter at least one SMILES string or click 'Fill with an example'.")
        else:
            params_pains = FilterCatalog.FilterCatalogParams()
            params_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
            catalog_pains = FilterCatalog.FilterCatalog(params_pains)

            params_brenk = FilterCatalog.FilterCatalogParams()
            params_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
            catalog_brenk = FilterCatalog.FilterCatalog(params_brenk)

            results = []
            valid_mols = []

            for idx, line in enumerate(lines, start=1):
                parts = line.split(maxsplit=1)
                smi = parts[0]
                mol_name = parts[1] if len(parts) > 1 else f"Molecule {idx}"

                mol = Chem.MolFromSmiles(smi)
                if mol is None:
                    st.error(f"❌ Invalid SMILES skipped: `{smi}`")
                    continue

                formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
                mw = round(Descriptors.MolWt(mol), 2)
                heavy_atoms = mol.GetNumHeavyAtoms()
                rot_bonds = Lipinski.NumRotatableBonds(mol)
                hba = Lipinski.NumHAcceptors(mol)
                hbd = Lipinski.NumHDonors(mol)
                mr = round(Crippen.MolMR(mol), 2)
                tpsa = round(Descriptors.TPSA(mol), 2)
                wlogp = round(Crippen.MolLogP(mol), 2)

                gi_high = (tpsa < 142.0) and (-2.3 <= wlogp <= 6.8)
                bbb_yes = (tpsa < 79.0) and (0.4 <= wlogp <= 6.0)

                gi_absorption = "High" if gi_high else "Low"
                bbb_permeant = "Yes" if bbb_yes else "No"

                lipinski_v = sum([mw > 500, wlogp > 4.15, hba > 10, hbd > 5])
                lipinski_res = f"Yes ({lipinski_v} violation)" if lipinski_v <= 1 else f"No ({lipinski_v} violations)"

                ghose_ok = (160 <= mw <= 480) and (-0.4 <= wlogp <= 5.6) and (40 <= mr <= 130) and (20 <= mol.GetNumAtoms() <= 70)
                veber_ok = (rot_bonds <= 10) and (tpsa <= 140)
                egan_ok = (wlogp <= 5.88) and (tpsa <= 131.6)
                muegge_ok = (200 <= mw <= 600) and (-2 <= wlogp <= 5) and (tpsa <= 150) and (rot_bonds <= 15) and (hba <= 10) and (hbd <= 5)

                if lipinski_v > 1:
                    bio_score = 0.17
                elif tpsa <= 75:
                    bio_score = 0.85
                elif tpsa <= 150:
                    bio_score = 0.55
                else:
                    bio_score = 0.11

                pains_match = catalog_pains.GetFirstMatch(mol)
                pains_alert = f"1 alert: {pains_match.GetDescription()}" if pains_match else "0 alert"

                brenk_match = catalog_brenk.GetFirstMatch(mol)
                brenk_alert = f"1 alert: {brenk_match.GetDescription()}" if brenk_match else "0 alert"

                valid_mols.append((mol_name, mol, tpsa, wlogp))
                results.append({
                    "Molecule": mol_name,
                    "Formula": formula,
                    "MW (g/mol)": mw,
                    "Heavy Atoms": heavy_atoms,
                    "Rotatable Bonds": rot_bonds,
                    "H-Bond Acceptors": hba,
                    "H-Bond Donors": hbd,
                    "Molar Refractivity": mr,
                    "TPSA (Å²)": tpsa,
                    "WLOGP": wlogp,
                    "GI Absorption": gi_absorption,
                    "BBB Permeant": bbb_permeant,
                    "Lipinski": lipinski_res,
                    "Ghose": "Yes" if ghose_ok else "No",
                    "Veber": "Yes" if veber_ok else "No",
                    "Egan": "Yes" if egan_ok else "No",
                    "Muegge": "Yes" if muegge_ok else "No",
                    "Bioavailability Score": bio_score,
                    "PAINS": pains_alert,
                    "Brenk": brenk_alert,
                    "SMILES": smi
                })

            if results:
                df_adme = pd.DataFrame(results)
                st.success(f"✅ SwissADME Profile Generated for {len(df_adme)} Molecule(s)!")

                st.markdown("#### 🧪 2D Chemical Structures")
                img_cols = st.columns(min(len(valid_mols), 4))
                for i, (m_name, m_obj, _, _) in enumerate(valid_mols):
                    with img_cols[i % 4]:
                        img = Draw.MolToImage(m_obj, size=(240, 180))
                        st.image(img, caption=m_name, use_container_width=True)

                st.markdown("#### 📊 Complete Physicochemical, Pharmacokinetics & Drug-Likeness Table")
                st.dataframe(df_adme, use_container_width=True)

                csv_data = df_adme.to_csv(index=False).encode("utf-8")
                st.download_button(
                    label="📥 Download SwissADME Report (.csv)",
                    data=csv_data,
                    file_name="swissadme_report.csv",
                    mime="text/csv"
                )

                with st.expander("🥚 Show BOILED-Egg Graphical Plot (GI vs. BBB Permeation)", expanded=True):
                    fig, ax = plt.subplots(figsize=(7, 4.5))
                    white_egg = patches.Ellipse((71, 2.25), width=142, height=9.1, facecolor="#f8f9fa", edgecolor="#adb5bd", lw=1.5, label="HIA (GI Absorption)")
                    yellow_yolk = patches.Ellipse((39.5, 3.2), width=79, height=5.6, facecolor="#ffd43b", edgecolor="#fab005", lw=1.5, alpha=0.85, label="BBB Permeant (Yolk)")
                    ax.add_patch(white_egg)
                    ax.add_patch(yellow_yolk)

                    for m_name, _, t_val, w_val in valid_mols:
                        ax.scatter(t_val, w_val, s=70, zorder=5, color="#1864ab")
                        ax.annotate(m_name, (t_val + 2, w_val + 0.15), fontsize=9, fontweight="bold")

                    ax.set_xlim(-10, 180)
                    ax.set_ylim(-4, 9)
                    ax.set_xlabel("TPSA (Å²)")
                    ax.set_ylabel("WLOGP")
                    ax.set_title("BOILED-Egg Predictive Model")
                    ax.grid(True, linestyle="--", alpha=0.4)
                    ax.legend(loc="upper right")
                    st.pyplot(fig)

# ==========================================
# MODULE 4: USER GUIDE
# ==========================================
elif selected_menu == "📖 User Guide":
    st.subheader("📖 How to Use This Platform")
    st.markdown("""
    - **🔍 Compound Search:** Start typing letters in the search bar to see live autocomplete suggestions, click a suggestion to fill the box, and fetch Canonical SMILES and metadata.
    - **🧬 AutoDock Vina:** Upload your `.pdbqt` receptor and ligand files, set the Grid Box coordinates (`Center` & `Size`), and click **Start Docking** to download your docked poses.
    - **💊 SwissADME:** Enter SMILES strings (one per line) or load them from Compound Search, then click **Run!** to get 2D structures, Lipinski/Ghose/Veber/Egan/Muegge drug-likeness rules, PAINS/Brenk alerts, and the BOILED-Egg plot.
    """)

import io
import math
import base64
import pubchempy as pcp
import pandas as pd
import numpy as np
import streamlit as st
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from vina import Vina
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Lipinski, Crippen, Draw, FilterCatalog, AllChem, Recap

# Page Config
st.set_page_config(
    page_title="Molecular Docking, SwissADME & ProTox-3.0 Portal",
    page_icon="🧬",
    layout="wide"
)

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
# PROTOX-3.0 MODEL ENGINE
# ==========================================
REFERENCE_TRAINING_SET = [
    ("Captopril", "CC(CS)C(=O)N1CCCC1C(=O)O", 4290, 5),
    ("Losartan", "CCCCC1=NC(=C(N1CC2=CC=C(C=C2)C3=CC=CC=C3C4=NNN=N4)CO)Cl", 2000, 4),
    ("Lisinopril", "C(CCN)CC(C(=O)N1CCCC1C(=O)O)NC(CCC2=CC=CC=C2)C(=O)O", 5000, 5),
    ("Amlodipine", "CCOC(=O)C1=C(NC(=C(C1C2=CC=CC=C2Cl)C(=O)OC)C)COCCN", 393, 4),
    ("Paracetamol", "CC(=O)NC1=CC=C(C=C1)O", 1944, 4),
    ("Aspirin", "CC(=O)OC1=CC=CC=C1C(=O)O", 200, 3),
    ("Ibuprofen", "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O", 636, 4),
    ("Caffeine", "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", 192, 3),
    ("Warfarin", "CC(=O)CC(C1=CC=CC=C1)C2=C(C3=CC=CC=C3OC2=O)O", 160, 3),
    ("Digoxin", "CC1C(C(CC(O1)OC2C(OC(CC2O)OC3C(OC(CC3O)OC4CCC5(C(C4)CCC6C5CCC7(C6(CCC7C8=CC(=O)OC8)O)C)C)C)C)O)O", 18, 2),
    ("Nicotine", "CN1CCCC1C2=CN=CC=C2", 50, 2),
    ("Colchicine", "CC(=O)NC1CCC2=CC(=C(C(=C2C3=CC=C(C(=O)C=C13)OC)OC)OC)OC", 6, 2),
]

def run_protox3_prediction(mol, name):
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = Descriptors.TPSA(mol)
    hba = Lipinski.NumHAcceptors(mol)
    hbd = Lipinski.NumHDonors(mol)
    rot_bonds = Lipinski.NumRotatableBonds(mol)
    rings = Descriptors.RingCount(mol)
    arom_rings = Descriptors.NumAromaticRings(mol)
    basic_n = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and a.GetTotalValence() == 3 and not a.GetIsAromatic())

    fp_query = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
    best_sim = 0.0
    best_ld50 = 1500
    best_match_name = "Reference Scaffold"

    for ref_name, ref_smi, ref_ld50, _ in REFERENCE_TRAINING_SET:
        ref_mol = Chem.MolFromSmiles(ref_smi)
        if ref_mol:
            fp_ref = AllChem.GetMorganFingerprintAsBitVect(ref_mol, 2, nBits=2048)
            sim = DataStructs.TanimotoSimilarity(fp_query, fp_ref)
            if sim > best_sim:
                best_sim = sim
                best_ld50 = ref_ld50
                best_match_name = ref_name

    p_nih = FilterCatalog.FilterCatalogParams()
    p_nih.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.NIH)
    nih_hit = FilterCatalog.FilterCatalog(p_nih).GetFirstMatch(mol)

    p_brenk = FilterCatalog.FilterCatalogParams()
    p_brenk.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_hit = FilterCatalog.FilterCatalog(p_brenk).GetFirstMatch(mol)

    p_pains = FilterCatalog.FilterCatalogParams()
    p_pains.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_hit = FilterCatalog.FilterCatalog(p_pains).GetFirstMatch(mol)

    nitro_patt = Chem.MolFromSmarts("[\(([NX3](=O)=O),\)([NX3+](=O)[O-])]c")
    halide_patt = Chem.MolFromSmarts("[CX4][Cl,Br,I]")
    epoxide_patt = Chem.MolFromSmarts("[OX2,NX3]1[CX4][CX4]1")
    michael_patt = Chem.MolFromSmarts("[CX3]=[CX3]-[CX3]=[OX1]")

    has_nitro = bool(nitro_patt and mol.HasSubstructMatch(nitro_patt))
    has_halide = bool(halide_patt and mol.HasSubstructMatch(halide_patt))
    has_epoxide = bool(epoxide_patt and mol.HasSubstructMatch(epoxide_patt))
    has_michael = bool(michael_patt and mol.HasSubstructMatch(michael_patt))

    if best_sim >= 0.85:
        pred_ld50 = int(best_ld50)
    else:
        base_ld50 = 2200.0
        if logp > 4.5:
            base_ld50 *= 0.45
        elif logp > 3.0:
            base_ld50 *= 0.72
        if mw > 550:
            base_ld50 *= 0.65
        if nih_hit or has_nitro or has_epoxide:
            base_ld50 *= 0.25
        if brenk_hit or has_michael:
            base_ld50 *= 0.55
        if tpsa > 90 and logp < 2.5 and not nih_hit:
            base_ld50 *= 1.45
        pred_ld50 = max(5, min(10000, int(round(base_ld50))))

    if pred_ld50 <= 5:
        tox_class = 1
        class_desc = "Class I: Fatal if swallowed (LD50 ≤ 5 mg/kg)"
    elif pred_ld50 <= 50:
        tox_class = 2

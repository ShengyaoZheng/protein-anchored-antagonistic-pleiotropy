import pandas as pd

CAT_MAP = {
    "I ": "Infectious", "II Neoplasms from": "Neoplasm", "II Neoplasms, from": "Neoplasm",
    "III ": "Blood/immune", "IV ": "Endocrine/metabolic", "V ": "Psychiatric",
    "VI ": "Nervous", "VII ": "Eye", "VIII ": "Ear", "IX ": "Circulatory",
    "X ": "Respiratory", "XI ": "Digestive", "XII ": "Skin", "XIII ": "Musculoskeletal",
    "XIV ": "Genitourinary", "XV ": "Pregnancy", "XVI ": "Perinatal", "XVII ": "Congenital",
    "XIX ": "Injury", "XXI ": "Health-contact", "XX ": "Health-contact",
    "Rheuma": "Musculoskeletal", "Gastrointestinal": "Digestive",
    "Psychiatric endpoints": "Psychiatric", "Neurological": "Nervous",
    "Diabetes endpoints": "Endocrine/metabolic", "Asthma and related": "Respiratory",
    "Interstitial lung": "Respiratory", "Alcohol related": "Psychiatric",
    "Drug purchase": "Drug-utilization", "Cardiometabolic": "Cardiometabolic",
}

NON_DISEASE = {"Other", "Drug-utilization", "Anthropometry/lifestyle"}


def domain_of(cat):
    if pd.isna(cat):
        return "Other"
    s = str(cat)
    for k, v in CAT_MAP.items():
        if s.startswith(k):
            return v
    return "Other"


def assign_domains(df, pheno_col="pheno", cat_col="category"):
    dom = df[cat_col].map(domain_of).fillna("Other") if cat_col in df.columns else pd.Series("Other", index=df.index)
    if pheno_col in df.columns:
        dom = dom.mask(df[pheno_col].astype(str).str.startswith("RX_"), "Drug-utilization")
        dom = dom.mask(df[pheno_col].isin(["CURRENT_SMOKER", "HEIGHT_IRN", "WEIGHT_IRN", "BMI_IRN"]), "Anthropometry/lifestyle")
    return dom.fillna("Other")

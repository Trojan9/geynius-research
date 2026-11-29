"""Build the runner's clinical tables (protocol §3) from the Data department's processed files.

Writes $GEYNIUS_DATA/processed/{tcga,cptac,metabric}_clinical.parquet with index = the expression
sample_id and columns: cohort, train_cohort, endpoint, time (days), event (0/1), age, sex (1 = male), stage (1-4).

- TCGA: only cohorts with included == True in cohort_table.csv (>= 60 events rule), with the cohort's
  pre-specified endpoint (OS, or PFI when TCGA-CDR advises). Index = tumour sample barcode.
- CPTAC: OS; cohorts with >= 20 OS events among RNA cases are kept for external validation and mapped to
  the matching TCGA training cohort (configs/external.yaml).
- METABRIC: OS, mapped to TCGA-BRCA.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

DATA = Path(os.environ.get("GEYNIUS_DATA", "data"))
P = DATA / "processed"
ROMAN = {"IV": 4, "III": 3, "II": 2, "I": 1}


def stage_num(x) -> float:
    if not isinstance(x, str):
        return np.nan
    m = re.search(r"Stage\s+(IV|III|II|I)", x, re.I)
    return float(ROMAN[m.group(1).upper()]) if m else np.nan


def sex_num(x) -> float:
    if not isinstance(x, str):
        return np.nan
    return 1.0 if x.strip().lower() == "male" else 0.0 if x.strip().lower() == "female" else np.nan


def build_tcga():
    ct = pd.read_csv(P / "cohort_table.csv")
    ct = ct[ct["included"]].set_index("cohort")
    clin = pd.read_csv(P / "tcga_clinical.csv").drop_duplicates("patient").set_index("patient")
    samples = pd.read_csv(P / "tcga_samples.csv")
    samples = samples[samples["cohort"].isin(ct.index)]
    rows = []
    for _, s in samples.iterrows():
        if s["patient"] not in clin.index:
            continue
        c = clin.loc[s["patient"]]
        ep = ct.loc[s["cohort"], "endpoint"]
        stage = stage_num(c["ajcc_pathologic_tumor_stage"])
        if np.isnan(stage):
            stage = stage_num(c["clinical_stage"])
        rows.append({"sample_id": s["sample"], "patient": s["patient"], "cohort": s["cohort"],
                     "train_cohort": s["cohort"], "endpoint": ep, "time": c[f"{ep}.time"], "event": c[ep],
                     "age": c["age_at_initial_pathologic_diagnosis"], "sex": sex_num(c["gender"]), "stage": stage})
    df = pd.DataFrame(rows).set_index("sample_id")
    df = df.dropna(subset=["time", "event"])
    df = df[df["time"] > 0]
    df["event"] = df["event"].astype(int)
    return df


def build_cptac(ext):
    c = pd.read_csv(P / "cptac_clinical.csv").drop_duplicates("case_id").set_index("case_id")
    c = c[c["cohort"].isin(ext["cptac"])]
    df = pd.DataFrame({"cohort": "CPTAC-" + c["cohort"], "train_cohort": c["cohort"].map(ext["cptac"]),
                       "endpoint": "OS", "time": c["OS_days"], "event": c["OS_event"], "age": c["Age"],
                       "sex": c["Sex"].map(sex_num), "stage": c["Stage"].map(stage_num)})
    df.index.name = "sample_id"
    df = df.dropna(subset=["time", "event"])
    df = df[df["time"] > 0]
    df["event"] = df["event"].astype(int)
    return df


def build_metabric():
    m = pd.read_csv(P / "metabric_clinical.csv").drop_duplicates("SAMPLE_ID").set_index("SAMPLE_ID")
    df = pd.DataFrame({"cohort": "METABRIC", "train_cohort": "BRCA", "endpoint": "OS", "time": m["OS_days"],
                       "event": m["OS_event"], "age": m["AGE_AT_DIAGNOSIS"], "sex": 0.0,
                       "stage": m["TUMOR_STAGE"].where(m["TUMOR_STAGE"] > 0)})
    df.index.name = "sample_id"
    df = df.dropna(subset=["time", "event"])
    df = df[df["time"] > 0]
    df["event"] = df["event"].astype(int)
    return df


def main():
    ext = yaml.safe_load(open(Path(__file__).resolve().parents[1] / "configs" / "external.yaml"))
    for name, df in [("tcga", build_tcga()), ("cptac", build_cptac(ext)), ("metabric", build_metabric())]:
        df.to_parquet(P / f"{name}_clinical.parquet")
        summ = df.groupby("cohort").agg(n=("event", "size"), events=("event", "sum"),
                                        stage_missing=("stage", lambda s: round(s.isna().mean(), 2)))
        print(f"== {name}: {len(df)} samples\n{summ.to_string()}")


if __name__ == "__main__":
    main()

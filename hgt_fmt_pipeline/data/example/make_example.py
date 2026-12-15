#!/usr/bin/env python3
"""Build a small SYNTHETIC example input set matching the schema used by the
Fig. 6 scripts. Numbers are invented; no real cohort data are included."""
import os, numpy as np, pandas as pd

rng = np.random.default_rng(20261123)
OUT = os.path.dirname(os.path.abspath(__file__))

cohorts = [("PRJNA672867", "Davar", "Melanoma", 6, 9),
           ("PRJCA044560", "Suzhou", "NSCLC", 4, 9),
           ("PRJNA1289847", "LUMINate", "NSCLC + Melanoma", 5, 9)]
TASKS = ["Before_FMT", "FMT_1M", "FMT_3M", "FMT_6M", "FMT_1Y"]
DAYS = {"Before_FMT": np.nan, "FMT_1M": 30, "FMT_3M": 90, "FMT_6M": 180, "FMT_1Y": 365}

rows, donor_rows = [], []
run = 0
donors = []
for pid, nm, dis, nd, nr in cohorts:
    for i in range(nd):
        did = f"{nm}-D{i+1:02d}"
        share = float(rng.uniform(0.08, 0.32))
        donors.append((pid, did, share, dis))
        for k in range(int(rng.integers(1, 3))):
            run += 1
            rows.append(dict(RunID=f"EX{run:05d}", ProjectID=pid, Patient_ID=did,
                             Donor_or_Recipient="Donor", donor_id=did,
                             TP_harmonized="Donor", days_after_FMT=np.nan,
                             PP_share=share, Response_group=np.nan,
                             Sampling_time_point="Donor", Response=np.nan,
                             Disease=dis))
            donor_rows.append(dict(RunID=f"EX{run:05d}", Total_HGT_events=int(rng.integers(800, 2500)),
                                   PP_events=int(rng.integers(100, 500)), PP_share=share,
                                   ProjectID=pid, Patient_ID=did))

med = np.median([d[2] for d in donors])
for pid, nm, dis, nd, nr in cohorts:
    dsub = [d for d in donors if d[0] == pid]
    for j in range(nr):
        pat = f"{nm}-{j+1:02d}"
        donor = dsub[int(rng.integers(0, len(dsub)))]
        high = donor[2] > med
        resp = "R" if rng.random() < (0.45 if high else 0.70) else "NR"
        base = float(rng.normal(0.18, 0.03)) if not high else float(rng.normal(0.20, 0.03))
        for tp in TASKS:
            if tp != "Before_FMT" and rng.random() < 0.30:
                continue
            run += 1
            d = DAYS[tp]
            if tp == "Before_FMT":
                v = base
            elif high:
                v = base + rng.normal(0.002, 0.01)
            else:
                v = base - 0.05 * min(1.0, d / 180.0) + rng.normal(0, 0.01)
            v = float(np.clip(v, 0.01, 0.6))
            rows.append(dict(RunID=f"EX{run:05d}", ProjectID=pid, Patient_ID=pat,
                             Donor_or_Recipient="Recipient", donor_id=donor[1],
                             TP_harmonized=tp, days_after_FMT=d,
                             PP_share=v, Response_group=resp, Sampling_time_point=tp,
                             Response=resp, Disease=dis))

meta = pd.DataFrame(rows)
meta.to_excel(os.path.join(OUT, "FMT_fig_input_filled.xlsx"), index=False)

cohort = meta[["ProjectID", "Patient_ID", "Donor_or_Recipient", "days_after_FMT", "Sampling_time_point"]].copy()
with pd.ExcelWriter(os.path.join(OUT, "FMT_cohort_table.xlsx")) as xw:
    cohort.to_excel(xw, sheet_name="Sheet1", index=False)

pd.DataFrame(donor_rows).to_csv(os.path.join(OUT, "donor_pp_share.csv"), index=False)

mods = ["Metabolic enzymes", "Transport", "Translation", "DNA replication / repair",
        "Regulation / signalling", "Defence systems", "Mobile genetic elements",
        "Antimicrobial resistance", "Motility / sporulation", "Virulence / secretion",
        "Colonization / adhesion", "Other"]
m = rng.uniform(0.5, 1.5, size=(len(meta), len(mods)))
m = m / m.sum(axis=1, keepdims=True)
mat = pd.DataFrame(m, columns=mods)
mat.insert(0, "RunID", meta["RunID"].values)
mat.to_csv(os.path.join(OUT, "PFAM_module_matrix.tsv"), sep="\t", index=False)

print("wrote", len(meta), "runs;", meta["Patient_ID"].nunique(), "participants")

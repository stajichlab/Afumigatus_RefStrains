#!/usr/bin/env python3
"""Secretome size and composition per strain from DeepLoc 2 and Phobius (one transcript per gene).

Definitions (all from the BFD tables):
  deeploc_extracellular : DeepLoc localization contains 'Extracellular'
  sp_deeploc            : DeepLoc has_signal_peptide
  sp_phobius            : Phobius signal peptide predicted (Y)
  secretome_consensus   : sp_deeploc AND sp_phobius AND DeepLoc membrane type 'Soluble'
SignalP 6 and TargetP are added when their merged tables exist (Analysis notes below).
Outputs: Analysis/secretome/secretome_per_strain.tsv, secretome_protein_calls.tsv.gz, fig_secretome.png
Run: /usr/bin/python3.12 05_secretome.py   (do not use -I)
"""
import os
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
T, OUT = M + "/BFD_run/tables/", M + "/Analysis/secretome/"
os.makedirs(OUT, exist_ok=True)
sm = pd.read_parquet(T + "samples.parquet"); p2s = dict(zip(sm["LOCUSTAG"], sm["STRAIN"])); strains = sorted(p2s.values())
keep = {}
for s in strains:
    for l in open(f"{M}/Orthology/input/{s}.fa"):
        if l[0] == ">": keep[l[1:].strip()] = s
dl = pd.read_parquet(T + "deeploc.parquet", columns=["protein_id", "localizations", "membrane_types", "has_signal_peptide", "p_extracellular"])
dl = dl[dl["protein_id"].isin(keep)].copy(); dl["strain"] = dl["protein_id"].map(keep)
ph = pd.read_parquet(T + "phobius.parquet", columns=["protein_id", "sp_predicted"]); ph = ph[ph["sp_predicted"] == "Y"]
dl["deeploc_extracellular"] = dl["localizations"].fillna("").str.contains("Extracellular")
dl["sp_deeploc"] = dl["has_signal_peptide"].astype(bool)
dl["sp_phobius"] = dl["protein_id"].isin(set(ph["protein_id"]))
dl["secretome_consensus"] = dl["sp_deeploc"] & dl["sp_phobius"] & (dl["membrane_types"].fillna("") == "Soluble")
cols = ["deeploc_extracellular", "sp_deeploc", "sp_phobius", "secretome_consensus"]
t = dl.groupby("strain")[cols].sum(); t.insert(0, "genes", dl.groupby("strain").size())
for c in cols: t[c + "_pct"] = (100 * t[c] / t["genes"]).round(2)
t.to_csv(OUT + "secretome_per_strain.tsv", sep="\t"); print(t.to_string())
dl.drop(columns=["has_signal_peptide"]).to_csv(OUT + "secretome_protein_calls.tsv.gz", sep="\t", index=False)
fig, ax = plt.subplots(1, 2, figsize=(12, 5))
o = t["secretome_consensus"].sort_values().index
ax[0].barh(o, t.loc[o, "secretome_consensus"], color="#4a6fa5"); ax[0].set_title("consensus secretome (SP by DeepLoc and Phobius, soluble)"); ax[0].set_xlabel("genes")
w = 0.38
ax[1].barh([i - w/2 for i in range(len(o))], t.loc[o, "deeploc_extracellular"], height=w, label="DeepLoc extracellular", color="#c9d6e8")
ax[1].barh([i + w/2 for i in range(len(o))], t.loc[o, "sp_phobius"], height=w, label="Phobius SP", color="#e0a458")
ax[1].set_yticks(range(len(o))); ax[1].set_yticklabels(o); ax[1].legend(fontsize=8); ax[1].set_title("other secretion calls")
fig.tight_layout(); fig.savefig(OUT + "fig_secretome.png", dpi=160)

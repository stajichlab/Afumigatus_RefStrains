#!/usr/bin/env python3
"""Enzyme-level view of KEGG modules that still vary after KO transfer: gene count per KO per strain.
Rows = KOs of the module (labelled with the plurality SwissProt name of SOGs that carry the KO). Cell = genes with the KO (eggNOG) ; '+' marks a KO added by transfer.
Outputs Analysis/master/fig_module_enzymes.png and module_enzyme_matrix.tsv."""
import collections
import os
SUF = os.environ.get("KO_SUFFIX", "")  # "_union": use KofamScan+eggNOG KOs and write *_union outputs
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/master/"
raw = pd.read_csv(M + f"Analysis/matrices/ko_genes{SUF}.tsv", sep="\t", index_col=0); S = list(raw.columns)
tr = pd.read_csv(M + f"Analysis/matrices/ko_presence_transferred{SUF}.tsv", sep="\t", index_col=0)
km = pd.read_csv(M + "Analysis/ref/kegg/ko_module.tsv", sep="\t", header=None, names=["ko", "module"]); km["ko"] = km.ko.str.replace("ko:", ""); km["module"] = km.module.str.replace("md:", "")
var = pd.read_csv(M + f"Analysis/matrices/module_variation_transferred{SUF}.tsv", sep="\t", index_col=0)
mods = [m for m in var.index[var["range"] > 0] if not m.startswith(("M010", "M0102"))]
mst = pd.read_csv(O + f"master_SOG_table{SUF}.tsv.gz", sep="\t", usecols=["KO", "swissprot"]).dropna(subset=["KO"])
nm = mst.groupby("KO").swissprot.agg(lambda x: x.dropna().value_counts().index[0] if x.notna().any() else "").to_dict()
rows, labels, ytl = [], [], []
for m in mods:
    for k in sorted(km[km.module == m].ko):
        r = raw.reindex([k]).fillna(0).iloc[0].reindex(S).astype(int); t = tr.reindex([k]).fillna(0).iloc[0].reindex(S).astype(int)
        if r.sum() == 0 and t.sum() == 0: present = False
        else: present = True
        rows.append(dict(module=m, KO=k, name=nm.get(k, ""), **{s: int(r[s]) for s in S}, **{s + "_transferred": int(t[s] > 0 and r[s] == 0) for s in S}, in_any=present))
d = pd.DataFrame(rows); d.to_csv(O + f"module_enzyme_matrix{SUF}.tsv", sep="\t", index=False)
dv = d[d.in_any].copy(); dv = dv[(dv[S].gt(0).sum(axis=1) < 16) | (dv[S].max(axis=1) > 1)]   # KOs that differ or have copy-number >1
fig, ax = plt.subplots(figsize=(10, 0.27 * len(dv) + 2)); ax.imshow(np.clip(dv[S].values, 0, 3), aspect="auto", cmap="Blues", vmin=0, vmax=3)
for i, (_, r) in enumerate(dv.iterrows()):
    for j, s in enumerate(S):
        if r[s + "_transferred"]: ax.text(j, i, "+", ha="center", va="center", color="#c0392b", fontsize=9, fontweight="bold")
ax.set_xticks(range(16)); ax.set_xticklabels(S, rotation=90, fontsize=8); ax.set_yticks(range(len(dv)))
ax.set_yticklabels([f"{r.module} {r.KO} {str(r['name'])[:38]}" for _, r in dv.iterrows()], fontsize=6.5)
ax.set_title("KOs in varying KEGG modules: genes per strain (colour 0-3+; red + = KO added by group transfer)", fontsize=9)
fig.savefig(O + f"fig_module_enzymes{SUF}.png", dpi=200, bbox_inches="tight"); print(len(dv), "KO rows shown;", dv.module.value_counts().to_dict())

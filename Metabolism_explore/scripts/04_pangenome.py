#!/usr/bin/env python3
"""Pangenome summary from an OrthoFinder Orthogroups.tsv or an orthoSynAssign Refined_SOGs.tsv.

Layout expected: first column = group ID, remaining columns = one per species, cells = protein IDs separated by ', '.
Af293 (FungiDB reference) is read but excluded from the 16-strain pangenome counts. It is used to flag groups that
contain a published gene.
Outputs in Analysis/pangenome/<label>/:
  group_copy_number.tsv.gz   group x strain copy number (+ Af293 column)
  group_classes.tsv          class per group: core (16/16), softcore (15), shell (2-14), cloud (1), plus n_strains
  pangenome_summary.tsv      number of groups per class, genes per strain per class
  accumulation.tsv           pangenome and core curves over random strain orders (200 permutations, seed 1)
  fig_pangenome.png          accumulation curves, group classes, genes per strain by class
Run: /usr/bin/python3.12 04_pangenome.py <label> <groups.tsv>     (do not use -I)
"""
import os, sys, random, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
label, path = sys.argv[1], sys.argv[2]
OUT = f"{M}/Analysis/pangenome/{label}/"; os.makedirs(OUT, exist_ok=True)
df = pd.read_csv(path, sep="\t", index_col=0, dtype=str).fillna("")
ref = "Af293"
strains = [c for c in df.columns if c != ref]
cn = df.apply(lambda col: col.map(lambda x: 0 if x == "" else len(re.split(r"[,;] *", x))))
cn.to_csv(OUT + "group_copy_number.tsv.gz", sep="\t")
P = (cn[strains] > 0)
n = P.sum(axis=1); N = len(strains)
cls = pd.cut(n, bins=[0, 1, N - 2, N - 1, N], labels=["cloud", "shell", "softcore", "core"])
cls = cls.astype(str)
gc = pd.DataFrame({"n_strains": n, "class": cls, "in_Af293": (cn[ref] > 0) if ref in cn else False,
                   "single_copy_in_all": (cn[strains] == 1).all(axis=1)})
gc.to_csv(OUT + "group_classes.tsv", sep="\t")
rows = []
for c in ["core", "softcore", "shell", "cloud"]:
    g = gc.index[gc["class"] == c]
    rows.append({"class": c, "groups": len(g), **{s: int(cn.loc[g, s].sum()) for s in strains}})
summ = pd.DataFrame(rows).set_index("class"); summ.to_csv(OUT + "pangenome_summary.tsv", sep="\t"); print(summ.iloc[:, :1].join(summ.iloc[:, 1:].sum(axis=1).rename("genes_total")))
print("single-copy core groups (1 gene in each of 16):", int(gc["single_copy_in_all"].sum()))
# accumulation
random.seed(1); arr = P.values; acc = []
for r in range(200):
    o = list(range(N)); random.shuffle(o)
    seen = np.zeros(len(arr), bool); core = np.ones(len(arr), bool)
    for k, i in enumerate(o, 1):
        seen |= arr[:, i]; core &= arr[:, i]; acc.append((r, k, int(seen.sum()), int(core.sum())))
a = pd.DataFrame(acc, columns=["perm", "n_strains", "pan", "core"]); a.to_csv(OUT + "accumulation.tsv", sep="\t", index=False)
m = a.groupby("n_strains")[["pan", "core"]].agg(["mean", "min", "max"])
print(m.loc[[1, 2, 4, 8, 12, 16]].round(0).to_string())
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
for col, colr in (("pan", "#4a6fa5"), ("core", "#c0504d")):
    g = a.groupby("n_strains")[col]; ax[0].plot(g.mean().index, g.mean(), color=colr, label=col)
    ax[0].fill_between(g.min().index, g.min(), g.max(), color=colr, alpha=.2)
ax[0].set_xlabel("strains"); ax[0].set_ylabel("groups"); ax[0].legend(); ax[0].set_title(f"accumulation ({label})")
cc = gc["class"].value_counts().reindex(["core", "softcore", "shell", "cloud"]); ax[1].bar(cc.index, cc.values, color="#4a6fa5")
for i, v in enumerate(cc.values): ax[1].text(i, v, str(v), ha="center", va="bottom", fontsize=8)
ax[1].set_title("groups by class")
bot = np.zeros(N); colors = {"core": "#2c3e50", "softcore": "#4a6fa5", "shell": "#e0a458", "cloud": "#c0504d"}
order = summ.sum(axis=0).sort_values().index if False else strains
for c in ["core", "softcore", "shell", "cloud"]:
    v = summ.loc[c, order].values; ax[2].barh(order, v, left=bot, label=c, color=colors[c]); bot += v
ax[2].legend(fontsize=8); ax[2].set_title("genes per strain by group class")
fig.tight_layout(); fig.savefig(OUT + "fig_pangenome.png", dpi=160)

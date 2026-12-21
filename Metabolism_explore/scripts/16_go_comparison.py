#!/usr/bin/env python3
"""GO term comparison (eggNOG GO terms, one transcript per gene).
(1) Enrichment of GO terms among genes in non-core SOGs vs core SOGs (Fisher, one-sided, BH FDR; terms with >=10 genes).
(2) Strain-level: GO terms whose gene count differs among strains; heatmap of the BP/MF/CC terms with the largest relative range.
Names/namespace from Analysis/ref/go/go-basic.obo. Outputs Analysis/master/go_enrichment_accessory.tsv, go_varying_terms.tsv, fig_go_varying.png."""
import re, collections
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/master/"
name, ns, cur = {}, {}, None
for l in open(M + "Analysis/ref/go/go-basic.obo"):
    if l.startswith("id: GO:"): cur = l[4:].strip()
    elif l.startswith("name: ") and cur: name[cur] = l[6:].strip()
    elif l.startswith("namespace: ") and cur: ns[cur] = l[11:].strip()
m = pd.read_csv(O + "master_SOG_table.tsv.gz", sep="\t", index_col=0); S = m.strain_columns.iloc[0].split(",")
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
p2c = {}
for sid, r in sog[S].iterrows():
    for s in S:
        for p in re.split(r"[,;] *", r[s]):
            if p: p2c[p] = m.loc[sid, "pangenome_class"] == "core"
eg = pd.read_parquet(M + "BFD_run/tables/eggnog.parquet", columns=["protein_id", "go_terms"]).dropna(subset=["go_terms"])
eg = eg[eg.protein_id.isin(p2c)]
cnt = {True: collections.Counter(), False: collections.Counter()}; n = {True: 0, False: 0}
for p, g in zip(eg.protein_id, eg.go_terms):
    ts = {t for t in g.split(",") if t.startswith("GO:")}; c = p2c[p]; n[c] += 1
    for t in ts: cnt[c][t] += 1
rows = []
for t in set(cnt[True]) | set(cnt[False]):
    a, c = cnt[False][t], cnt[True][t]
    if a + c < 10: continue
    o, p = fisher_exact([[a, n[False] - a], [c, n[True] - c]], alternative="greater"); rows.append((t, name.get(t, ""), ns.get(t, ""), a, c, o, p))
e = pd.DataFrame(rows, columns=["GO", "name", "namespace", "genes_accessory", "genes_core", "odds_ratio", "p"]).sort_values("p")
pv = e.p.values; o = np.argsort(pv); k = len(pv); adj = np.empty(k); prev = 1.0
for r, i in zip(range(k, 0, -1), o[::-1]): prev = min(prev, pv[i] * k / r); adj[i] = prev
e["fdr"] = adj; e.to_csv(O + "go_enrichment_accessory.tsv", sep="\t", index=False)
print("genes with GO: accessory", n[False], "core", n[True], "| terms tested", len(e), "| FDR<0.05:", int((e.fdr < 0.05).sum())); print(e.head(12)[["GO", "name", "genes_accessory", "genes_core", "odds_ratio", "fdr"]].to_string(index=False))
g = pd.read_csv(M + "Analysis/matrices/go_genes.tsv", sep="\t", index_col=0)[S]
v = pd.DataFrame({"name": [name.get(t, "") for t in g.index], "namespace": [ns.get(t, "") for t in g.index], "median": g.median(axis=1), "min": g.min(axis=1), "max": g.max(axis=1)}, index=g.index)
v["range"] = v["max"] - v["min"]; v["rel_range"] = v["range"] / v["median"].clip(lower=1); v.to_csv(O + "go_varying_terms.tsv", sep="\t")
t = v[(v["median"] >= 10) & (v["range"] >= 3)].sort_values("rel_range", ascending=False).head(30)
z = g.loc[t.index].sub(g.loc[t.index].median(axis=1), axis=0)
fig, ax = plt.subplots(figsize=(10, 9)); im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-4, vmax=4)
ax.set_xticks(range(16)); ax.set_xticklabels(S, rotation=90, fontsize=8); ax.set_yticks(range(len(t))); ax.set_yticklabels([f"{i} {str(nm)[:44]}" for i, nm in zip(t.index, t.name)], fontsize=7)
fig.colorbar(im, label="genes minus strain median"); ax.set_title("GO terms with the largest relative range among strains (median >=10 genes, range >=3)", fontsize=9)
fig.savefig(O + "fig_go_varying.png", dpi=200, bbox_inches="tight"); print(t[["name", "median", "min", "max"]].head(10).to_string())

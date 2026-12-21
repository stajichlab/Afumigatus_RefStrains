#!/usr/bin/env python3
"""(1) Pfam enrichment in shell/softcore SOGs vs core SOGs (Fisher exact, one-sided, BH FDR).
(2) Table of variable SOGs that carry a KO (enzyme/transporter candidates) with KEGG pathways, strains lacking, absence-check calls.
Outputs Analysis/master/: pfam_enrichment_accessory.tsv, variable_enzyme_SOGs.tsv. Descriptive; 16 related strains, no phylogenetic correction."""
import re, collections
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/master/"
m = pd.read_csv(O + "master_SOG_table.tsv.gz", sep="\t", index_col=0); S = m["strain_columns"].iloc[0].split(",")
acc = m.pangenome_class != "core"; dom = m["pfam"].fillna("")
cnt = collections.Counter(); cntc = collections.Counter()
for a, d in zip(acc, dom):
    for x in set(d.split(";")) - {""}: (cnt if a else cntc)[x] += 1
na, nc = int(acc.sum()), int((~acc).sum()); rows = []
for x in set(cnt) | set(cntc):
    a, c = cnt[x], cntc[x]
    if a + c < 5: continue
    o, p = fisher_exact([[a, na - a], [c, nc - c]], alternative="greater"); rows.append((x, a, c, round(a / na, 4), round(c / nc, 4), o, p))
e = pd.DataFrame(rows, columns=["pfam", "n_accessory_SOGs", "n_core_SOGs", "frac_accessory", "frac_core", "odds_ratio", "p"]).sort_values("p")
p = e.p.values; o = np.argsort(p); n = len(p); adj = np.empty(n); prev = 1.0
for r, i in zip(range(n, 0, -1), o[::-1]): prev = min(prev, p[i] * n / r); adj[i] = prev
e["fdr"] = adj; e.to_csv(O + "pfam_enrichment_accessory.tsv", sep="\t", index=False)
print("accessory SOGs:", na, "core:", nc, "| Pfam tested:", len(e), "| FDR<0.05:", int((e.fdr < 0.05).sum())); print(e.head(15).to_string(index=False))
kp = pd.read_csv(M + "Analysis/ref/kegg/ko_pathway.tsv", sep="\t", header=None, names=["ko", "pathway"]); kp["ko"] = kp.ko.str.replace("ko:", ""); kp = kp[kp.pathway.str.startswith(("path:ko", "ko"))]
pn = pd.read_csv(M + "Analysis/ref/kegg/pathway_names.tsv", sep="\t", header=None, names=["pathway", "name"]); pn["pathway"] = pn.pathway.str.replace("path:", "")
kp["pathway"] = kp.pathway.str.replace("path:", ""); kp = kp.merge(pn, on="pathway", how="left")
k2p = kp.groupby("ko")["name"].agg(lambda x: "; ".join(sorted(set(map(str, x)))[:4])).to_dict()
v = m[(m.pangenome_class != "core") & m.KO.notna()].copy(); v["pathways"] = v.KO.map(k2p)
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
v["strains_lacking"] = [",".join(s for s in S if not sog.loc[i, s]) for i in v.index]
v.drop(columns=["strain_columns"]).sort_values("n_strains").to_csv(O + "variable_enzyme_SOGs.tsv", sep="\t")
print("variable SOGs with a KO:", len(v), "| of those, lacking in 1-2 strains:", int((v.n_strains >= 14).sum()))

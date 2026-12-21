#!/usr/bin/env python3
"""Per KEGG pathway: how many SOGs with a KO in that pathway vary among strains, and which strains lack/duplicate them.
Input: Analysis/master/master_SOG_table.tsv.gz (copy_numbers per strain), Analysis/ref/kegg/ko_pathway.tsv, pathway_names.tsv.
Output: Analysis/master/pathway_variation.tsv, pathway_enzyme_changes.tsv (one row per SOG x pathway with copy numbers), fig_pathway_variation.png.
Variation = not all 16 strains have exactly one gene (copy number != 1 in >=1 strain). Annotation-based (eggNOG KO, plurality per SOG); see absence-check caveats in SUMMARY.md."""
import numpy as np, pandas as pd
import os
SUF = os.environ.get("KO_SUFFIX", "")  # "_union": use KofamScan+eggNOG KOs and write *_union outputs
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/master/"
m = pd.read_csv(O + f"master_SOG_table{SUF}.tsv.gz", sep="\t", index_col=0); S = m.strain_columns.iloc[0].split(",")
cn = m.copy_numbers.str.split(",", expand=True).astype(int); cn.columns = S; cn.index = m.index
m = m[m.KO.notna()].copy(); cn = cn.loc[m.index]
kp = pd.read_csv(M + "Analysis/ref/kegg/ko_pathway.tsv", sep="\t", header=None, names=["ko", "pathway"])
kp["ko"] = kp.ko.str.replace("ko:", ""); kp["pathway"] = kp.pathway.str.replace("path:", ""); kp = kp[kp.pathway.str.startswith("ko00")]   # metabolism pathways only
pn = pd.read_csv(M + "Analysis/ref/kegg/pathway_names.tsv", sep="\t", header=None, names=["pathway", "name"]); pn["pathway"] = pn.pathway.str.replace("path:", "").str.replace("map", "ko")
pn["name"] = pn.name.str.replace(r" - .*", "", regex=True)
j = m.reset_index().merge(kp, left_on="KO", right_on="ko").merge(pn, on="pathway", how="left")
cnj = cn.loc[j.SOG].reset_index(drop=True); j["varies"] = ~(cnj == 1).all(axis=1).values
j["n_lacking"] = (cnj == 0).sum(axis=1).values; j["n_multi"] = (cnj > 1).sum(axis=1).values
j[["pathway", "name", "SOG", "KO", "swissprot", "pangenome_class", "copy_numbers", "n_lacking", "n_multi"]].loc[j.varies].to_csv(O + f"pathway_enzyme_changes{SUF}.tsv", sep="\t", index=False)
g = j.groupby(["pathway", "name"]).agg(n_SOGs=("SOG", "nunique"), n_varying=("varies", "sum"), with_gap=("n_lacking", lambda x: int((x > 0).sum())), with_multi=("n_multi", lambda x: int((x > 0).sum()))).reset_index()
g["frac_varying"] = (g.n_varying / g.n_SOGs).round(3); g = g[g.n_SOGs >= 10].sort_values("frac_varying", ascending=False)
g.to_csv(O + f"pathway_variation{SUF}.tsv", sep="\t", index=False); print(g.head(15).to_string(index=False))
t = g.head(25).iloc[::-1]; fig, ax = plt.subplots(figsize=(9, 7))
ax.barh(t.name.str[:45], t.n_SOGs, color="#d9d9d9", label="SOGs with KO in pathway"); ax.barh(t.name.str[:45], t.n_varying, color="#3b6ea5", label="vary in copy number or presence")
ax.set_xlabel("SOGs (pathways with >=10 SOGs; top 25 by fraction varying)"); ax.legend(); fig.savefig(O + f"fig_pathway_variation{SUF}.png", dpi=200, bbox_inches="tight")

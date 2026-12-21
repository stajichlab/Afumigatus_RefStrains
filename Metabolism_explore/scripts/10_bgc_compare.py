#!/usr/bin/env python3
"""Compare antiSMASH biosynthetic regions across the 16 strains by shared SOGs (not by counts).
Region -> set of SOGs of its CDS genes (locus_tag, transcript suffix removed). Two regions are linked when they share
>= 3 SOGs and >= 50% of the smaller region's SOGs. Families = connected components (single linkage; may chain).
Outputs Analysis/bgc/: regions_with_family.tsv, family_presence.tsv (family x strain, region count), family_summary.tsv,
regions_per_strain.tsv, fig_bgc_family_matrix.png. NOTE: ACX4JX (eAF1560) antiSMASH output used the old, wrong GFF until rerun.
Contig-edge regions are flagged: a family 'absent' next to a contig edge needs checking. Missing family = no region, not proof of gene loss.
"""
import os, re, glob, gzip, collections
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/bgc/"; os.makedirs(O, exist_ok=True)
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
S = [c for c in sog.columns if c != "Af293"]
g2sog, pref = {}, {}
for sid, r in sog[S].iterrows():
    for s in S:
        for p in re.split(r"[,;] *", r[s]):
            if p: g2sog[re.sub(r"-T\d+$", "", p)] = sid; pref[p.split("_")[0]] = s
reg, cds = [], []
for f in sorted(glob.glob(M + "BFD_run_antismash/results/function/antismash/*/*.antismash.regions.tsv.gz")):
    reg.append(pd.read_csv(f, sep="\t")); cds.append(pd.read_csv(f.replace("regions", "cds"), sep="\t"))
reg = pd.concat(reg); cds = pd.concat(cds)
reg["strain"] = reg["genome"].map(pref); cds["sog"] = cds["locus_tag"].map(g2sog)
reg["rid"] = reg["genome"] + ":" + reg["record"] + ":" + reg["region"].astype(str); cds["rid"] = cds["genome"] + ":" + cds["record"] + ":" + cds["region"].astype(str)
sets = cds.dropna(subset=["sog"]).groupby("rid")["sog"].apply(set).to_dict()
reg["n_sog"] = reg["rid"].map(lambda r: len(sets.get(r, ())))
ids = list(reg["rid"]); par = {r: r for r in ids}
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
inv = collections.defaultdict(list)
for r in ids:
    for g in sets.get(r, ()): inv[g].append(r)
share = collections.Counter()
for g, rs in inv.items():
    if len(rs) > 40: continue
    for i in range(len(rs)):
        for j in range(i + 1, len(rs)): share[(rs[i], rs[j])] += 1
for (a, b), n in share.items():
    if n >= 3 and n >= 0.5 * min(len(sets[a]), len(sets[b])): par[find(a)] = find(b)
reg["family"] = reg["rid"].map(find)
fam_n = {f: i + 1 for i, f in enumerate(reg.groupby("family").size().sort_values(ascending=False).index)}
reg["family"] = reg["family"].map(lambda f: f"BGCF{fam_n[f]:03d}")
reg.drop(columns=["rid"]).to_csv(O + "regions_with_family.tsv", sep="\t", index=False)
pres = reg.pivot_table(index="family", columns="strain", values="region", aggfunc="count", fill_value=0).reindex(columns=S, fill_value=0)
prod = reg.groupby("family")["products"].agg(lambda x: ";".join(sorted(set(x)))); cat = reg.groupby("family")["categories"].agg(lambda x: ";".join(sorted(set(x))))
edge = reg.groupby("family")["contig_edge"].apply(lambda x: int(x.astype(str).eq("True").sum()))
fs = pd.DataFrame({"products": prod, "categories": cat, "n_strains": (pres > 0).sum(axis=1), "n_regions": pres.sum(axis=1), "n_contig_edge_regions": edge})
pres.to_csv(O + "family_presence.tsv", sep="\t"); fs.join(pres).sort_values("n_strains").to_csv(O + "family_summary.tsv", sep="\t")
rp = reg.groupby("strain").agg(regions=("region", "size"), contig_edge=("contig_edge", lambda x: int(x.astype(str).eq("True").sum()))).reindex(S)
rp["families"] = (pres > 0).sum(axis=0)
rp = rp.join(reg.pivot_table(index="strain", columns="categories", values="region", aggfunc="count", fill_value=0)); rp.to_csv(O + "regions_per_strain.tsv", sep="\t")
print(rp.to_string()); print("families:", len(fs), "| in all 16:", int((fs.n_strains == 16).sum()), "| variable:", int((fs.n_strains < 16).sum()))
var = fs[fs.n_strains < 16].sort_values("n_strains"); print(var.join(pres).to_string(max_colwidth=40))
order = fs.sort_values(["n_strains", "n_regions"]).index; v = pres.loc[order]; v = v[(v > 0).sum(axis=1) < 16]
fig, ax = plt.subplots(figsize=(9, 0.28 * len(v) + 2)); ax.imshow((v.values > 0).astype(int), aspect="auto", cmap="Blues", vmin=0, vmax=1.4)
ax.set_xticks(range(16)); ax.set_xticklabels(S, rotation=90, fontsize=8); ax.set_yticks(range(len(v))); ax.set_yticklabels([f"{f} {fs.loc[f,'products'][:30]}" for f in v.index], fontsize=7)
ax.set_title("Variable BGC families (shared-SOG families; dark = region present)"); fig.savefig(O + "fig_bgc_family_matrix.png", dpi=200, bbox_inches="tight")

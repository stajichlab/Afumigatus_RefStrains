#!/usr/bin/env python3
"""Master SOG x strain table + figures. Usage: python3.12 09_master_table.py
Table Analysis/master/master_SOG_table.tsv.gz: one row per SOG: class, n_strains, copy numbers, KO (eggNOG, plurality),
Pfam domains (present in >=50% of member genes), SwissProt best name (plurality), secreted fraction (DeepLoc extracellular+SP),
n strains with genome-level 'present_unannotated'/'absent' calls (from the parent orthogroup), selection stats if available.
Figures: fig_module_heatmap.png (varying KEGG modules, raw vs transferred), fig_pangenome_upset.png (strain-set patterns of shell SOGs).
"""
import os, re, collections
SUF = os.environ.get("KO_SUFFIX", "")  # "_union": use KofamScan+eggNOG KOs and write *_union outputs
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/master/"; os.makedirs(O, exist_ok=True)
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
S = [c for c in sog.columns if c != "Af293"]
sp = lambda v: [x for x in re.split(r"[,;] *", v) if x]
mem = {g: {s: sp(r[s]) for s in S} for g, r in sog.iterrows()}
p2g = {p: g for g, d in mem.items() for s in S for p in d[s]}
def plurality(series_by_prot, g):
    c = collections.Counter(series_by_prot.get(p) for s in S for p in mem[g][s] if series_by_prot.get(p))
    return c.most_common(1)[0][0] if c else ""
eg = pd.read_parquet(M + "BFD_run/tables/eggnog.parquet", columns=["protein_id", "kegg_ko", "preferred_name", "description"]).set_index("protein_id")
ko = {p: v.replace("ko:", "") for p, v in eg["kegg_ko"].dropna().items() if v != "-"}
if SUF == "_union":   # add the best-scoring significant KofamScan KO for genes without an eggNOG KO
    kf = pd.read_csv(M + "Analysis/kofamscan/kofam_gene_ko.tsv.gz", sep="\t").sort_values("score", ascending=False).drop_duplicates("gene")
    for g, k in zip(kf["gene"], kf["KO"]): ko.setdefault(g, k)
sw = pd.read_parquet(M + "BFD_run/tables/swissprot_best.parquet", columns=["protein_id", "protein_name"]).set_index("protein_id")["protein_name"].to_dict()
pf = pd.read_parquet(M + "BFD_run/tables/pfam.parquet", columns=["protein_id", "pfam_id"])
pf = pf[pf.protein_id.isin(p2g)]; pfd = pf.groupby("protein_id")["pfam_id"].apply(set).to_dict()
dl = pd.read_parquet(M + "BFD_run/tables/deeploc.parquet", columns=["protein_id", "localizations", "has_signal_peptide"]).set_index("protein_id")
sec = {p: ("Extracellular" in str(l)) for p, l in dl["localizations"].items() if p in p2g}
ab = pd.read_csv(M + "Analysis/absence/absence_calls.tsv", sep="\t")
ogmap = {}   # SOG id -> parent OG
rows = []
for g, d in mem.items():
    n = [len(d[s]) for s in S]; ns = sum(1 for x in n if x); genes = [p for s in S for p in d[s]]
    cls = "core" if ns == 16 else "softcore" if ns == 15 else "shell"
    pc = collections.Counter(x for p in genes for x in pfd.get(p, ())); dom = sorted(k for k, v in pc.items() if v >= 0.5 * len(genes))
    r = dict(SOG=g, OG=g.split(".")[1], pangenome_class=cls, n_strains=ns, total_genes=len(genes), copy_numbers=",".join(map(str, n)),
             KO=plurality(ko, g), swissprot=plurality(sw, g), pfam=";".join(dom),
             secreted_frac=round(float(np.mean([sec.get(p, False) for p in genes])), 2) if genes else 0)
    rows.append(r)
df = pd.DataFrame(rows).set_index("SOG")
a = ab.groupby(["group", "call"]).size().unstack(fill_value=0)
for c in ["absent", "present_unannotated", "hit_in_other_gene", "weak_hit"]:
    df["og_gap_" + c] = df["OG"].map(a[c] if c in a else {}).fillna(0).astype(int)
sel = M + "Analysis/selection/selection_screen.tsv"
if os.path.exists(sel):
    s = pd.read_csv(sel, sep="\t", index_col=0)[["mean_dS", "mean_dN", "omega", "S_poly", "N_poly", "p_excess_N", "fdr_excess_N"]]
    df = df.join(s)
df["strain_columns"] = ",".join(S)
df.to_csv(O + f"master_SOG_table{SUF}.tsv.gz", sep="\t"); print(df.shape, df.pangenome_class.value_counts().to_dict())
# figure 1: varying KEGG modules, raw vs transferred
raw = pd.read_csv(M + f"Analysis/matrices/module_completeness{SUF}.tsv", sep="\t", index_col=0)
tr = pd.read_csv(M + f"Analysis/matrices/module_completeness_transferred{SUF}.tsv", sep="\t", index_col=0)
v = tr.index[(tr[S].max(axis=1) - tr[S].min(axis=1)) > 0]
v = [m for m in v if not m.startswith(("M01016", "M01017", "M01018", "M01019", "M01020", "M01034", "M01025", "M01006"))]  # likely definition artifacts (see summary)
rv = raw.index[(raw[S].max(axis=1) - raw[S].min(axis=1)) > 0]; v = list(dict.fromkeys(list(v) + [m for m in rv if m in tr.index and m not in ("M01016",)][:0]))
fig, ax = plt.subplots(1, 2, figsize=(13, 0.45 * len(v) + 2.5), sharey=True)
for a_, d, t in zip(ax, [raw, tr], ["eggNOG KOs only", "after KO transfer within orthogroups + genome hits"]):
    im = a_.imshow(d.loc[v, S].values, aspect="auto", cmap="viridis", vmin=0, vmax=1); a_.set_title(t, fontsize=10)
    a_.set_xticks(range(16)); a_.set_xticklabels(S, rotation=90, fontsize=8)
ax[0].set_yticks(range(len(v))); ax[0].set_yticklabels([f"{m} {tr.loc[m,'name'][:42]}" for m in v], fontsize=8)
fig.colorbar(im, ax=ax, label="module completeness", shrink=0.6); fig.savefig(O + f"fig_module_heatmap{SUF}.png", dpi=200, bbox_inches="tight")
# figure 2: strain-set patterns of shell SOGs (UpSet-like)
pat = collections.Counter()
for g, d in mem.items():
    ns = sum(1 for s in S if d[s])
    if ns < 15: pat[tuple(s for s in S if not d[s]) if ns >= 8 else tuple(s for s in S if d[s])] += 1
top = pat.most_common(25)
fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 8), gridspec_kw=dict(height_ratios=[1, 1.4]), sharex=True)
a1.bar(range(len(top)), [c for _, c in top], color="#3b6ea5"); a1.set_ylabel("SOGs")
a1.set_title("Most common strain sets among variable SOGs (dots = strains lacking the SOG if present in >=8 strains; else strains having it)", fontsize=9)
for i, (k, c) in enumerate(top):
    for j, s in enumerate(S): a2.scatter(i, j, s=25, color="#c0392b" if s in k else "#dddddd")
a2.set_yticks(range(16)); a2.set_yticklabels(S, fontsize=8); fig.savefig(O + f"fig_pangenome_upset{SUF}.png", dpi=200, bbox_inches="tight")
pd.DataFrame([(";".join(k), c) for k, c in pat.most_common()], columns=["strain_set", "n_SOGs"]).to_csv(O + f"variable_SOG_strain_sets{SUF}.tsv", sep="\t", index=False)

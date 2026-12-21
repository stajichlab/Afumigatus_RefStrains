#!/usr/bin/env python3
"""Subcellular localization (DeepLoc 2.0), signal peptide (DeepLoc, Phobius, SignalP 6, TargetP 2) and mitochondrial targeting by lineage, 15 strains (A1163 removed: JCVI gene models).
Unit 1: per-strain counts of genes by DeepLoc primary localization and by secretome consensus (SP by DeepLoc and Phobius, from Analysis/secretome/secretome_protein_calls_4tools.tsv.gz),
 restricted to reference proteins (protein ids in Orthology/Refined_SOGs.tsv). Lineage test: exact permutation of strain labels (3 lineages: F statistic of one-way ANOVA on counts, 9,999 random
 permutations; lineage 3 vs rest: |difference of means|, exact over C(15,5)=3,003 labelings). BH FDR across classes with a mean count >= 5 (rarer classes are not tested).
Unit 2: SOGs with exactly one gene in each of the 15 strains; a call is 'lineage 3 specific' when all 5 lineage 3 strains share a value that none of the other 10 strains has.
 Calls: secretome consensus (True/False), DeepLoc primary localization, TargetP class (SP/mTP/noTP).
Limits: predictors are run per protein; one gene model change can flip a call; 5 strains per group; strains in a lineage are related. No experimental localization.
Outputs: Analysis/localization/{localization_counts_per_strain.tsv, localization_lineage_tests.tsv, lineage3_specific_calls.tsv}, fig_localization_lineage.{png,pdf}. Run: /usr/bin/python3.12 29_localization_by_lineage.py (no -I)."""
import itertools, re, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/localization/"; os.makedirs(O, exist_ok=True)
lin = pd.read_csv(M + "Analysis/strain_lineages.tsv", sep="\t", index_col=0)
S = sorted((s for s in lin.index if lin.loc[s, "in_16_strain_set"] == "yes" and s != "A1163"), key=lambda s: (lin.loc[s, "lineage"], s)); L = lin.loc[S, "lineage"].astype(int).values
COL = {1: "#3b6fb6", 2: "#c2185b", 3: "#e6a100"}
c = pd.read_csv(M + "Analysis/secretome/secretome_protein_calls_4tools.tsv.gz", sep="\t")
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
ref = {x for s in S for v in sog[s] for x in re.split(r"[,;] *", v) if x}
c = c[c.protein_id.isin(ref) & c.strain.isin(S)].copy(); print("reference proteins scored:", len(c), "| strains:", c.strain.nunique())
c["loc"] = c.localizations.fillna("NA")
cls = {}
loc = c.groupby(["strain", "loc"]).size().unstack(fill_value=0)
for k in loc.columns: cls[f"DeepLoc: {k}"] = loc[k]
for col, nm in (("secretome_consensus", "secretome consensus (DeepLoc+Phobius SP)"), ("sp_signalp", "SignalP6 SP"), ("sp_targetp", "TargetP SP"), ("mtp_targetp", "TargetP mTP"), ("deeploc_extracellular", "DeepLoc extracellular")):
    cls[nm] = c.groupby("strain")[col].sum()
T = pd.DataFrame(cls).reindex(S).fillna(0).astype(int); T["lineage"] = L; T.to_csv(O + "localization_counts_per_strain.tsv", sep="\t")
rng = np.random.default_rng(1)
def Fstat(y, g):
    m = y.mean(); ssb = sum((g == k).sum() * (y[g == k].mean() - m) ** 2 for k in (1, 2, 3)); ssw = sum(((y[g == k] - y[g == k].mean()) ** 2).sum() for k in (1, 2, 3)); return (ssb / 2) / (ssw / (len(y) - 3)) if ssw > 0 else 0
rows = []
l3idx = [i for i in range(len(S)) if L[i] == 3]; combos = list(itertools.combinations(range(len(S)), 5))
for k in [k for k in T.columns[:-1] if T[k].mean() >= 5]:
    y = T[k].values.astype(float); f = Fstat(y, L); p3 = (1 + sum(Fstat(y, rng.permutation(L)) >= f for _ in range(9999))) / 10000
    d = abs(y[l3idx].mean() - np.delete(y, l3idx).mean()); pl = np.mean([abs(y[list(cb)].mean() - np.delete(y, list(cb)).mean()) >= d - 1e-9 for cb in combos])
    rows.append(dict(feature=k, mean_L1=y[L == 1].mean(), mean_L2=y[L == 2].mean(), mean_L3=y[L == 3].mean(), p_3lineages=p3, p_L3_vs_rest=pl))
R = pd.DataFrame(rows)
def bh(p): o = np.argsort(p); q = np.empty(len(p)); r = p[o] * len(p) / (np.arange(len(p)) + 1); q[o] = np.minimum.accumulate(r[::-1])[::-1]; return np.minimum(q, 1)
R["fdr_3lineages"] = bh(R.p_3lineages.values); R["fdr_L3_vs_rest"] = bh(R.p_L3_vs_rest.values); R.round(4).to_csv(O + "localization_lineage_tests.tsv", sep="\t", index=False); print(R.round(4).to_string())
# unit 2
cs = c.set_index("protein_id"); rows = []
for sid, r in sog.iterrows():
    ids = [[x for x in re.split(r"[,;] *", r[s]) if x] for s in S]
    if any(len(i) != 1 for i in ids): continue
    ids = [i[0] for i in ids]
    if not all(i in cs.index for i in ids): continue
    for what, ser in (("secretome_consensus", cs.secretome_consensus), ("DeepLoc primary localization", cs["loc"]), ("TargetP class", cs.targetp)):
        v = np.array([ser[i] for i in ids]); g3 = set(v[L == 3]); rest = set(v[L != 3])
        if len(g3) == 1 and not (g3 & rest): rows.append(dict(SOG=sid, what=what, lineage3_value=list(g3)[0], others_values=";".join(sorted(map(str, rest))), **{s: x for s, x in zip(S, v)}))
D = pd.DataFrame(rows); D.to_csv(O + "lineage3_specific_calls.tsv", sep="\t", index=False); print(D.groupby("what").size())
# figure
fig, ax = plt.subplots(1, 3, figsize=(18, 5.4), gridspec_kw={"width_ratios": [1.2, 1.5, 0.9]})
tools = ["secretome consensus (DeepLoc+Phobius SP)", "SignalP6 SP", "TargetP SP", "TargetP mTP", "DeepLoc extracellular"]
for j, k in enumerate(tools):
    y = T[k].values
    for l in (1, 2, 3):
        yy = y[L == l]; ax[0].scatter(np.random.default_rng(0).normal(j + (l - 2) * 0.27, 0.03, len(yy)), yy / T[k].mean(), c=COL[l], edgecolor="k", s=36, zorder=3)
ax[0].axhline(1, c="#ccc", lw=0.8); ax[0].set_xticks(range(len(tools))); ax[0].set_xticklabels([t.replace(" (", "\n(") for t in tools], fontsize=7); ax[0].set_ylabel("genes / mean over 15 strains")
for l, cc in COL.items(): ax[0].scatter([], [], c=cc, edgecolor="k", label=f"lineage {l}")
ax[0].legend(fontsize=8); ax[0].set_title("Signal peptide / targeting calls per strain", fontsize=10)
sel = R.sort_values("p_L3_vs_rest").head(12).feature.tolist()[::-1]
for i, l in enumerate((1, 2, 3)):
    dev = [(T.loc[L == l, k].mean() / T[k].mean() - 1) * 100 for k in sel]; ax[1].scatter(dev, np.arange(len(sel)) + (i - 1) * 0.2, c=COL[l], edgecolor="k", s=40, label=f"lineage {l}", zorder=3)
ax[1].axvline(0, c="#bbb", lw=0.8); ax[1].set_yticks(range(len(sel))); ax[1].set_yticklabels([s.replace("DeepLoc: ", "")[:38] + f" (mean {T[s].mean():.0f})" for s in sel], fontsize=7)
ax[1].set_xlabel("lineage mean vs mean of 15 strains (%)"); ax[1].set_title("12 classes with the smallest lineage 3 vs rest p (DeepLoc localization, TargetP, SP)", fontsize=9); ax[1].legend(fontsize=7)
top = R[R.feature.str.startswith("DeepLoc")].sort_values("p_L3_vs_rest").head(8)
ax[2].axis("off"); ax[2].text(0, 1, "Smallest lineage 3 vs rest p (permutation)\n" + "\n".join(f"{r.feature.replace('DeepLoc: ','')[:26]:26s} p={r.p_L3_vs_rest:.3f} FDR={r.fdr_L3_vs_rest:.2f}" for r in top.itertuples()) + f"\n\nLineage 3 specific calls in core 1:1 SOGs:\n" + "\n".join(f"{k}: {n}" for k, n in D.groupby('what').size().items()), va="top", fontsize=8, family="monospace")
plt.tight_layout(); plt.savefig(O + "fig_localization_lineage.png", dpi=170); plt.savefig(O + "fig_localization_lineage.pdf")

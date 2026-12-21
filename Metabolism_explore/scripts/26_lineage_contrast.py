#!/usr/bin/env python3
"""Contrast lineages 1, 2, 3 (Analysis/strain_lineages.tsv) on genome-derived metabolism and gene content.
Outputs in Analysis/lineage3/: fig_lineage_overview.png (PCA of strains by SOG presence, KO copy number, Pfam copies + PERMANOVA),
fig_lineage_modules.png (KEGG module completeness for modules that vary, strains ordered by lineage), fig_lineage_features.png (strain x feature heatmap of
the Pfam/KO features with FDR<0.05 in the lineage 3 or subpopulation contrasts), fig_lineage_counts.png (genes, BGC regions, secreted fraction, SOG presence by lineage),
lineage_diagnostic_SOGs.tsv (SOGs present in all strains of one lineage and absent from all others; and relaxed version), permanova.tsv.
PERMANOVA: pseudo-F on Euclidean distance, 9,999 random label permutations (seed 1). n = 6/5/5 strains. Strains in one lineage are not independent samples of a random process.
Run: /usr/bin/python3.12 26_lineage_contrast.py (no -I)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; X = M + "Analysis/matrices/"; O = M + "Analysis/lineage3/"
lin = pd.read_csv(M + "Analysis/strain_lineages.tsv", sep="\t", index_col=0); S = sorted((s for s in lin.index if lin.loc[s, "in_16_strain_set"] == "yes"), key=lambda s: (lin.loc[s, "lineage"], s))
L = lin.loc[S, "lineage"].astype(int); COL = {1: "#3b6fb6", 2: "#c2185b", 3: "#e6a100"}; sc = [COL[l] for l in L]
ld = lambda f, **k: pd.read_csv(X + f, sep="\t", index_col=0, **k)
m = pd.read_csv(M + "Analysis/master/master_SOG_table_union.tsv.gz", sep="\t", index_col=0); cn = m.copy_numbers.str.split(",", expand=True).astype(int); cn.columns = m.strain_columns.iloc[0].split(","); cn = cn[S]
ko = ld("ko_genes_union.tsv")[S]; pf = ld("pfam_domain_copies_genes.tsv")[S]
sets = {"SOG presence (all SOGs)": (cn > 0).astype(float), "KO copy number (eggNOG+KofamScan)": ko, "Pfam domain copies": pf}
def pca(F):
    F = F[F.max(axis=1) != F.min(axis=1)]; Z = F.values.T.astype(float); Z = Z - Z.mean(axis=0); U, s, Vt = np.linalg.svd(Z, full_matrices=False); return U * s, s ** 2 / (s ** 2).sum()
def pseudoF(D2, lab):
    n = len(lab); g = np.unique(lab); 
    ss_t = D2[np.triu_indices(n, 1)].sum() / n; ss_w = sum(D2[np.ix_(lab == k, lab == k)][np.triu_indices((lab == k).sum(), 1)].sum() / (lab == k).sum() for k in g)
    return ((ss_t - ss_w) / (len(g) - 1)) / (ss_w / (n - len(g)))
rng = np.random.default_rng(1); perm = []
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
for a, (name, F) in zip(ax, sets.items()):
    P, ve = pca(F); a.scatter(P[:, 0], P[:, 1], c=sc, s=70, edgecolor="k")
    for i, s in enumerate(S): a.annotate(s, (P[i, 0], P[i, 1]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    a.set_xlabel(f"PC1 ({ve[0]*100:.1f}%)"); a.set_ylabel(f"PC2 ({ve[1]*100:.1f}%)"); a.set_title(name, fontsize=10)
    Z = F[F.max(axis=1) != F.min(axis=1)].values.T.astype(float); D2 = ((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1); lab = L.values; f0 = pseudoF(D2, lab)
    p = (1 + sum(pseudoF(D2, rng.permutation(lab)) >= f0 for _ in range(9999))) / 10000
    # lineage 3 vs rest only
    l3 = (lab == 3).astype(int); f3 = pseudoF(D2, l3); p3 = (1 + sum(pseudoF(D2, rng.permutation(l3)) >= f3 for _ in range(9999))) / 10000
    perm.append(dict(dataset=name, features=Z.shape[1], F_3lineages=round(f0, 3), p_3lineages=p, F_L3_vs_rest=round(f3, 3), p_L3_vs_rest=p3)); a.set_title(name + f"\nPERMANOVA: 3 lineages p={p:.4f}; lineage 3 vs rest p={p3:.4f}", fontsize=8)
for l, c in COL.items(): ax[0].scatter([], [], c=c, edgecolor="k", label=f"lineage {l}")
ax[0].legend(fontsize=8, loc="upper right"); plt.tight_layout(); plt.savefig(O + "fig_lineage_overview.png", dpi=160); plt.close()
pd.DataFrame(perm).to_csv(O + "permanova.tsv", sep="\t", index=False); print(pd.DataFrame(perm).to_string())
# module heatmap
mod = ld("module_completeness_transferred_union.tsv"); names = mod.pop("name"); mod = mod[S]; v = mod[(mod.max(axis=1) - mod.min(axis=1)) > 0]
fig, a = plt.subplots(figsize=(9, 0.32 * len(v) + 2.2)); im = a.imshow(v.values, cmap="viridis", vmin=0, vmax=1, aspect="auto")
a.set_yticks(range(len(v))); a.set_yticklabels([f"{i} {names[i][:55]}" for i in v.index], fontsize=7); a.set_xticks(range(len(S))); a.set_xticklabels(S, rotation=90, fontsize=8)
for t, c in zip(a.get_xticklabels(), sc): t.set_color(c)
plt.colorbar(im, label="module completeness"); a.set_title("KEGG modules that vary among strains (after KO transfer, eggNOG+KofamScan)\nlabel colour = lineage (1 blue, 2 magenta, 3 gold)", fontsize=9); plt.tight_layout(); plt.savefig(O + "fig_lineage_modules.png", dpi=160); plt.close()
# feature heatmap: top features from lineage-3 and subpopulation tests
rows = []
for cls, tag, src in (("Pfam_copies", "pf", pf), ("KO_transferred_presence", "ko", None)):
    for c in ("L3", "subpop4"):
        t = pd.read_csv(O + f"{cls}_{'L3' if c=='L3' else 'subpop4'}_vs_rest.tsv", sep="\t", index_col=0); t = t[t.fdr < 0.05]; rows += [(cls, c, i) for i in t.index]
kot = ld("ko_presence_transferred_union.tsv")[S]; pick = []
for cls, c, i in rows:
    pick.append((f"{'Pfam' if cls.startswith('Pf') else 'KO'} {i}", (pf if cls.startswith("Pf") else kot).loc[i, S].astype(float)))
seen = set(); H = []
for n, r in pick:
    if n not in seen: seen.add(n); H.append((n, r))
Hd = pd.DataFrame({n: r for n, r in H}).T; Hz = Hd.sub(Hd.mean(axis=1), axis=0).div(Hd.std(axis=1).replace(0, 1), axis=0)
fig, a = plt.subplots(figsize=(9, 0.2 * len(Hd) + 2)); im = a.imshow(Hz.values, cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto"); a.set_yticks(range(len(Hd))); a.set_yticklabels(Hd.index, fontsize=6)
a.set_xticks(range(len(S))); a.set_xticklabels(S, rotation=90, fontsize=8)
for t, c in zip(a.get_xticklabels(), sc): t.set_color(c)
plt.colorbar(im, label="z-score of count across strains"); a.set_title("Pfam / KO features with FDR<0.05 (lineage 3 or TTC-subpopulation contrast)", fontsize=9); plt.tight_layout(); plt.savefig(O + "fig_lineage_features.png", dpi=160); plt.close()
Hd.to_csv(O + "features_heatmap_values.tsv", sep="\t")
# counts per lineage
g = pd.read_csv(X + "genes_per_strain.tsv", sep="\t", index_col=0).genes[S]; b = pd.read_csv(M + "Analysis/bgc/regions_per_strain.tsv", sep="\t", index_col=0).regions[S]
sec = pd.read_csv(M + "Analysis/secretome/secretome_per_strain.tsv", sep="\t", index_col=0); print(sec.columns.tolist())
nsog = (cn > 0).sum(); met = {"genes": g, "BGC regions (antiSMASH)": b, "SOGs present": nsog}
if "secreted_signalp" in sec.columns: met["SignalP secreted genes"] = sec["secreted_signalp"][S]
fig, ax = plt.subplots(1, len(met), figsize=(3.4 * len(met), 3.6))
for a, (n, s) in zip(ax, met.items()):
    for l in (1, 2, 3):
        y = s[L[L == l].index]; xs = np.random.default_rng(0).normal(l, 0.05, len(y)); a.scatter(xs, y, c=COL[l], edgecolor="k", s=45); a.hlines(y.mean(), l - .25, l + .25, colors="k")
    a.set_xticks([1, 2, 3]); a.set_xticklabels(["lineage 1", "lineage 2", "lineage 3"], fontsize=8); a.set_title(n, fontsize=9)
plt.tight_layout(); plt.savefig(O + "fig_lineage_counts.png", dpi=160); plt.close()
pd.DataFrame(met).assign(lineage=L).to_csv(O + "counts_per_strain.tsv", sep="\t")
# lineage-diagnostic SOGs
rows = []
for l in (1, 2, 3):
    inn = L[L == l].index; out = L[L != l].index; pres = cn > 0; k = len(inn)
    strict = pres[inn].all(axis=1) & ~pres[out].any(axis=1); lost = ~pres[inn].any(axis=1) & pres[out].all(axis=1)
    relax = (pres[inn].sum(axis=1) >= k - 1) & (pres[out].sum(axis=1) == 0)
    for sid in cn.index[strict | lost | relax]:
        rows.append(dict(lineage=l, SOG=sid, kind="present in all lineage strains, absent elsewhere" if strict[sid] else "absent in all lineage strains, present in all others" if lost[sid] else "present in all but one lineage strain, absent elsewhere",
                         n_in_lineage=int(pres.loc[sid, inn].sum()), swissprot=m.loc[sid].swissprot, KO=m.loc[sid].KO, pfam=m.loc[sid].pfam, pangenome_class=m.loc[sid].pangenome_class))
d = pd.DataFrame(rows); d.to_csv(O + "lineage_diagnostic_SOGs.tsv", sep="\t", index=False); print(d.groupby(["lineage", "kind"]).size())

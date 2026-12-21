#!/usr/bin/env python3
"""Lineage 3 (W72310, eAF1023, eAF1090, eAF1436, eAF1560) vs lineages 1+2 (11 strains), per feature class.
Groups: Analysis/strain_lineages.tsv (from the HetSet draft; TP9 = AF100-9B). Test: exact permutation of the 16 strain labels
(C(16,5) = 4,368 labelings) on the difference in mean count (lineage 3 minus the rest); two-sided; the smallest possible p is 1/4,368 = 2.3e-4.
BH FDR within each feature class. 'separated' = every lineage 3 strain is above (or below) every other strain.
Second contrast: the 4-strain TTC-sensitive subpopulation (eAF1023, eAF1090, eAF1560, W72310) vs the other 12 (C(16,4) = 1,820 labelings).
Feature classes: KO (eggNOG + KofamScan union), KO after transfer (0/1), Pfam domain copies, GO terms, KEGG module completeness (transferred, union),
SOG gene copy number, BGC families (shared-SOG, BiG-SCAPE 0.5).
Limits: the 16 strains are not independent (lineages are clades); a lineage-3 difference is a lineage-defining difference, not evidence of selection.
A1163 (lineage 1) has outlier gene models; that adds noise to the lineage 1 group only.
Outputs: Analysis/lineage3/<class>_L3_vs_rest.tsv, <class>_subpop4_vs_rest.tsv, summary.tsv. Run: /usr/bin/python3.12 24_lineage3_compare.py (no -I)."""
import itertools, os
import numpy as np, pandas as pd
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; X = M + "Analysis/matrices/"; O = M + "Analysis/lineage3/"; os.makedirs(O, exist_ok=True)
lin = pd.read_csv(M + "Analysis/strain_lineages.tsv", sep="\t", index_col=0)
S = sorted(s for s in lin.index if lin.loc[s, "in_16_strain_set"] == "yes")
L3 = [s for s in S if lin.loc[s, "lineage"] == 3]; SUB = [s for s in S if lin.loc[s, "lineage3_ttc_subpopulation"] == "yes"]
print("L3:", L3, "| subpopulation:", SUB, "| n strains:", len(S))
def perm_p(F, grp):
    n = len(S); k = len(grp); idx = [S.index(g) for g in grp]
    ind = np.zeros(n, bool); ind[idx] = True
    combos = np.array(list(itertools.combinations(range(n), k))); Wm = np.zeros((len(combos), n)); 
    for i, c in enumerate(combos): Wm[i, c] = 1
    W = Wm / k - (1 - Wm) / (n - k)
    obs = F[:, ind].mean(axis=1) - F[:, ~ind].mean(axis=1); p = np.empty(len(F))
    for a in range(0, len(F), 2000):
        D = F[a:a + 2000] @ W.T; p[a:a + 2000] = (np.abs(D) >= np.abs(obs[a:a + 2000, None]) - 1e-9).mean(axis=1)
    sep_up = F[:, ind].min(axis=1) > F[:, ~ind].max(axis=1); sep_dn = F[:, ind].max(axis=1) < F[:, ~ind].min(axis=1)
    return obs, p, sep_up | sep_dn, ind
def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); r = p[o] * len(p) / (np.arange(len(p)) + 1); q[o] = np.minimum.accumulate(r[::-1])[::-1]; return np.minimum(q, 1)
def run(name, df, grp, tag):
    df = df[S]; df = df[(df.max(axis=1) != df.min(axis=1))]   # drop invariant features
    F = df.values.astype(float); obs, p, sep, ind = perm_p(F, grp)
    t = pd.DataFrame({"diff_mean_L3_minus_rest": obs, "mean_group": F[:, ind].mean(axis=1), "mean_rest": F[:, ~ind].mean(axis=1), "p_perm": p, "fdr": bh(p), "separated": sep}, index=df.index)
    t = pd.concat([t, df], axis=1).sort_values(["fdr", "p_perm", "diff_mean_L3_minus_rest"], key=lambda c: c if c.name != "diff_mean_L3_minus_rest" else -c.abs())
    t.to_csv(O + f"{name}_{tag}.tsv", sep="\t"); return dict(class_=name, contrast=tag, features_tested=len(t), fdr_lt_0_05=int((t.fdr < 0.05).sum()), separated=int(t.separated.sum()), min_p=float(t.p_perm.min()))
ko = pd.read_csv(X + "ko_genes_union.tsv", sep="\t", index_col=0); kot = pd.read_csv(X + "ko_presence_transferred_union.tsv", sep="\t", index_col=0)
pf = pd.read_csv(X + "pfam_domain_copies_genes.tsv", sep="\t", index_col=0); go = pd.read_csv(X + "go_genes.tsv", sep="\t", index_col=0)
mod = pd.read_csv(X + "module_completeness_transferred_union.tsv", sep="\t", index_col=0).drop(columns="name")
m = pd.read_csv(M + "Analysis/master/master_SOG_table_union.tsv.gz", sep="\t", index_col=0); cn = m.copy_numbers.str.split(",", expand=True).astype(int); cn.columns = m.strain_columns.iloc[0].split(","); 
bg = pd.read_csv(M + "Analysis/bgc/family_presence.tsv", sep="\t", index_col=0); bs = pd.read_csv(M + "Analysis/bgc/bigscape_gcf_presence_c0.5.tsv", sep="\t", index_col=0)
classes = {"KO_union": ko, "KO_transferred_presence": kot, "Pfam_copies": pf, "GO_genes": go, "KEGG_module_completeness": mod, "SOG_copy_number": cn, "BGC_families_SOG": bg, "BGC_GCF_bigscape0.5": bs}
rows = []
for name, df in classes.items():
    for tag, grp in (("L3_vs_rest", L3), ("subpop4_vs_rest", SUB)): rows.append(run(name, df, grp, tag)); print(rows[-1])
pd.DataFrame(rows).to_csv(O + "summary.tsv", sep="\t", index=False)

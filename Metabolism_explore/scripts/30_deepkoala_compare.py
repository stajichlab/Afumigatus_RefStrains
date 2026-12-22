#!/usr/bin/python3.12
"""Compare DeepKOALA (202612) KO calls with KofamScan, per strain, and test lineage differences.

Inputs : Analysis/deepkoala/raw/<strain>.deepkoala_202612.tsv.gz  (above_threshold == 1 are calls)
         Analysis/kofamscan/kofam_gene_ko.tsv.gz                    (KofamScan, strain gene KO score evalue)
         Analysis/strain_lineages.tsv
Outputs: Analysis/deepkoala/ko_genes_deepkoala.tsv        KO x strain, genes per KO (isoforms collapsed)
         Analysis/deepkoala/deepkoala_vs_kofam_per_strain.tsv
         Analysis/deepkoala/ko_presence_deepkoala_vs_kofam.tsv   KOs whose presence/absence differs
         Analysis/deepkoala/lineage3_ko_tests_deepkoala.tsv
Gene id = protein id without the trailing -T<n> isoform suffix (A1163 has one model per gene).
"""
import gzip
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis")
DK = ROOT / "deepkoala"
ISO = re.compile(r"-T\d+$")


def gene_of(p):
    return ISO.sub("", p)


lin = pd.read_csv(ROOT / "strain_lineages.tsv", sep="\t")
lin = lin[lin["in_16_strain_set"].astype(str) == "yes"]
strain_lin = dict(zip(lin["strain"], lin["lineage"]))
strains = sorted(strain_lin)

kofam = pd.read_csv(ROOT / "kofamscan" / "kofam_gene_ko.tsv.gz", sep="\t")
kofam["gene"] = kofam["gene"].map(gene_of)

rows, dk_pairs = [], []
for s in strains:
    d = pd.read_csv(DK / "raw" / f"{s}.deepkoala_202612.tsv.gz", sep="\t")
    n_prot = len(d)
    d = d[d["above_threshold"] == 1].copy()
    d["gene"] = d["id_protein"].map(gene_of)
    p = d[["gene", "id_ko"]].drop_duplicates().assign(strain=s)
    dk_pairs.append(p)
    k = kofam[kofam["strain"] == s][["gene", "KO"]].drop_duplicates()
    dset = set(zip(p["gene"], p["id_ko"]))
    kset = set(zip(k["gene"], k["KO"]))
    dg, kg = {g for g, _ in dset}, {g for g, _ in kset}
    both = dg & kg
    d_map = p.groupby("gene")["id_ko"].apply(set)
    k_map = k.groupby("gene")["KO"].apply(set)
    same = sum(1 for g in both if d_map[g] & k_map[g])
    rows.append(dict(strain=s, lineage=strain_lin[s], proteins=n_prot,
                     deepkoala_genes_with_ko=len(dg), kofam_genes_with_ko=len(kg),
                     genes_both=len(both), genes_both_share_a_ko=same,
                     only_deepkoala=len(dg - kg), only_kofam=len(kg - dg),
                     deepkoala_distinct_ko=p["id_ko"].nunique(), kofam_distinct_ko=k["KO"].nunique()))
cmp_ = pd.DataFrame(rows)
cmp_.to_csv(DK / "deepkoala_vs_kofam_per_strain.tsv", sep="\t", index=False)

dkp = pd.concat(dk_pairs)
mat = dkp.groupby(["id_ko", "strain"]).size().unstack(fill_value=0).reindex(columns=strains, fill_value=0)
mat.index.name = "KO"
mat.to_csv(DK / "ko_genes_deepkoala.tsv", sep="\t")

kmat = (kofam.drop_duplicates(["strain", "gene", "KO"]).groupby(["KO", "strain"]).size()
        .unstack(fill_value=0).reindex(columns=strains, fill_value=0))

# KO presence/absence variation in each tool, and where the tools disagree
dpa, kpa = (mat > 0), (kmat > 0)
allko = sorted(set(dpa.index) | set(kpa.index))
dpa, kpa = dpa.reindex(allko, fill_value=False), kpa.reindex(allko, fill_value=False)
out = pd.DataFrame({"n_strains_deepkoala": dpa.sum(1), "n_strains_kofam": kpa.sum(1)})
out["variable_deepkoala"] = out.n_strains_deepkoala.between(1, len(strains) - 1)
out["variable_kofam"] = out.n_strains_kofam.between(1, len(strains) - 1)
out["presence_calls_differ"] = (dpa != kpa).sum(1)
out[out.presence_calls_differ > 0].to_csv(DK / "ko_presence_deepkoala_vs_kofam.tsv", sep="\t")

# Lineage 3 vs the other 11 strains: exact permutation of labels on the KO presence matrix
rng = np.random.default_rng(1)
l3 = np.array([strain_lin[s] == 3 or strain_lin[s] == "3" for s in strains])
res = []
for ko in dpa.index[dpa.sum(1).between(1, len(strains) - 1)]:
    v = dpa.loc[ko].to_numpy().astype(float)
    obs = abs(v[l3].mean() - v[~l3].mean())
    perm = [abs(v[list(c)].mean() - v[[i for i in range(len(v)) if i not in c]].mean())
            for c in itertools.combinations(range(len(v)), l3.sum())]
    p = (np.array(perm) >= obs - 1e-12).mean()
    res.append((ko, v[l3].sum(), v[~l3].sum(), p))
t = pd.DataFrame(res, columns=["KO", "n_L3_with_KO", "n_other_with_KO", "p_perm"])
m = len(t)
order = t.p_perm.rank(method="first")
t = t.sort_values("p_perm")
t["fdr_bh"] = np.minimum.accumulate((t.p_perm * m / np.arange(1, m + 1))[::-1])[::-1].clip(upper=1)
t.to_csv(DK / "lineage3_ko_tests_deepkoala.tsv", sep="\t", index=False)

print(cmp_.to_string(index=False))
print("\nTotals: DeepKOALA distinct KOs", len(mat), "| KofamScan distinct KOs", len(kmat))
print("Variable KOs: DeepKOALA", int(out.variable_deepkoala.sum()), "| KofamScan", int(out.variable_kofam.sum()),
      "| both", int((out.variable_deepkoala & out.variable_kofam).sum()))
print("KOs with differing presence calls in >=1 strain:", int((out.presence_calls_differ > 0).sum()))
print("L3 vs rest, DeepKOALA KO presence: tested", m, "| FDR<0.05:", int((t.fdr_bh < 0.05).sum()),
      "| min p", t.p_perm.min())

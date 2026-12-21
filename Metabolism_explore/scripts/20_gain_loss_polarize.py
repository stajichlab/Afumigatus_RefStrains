#!/usr/bin/env python3
"""Polarize SOG presence/absence with one outgroup (A. fischeri NRRL 181; diamond blastp, evalue 1e-10, identity >=40%, query coverage >=50%).
For each non-core SOG (present in 1-15 of 16 strains): outgroup homolog present => the gene is probably ancestral and absence in some strains is a loss (parsimony, one outgroup);
no outgroup homolog => presence in a subset of strains is consistent with gain (or loss in the outgroup lineage; a single outgroup cannot tell these apart).
A strain gap is 'confirmed' only if the genome-level check (Analysis/absence) called the parent orthogroup absent in that strain.
Outputs: Analysis/master/sog_polarity.tsv, gain_loss_summary.tsv, fig_gain_loss.png. Run without -I; needs diamond."""
import re, subprocess, os, collections
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; O = M + "Analysis/master/"; G = M + "Analysis/selection/outgroup/"
m = pd.read_csv(O + "master_SOG_table.tsv.gz", sep="\t", index_col=0); S = m.strain_columns.iloc[0].split(",")
sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
prot = {}
for s in S:
    k = None
    for l in open(f"{M}Orthology/input/{s}.fa"):
        if l[0] == ">": k = l[1:].strip(); prot[k] = []
        else: prot[k].append(l.strip())
prot = {a: "".join(b) for a, b in prot.items()}
nc = m[m.pangenome_class != "core"]
with open(G + "noncore_query.faa", "w") as o:
    for sid in nc.index:
        g = max((x for s in S for x in re.split(r"[,;] *", sog.loc[sid, s]) if x), key=lambda x: len(prot[x]), default=None)
        if g: o.write(f">{sid}|{g}\n{prot[g]}\n")
subprocess.run(["diamond", "blastp", "-q", G + "noncore_query.faa", "-d", G + "out", "-o", G + "noncore_vs_out.tsv", "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore", "--max-target-seqs", "1", "--evalue", "1e-10", "-p", "8"], check=True, capture_output=True)
h = pd.read_csv(G + "noncore_vs_out.tsv", sep="\t", names=["q", "s", "pident", "length", "qlen", "slen", "evalue", "bitscore"])
h["cov"] = h.length / h.qlen; h = h[(h.pident >= 40) & (h["cov"] >= 0.5)]; h["SOG"] = h.q.str.split("|").str[0]; has = set(h.SOG)
ab = pd.read_csv(M + "Analysis/absence/absence_calls.tsv", sep="\t"); abs_ = set(zip(ab[ab.call == "absent"].group, ab[ab.call == "absent"].strain))
rows = []
for sid, r in nc.iterrows():
    n = r.n_strains; lack = [s for s in S if not sog.loc[sid, s]]
    conf = sum(1 for s in lack if (r.OG, s) in abs_)
    rows.append((sid, r.OG, n, "ancestral_present_in_outgroup_loss" if sid in has else "no_outgroup_homolog_gain_or_outgroup_loss", len(lack), conf, r.pangenome_class, r.KO, r.swissprot, ",".join(lack)))
d = pd.DataFrame(rows, columns=["SOG", "OG", "n_strains", "polarity", "n_strains_lacking", "n_lacking_confirmed_absent_in_genome", "pangenome_class", "KO", "swissprot", "strains_lacking"])
d.to_csv(O + "sog_polarity.tsv", sep="\t", index=False)
d["bin"] = pd.cut(d.n_strains, [0, 1, 4, 8, 12, 14, 15], labels=["1", "2-4", "5-8", "9-12", "13-14", "15"])
t = d.groupby(["bin", "polarity"], observed=True).size().unstack(fill_value=0); t.to_csv(O + "gain_loss_summary.tsv", sep="\t"); print(t.to_string())
print("non-core SOGs:", len(d), "| with outgroup homolog:", int((d.polarity.str.startswith("ancestral")).sum()))
loss = d[d.polarity.str.startswith("ancestral")]
print("SOGs with outgroup homolog and >=1 genome-confirmed absence:", int((loss.n_lacking_confirmed_absent_in_genome > 0).sum()))
per = collections.Counter(s for _, r in loss.iterrows() for s in r.strains_lacking.split(",") if s and (r.OG, s) in abs_)
print("genome-confirmed losses (outgroup homolog present) per strain:", dict(sorted(per.items(), key=lambda x: -x[1])))
t.plot(kind="bar", stacked=True, figsize=(7, 4), color=["#c0392b", "#7f8c8d"]); plt.ylabel("non-core SOGs"); plt.xlabel("strains with the SOG"); plt.title("Non-core SOGs by presence of an A. fischeri homolog"); plt.tight_layout(); plt.savefig(O + "fig_gain_loss.png", dpi=180)
pd.Series(per).rename("confirmed_losses").to_csv(O + "confirmed_losses_per_strain.tsv", sep="\t")

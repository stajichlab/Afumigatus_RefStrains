#!/usr/bin/env python3
"""Per-strain feature x strain gene-count matrices from the BFD tables.

Unit: genes, using one transcript per gene (the proteins in Orthology/input/<strain>.fa, longest CDS).
Features: eggNOG KEGG KO, GO, EC, KEGG pathway; Pfam domains (genes with >= 1 copy, and domain copies).
Writes Analysis/matrices/<feature>_genes.tsv (rows = feature, columns = strains) and
Analysis/matrices/<feature>_variation.tsv (min, max, range, n strains absent, class).
Caveat written into the output README: eggNOG assigns KO/GO by homology transfer. A missing KO means
"no assignment", not "gene absent".
Run: /usr/bin/python3.12 01_feature_matrices.py   (needs pandas + pyarrow from the user site; do not use -I)
"""
import os, re, collections
import pandas as pd

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
T = M + "/BFD_run/tables/"
OUT = M + "/Analysis/matrices/"
os.makedirs(OUT, exist_ok=True)

samples = pd.read_parquet(T + "samples.parquet")
prefix2strain = dict(zip(samples["LOCUSTAG"], samples["STRAIN"]))
strains = sorted(prefix2strain.values())

# one transcript per gene
keep = {}
for s in strains:
    with open(f"{M}/Orthology/input/{s}.fa") as f:
        keep[s] = {l[1:].strip() for l in f if l[0] == ">"}
all_keep = {p: s for s, ids in keep.items() for p in ids}
n_genes = {s: len(keep[s]) for s in strains}
pd.Series(n_genes, name="genes").to_csv(OUT + "genes_per_strain.tsv", sep="\t")

def strain_of(pid): return all_keep.get(pid)

def split_terms(x, sep=","):
    if x is None or x in ("", "-"): return []
    return [t for t in x.split(sep) if t and t != "-"]

def matrix(pairs):
    """pairs: iterable of (strain, protein, feature); genes counted once per (protein, feature)."""
    d = collections.defaultdict(lambda: collections.Counter())
    seen = set()
    for s, p, f in pairs:
        if (p, f) in seen: continue
        seen.add((p, f)); d[f][s] += 1
    df = pd.DataFrame(d).T.reindex(columns=strains).fillna(0).astype(int)
    return df.sort_index()

def variation(df):
    v = pd.DataFrame({"min": df.min(axis=1), "max": df.max(axis=1)})
    v["range"] = v["max"] - v["min"]
    v["n_strains_absent"] = (df == 0).sum(axis=1)
    v["median"] = df.median(axis=1)
    cls = []
    for f, r in v.iterrows():
        if r["n_strains_absent"] == 0 and r["range"] == 0: cls.append("invariant")
        elif r["n_strains_absent"] == 0: cls.append("copy_number_varies")
        elif r["n_strains_absent"] == len(strains) - 1: cls.append("singleton_strain")
        elif r["n_strains_absent"] == len(strains): cls.append("absent")
        else: cls.append("presence_absence")
    v["class"] = cls
    return v

def write(name, df):
    df.to_csv(OUT + f"{name}_genes.tsv", sep="\t")
    v = variation(df); v.to_csv(OUT + f"{name}_variation.tsv", sep="\t")
    print(f"{name}: {len(df)} features; {dict(v['class'].value_counts())}")

# --- eggNOG
eg = pd.read_parquet(T + "eggnog.parquet", columns=["protein_id", "kegg_ko", "kegg_pathway", "go_terms", "ec"])
eg["strain"] = eg["protein_id"].map(strain_of)
eg = eg[eg["strain"].notna()]
cov = eg.groupby("strain").agg(proteins_with_hit=("protein_id", "nunique"),
                               with_ko=("kegg_ko", lambda x: sum(1 for v in x if split_terms(v))),
                               with_go=("go_terms", lambda x: sum(1 for v in x if split_terms(v))),
                               with_ec=("ec", lambda x: sum(1 for v in x if split_terms(v))))
cov["genes"] = pd.Series(n_genes)
cov.to_csv(OUT + "eggnog_coverage_per_strain.tsv", sep="\t")
print(cov)
def explode(col, fix=lambda t: t):
    for s, p, v in zip(eg["strain"], eg["protein_id"], eg[col]):
        for t in split_terms(v): yield s, p, fix(t)
write("ko", matrix(explode("kegg_ko", lambda t: t.replace("ko:", ""))))
write("go", matrix(explode("go_terms")))
write("ec", matrix(explode("ec")))
# KEGG pathway: keep ko#### ids only (map#### duplicates them)
write("kegg_pathway", matrix((s, p, t) for s, p, t in explode("kegg_pathway") if t.startswith("ko")))

# --- Pfam (hmmscan tables, column names from the BFD merge)
pf = pd.read_parquet(T + "pfam.parquet", columns=["protein_id", "pfam_acc", "pfam_id"])
pf["strain"] = pf["protein_id"].map(strain_of)
pf = pf[pf["strain"].notna()]
pf["feature"] = pf["pfam_acc"].str.split(".").str[0] + "|" + pf["pfam_id"]
write("pfam", matrix(zip(pf["strain"], pf["protein_id"], pf["feature"])))
# Pfam domain copies (a gene with 3 copies of a domain counts 3)
dc = pf.groupby(["feature", "strain"]).size().unstack("strain").reindex(columns=strains).fillna(0).astype(int)
write("pfam_domain_copies", dc)

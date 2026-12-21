#!/usr/bin/env python3
"""McDonald-Kreitman screen with an outgroup (Aspergillus fischeri NRRL 181, NCBI GCF_000149645.3).
Steps: (1) reciprocal best diamond hit between the 47_10 member of each QC-passed single-copy core SOG (Analysis/selection/selection_screen.tsv, qc_pass) and the outgroup proteome
(min identity 50%, query and subject coverage >= 70%); (2) mafft protein alignment of 16 strains + outgroup, back-translation, complete columns only;
(3) polymorphism within the 16 strains (Pn, Ps: variable codon columns classed by minor alleles, as in script 08); fixed differences (Dn, Ds: columns monomorphic in the strains that differ in the outgroup,
NG86 pathway-averaged counts). Columns that are polymorphic are not counted as divergence.
Statistics: Fisher exact test on [[Dn, Ds],[Pn, Ps]] per gene (two-sided), BH FDR; neutrality index NI = (Pn/Ps)/(Dn/Ds); alpha = 1 - NI; direction of selection DoS = Dn/(Dn+Ds) - Pn/(Pn+Ps).
Positive DoS with small FDR = excess fixed nonsynonymous differences (consistent with adaptive substitution). Negative DoS = excess nonsynonymous polymorphism (weak purifying selection or balancing selection).
Caveats: one outgroup sequence, dS to the outgroup near saturation for some genes (reported), few sites per gene (low power), no recombination or demography control, recently diverged strains share ancestry (polymorphism is not independent).
Usage: 19_mk_outgroup.py   (needs diamond and mafft in PATH; run from a job). Output: Analysis/selection/mk_screen.tsv, mk_summary.txt, mk_pairs.tsv"""
import os, sys, re, gzip, subprocess, tempfile, itertools, math, collections
sys.argv = [sys.argv[0], "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Orthology/Refined_SOGs.tsv"]
import importlib.util
M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/"; OG = M + "Analysis/selection/outgroup/"; OUT = M + "Analysis/selection/"
spec = importlib.util.spec_from_file_location("s08", M + "scripts/08_selection_screen.py"); s08 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s08)
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import fisher_exact
strains, TR, CODONS, IDX, SD, ND = s08.strains, s08.TR, s08.CODONS, s08.IDX, s08.SD, s08.ND
# outgroup sequences keyed by protein_id (XP_...)
def readfa(p):
    d, k, h = {}, None, {}
    for l in gzip.open(p, "rt"):
        if l[0] == ">":
            k = re.search(r"protein_id=([^\]]+)", l); k = k.group(1) if k else l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {a: "".join(b).upper() for a, b in d.items()}
OP = readfa(OG + "GCF_000149645.3_ASM14964v4_translated_cds.faa.gz"); OC = readfa(OG + "GCF_000149645.3_ASM14964v4_cds_from_genomic.fna.gz")
def pairs():
    f = OUT + "mk_pairs.tsv"
    if os.path.exists(f): return pd.read_csv(f, sep="\t")
    sel = pd.read_csv(OUT + "selection_screen.tsv", sep="\t", index_col=0); sel = sel[sel.qc_pass]
    sog = pd.read_csv(M + "Orthology/Refined_SOGs.tsv", sep="\t", index_col=0, dtype=str).fillna("")
    q = {sid: sog.loc[sid, "47_10"] for sid in sel.index}
    with open(OG + "query.faa", "w") as o:
        s08.load()
        for sid, g in q.items(): o.write(f">{sid}|{g}\n{s08.PROT[g]}\n")
    with open(OG + "out.faa", "w") as o:
        for k, v in OP.items(): o.write(f">{k}\n{v}\n")
    subprocess.run(["diamond", "makedb", "--in", OG + "out.faa", "-d", OG + "out"], check=True, capture_output=True)
    subprocess.run(["diamond", "makedb", "--in", OG + "query.faa", "-d", OG + "query"], check=True, capture_output=True)
    cols = "qseqid sseqid pident length qlen slen evalue bitscore"
    for a, b, f2 in [(OG + "query.faa", OG + "out", "fw.tsv"), (OG + "out.faa", OG + "query", "rv.tsv")]:
        subprocess.run(["diamond", "blastp", "-q", a, "-d", b, "-o", OG + f2, "--outfmt", "6"] + cols.split() + ["--max-target-seqs", "1", "--evalue", "1e-10", "-p", "8"], check=True, capture_output=True)
    fw = pd.read_csv(OG + "fw.tsv", sep="\t", names=cols.split()); rv = pd.read_csv(OG + "rv.tsv", sep="\t", names=cols.split())
    fw["cov_q"] = fw.length / fw.qlen; fw["cov_s"] = fw.length / fw.slen; fw = fw[(fw.pident >= 50) & (fw.cov_q >= 0.7) & (fw.cov_s >= 0.7)]
    rvm = dict(zip(rv.qseqid, rv.sseqid)); fw = fw[[rvm.get(s) == q for s, q in zip(fw.sseqid, fw.qseqid)]]
    fw = fw.assign(SOG=fw.qseqid.str.split("|").str[0], out_protein=fw.sseqid)[["SOG", "out_protein", "pident", "cov_q", "cov_s"]]
    fw.to_csv(f, sep="\t", index=False); return fw
def fa_str(t):
    d, k = {}, None
    for l in t.splitlines():
        if l.startswith(">"): k = l[1:].strip(); d[k] = []
        else: d[k].append(l.strip())
    return {a: "".join(b).upper() for a, b in d.items()}
def mk(args):
    sid, out = args
    ids = [s08.sog.loc[sid, s] for s in strains]
    try:
        with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as td:
            with open(f"{td}/p.faa", "w") as o:
                for s, i in zip(strains, ids): o.write(f">{s}\n{s08.PROT[i]}\n")
                o.write(f">OUT\n{OP[out]}\n")
            al = fa_str(subprocess.run(["mafft", "--auto", "--quiet", f"{td}/p.faa"], capture_output=True, text=True, check=True).stdout)
    except Exception as e: return sid, None, "mafft"
    names = strains + ["OUT"]; nts = [s08.CDS[i].upper() for i in ids] + [OC[out]]; cod = []
    for nm, nt in zip(names, nts):
        aa = al[nm]; k = 0; row = []
        for a in aa:
            if a == "-": row.append(None); continue
            c = nt[3 * k: 3 * k + 3]; k += 1
            if len(c) < 3 or c not in TR: return sid, None, "bad_codon"
            if TR[c] == "*": return sid, None, "internal_stop"
            if TR[c] != a and a != "X": return sid, None, "cds_protein_mismatch"
            row.append(c)
        cod.append(row)
    L = len(cod[0]); keep = [j for j in range(L) if all(r[j] is not None for r in cod)]
    if len(keep) < 60: return sid, None, "short_alignment"
    Pn = Ps = Dn = Ds = 0.0; sites_s = 0.0
    for j in keep:
        col = [IDX[r[j]] for r in cod[:-1]]; o = IDX[cod[-1][j]]; u = set(col)
        if len(u) == 1:
            a = col[0]
            if a != o: Ds += SD[a, o]; Dn += ND[a, o]
        else:
            vals, cnt = np.unique(col, return_counts=True); maj = vals[cnt.argmax()]; syn = nonsyn = False
            for v in vals:
                if v == maj: continue
                if SD[maj, v] > ND[maj, v] or (SD[maj, v] == ND[maj, v] and TR[CODONS[maj]] == TR[CODONS[v]]): syn = True
                else: nonsyn = True
            Ps += int(syn); Pn += int(nonsyn)
    dS_out = float(np.mean([SD[IDX[cod[0][j]], IDX[cod[-1][j]]] for j in keep])) 
    return sid, dict(L_codons=len(keep), Pn=Pn, Ps=Ps, Dn=round(Dn, 2), Ds=round(Ds, 2), subs_per_codon_syn_vs_out=round(dS_out, 4)), None
if __name__ == "__main__":
    s08.load(); pr = pairs(); print(len(pr), "reciprocal best-hit pairs with the outgroup")
    with Pool(int(os.environ.get("SLURM_CPUS_ON_NODE", 8))) as pool: res = pool.map(mk, list(zip(pr.SOG, pr.out_protein)), chunksize=20)
    rows, drop = [], []
    for sid, d, e in res:
        if d is None: drop.append(e)
        else: d["SOG"] = sid; rows.append(d)
    df = pd.DataFrame(rows).set_index("SOG")
    p = []
    for _, r in df.iterrows():
        tab = [[round(r.Dn), round(r.Ds)], [int(r.Pn), int(r.Ps)]]
        p.append(fisher_exact(tab)[1] if min(sum(tab[0]), sum(tab[1])) > 0 and r.Dn + r.Ds + r.Pn + r.Ps > 0 else 1.0)
    df["p_MK"] = p; pv = np.array(p); o = np.argsort(pv); n = len(pv); adj = np.empty(n); prev = 1.0
    for rk, i in zip(range(n, 0, -1), o[::-1]): prev = min(prev, pv[i] * n / rk); adj[i] = prev
    df["fdr_MK"] = adj
    df["NI"] = (df.Pn / df.Ps.replace(0, np.nan)) / (df.Dn / df.Ds.replace(0, np.nan)); df["alpha"] = 1 - df.NI
    df["DoS"] = df.Dn / (df.Dn + df.Ds).replace(0, np.nan) - df.Pn / (df.Pn + df.Ps).replace(0, np.nan)
    df.to_csv(OUT + "mk_screen.tsv", sep="\t", float_format="%.5g")
    with open(OUT + "mk_summary.txt", "w") as f:
        f.write(f"pairs {len(pr)}; scored {len(df)}; dropped {len(drop)} {dict(collections.Counter(drop))}\n")
        f.write(f"totals: Pn {df.Pn.sum():.0f} Ps {df.Ps.sum():.0f} Dn {df.Dn.sum():.0f} Ds {df.Ds.sum():.0f}; pooled NI {(df.Pn.sum()/df.Ps.sum())/(df.Dn.sum()/df.Ds.sum()):.3f}\n")
        f.write(f"mean DoS {df.DoS.mean():.3f}; genes DoS>0: {(df.DoS>0).sum()}, DoS<0: {(df.DoS<0).sum()}\n")
        f.write(f"FDR<0.05: {(df.fdr_MK<0.05).sum()} (DoS>0: {((df.fdr_MK<0.05)&(df.DoS>0)).sum()}, DoS<0: {((df.fdr_MK<0.05)&(df.DoS<0)).sum()})\n")
    print(open(OUT + "mk_summary.txt").read())

#!/usr/bin/env python3
"""Within-species coding-sequence screen on single-copy core SOGs (16 strains).

For each SOG with exactly one gene in each of the 16 strains:
  1. align proteins (mafft --auto), back-translate onto the CDS (codon alignment); genes whose CDS does not
     translate to its protein, or that have an internal stop, are dropped and counted;
  2. mean pairwise dN, dS, dN/dS (Nei-Gojobori 1986 with Jukes-Cantor correction) over the 120 strain pairs;
  3. segregating sites: each variable codon column is classed synonymous or nonsynonymous by its minor alleles
     (a column with both counts once in each class). Sites available: mean NG86 synonymous / nonsynonymous sites.
  4. excess-nonsynonymous test: with r = genome-wide (N_poly/N_sites)/(S_poly/S_sites), expected N fraction
     q = r*Nsites/(r*Nsites + Ssites). One-sided binomial P(X >= N_poly | N_poly + S_poly, q), BH FDR.
Outputs in Analysis/selection/: selection_screen.tsv, selection_summary.txt, dropped.tsv
Caveats (also in the summary): within one species, differences are polymorphisms, not fixed substitutions, so
dN/dS > 1 or an excess of N polymorphism can mean positive/balancing selection OR relaxed constraint. Recombination,
gene-model errors and low diversity (many genes have S_poly = 0) limit the screen. It ranks genes. It does not prove selection.
Run (job): python3.12 08_selection_screen.py <Refined_SOGs.tsv> [limit] ; needs mafft in PATH, pandas, numpy, scipy.
"""
import os, sys, re, subprocess, tempfile, itertools, math
from multiprocessing import Pool
import numpy as np, pandas as pd

M = "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore"
OUT = M + "/Analysis/selection/"; os.makedirs(OUT, exist_ok=True)
sogf = sys.argv[1]; LIMIT = int(sys.argv[2]) if len(sys.argv) > 2 else None
sog = pd.read_csv(sogf, sep="\t", index_col=0, dtype=str).fillna("")
strains = [c for c in sog.columns if c != "Af293"]

BASES = "TCAG"; AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = ["".join(c) for c in itertools.product(BASES, repeat=3)]; TR = dict(zip(CODONS, AA)); IDX = {c: i for i, c in enumerate(CODONS)}
def syn_sites(c):
    if TR[c] == "*": return 0.0
    s = 0.0
    for p in range(3):
        n = sum(1 for b in BASES if b != c[p] and TR[c[:p] + b + c[p + 1:]] == TR[c]); s += n / 3.0
    return s
SS = np.array([syn_sites(c) for c in CODONS])
def pair_diff(a, b):
    """mean over shortest pathways of (syn, nonsyn) differences between two sense codons"""
    pos = [i for i in range(3) if a[i] != b[i]]
    if not pos: return 0.0, 0.0
    sd = nd = 0.0; paths = list(itertools.permutations(pos))
    ok = 0
    for path in paths:
        cur = a; s = n = 0; bad = False
        for p in path:
            nxt = cur[:p] + b[p] + cur[p + 1:]
            if TR[nxt] == "*": bad = True; break
            if TR[nxt] == TR[cur]: s += 1
            else: n += 1
            cur = nxt
        if not bad: sd += s; nd += n; ok += 1
    return (sd / ok, nd / ok) if ok else (np.nan, np.nan)
SD = np.zeros((64, 64)); ND = np.zeros((64, 64))
for i, a in enumerate(CODONS):
    for j, b in enumerate(CODONS):
        if TR[a] == "*" or TR[b] == "*": SD[i, j] = ND[i, j] = np.nan
        else: SD[i, j], ND[i, j] = pair_diff(a, b)

def fasta(p):
    d, k = {}, None
    for l in open(p):
        if l[0] == ">": k = l[1:].split()[0]; d[k] = []
        else: d[k].append(l.strip())
    return {a: "".join(b) for a, b in d.items()}
PROT = {}; CDS = {}
def load():
    for s in strains:
        PROT.update(fasta(f"{M}/Orthology/input/{s}.fa")); CDS.update(fasta(f"{M}/Orthology/cds/{s}.cds.fa"))

def jc(p):
    return -0.75 * math.log(1 - 4.0 * p / 3.0) if p < 0.75 else float("nan")

def one(args):
    sid, ids = args
    if not PROT: load()
    try:
        with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as td:
            fa_in = f"{td}/p.faa"
            with open(fa_in, "w") as o:
                for s, i in zip(strains, ids): o.write(f">{s}\n{PROT[i]}\n")
            aln = subprocess.run(["mafft", "--auto", "--quiet", fa_in], capture_output=True, text=True, check=True).stdout
        al = fasta_str(aln)
    except Exception as e:
        return sid, None, f"mafft:{e}"
    cod = []
    for s, i in zip(strains, ids):
        nt = CDS[i].upper(); aa = al[s]; k = 0; row = []
        for a in aa:
            if a == "-": row.append(None); continue
            c = nt[3 * k: 3 * k + 3]; k += 1
            if len(c) < 3 or c not in TR: return sid, None, "bad_codon"
            if TR[c] != a and not (a == "X"): return sid, None, "cds_protein_mismatch"
            row.append(c)
        if k * 3 > len(nt) or TR.get(nt[3 * k: 3 * k + 3], "*") != "*" and len(nt) - 3 * k >= 3: pass
        cod.append(row)
    L = len(cod[0]); C = np.full((len(strains), L), -1, dtype=int)
    for r, row in enumerate(cod):
        for j, c in enumerate(row):
            if c is not None and TR[c] != "*": C[r, j] = IDX[c]
            elif c is not None and TR[c] == "*": return sid, None, "internal_stop"
    keep = (C >= 0).all(axis=0)                       # complete columns only
    Ck = C[:, keep]; Lk = Ck.shape[1]
    if Lk < 30: return sid, None, "short_alignment"
    sites_s = SS[Ck].mean(); sites_n = 3 - sites_s     # mean per codon over strains
    S_tot = SS[Ck].mean(axis=0).sum(); N_tot = 3 * Lk - S_tot
    dS = []; dN = []; sd_sum = nd_sum = 0.0; per = np.zeros(len(strains)); pairs = list(itertools.combinations(range(len(strains)), 2))
    for a, b in itertools.combinations(range(len(strains)), 2):
        sd = SD[Ck[a], Ck[b]].sum(); nd = ND[Ck[a], Ck[b]].sum()
        s_sites = (SS[Ck[a]] + SS[Ck[b]]).sum() / 2; n_sites = 3 * Lk - s_sites
        dS.append(jc(sd / s_sites) if s_sites else np.nan); pd_ = (sd + nd) / (3 * Lk); per[a] += pd_; per[b] += pd_; dN.append(jc(nd / n_sites) if n_sites else np.nan); sd_sum += sd; nd_sum += nd
    per /= (len(strains) - 1); lens = [len(PROT[i]) for i in ids]
    outl = float(per.max() / (np.median(per) + 1e-4)); lenr = max(lens) / min(lens)
    mdS = float(np.nanmean(dS)); mdN = float(np.nanmean(dN))
    # segregating sites
    Spoly = Npoly = 0
    for j in range(Lk):
        col = Ck[:, j]; u = np.unique(col)
        if len(u) == 1: continue
        vals, cnt = np.unique(col, return_counts=True); maj = vals[cnt.argmax()]
        syn = nonsyn = False
        for v in vals:
            if v == maj: continue
            if SD[maj, v] > ND[maj, v] or (SD[maj, v] == ND[maj, v] and TR[CODONS[maj]] == TR[CODONS[v]]): syn = True
            else: nonsyn = True
        Spoly += int(syn); Npoly += int(nonsyn)
    return sid, dict(L_codons=Lk, S_sites=round(float(S_tot), 2), N_sites=round(float(N_tot), 2), S_poly=Spoly, N_poly=Npoly,
                     outlier_strain=strains[int(per.argmax())], outlier_ratio=outl, outlier_div=float(per.max()), len_ratio=lenr, mean_dS=mdS, mean_dN=mdN, omega=(mdN / mdS if mdS > 0 else np.nan)), None

def fasta_str(t):
    d, k = {}, None
    for l in t.splitlines():
        if l.startswith(">"): k = l[1:].strip(); d[k] = []
        else: d[k].append(l.strip())
    return {a: "".join(b).upper() for a, b in d.items()}

if __name__ == "__main__":
    import scipy.stats as st
    tasks = []
    for sid, r in sog[strains].iterrows():
        cells = [[x for x in re.split(r"[,;] *", r[s]) if x] for s in strains]
        if all(len(c) == 1 for c in cells): tasks.append((sid, [c[0] for c in cells]))
    print(len(tasks), "single-copy core SOGs"); tasks = tasks[:LIMIT] if LIMIT else tasks
    with Pool(int(os.environ.get("SLURM_CPUS_ON_NODE", 8))) as pool:
        res = pool.map(one, tasks, chunksize=20)
    rows, dropped = [], []
    for sid, d, err in res:
        if d is None: dropped.append((sid, err))
        else: d["SOG"] = sid; d["genes"] = ";".join(i for i in dict(tasks)[sid]) ; rows.append(d)
    df = pd.DataFrame(rows).set_index("SOG"); pd.DataFrame(dropped, columns=["SOG", "reason"]).to_csv(OUT + "dropped.tsv", sep="\t", index=False)
    df["qc_pass"] = ~((df["outlier_ratio"] >= 5) & (df["outlier_div"] > 0.02)) & (df["len_ratio"] <= 1.1)
    df_all = df; df = df[df["qc_pass"]].copy()
    r = (df["N_poly"].sum() / df["N_sites"].sum()) / (df["S_poly"].sum() / df["S_sites"].sum())
    q = r * df["N_sites"] / (r * df["N_sites"] + df["S_sites"]); n = df["N_poly"] + df["S_poly"]
    df["p_excess_N"] = [st.binom.sf(k - 1, nn, qq) if nn > 0 else 1.0 for k, nn, qq in zip(df["N_poly"], n, q)]
    p = df["p_excess_N"].values; o = np.argsort(p); m = len(p); adj = np.empty(m); prev = 1.0
    for rank, i in zip(range(m, 0, -1), o[::-1]): prev = min(prev, p[i] * m / rank); adj[i] = prev
    df["fdr_excess_N"] = adj
    out = df_all.join(df[["p_excess_N", "fdr_excess_N"]]); out.to_csv(OUT + "selection_screen.tsv", sep="\t", float_format="%.5g")
    with open(OUT + "selection_summary.txt", "w") as f:
        f.write(f"scored: {len(df_all)}; failed QC (one strain >=5x median divergence and >2% divergent, or protein length ratio >1.1): {int((~df_all.qc_pass).sum())}; kept: {len(df)}\n")
        f.write(f"kept SOGs tested: {len(df)}; dropped: {len(dropped)} ({pd.Series([d[1] for d in dropped]).value_counts().to_dict()})\n")
        f.write(f"genome-wide pN/pS (polymorphism per site, N over S): {r:.3f}\n")
        f.write(f"genes with S_poly = 0: {(df['S_poly']==0).sum()}; with no variation: {((df['S_poly']+df['N_poly'])==0).sum()}\n")
        f.write(f"FDR < 0.05 for excess N polymorphism: {(df['fdr_excess_N']<0.05).sum()}; mean dS {df['mean_dS'].mean():.5f}; mean dN {df['mean_dN'].mean():.5f}\n")
        f.write(f"omega > 1 with dS >= 0.002: {((df['omega']>1)&(df['mean_dS']>=0.002)).sum()}\n")
    print(open(OUT + "selection_summary.txt").read())

#!/usr/bin/python3.12
"""Part 1: reads reaching the eAF1560 scaffold_2 end. Input: SAM text from samtools view region_eAF1560.bam (stdin). Primary alignments only."""
import sys, gzip, collections
sys.path.insert(0, "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/validation/ergot/junction")
from telo import *
SC, L = "scaffold_2", 4685192
out = sys.argv[1]
rows = []
for line in sys.stdin:
    if line[0] == "@": continue
    f = line.rstrip("\n").split("\t")
    flag = int(f[1])
    if f[2] != SC or flag & 0x900: continue   # primary only
    pos0 = int(f[3]) - 1; cig = parse_cigar(f[5]); seq = f[9]
    rend = pos0 + ref_len(cig)
    if rend < L - 100: continue
    rev = bool(flag & 16)
    cl, cr = clips(cig)   # in genome orientation
    # read oriented in genome (top-strand) orientation
    gseq = seq  # SAM SEQ is already in reference orientation
    # 3' (right-hand) end of the genome-oriented read -> telomere TTAGGG strand terminus
    tail = gseq[-500:][::-1]
    n, m, sc = tract(tail)
    # ref coordinate at which the tract starts: read offset (genome orientation) = len(gseq)-n ; map via cigar (genome orientation == SAM order)
    cm = read_to_ref_map(cig, pos0)
    q_start = len(gseq) - n
    # nearest mapped read offset at or before q_start
    k = q_start
    while k >= 0 and k not in cm: k -= 1
    ref_tract_start = cm.get(k, None)
    # unique end = last aligned ref pos that precedes the tract (if tract inside aligned part)
    tract_in_aln = (cr == 0) or (n <= cr + 0)  # tract lies in clipped part if n <= right clip
    rows.append(dict(read=f[0], strand="-" if rev else "+", ref_start=pos0+1, ref_end=rend, clip_L=cl, clip_R=cr,
                     dist_to_end=L - rend, mapq=int(f[4]), read_len=len(gseq), tract_bp=n, tract_units_approx=round(n/6, 1),
                     tract_matches=m, tract_score=sc, tract_ref_start=(ref_tract_start+1 if ref_tract_start is not None else "NA"),
                     exact_TTAGGG=gseq[-n:].count("TTAGGG") if n else 0))
rows.sort(key=lambda r: (r["ref_end"], r["read"]))
cols = list(rows[0].keys())
with gzip.open(out, "wt") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")
print(len(rows), "reads reaching within 100 bp of end")

#!/usr/bin/python3.12
"""Part 2/3: per-alignment table for eAF1560 reads on 47_10, CM079222.1:1-100000 (primary + supplementary). stdin: SAM text."""
import sys, gzip
sys.path.insert(0, "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/validation/ergot/junction")
from telo import *
out = sys.argv[1]
LO, HI = 2920, 33077   # low-depth boundaries from 1-bp depth (see junction_summary.md)
rows = []
for line in sys.stdin:
    if line[0] == "@": continue
    f = line.rstrip("\n").split("\t"); flag = int(f[1]); cig = parse_cigar(f[5]); pos0 = int(f[3]) - 1
    tags = {t.split(":")[0]: t.split(":", 2)[2] for t in f[11:]}
    rl = query_len_total(cig); cl, cr = clips(cig); rend = pos0 + ref_len(cig)
    inside = max(0, min(rend, HI) - max(pos0, LO))
    rows.append(dict(read=f[0], flag=flag, kind="supp" if flag & 0x800 else "primary", strand="-" if flag & 16 else "+",
        ref_start=pos0+1, ref_end=rend, ref_span=rend-pos0, aligned_q=rl-cl-cr, read_len=rl, clip_L=cl, clip_R=cr, mapq=f[4],
        NM=tags.get("NM", "NA"), de=tags.get("de", "NA"), bp_inside_region=inside, SA=tags.get("SA", ""), seq=f[9] if f[9] != "*" else "", cigar_head=f[5][:60]))
with gzip.open(out, "wt") as o:
    cols = [c for c in rows[0] if c != "seq"]
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")

print(len(rows))

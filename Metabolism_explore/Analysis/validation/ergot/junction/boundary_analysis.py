#!/usr/bin/python3.12
"""Part 2: reads at the boundaries of the low-depth region on 47_10 (CM079222.1). stdin: SAM text of readsets_47_10.bam (all alignments of reads touching 1-100000).
args: out_prefix"""
import sys, gzip
sys.path.insert(0, "/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/validation/ergot/junction")
from telo import *
pref = sys.argv[1]
CH = "CM079222.1"; WIN = 100
BOUND = {"L_2920": 2920, "R_33077": 33077}
prim = {}; recs = []
for line in sys.stdin:
    if line[0] == "@": continue
    f = line.rstrip("\n").split("\t"); flag = int(f[1])
    if not flag & 0x800: prim[f[0]] = (f[9], bool(flag & 16))
    if f[2] != CH: continue
    cig = parse_cigar(f[5]); pos0 = int(f[3]) - 1; cl, cr = clips(cig)
    tags = {t.split(":")[0]: t.split(":", 2)[2] for t in f[11:]}
    recs.append(dict(read=f[0], flag=flag, rev=bool(flag & 16), kind="supp" if flag & 0x800 else "primary", s=pos0+1, e=pos0+ref_len(cig),
                     cl=cl, cr=cr, rl=query_len_total(cig), mapq=int(f[4]), de=tags.get("de", "NA"), SA=tags.get("SA", "")))
def rec_seq(r):
    seq, prev = prim[r["read"]]
    return seq if prev == r["rev"] else revcomp(seq)
rows = []; frags = []; nontract = []
for name, B in BOUND.items():
    for r in recs:
        if r["e"] < B - WIN or r["s"] > B + WIN:
            # spans? (alignment wholly on one side) -> skip
            continue
        if r["s"] < B - WIN and r["e"] > B + WIN: cls = "span"
        elif B - WIN <= r["s"] <= B + WIN and r["cl"] >= 15: cls = "start_clipped"
        elif B - WIN <= r["s"] <= B + WIN: cls = "start_unclipped"
        elif B - WIN <= r["e"] <= B + WIN and r["cr"] >= 15: cls = "end_clipped"
        elif B - WIN <= r["e"] <= B + WIN: cls = "end_unclipped"
        else: cls = "other"
        row = dict(boundary=name, cls=cls, read=r["read"], kind=r["kind"], strand="-" if r["rev"] else "+", ref_start=r["s"], ref_end=r["e"], read_len=r["rl"],
                   clip_L=r["cl"], clip_R=r["cr"], mapq=r["mapq"], de=r["de"], frag_side="", frag_len=0, tract_bp=0, tract_unit="", tract_matches=0, frag_id="")
        if cls in ("start_clipped", "end_clipped"):
            sq = rec_seq(r)
            if cls == "start_clipped":
                frag = sq[:r["cl"]]; q = frag[::-1]; units = ("GGGATT", "AATCCC"); side = "left"   # repeat on + strand reads CCCTAA (AATCCC outward) or TTAGGG (GGGATT outward)
            else:
                frag = sq[len(sq) - r["cr"]:]; q = frag; units = ("TTAGGG", "CCCTAA"); side = "right"
            best = max((tract(q[:500], u) + (u,) for u in units), key=lambda x: x[2])
            row.update(frag_side=side, frag_len=len(frag), tract_bp=best[0], tract_matches=best[1], tract_unit={"GGGATT": "TTAGGG-strand", "TTAGGG": "TTAGGG-strand", "AATCCC": "CCCTAA-strand", "CCCTAA": "CCCTAA-strand"}[best[3]])
            fid = f"{name}|{r['read']}|{r['kind']}|{side}|{r['s']}"
            row["frag_id"] = fid; frags.append((fid, frag))
            rest = frag[:len(frag) - best[0]] if cls == "start_clipped" else frag[best[0]:]
            nontract.append((fid, rest, side))
        rows.append(row)
cols = list(rows[0].keys())
with gzip.open(pref + "_boundary_reads.tsv.gz", "wt") as o:
    o.write("\t".join(cols) + "\n")
    for r in rows: o.write("\t".join(str(r[c]) for c in cols) + "\n")
with open(pref + "_clipped_fragments.fa", "w") as o:
    for fid, s in frags: o.write(f">{fid}\n{s}\n")
with open(pref + "_nontract_fragments.fa", "w") as o:
    for fid, s2, side in nontract:
        if len(s2) >= 150:
            # orient so that the junction-adjacent end is the right end (as for a left clip) -- only orientation bookkeeping; mapping is strand agnostic
            o.write(f">{fid}|nontract{len(s2)}\n{s2}\n")
import collections
c = collections.Counter((r["boundary"], r["cls"]) for r in rows)
for k in sorted(c): print(k, c[k])

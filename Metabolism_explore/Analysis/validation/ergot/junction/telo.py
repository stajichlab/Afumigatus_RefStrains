"""Shared helpers: CIGAR parsing, revcomp, end-anchored telomere-tract alignment (approximate, tolerant to nanopore indels)."""
import re
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def revcomp(s): return s.translate(COMP)[::-1]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
def parse_cigar(c): return [(int(n), o) for n, o in CIG.findall(c)]
def clips(cig):
    l = r = 0
    ops = cig
    if ops and ops[0][1] in "SH": l = ops[0][0]
    if ops and ops[-1][1] in "SH": r = ops[-1][0]
    return l, r
def ref_len(cig): return sum(n for n, o in cig if o in "MDN=X")
def query_len_total(cig): return sum(n for n, o in cig if o in "MISH=X")
def read_to_ref_map(cig, pos0):
    """map read offsets (in alignment orientation, incl. clips) -> ref coord (0-based) for M/=/X columns"""
    m = {}; q = 0; r = pos0
    for n, o in cig:
        if o in "M=X":
            for i in range(n): m[q+i] = r+i
            q += n; r += n
        elif o in "IS": q += n
        elif o in "DN": r += n
    return m
def tract(tail_rev, unit="GGGATT", match=2, mis=-3, gap=-3, maxlen=500):
    """End-anchored alignment of tail (read bases listed from the terminal base inward, as seen on the
    strand where the terminus is the 3' end TTAGGG-strand, i.e. tail_rev = reverse of the 3' tail) to the repeat.
    Walking inward from the 3' end of a TTAGGG strand the sequence reads GGGATT GGGATT...; pattern = reverse of TTAGGG repeated.
    Returns (bases_consumed, matched_cols, best_score)."""
    pat = (unit * (maxlen // 6 + 2))  # unit = repeat unit as it reads in the direction of the query (default GGGATT = TTAGGG read 3'->5')
    q = tail_rev[:maxlen]
    best = (0, 0, 0)
    NEG = -10**9
    # semi-global: query start anchored at 0, ref start free in phases 0..5 (try each phase), ref end free; query end free (local end)
    for ph in range(6):
        ref = pat[ph:ph+maxlen+6]
        prev = [j*gap for j in range(len(ref)+1)]  # row for i=0 (query consumed 0): ref start anchored at phase
        mt_prev = [0]*(len(ref)+1)
        for i in range(1, len(q)+1):
            cur = [i*gap]+[0]*len(ref); mt = [0]*(len(ref)+1)
            qi = q[i-1]
            for j in range(1, len(ref)+1):
                s = prev[j-1] + (match if qi == ref[j-1] else mis)
                a = prev[j] + gap
                b = cur[j-1] + gap
                if s >= a and s >= b: cur[j] = s; mt[j] = mt_prev[j-1] + (1 if qi == ref[j-1] else 0)
                elif a >= b: cur[j] = a; mt[j] = mt_prev[j]
                else: cur[j] = b; mt[j] = mt[j-1]
                if cur[j] > best[2]: best = (i, mt[j], cur[j])
            prev, mt_prev = cur, mt
    return best

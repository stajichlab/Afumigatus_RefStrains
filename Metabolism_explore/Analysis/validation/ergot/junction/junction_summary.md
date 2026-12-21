# Per-read check of the eAF1560 deletion junction (ergot-type cluster, 47_10 CM079222.1)

Method: eAF1560 Nanopore reads, minimap2 2.30 `-ax map-ont --secondary=no`, then `samtools view -F 256` (primary + supplementary kept). Jobs 33429710 (on 47_10) and 33429711 (on eAF1560). 1,210,146 primary + 331,984 supplementary alignments on each genome (see flagstat_*.txt). Scripts: map_job.sh, telo.py, end_analysis.py, boundary_analysis.py, region_analysis.py.
Telomere counting: end-anchored semi-global alignment of the read end to (TTAGGG)n / (CCCTAA)n (match +2, mismatch -3, gap -3, 6 phases, max 500 bp). This tolerates Nanopore indels. "tract_bp" is the aligned length; units are approx bp/6. Exact TTAGGG counts are in the tables and are lower (about 1 per 6-7 bp).
All counts are from this one library.

## 1. eAF1560 reads on the eAF1560 scaffold_2 end (length 4,685,192)
Table: end_reads_eAF1560.tsv.gz (47 primary alignments end within 100 bp of the scaffold end).
- The assembly end carries a 114 bp tract (about 19 units, 16-17 exact TTAGGG). Unique sequence ends at 4,685,078; first repeat base 4,685,079.
- 42 reads end within 50 bp of the end, 23 within 10 bp, 14 exactly at 4,685,192.
- 28 reads have a terminal tract >= 60 bp (17 on + strand, 11 on - strand). All 28 place the tract start at 4,685,076-4,685,079. Caution: the reads align to a reference that has the repeat there, so this position is partly fixed by the alignment. The 47_10 side (part 2) is independent of this.
- 12 of the 23 reads that reach the end have a tract >= 60 bp (7 +, 5 -). Tract lengths: 105-123 bp in 9 reads with no overhang; 273, 306, 377 bp in 3 reads that carry 165-263 bp of extra repeat beyond the assembly end (a 4th such read, c8f5cdb6, ends 20 bp short: 352 bp). The assembly tract is shorter than these reads.
- 22 other reads stop 12-80 bp short of the end inside the repeat (tract 34-129 bp). Their tract is cut by the read end.
- 11 of the 23 reads that reach the end have no telomere repeat at the end (tract < 60). They carry soft clips of 165-3,086 bp or large clips on the other side. I did not classify them.
- Reads supporting a cap at the same position (tract start within 30 bp of 4,685,079): 28 reads, strands both.

Five example reads (genome orientation; clip L/R in bases; tract = terminal repeat):
| read | strand | aligned span | clip L / R | tract bp (approx units) |
|---|---|---|---|---|
| 53f3bf46-d9ed-4f6d-8d36-7dad1a494d7b | + | 4,678,192-4,685,192 | 0 / 9 | 123 (20.5) |
| 09c66872-9c4a-4f0f-aa9d-fe5f00a2ce67 | + | 4,684,272-4,685,192 | 0 / 4 | 118 (19.7) |
| d7fab4a5-413f-4829-b994-675a23ecc5a1 | - | 4,684,060-4,685,192 | 730 / 5 | 119 (19.8) |
| 46ae4ad8-deb3-4d04-ae08-6011238a2cbd | - | 4,684,349-4,685,192 | 0 / 192 | 306 (51), 192 bp beyond assembly end |
| b6ae935f-bcf8-42f2-8413-d0f954a6c287 | - | 4,683,526-4,685,192 | 189 / 263 | 377 (62.8), 263 bp beyond assembly end |

## 2. eAF1560 reads on 47_10, boundaries of the low-depth region
Tables: b47_boundary_reads.tsv.gz, clipped_fragment_hits.tsv, region_47_10_alignments.tsv.gz, depth_47_10_1-60000.tsv.gz.
Depth (1 bp, primary + supp): 0 at 1-2,919; about 2 (flat) at 2,920-33,076; 55-70 from 33,077.
- Right boundary: 33,077 (sharp, to 1 bp).
- Left boundary: not resolved to 100 bp. Alignments at 2,920-3,367 are 3 records of one 448 bp segment with MAPQ 1 and divergence 0.13-0.16 (multi-mapping, repeat-like). The first MAPQ-60 alignments start at 3,368 (2 reads, part 3). All 3 records have a CCCTAA-type tract (94, 104, 160 bp) in the clipped part.
Right boundary 33,077 +/- 100 bp (61 reads):
- 2 reads span it: 223cd128 (primary, 3,368-46,027) and 6e3b12d1 (supplementary, 31,892-38,848).
- 57 alignment records (55 reads) start at the boundary with a clip >= 15 bp on the left. 50 of 55 reads have a clipped CCCTAA-strand tract of 41-137 bp right at the junction (52 records; 50 of 52 start at exactly 33,077; others 33,078 and 33,086). Both strands: 27 -, 25 +. 3 more reads have a 21-26 bp clip that is all repeat. 2 reads (8826ae56, 05e0675d) have a clip with no repeat and start at 33,093 and 33,126.
- 4 reads start at 33,080-33,114 with no clip.
- 23 of the 50 telomere reads have extra sequence beyond the tract (50 bp up to 5.8 kb). 29 such pieces >= 150 bp were mapped to both genomes: they land on many different chromosomes (24 hit 47_10, 25 hit eAF1560), no shared partner locus, none at the scaffold_2 end. This is consistent with read chimeras. It does not show a rearrangement partner.
So: at 33,077 about 50 independent reads show chromosome sequence on the right and a telomere repeat on the left. This matches a telomere cap at the deletion junction. It is not a coverage gap, and no common rearrangement partner appears.

## 3. Reads across the cluster (47_10 CM079222.1:2,920-33,077)
75 reads have any alignment in the region; 12 have > 500 bp; 7 have > 1 kb; 3 have > 5 kb:
| read | strand | 47_10 span | bases inside | MAPQ / de |
|---|---|---|---|---|
| 223cd128-c1f2-41e0-ac7d-f3bbc8fea2e6 | - | 3,368-46,027 (read 53,073 bp) | 29,710 | 60 / 0.0082 |
| b47fa93c-8894-4337-ba3e-d16092adccb2 | + | 3,368-17,433 (read 24,320 bp) | 14,066 | 60 / 0.0066 |
| 839c4cb2-3e84-4b3a-84a6-fcd8184d7c39 | + | 20,117-31,074 (read 10,920 bp, no clip) | 10,958 | 60 / 0.0246 |
These three give the depth of about 2. 
- 223cd128 and b47fa93c both start at 3,368 and share the same first 10.2 kb (9,941 matching columns of 10,216 between them). Both begin with CCCTAA repeats at the read start (16 and 9 repeat copies in the first 100 bp). This 10.2 kb is repeat-rich (pieces map to several scaffolds).
- 223cd128 continues past 33,077 into sequence that maps to eAF1560 scaffold_2:4,672,128-4,685,086 (12.9 kb, MAPQ 60), ending where the assembly telomere starts. So this read links "telomere - 10.2 kb - cluster-like 29.7 kb - scaffold_2 end flank". Its 12.8 kb flank has 96.5% matching columns on eAF1560 and 94.8% on 47_10 (one segment; 6e3b12d1's flank: 97.5% vs 94.8%). So the flank looks eAF1560-like, not 47_10.
- 6e3b12d1 is a chimera: 8.8 kb maps to scaffold_1:3,037,213-3,045,980, then 5.6 kb of the scaffold_2 end flank to 4,685,086. No telomere repeat in the 1.2 kb between (0 repeat copies).
- 839c4cb2 has no flank information.

## 4. Verdict
(a) is supported for the main population: about 50 reads (47_10 side) and 28 reads (eAF1560 side) show a telomere cap at the same place (47_10 33,077 = eAF1560 4,685,078), with depth about 2 versus about 84 in the region.
It is not a clean single structure: 3 reads carry cluster sequence, and 2 of them show a telomere-10 kb-cluster end that one read joins to the eAF1560 scaffold_2 flank. The reads cannot say whether this is a minor molecule population in the strain, a second copy, or contamination by a cluster-bearing strain. So: (a) for most molecules; the minority is (c) not decidable.
Limits: one library, one assembly; 3 reads is too few to estimate a fraction; only 223cd128 reaches the flank; the left boundary (2,920-3,368) is multi-mapping (MAPQ 1); telomere tract length is approximate (Nanopore indels, 500 bp cap, reads cut inside the repeat); 11 end-reaching reads without repeat were not classified; read-level evidence does not rule out chimeric or contaminant reads; telomere-cap counts on the eAF1560 side are partly fixed by alignment to the repeat in the assembly.

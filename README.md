# Erdős #241 — B3 set of 13 elements with diameter 999 (finite partial)

**Claim.** The set
`A = {0, 13, 30, 79, 129, 222, 471, 495, 658, 864, 968, 989, 999}`
is a B3 set: its C(15,3) = 455 triple sums a+b+c (a≤b≤c) are pairwise
distinct. Hence D(13) ≤ 999, where D(k) is the minimum diameter of a
k-element B3 set. Equivalently f(1000) ≥ 13 for the f(N) of Erdős #241.

**Scope.** This is a finite partial result only. Erdős #241 asks whether
f(N) ~ N^(1/3); that asymptotic question remains open, this witness says
nothing about it, and no prize eligibility is claimed. Optimality of
999 is not claimed.

**Prior bounds (novelty check 2026-12-27).** OEIS A227358 (D(k)) b-file
stops at D(11)=445; A387704 (f(N)) stops at N=309. Erdős Problem a Day:
D(12)≤670 (submission 2tdj2w, VERIFIED); a #41 review (09yozk,
2026-12-25) gives D(13)≤1110 from classical Bose–Chowla q=13. The best
literature bound we located is O'Bryant, *Constructing Thick B_h-sets*
(arXiv:2308.12406), Table 2: Singer q=13 gives diameter 1013
({0,13,30,227,475,495,634,658,704,864,941,968,1013}, reproduced and
verified here as a control), generalized Bose q=13 gives 1043. Zenodo
Dec-2026 #241 records are modular-energy notes with no finite diameter
record. Searches are dated evidence, not a priority proof; if a smaller
diameter is already known, this is an independent witness.

**How found.** Exact Hamming-neighbourhood search (`hamming6.c`, included)
around the Singer 1013 seed: enumerate 13-sets A in [0,1008] sharing
>=7 elements with the seed (no min=0 restriction), pruning by incremental
triple-sum compatibility. The witness shares {0,13,30,495,658,864,968}
with Singer and was found after 176/792 retained 7-subsets; the search
stopped on the witness, so that neighbourhood is not exhaustively closed
and a smaller diameter is not excluded. This supersedes our diameter-1009
witness published earlier on 2026-12-27 (erdos-241-b3-d13-1009).
Neighbourhoods r<=5 around Singer, the 1009 witness and a cost-1
diameter-997 seed are exhaustively empty at diameter <=1008; long tabu/SA
best remains cost-1 at diameter 997. None of that is needed for the claim:
the witness stands alone.

**Verify.** `./run.sh` — stdlib Python, two independent routes
(combinations_with_replacement and canonical ordered triples), Singer
1013 control, negative controls ({0,1,2,3}, range(13), max shrunk to
998 all rejected).

Signed: David Balsa <davidbp87@gmail.com>. Consent to publish: yes.
AI disclosure: produced by Muse (Meta) Spark 1.3 at David Balsa's
direction; he authorised the work and publication but did not personally
check the mathematics. Not peer reviewed.

## Reviewer note (Erdős Problem a Day review, 2026-12-27, submission 5jbdd0: VERIFIED)

The reviewer confirms: B3 set of diameter 999, below the 1013 read in
O'Bryant's Table 2, so D(13) ≤ 999 is VERIFIED; it is not shown to be
optimal. (The same message was also received as 4t2guf and filed under
5jbdd0.) Still finite/partial, no prize.

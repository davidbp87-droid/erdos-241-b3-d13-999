#!/usr/bin/env python3
"""Independent verifier for the Erdős #241 B3 diameter-999 witness.
Stdlib only. Two routes: combinations_with_replacement, and canonical
sorted tuples from all ordered triples. Negative controls included."""
import json
from collections import Counter
from itertools import combinations_with_replacement

def excess(A):
    c = Counter(a+b+d for a, b, d in combinations_with_replacement(sorted(A), 3))
    return sum(v*(v-1)//2 for v in c.values()), len(c)

def excess_ordered(A):
    T = {tuple(sorted(t)) for t in ((a, b, c) for a in A for b in A for c in A)}
    sums = [sum(t) for t in T]
    return len(sums) - len(set(sums)), len(T)

data = json.load(open('witness.json'))
A = data['our_best']['set']
assert len(A) == 13 and A == sorted(set(A))
assert max(A) - min(A) == data['our_best']['diameter'] == 999
e1, n1 = excess(A); e2, n2 = excess_ordered(A)
assert (e1, n1) == (0, 455) and (e2, n2) == (0, 455), (e1, n1, e2, n2)
print(f"k=13 diameter=999 triple_sums=455 all distinct: OK (two routes)")
# Singer q=13 literature set, diameter 1013, also B3 (control)
S = [0,13,30,227,475,495,634,658,704,864,941,968,1013]
assert excess(S) == (0, 455) and max(S)-min(S) == 1013
# Negative controls
assert excess([0,1,2,3])[0] > 0
assert excess(list(range(13)))[0] > 0
B = A.copy(); B[-1] -= 1
assert excess(sorted(B))[0] > 0  # shrinking max to 998 breaks it
print("controls: OK")
print("ALL CHECKS PASSED")

#!/usr/bin/env python3
"""Second, independent check: nested-loop triple sums, sort, adjacent-distinct.
Also pair sums / differences, sharing with seeds, mutation negative controls."""
A=[0,13,30,79,129,222,471,495,658,864,968,989,999]
S_singer=[0,13,30,227,475,495,634,658,704,864,941,968,1013]
S_1009=[0,13,30,123,224,291,383,658,864,941,968,989,1009]
def triple_sums(X):
    out=[]
    for i in range(len(X)):
        for j in range(i,len(X)):
            for k in range(j,len(X)):
                out.append(X[i]+X[j]+X[k])
    return sorted(out)
def is_b3(X):
    s=triple_sums(X)
    return len(s), all(s[i]<s[i+1] for i in range(len(s)-1))
n,ok=is_b3(A)
print('k',len(A),'diameter',A[-1]-A[0],'triple_sums',n,'all_distinct',ok)
assert len(A)==13 and len(set(A))==13 and A==sorted(A) and A[-1]-A[0]==999 and n==455 and ok
pairs=sorted(A[i]+A[j] for i in range(13) for j in range(i,13))
diffs=sorted(A[j]-A[i] for i in range(13) for j in range(i+1,13))
print('pair_sums',len(pairs),'distinct',len(set(pairs)),'pos_differences',len(diffs),'distinct',len(set(diffs)))
assert len(set(pairs))==91 and len(set(diffs))==78
print('shared_with_singer',sorted(set(A)&set(S_singer)),len(set(A)&set(S_singer)))
print('shared_with_w1009',sorted(set(A)&set(S_1009)),len(set(A)&set(S_1009)))
assert len(set(A)&set(S_singer))==7
# negative controls: single-element mutations must be detected as non-B3 (check a few)
for mut in ([0,13,30,79,129,222,471,495,658,864,968,989,998],
            [0,13,30,79,129,222,471,495,658,864,968,989,1000],
            [0,13,30,79,129,222,471,495,658,864,968,990,999],
            [1,13,30,79,129,222,471,495,658,864,968,989,999],
            [0,13,30,80,129,222,471,495,658,864,968,989,999]):
    n2,ok2=is_b3(mut)
    print('mutation',mut,'is_B3',ok2)
    assert not ok2
# reflection also B3, diameter same (sanity, not a new witness claim)
R=[999-a for a in reversed(A)]
print('reflection',R,is_b3(R))
assert is_b3(R)[1]
print('INDEPENDENT VERIFICATION OK')

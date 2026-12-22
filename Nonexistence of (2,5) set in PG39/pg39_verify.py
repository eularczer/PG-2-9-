#!/usr/bin/env python3
"""Exhaustive verification for (2,5)-sets in PG(3,9). Run with Python 3.9+.

No inputs, packages, random choices or external solvers. The three candidate
direction sets and the six lists of planes are checked, not taken on faith.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product

if not __debug__:
    raise SystemExit("Run without -O so that all checks are enabled.")

# Field F_3[i], i^2 = -1. The integer a+3*b represents a+b*i.
F = range(9)
A = [[(x%3 + y%3)%3 + 3*((x//3 + y//3)%3) for y in F] for x in F]
M = [[(x%3*(y%3) - x//3*(y//3))%3 + 3*((x%3*(y//3) + x//3*(y%3))%3)
      for y in F] for x in F]
neg = M[2]
inv = [0] + [M[x].index(1) for x in range(1,9)]

def add(u,v):
    return tuple(A[x][y] for x,y in zip(u,v))

def scale(c,u):
    return tuple(M[c][x] for x in u)

def normal(u):
    c = next(x for x in u if x)
    return scale(inv[c],u)

def field_sum(u):
    s = 0
    for x in u:
        s = A[s][x]
    return s

Q = [(1,x) for x in F] + [(0,1)]
P = [(1,x,y) for x in F for y in F] + [(0,)+u for u in Q]
index = {p:i for i,p in enumerate(P)}
lines = [{j for j,p in enumerate(P) if field_sum(M[a][b] for a,b in zip(p,h))==0}
         for h in P]
assert all(len(L)==10 for L in lines) and len(P)==len(index)==91

# The two five-subsets of PG(1,9) and a pair. Check orbit coverage.
U = frozenset([0,1,2,3,4])
V = frozenset([0,1,2,3,7])
E = frozenset([0,1])
def check_orbits():
    images = {S:set() for S in (U,V,E)}
    for u,v in permutations(Q,2):
        for c in range(1,9):
            proj = [Q.index(normal(add(scale(a,u),scale(M[b][c],v)))) for a,b in Q]
            for S in images:
                images[S].add(frozenset(proj[j] for j in S))
    assert [len(images[S]) for S in (U,V,E)] == [180,72,45]
    assert images[U].isdisjoint(images[V])

# Subsets of F are stored as nine-bit masks.
def mask(X):
    return sum(1 << x for x in X)

subsets = defaultdict(list)
for k in (1,2,4,5):
    for X in combinations(F,k):
        subsets[k,field_sum(X)].append(mask(X))

# The 81 lines avoiding the distinguished point are indexed by (a,b).
# A single contribution is 81 bytes, packed as an integer. At most ten
# contributions are added, so no carry between bytes is possible.
@lru_cache(None)
def contribution(j,X):
    s,t = Q[j]
    return int.from_bytes(bytes((X >> A[M[a][s]][M[b][t]]) & 1
                                for a in F for b in F), 'little')

def half(indices,choices):
    for row in product(*(choices[j] for j in indices)):
        yield row, sum(contribution(j,x) for j,x in zip(indices,row))

def planar(S):
    # U,V: O in the section, one point off O on rays in S, four elsewhere.
    # E: O outside, five points on rays in E, two elsewhere.
    sizes = [((5 if j in S else 2) if S==E else (1 if j in S else 4))
             for j in range(10)]
    left,right = range(0,10,2),range(1,10,2)
    mod = bytes(x%3 for x in range(256))
    need = bytes((2-x)%3 for x in range(256))
    out = set()
    for c,d in product(F,repeat=2):
        # First moments on rays 0 and 1 vanish. See the interpolation lemma.
        b = neg[A[c][d]]
        moments = []
        for x in F:
            x3 = M[x][M[x][x]]
            moments.append(field_sum((M[b][x],M[c][x3],M[d][M[x3][x3]])))
        moments.append(b)
        choices = [subsets[k,s] for k,s in zip(sizes,moments)]
        assert all(choices)
        by_residue = defaultdict(list)
        for row,n in half(left,choices):
            by_residue[n.to_bytes(81,'little').translate(mod)].append((row,n))
        for row,n in half(right,choices):
            for other,m in by_residue.get(n.to_bytes(81,'little').translate(need),()):
                if all(z in (2,5) for z in (n+m).to_bytes(81,'little')):
                    X = [0]*10
                    X[::2],X[1::2] = other,row
                    out.add(tuple(X))
    return out

# Point indices for the three possible direction sets. Plane indices use
# the same order for line normals in the quotient.
certificates = [
    ('A', {0,3,4,6,8,16,17,22,23,28,35,37,38,47,49,56,58,64,71,73,74,81,82,83,84,85},
     [63,14,58,36,68,34,52,3], [24,16,57,87,7,33,30]),
    ('B', {0,1,2,5,7,14,16,19,21,28,34,37,38,39,41,43,47,48,58,62,65,66,77,78,81,82},
     [53,44,57,77,69,39,51], [81,33,32,3,8,38]),
    ('C', {0,1,4,5,6,12,15,21,26,34,35,37,38,48,51,57,62,64,71,73,78,81,82,86,87,89},
     [31,37,69,60,28,67,41], [64,6,25,24,80])
]

def covered_by(D):
    """Pull D back by projectivities taking O and its first two singletons
    to p, q, r. It suffices to cover the computed internal lists."""
    assert len(D)==26 and all(len(D & L) in (2,5) for L in lines)
    out = set()
    for p in sorted(D):
        others = [next(iter((L & D)-{p})) for L in lines if p in L and len(L & D)==2]
        assert len(others)==5
        @lru_cache(None)
        def fiber(w):
            return mask(x for x in F if index[normal(add(scale(x,P[p]),w))] in D)
        for q,r in permutations(others,2):
            # The two lines pq and pr differ, hence p,q,r are independent.
            for h in range(1,9):
                u = P[q]
                v = add(scale(h,P[r]),scale(2,u))
                W = [add(scale(s,u),scale(t,v)) for s,t in Q]
                X = tuple(fiber(w) for w in W)
                if frozenset(j for j,x in enumerate(X) if bin(x).count('1')==1) in (U,V):
                    for a in range(1,9):
                        out.add(tuple(fiber(scale(a,w)) for w in W))
        fiber.cache_clear()
    return out

# Coordinate maps acting on the nine bits of a ray.
@lru_cache(None)
def affine(c,b):
    return [mask(A[M[c][x]][b] for x in F if (X>>x)&1) for X in range(512)]

def chart(D,L):
    """Choose u,v on L such that s*u+t*v = c_j P[g_j] in the standard order."""
    for i,j in permutations(sorted(L),2):
        for h in range(1,9):
            W = [add(scale(s,P[i]),scale(M[t][h],P[j])) for s,t in Q]
            g = [index[normal(w)] for w in W]
            S = frozenset(k for k,d in enumerate(g) if d in D)
            if S in (U,V,E):
                assert set(g)==L
                return S,g,[next(x for x in w if x) for w in W]
    raise AssertionError("No chart")

def join(D,ids,local,external):
    """Count compatible ordered prefixes. A key is the tuple of ray masks
    at the intersections with earlier planes, in the order of those planes."""
    planes = [lines[i] for i in ids]
    k = len(ids)
    assert len(set(ids))==k and all(len(D & L)==(2 if external else 5) for L in planes)
    tables = []
    for i,L in enumerate(planes):
        S,g,c = chart(D,L)
        rows = local[S]
        # On the first plane use a common scalar to keep just one row per orbit.
        if i==0:
            rows = {min(tuple(affine(a,0)[x] for x in R) for a in range(1,9))
                    for R in rows}
        # Shift by a*s + b*t on this plane. On the first plane the two
        # moments are already zero. On the second, keep one new moment zero.
        shifts = list(product(F,repeat=2))
        if i==0:
            shifts = [(0,0)]
        if i==1:
            j = next(j for j in (0,1) if g[j] not in planes[0])
            s,t = Q[j]
            shifts = [(a,b) for a,b in shifts if A[M[a][s]][M[b][t]]==0]
            assert len(shifts)==9
        # Include each pair of planes, even if a third contains their intersection.
        positions = [g.index(next(iter(L & R))) for R in planes if R!=L]
        table = defaultdict(list)
        for a,b in shifts:
            maps = []
            for j in positions:
                s,t = Q[j]
                shift = A[M[a][s]][M[b][t]]
                maps.append(affine(inv[c[j]],M[inv[c[j]]][shift]))
            for row in rows:
                key = tuple(f[row[j]] for f,j in zip(maps,positions))
                table[key[:i]].append(key[i:])
        tables.append(table)

    counts = [0]*k
    chosen = []
    def visit(i):
        # Row j has a tail indexed by planes j+1,...,k-1.
        wanted = tuple(chosen[j][i-j-1] for j in range(i))
        matches = tables[i].get(wanted,())
        counts[i] += len(matches)
        if i+1 < k:
            for tail in matches:
                chosen.append(tail)
                visit(i+1)
                chosen.pop()
    visit(0)
    tables.clear()
    return counts

def main():
    check_orbits()
    local = {S:planar(S) for S in (U,V,E)}
    print("Normalized lists U, V, E:", *(len(local[S]) for S in (U,V,E)),flush=True)
    assert [len(local[S]) for S in (U,V,E)]==[140,122,1888]
    internal = local[U] | local[V]
    covered = set()
    for name,D,_,_ in certificates:
        images = covered_by(D)
        print("Direction set",name,"covers",len(images),"normalized rows",flush=True)
        assert images <= internal and not covered & images
        covered.update(images)
    assert covered==internal
    for external in (True,False):
        for name,D,e,i in certificates:
            counts = join(D,e if external else i,local,external)
            print(260 if external else 287,name,counts,flush=True)
            assert counts[-1]==0
    print("All six cases excluded.")

if __name__ == '__main__':
    main()

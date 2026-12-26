"""Exact checks for the sharp quantum Wielandt bound. Python 3.10+, standard library.

Run python -B check.py. All matrix products are over the stated prime field.
The binary enumeration tests every two-dimensional subspace, once, by RREF.
The finite checks do not enter the universal proof.
"""
from collections import Counter
from itertools import combinations, product


def echelon(rows):
    """Gaussian elimination over F_2 on vectors encoded as integers."""
    basis = {}
    for v in rows:
        while v:
            i = v.bit_length() - 1
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
    return list(basis.values())


def subspaces2(N):
    for i, j in combinations(range(N), 2):
        for x in range(1 << i):
            for y in range(1 << (j - 1)):
                # Descending pivot columns j and i. Insert a zero at i in y.
                yield ((1 << i) | x, (1 << j) | (y & ((1 << i) - 1)) | ((y >> i) << (i + 1)))


def check_binary(n):
    N, M = n * n, 1 << (n * n)
    rows = tuple(tuple((a >> (n * i)) & ((1 << n) - 1) for i in range(n))
                 for a in range(M))
    table = []
    for b in rows:
        row_prod = [0] * (1 << n)
        for u in range(1, 1 << n):
            row_prod[u] = row_prod[u ^ (u & -u)] ^ b[(u & -u).bit_length() - 1]
        table.append(tuple(sum(row_prod[u] << (n * i) for i, u in enumerate(a)) for a in rows))
    q = N - n + 1
    hist, extremal, hits = Counter(), Counter(), set()
    for a, b in subspaces2(N):
        U = [a, b]
        reached = 0
        for j in range(2, q + 2):
            U = echelon(table[y][x] for x in U for y in (a, b))
            if len(U) == N:
                reached = j
                break
        hist[reached] += 1
        if reached == q:
            extremal[tuple(sorted(len(echelon(rows[x])) for x in (a, b, a ^ b)))] += 1
            hits.add(frozenset((a, b, a ^ b)))
    assert sum(hist.values()) == (M-1)*(M-2)//6
    assert hist[q] and hist[q+1] == 0
    print(f"F_2, n={n}: {sum(hist.values())} pencils")
    print("  first full length (0 = no hit through q+1):", sorted(hist.items()))
    print("  ranks at the three points of each extremal pencil:", sorted(extremal.items()))
    group = [x for x in range(M) if len(echelon(rows[x])) == n]
    eye = sum(1 << (i*n+i) for i in range(n))
    assert len(group) == (6 if n == 2 else 168)
    inverses = {x: next(y for y in group if table[x][y] == eye) for x in group}
    seen = set()
    for kind in kinds(n):
        a, b = [sum((v % 2) << i for i, v in enumerate(X)) for X in example(n, kind)]
        orbit = {frozenset(table[inverses[g]][table[z][g]] for z in (a, b, a ^ b))
                 for g in group}
        assert len(orbit) == len(group) and seen.isdisjoint(orbit)
        print(f"  similarity orbit of type {kind}: {len(orbit)}")
        seen.update(orbit)
    assert hits == seen
    print("  exact comparison of orbits and enumerated pencils: OK")


def kinds(n):
    return ("I",) if n == 2 else ("I", "II")


def example(n, kind):
    a, b = [[0] * (n*n) for _ in range(2)]
    for i in range(n-1):
        a[(i+1)*n+i] = 1
    b[n-1] = 1
    if kind == "I":
        b[n-2] = 1
    elif kind == "II" and n >= 3:
        for i in range(1, n):
            a[(i+1)*n-1] = -1
    else:
        raise ValueError("Unknown normal form")
    return a, b


def second_example(n):
    """The two-letter spaces without rank-one members in Section 11."""
    if n == 3:
        return ([0, 0, 1, 1, 0, 0, 0, 0, 0],
                [0, 1, 1, 0, 0, 0, 0, 1, 0])
    b, c = [[0] * (n*n) for _ in range(2)]
    for i in range(1, n-1):
        b[(i+1)*n+i] = 1
    c[n] = c[n-2] = c[n-1] = 1
    return b, c


def mod_echelon(rows, p):
    basis = {}
    for r in rows:
        for i, x in enumerate(r):
            if not x:
                continue
            if i not in basis:
                u = pow(x, -1, p)
                basis[i] = [(t*u) % p for t in r]
                break
            r[i:] = [(a-x*b) % p for a, b in zip(r[i:], basis[i][i:])]
    return list(basis.values())


def check_example(n, p, kind):
    def entries(x):
        return [(i//n, i % n, a) for i, a in enumerate(x) if a]
    S = second_example(n) if kind == "second" else example(n, kind)
    letters = [entries(x) for x in S]

    def extend(x, y):
        r = [0]*(n*n)
        for i, j, a in y:
            for k in range(0, n*n, n):
                r[k+j] = (r[k+j] + a*x[k+i]) % p
        return r
    q = n*n-n+(kind != "second")
    U, dims = S, [1, 2]
    for k in range(2, q+1):
        U = mod_echelon((extend(x, y) for x in U for y in letters), p)
        dims.append(len(U))
    assert dims[-2:] == [n*n-1, n*n] and all(d < n*n for d in dims[:-1])
    if kind == "second":
        for a, b in [(1, t) for t in range(p)] + [(0, 1)]:
            X = [(a*x+b*y) % p for x,y in zip(*S)]
            assert len(mod_echelon((X[i:i+n] for i in range(0,n*n,n)), p)) >= 2
        initial = ([0,0,1] if n == 3
                   else [0]+[(-1)**(n-1-i) for i in range(1,n)])
        U = [initial]
        for k in range(1,q+1):
            U = mod_echelon(([sum(A[i*n+j]*x[j] for j in range(n)) % p
                              for i in range(n)] for A in S for x in U), p)
            if k == q-1:
                assert len(U) == n-1
                assert all((x[0] == x[2] if n == 3 else x[-1] == 0) for x in U)
        assert len(U) == n
    return dims


def check_windows():
    count = 0
    for p in range(2, 14):
        for word in product((0, 1), repeat=p):
            rotations = {word[i:]+word[:i] for i in range(p)}
            if len(rotations) != p:
                continue
            if len({w[:p-2] for w in rotations}) >= p:
                continue
            for k in range(p+1):
                counts = [sum(w[:k]) for w in rotations]
                assert max(counts)-min(counts) <= 1
            count += 1
    print(f"Balanced-period lemma: {count} primitive binary words of periods 2..13 meet the premise")


if __name__ == "__main__":
    check_windows()
    for n in (2, 3):
        check_binary(n)
    for n in range(2, 10):
        for kind in kinds(n) + (("second",) if n >= 3 else ()):
            profiles = [check_example(n, p, kind) for p in (2, 3, 5, 7, 11)]
            assert all(d == profiles[0] for d in profiles)
            print(f"Type {kind}, n={n}, primes 2,3,5,7,11: first full length {len(profiles[0])-1}, last two ranks {profiles[0][-2:]}")

"""Null pairs of Latin squares.

A null pair of order n is a pair (A, B) of Latin squares of order n with the symbols
0, 1, ..., n-1 such that every entry of the integer matrix product AB is divisible by n.

Theorem. For n >= 2 a null pair of order n exists if and only if n is not 3 or 4 and n is not
congruent to 2 modulo 4.

This program builds a null pair for every admissible order up to a limit, following the
constructions in Section 4 of the paper, and checks each pair entry by entry.

    python null_pairs.py            check all orders 2..200
    python null_pairs.py 99         check all orders 2..99
    python null_pairs.py show 12    print the null pair of order 12

Requires NumPy. The code was written by the AI system Claude (Anthropic); see README.md.
"""
import itertools, sys
from functools import lru_cache
import numpy as np

# Lemma 4.4: pairs (L_d, M_d) of Latin squares of order q = 3, 4, written row by row, with sum of L_d M_d = 0 (mod q).
TWO3 = [("012120201", "012120201"), ("012120201", "021210102")]
THREE3 = [("012120201", "012120201"), ("012120201", "120201012"), ("012120201", "201012120")]
TWO4 = [('0123230110323210', '1302021331202031'), ('0123230110323210', '1302021331202031')]
THREE4 = [('0123230110323210', '1302021331202031'), ('0123103223013210', '1032012332102301'), ('0123103232102301', '1023013232012310')]

# Lemma 4.5, order 8: A_ij = PHI[i+j], B_jl = PSI[j+l], indices mod 8 (found with search/search_group.c).
PHI, PSI = [2, 6, 1, 3, 0, 4, 7, 5], [7, 6, 1, 2, 3, 0, 5, 4]
# Lemma 4.6, order 12 (found with search/search_order12.py).
A12 = np.array([[9, 3, 6, 0, 1, 4, 7, 10, 8, 5, 2, 11], [6, 0, 9, 3, 10, 1, 4, 7, 2, 8, 11, 5], [0, 6, 3, 9, 7, 10, 1, 4, 5, 11, 8, 2], [3, 9, 0, 6, 4, 7, 10, 1, 11, 2, 5, 8], [1, 7, 10, 4, 5, 8, 11, 2, 0, 9, 6, 3], [10, 4, 1, 7, 2, 5, 8, 11, 6, 0, 3, 9], [4, 10, 7, 1, 11, 2, 5, 8, 9, 3, 0, 6], [7, 1, 4, 10, 8, 11, 2, 5, 3, 6, 9, 0], [5, 11, 2, 8, 9, 0, 3, 6, 4, 1, 10, 7], [2, 8, 5, 11, 6, 9, 0, 3, 10, 4, 7, 1], [8, 2, 11, 5, 3, 6, 9, 0, 1, 7, 4, 10], [11, 5, 8, 2, 0, 3, 6, 9, 7, 10, 1, 4]])
B12 = np.array([[4, 10, 1, 7, 8, 2, 5, 11, 0, 6, 9, 3], [7, 1, 10, 4, 11, 5, 2, 8, 3, 9, 6, 0], [11, 5, 8, 2, 3, 9, 0, 6, 7, 1, 4, 10], [2, 8, 5, 11, 6, 0, 9, 3, 10, 4, 1, 7], [6, 3, 0, 9, 10, 7, 4, 1, 2, 11, 8, 5], [9, 6, 3, 0, 1, 10, 7, 4, 5, 2, 11, 8], [10, 7, 4, 1, 2, 11, 8, 5, 6, 3, 0, 9], [8, 11, 2, 5, 0, 3, 6, 9, 4, 7, 10, 1], [3, 0, 9, 6, 7, 4, 1, 10, 11, 8, 5, 2], [0, 9, 6, 3, 4, 1, 10, 7, 8, 5, 2, 11], [1, 4, 7, 10, 5, 8, 11, 2, 9, 0, 3, 6], [5, 2, 11, 8, 9, 6, 3, 0, 1, 10, 7, 4]])

def cyclic(n):
    """The square (i + j) mod n; its square vanishes mod n if gcd(n, 6) = 1 (Theorem 2.2)."""
    i = np.arange(n); return (i[:, None] + i) % n

def join(S, R):
    """Lemma 4.1, recursive product: a_ij = s(i0,j0) + m r(i1,j1), i = i0 + m i1, j = j0 + m j1 (Dabbaghian and Wu, 2013)."""
    m, k = len(S), len(R); I, J = np.indices((m*k, m*k))
    return S[I % m, J % m] + m*R[I // m, J // m]

def power_of_3(e):
    """Lemma 4.2, order 3^e, e >= 2: digitwise addition in base 3; B uses the digits of its row index in reverse."""
    n = 3**e; dig = [[x // 3**t % 3 for t in range(e)] for x in range(n)]
    add = lambda u, v: sum((a + b) % 3 * 3**t for t, (a, b) in enumerate(zip(u, v)))
    return (np.array([[add(dig[i], dig[j]) for j in range(n)] for i in range(n)]),
            np.array([[add(dig[j][::-1], dig[l]) for l in range(n)] for j in range(n)]))

def fibre(q, two, three, U, V):
    """Lemma 4.3, order qm from a pair (U, V) of order m prime to q, with m = 2a + 3b blocks of order q."""
    m = len(U); sq = lambda s: np.array(list(map(int, s))).reshape(q, q)
    blocks = two*(m // 2) if m % 2 == 0 else two*((m - 3)//2) + three
    crt = np.zeros((q, m), int)
    for x in range(q*m): crt[x % q, x % m] = x
    A = np.zeros((q*m, q*m), int); B = A.copy()
    for d, (l, r) in enumerate(blocks):
        l, r = sq(l), sq(r)
        for b in range(m):
            for a in range(q):
                for c in range(q):
                    A[a*m + b, c*m + d] = crt[l[a, c], U[b, d]]
                    B[c*m + d, a*m + b] = crt[r[c, a], V[d, b]]
    return A, B

@lru_cache(None)
def pair(n):
    """A null pair of order n >= 2, or None if there is none (cases as in Section 4.5)."""
    if n % 4 == 2 or n in (3, 4): return None
    if n == 12: return A12, B12
    if n % 2 and n % 3: return cyclic(n), cyclic(n)
    if n == 8:
        i = np.arange(8); s = (i[:, None] + i) % 8; return np.array(PHI)[s], np.array(PSI)[s]
    odd = n
    while odd % 2 == 0: odd //= 2
    two = n // odd
    if odd == 1:                                            # 16, 32, 64, ...
        S, T = pair(n // 2); R = cyclic(2); return join(S, R), join(T, R)
    if two == 4: return fibre(4, TWO4, THREE4, *pair(odd))  # odd >= 5
    if two >= 8:
        if odd == 3: return fibre(3, TWO3, THREE3, *pair(two))
        (S, T), (R, Q) = pair(two), pair(odd); return join(S, R), join(T, Q)
    e, c = 0, n                                             # n odd, divisible by 3
    while c % 3 == 0: c //= 3; e += 1
    if c == 1: return power_of_3(e)
    if e == 1: return fibre(3, TWO3, THREE3, *pair(c))
    (S, T), (R, Q) = power_of_3(e), pair(c); return join(S, R), join(T, Q)

def is_latin(A):
    f = list(range(len(A))); return all(sorted(r) == f for r in A.tolist()) and all(sorted(c) == f for c in A.T.tolist())

def exhaustive(n):
    """True if some null pair of order n exists; tries all Latin squares (feasible for n <= 4)."""
    P = list(itertools.permutations(range(n))); L = []
    def go(R):
        if len(R) == n: L.append(R); return
        for p in P:
            if all(p[c] != r[c] for r in R for c in range(n)): go(R + [p])
    go([]); X = np.array(L)
    return any((~((A @ X) % n).any(axis=(1, 2))).any() for A in X)

if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "show":
        r = pair(int(sys.argv[2])); np.set_printoptions(threshold=10**9, linewidth=10**6)
        print("no null pair exists" if r is None else f"A =\n{r[0]}\nB =\n{r[1]}"); sys.exit()
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    for n in (2, 3, 4): assert not exhaustive(n)
    yes, no = [], []
    for n in range(2, N + 1):
        r = pair(n)
        if r is None: no.append(n); continue
        assert is_latin(r[0]) and is_latin(r[1]) and not ((r[0] @ r[1]) % n).any(), n
        yes.append(n)
    print(f"null pair constructed and verified ({len(yes)} orders):", *yes)
    print(f"no null pair exists ({len(no)} orders):", *no)

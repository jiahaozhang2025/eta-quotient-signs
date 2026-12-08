"""Exploratory (not a proof): fit holomorphic residue components of the 3 remaining rows by
Eisenstein series, to see whether they are pure Eisenstein. Exact rational linear algebra."""
import sys
from fractions import Fraction as Fr
from math import gcd
from flint import fmpq_mat, fmpq

def eta_prod(row, N):
    c = [0]*(N+1); c[0] = 1
    for d, e in row.items():
        for n in range(1, N//d+1):
            m = d*n
            for _ in range(abs(e)):
                if e > 0:
                    for i in range(N, m-1, -1): c[i] -= c[i-m]
                else:
                    for i in range(m, N+1): c[i] += c[i-m]
    return c

def chi(D):
    D = int(D)
    if D == 1: return lambda n: 1 if n else 1
    tab = {-4: lambda n: [0,1,0,-1][n % 4],
           -3: lambda n: [0,1,-1][n % 3],
           12: lambda n: {1:1,11:1,5:-1,7:-1}.get(n % 12, 0),
           8: lambda n: {1:1,7:1,3:-1,5:-1}.get(n % 8, 0),
           -8: lambda n: {1:1,3:1,5:-1,7:-1}.get(n % 8, 0),
           -24: None}
    return tab[D]
COND = {1:1, -4:4, -3:3, 12:12, 8:8, -8:8}

def divisors(n):
    out = []
    d = 1
    while d*d <= n:
        if n % d == 0:
            out.append(d)
            if d*d != n: out.append(n//d)
        d += 1
    return out

def eis(k, A, B, t, nmax):
    """coefficients n>=1 of E_k^{A,B}(t tau): sum_{d|m} A(m/d) B(d) d^{k-1}, m=n/t"""
    a, b = chi(A), chi(B)
    c = [0]*(nmax+1)
    for n in range(1, nmax+1):
        if n % t: continue
        m = n//t
        c[n] = sum(a(m//d)*b(d)*d**(k-1) for d in divisors(m))
    return c

def fit(target_idx, target_vals, basis, names, ntrain):
    rows = target_idx[:ntrain]
    A = fmpq_mat(len(rows), len(basis), [fmpq(basis[j][n]) for n in rows for j in range(len(basis))])
    b = fmpq_mat(len(rows), 1, [fmpq(v) for v in target_vals[:ntrain]])
    # least-squares-free: solve normal equations exactly via rref of augmented system
    At = A.transpose()
    M = At*A; rhs = At*b
    # handle rank deficiency: rref on [M|rhs]
    aug = fmpq_mat(M.nrows(), M.ncols()+1, [M[i,j] if j < M.ncols() else rhs[i,0] for i in range(M.nrows()) for j in range(M.ncols()+1)])
    R, rank = aug.rref()
    x = [fmpq(0)]*len(basis)
    for i in range(rank):
        piv = next(j for j in range(len(basis)+1) if R[i,j] != 0)
        if piv == len(basis): return None, 'inconsistent'
        x[piv] = R[i, len(basis)]
    return x, rank

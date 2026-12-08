"""Review 6 scratch: independent exact coefficients by multi-modular arithmetic (nmod_poly over 18 primes near
2^62, then CRT to the symmetric range), a code path different from signs.EtaCoeffs (fmpz_poly) and from the
log-derivative recurrence of exact_check_ext.py.  Checks the sign pattern for 0 <= n <= nmax.
Usage: python -P exact_crt.py nmax "row" pattern ["row" pattern ...]"""
import sys

from flint import fmpz, nmod_poly


def primes_below(B, cnt):
    out = []
    p = B - 1
    while len(out) < cnt:
        if fmpz(p).is_probable_prime() and all(p % q for q in range(2, 1000)):
            # deterministic check for the 62-bit range: is_probable_prime is BPSW (no known counterexample);
            # a false prime would only make the CRT fail the consistency check below
            out.append(p)
        p -= 2
    return out


PR = primes_below(2 ** 62, 18)


def pent(N, d):
    c = [0] * (N + 1)
    c[0] = 1
    k = 1
    while True:
        g1, g2 = d * k * (3 * k - 1) // 2, d * k * (3 * k + 1) // 2
        if g1 > N:
            break
        sg = -1 if k % 2 else 1
        c[g1] += sg
        if g2 <= N:
            c[g2] += sg
        k += 1
    return c


def coeffs_mod(row, N, p):
    tot = nmod_poly([1], p)
    for d, e in row:
        b = nmod_poly([x % p for x in pent(N, d)], p)
        if e < 0:
            b = b.inverse_series_trunc(N + 1)
        bb = nmod_poly([1], p)
        for _ in range(abs(e)):
            bb = bb.mul_low(b, N + 1)
        tot = tot.mul_low(bb, N + 1)
    c = [int(x) for x in tot.coeffs()]
    return c + [0] * (N + 1 - len(c))


def exact(row, N):
    M = 1
    vals = [0] * (N + 1)
    for p in PR:
        cp = coeffs_mod(row, N, p)
        # incremental CRT
        inv = pow(M % p, -1, p)
        for n in range(N + 1):
            t = ((cp[n] - vals[n]) * inv) % p
            vals[n] += M * t
        M *= p
    half = M // 2
    return [v - M if v > half else v for v in vals], M


def main(nmax, args):
    for i in range(0, len(args), 2):
        rowstr, pat = args[i], args[i + 1]
        row = [(int(t.split("^")[0]), int(t.split("^")[1])) for t in rowstr.split()]
        c, M = exact(row, nmax)
        assert max(abs(x) for x in c) < M // 2 ** 40, "CRT range too small"
        want = {"+": 1, "-": -1, "0": 0}
        P = len(pat)
        bad = [n for n in range(nmax + 1) if ((c[n] > 0) - (c[n] < 0)) != want[pat[n % P]]]
        print(f"{rowstr:28s} {pat:16s} n<={nmax}: violations {len(bad)} {bad[:5]}; max digits {len(str(max(abs(x) for x in c)))}",
              flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2:])

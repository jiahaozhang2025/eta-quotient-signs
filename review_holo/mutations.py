"""Reviewer mutation / control tests for holo_identity.py (run from the project folder: python -P review_holo/mutations.py)."""
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import holo_identity as H  # noqa: E402
from zero_proof import Group, pp_zero_at  # noqa: E402


def char_matches_no_iw(row_g, w, A, gens):
    """mutation: forget the (-i)^w factor."""
    cond, ch = H.CHI[A]
    for g in gens:
        g = H.pos(g)
        if g[2] == 0:
            continue
        x = H.eta_S(row_g, g)
        want = 0 if ch(g[3]) == 1 else 1
        if (x - want) % 2 != 0:
            return False, g
    return True, None


def main():
    G864 = Group(864, 6).enumerate()
    print("row 1^5 2^2 3^-3 on Gamma0(864) cap Gamma1(6):", len(G864.order), "cosets,", len(G864.gens), "gens")
    print("  char_matches chi_12 (correct):", H.char_matches(H.ROW2, 2, 12, G864.gens)[0])
    print("  char_matches without (-i)^w (mutation, must fail):", char_matches_no_iw(H.ROW2, 2, 12, G864.gens)[0])
    print("  char_matches chi_8 (mutation, must fail):", H.char_matches(H.ROW2, 2, 8, G864.gens)[0])
    # how many generators have chi_12(d) = -1 (so the test is not vacuous)
    neg = sum(1 for g in G864.gens if H.pos(g)[2] != 0 and H.CHI[12][1](H.pos(g)[3]) == -1)
    print("  generators with chi_12(d) = -1:", neg)
    # Eisenstein: swapping x-coefficients of two series must fail the coefficient check
    bad = list(H.EIS2[2])
    bad[2], bad[6] = (bad[2][0], (-4, -3, 2)), (bad[6][0], (12, 1, 2))
    ok = H.prove_identity("mutation: swap (12,1,2) <-> (-4,-3,2) [same x, must still pass: equal x]", H.ROW2, 2, 6, 2,
                          eis_cmp=bad, eis_char=12, eis_level=864)[0]
    bad = list(H.EIS2[5])
    bad[4] = (Fr(-1), (1, 12, 1))  # replace E^{chi12,1} by E^{1,chi12}
    H.prove_identity("mutation: (12,1,1) -> (1,12,1) (must fail)", H.ROW2, 2, 6, 5,
                     eis_cmp=bad, eis_char=12, eis_level=864)
    H.prove_identity("control: r=2 with the r=5 combination (must fail)", H.ROW2, 2, 6, 2,
                     eis_cmp=H.EIS2[5], eis_char=12, eis_level=864)

    # row 3: principal-part test for g at every residue of the F-index mod 24 (only 8, 20 may pass;
    # residues not = 0 mod 4 are identically zero classes of g, so they pass trivially)
    G576 = Group(576, 24).enumerate()
    print("row 3, g = G(4 tau), Gamma0(576) cap Gamma1(24):", len(G576.order), "cosets,", len(G576.cusps), "cusps")
    for rF in range(0, 24, 4):
        cache = {}
        fail = None
        for a, c in G576.cusps:
            if c == 0:
                continue
            good, lam = pp_zero_at(H.ROW3, 3, 24, rF, a, c, cache)
            if not good:
                fail = (a, c, lam)
                break
        print(f"  F-index residue {rF} (exponent {rF + 1} mod 24): principal parts vanish: {fail is None}"
              + (f"  first failure {fail}" if fail else ""))
    # a residue that is identically zero (exponent 10 mod 24): what the code would test if alpha were forgotten
    cache = {}
    allz = all(pp_zero_at(H.ROW3, 3, 24, 9, a, c, cache)[0] for a, c in G576.cusps if c)
    print(f"  F-index residue 9 (the value rF would take if alpha=1 were forgotten, an identically-zero class): passes {allz}")


if __name__ == "__main__":
    main()

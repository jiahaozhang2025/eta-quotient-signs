# Sign patterns of eta quotients: programs, data and proof records

This repository holds the programs, data, certificates and review records for the paper

> Jiahao Zhang, *Effective sign criteria for eta quotients and the conjectures of Bringmann, Han, Heim and Kane*,
> 2026. Preprint on HAL: [to be added]. The source and PDF are in `writeup/`.

## What the paper proves

K. Bringmann, G.-N. Han, B. Heim and B. Kane (*Periodic sign changes for weakly holomorphic η-quotients*, Int. J.
Number Theory 21 (2025), 2111–2139; arXiv:2409.07164) list 447 eta quotients
F = ∏_{d≤5} (q^d; q^d)_∞^{e_d} = Σ C(n) qⁿ whose coefficients appear to have purely periodic signs: sgn C(n) depends
only on n mod P, with a listed pattern. This is Table A.1 of their paper.

- J. Jin, O.X.M. Yao and S. Zhou (arXiv:2609.35893) proved 72 of the patterns. Three more follow from earlier
  theorems.
- The paper proves the remaining 372. It gives new proofs of those three, and independent proofs of 69 of the 72.
- The tool is a sign criterion, with an explicit threshold, for the coefficients of any eta quotient on a residue
  class. It rests on a finite Farey dissection with explicit error terms. Exact arithmetic in cyclotomic fields picks
  the dominant term, and all inequalities are certified in ball arithmetic.
- Run without a conjectured period, the same criterion finds the eventual sign pattern of an eta quotient from its
  exponents alone when its searches succeed and every class has a dominant term or vanishes identically.
  This gives the eventual patterns of all 21 quotients omitted from the revision and 10295 of the 12896 in the census.

Of the 468 patterns in [arXiv v1](https://arxiv.org/pdf/2409.07164v1#page=19), 36 fail. The
[revised table](https://irma.math.unistra.fr/~guoniu/papers/p122signch.pdf#page=19) corrects 18 and omits
the other 18 along with three valid cases. See [§8.5 of the paper](writeup/paper.pdf#page=32) and the
[reproduction instructions](repro/README.md#regression-checks).

A row is written `1^a 2^b 3^c 4^d 5^e` for f₁^a f₂^b f₃^c f₄^d f₅^e, with f_d = (q^d; q^d)_∞.

## Rerunning the computations

You need Python 3 with python-flint, mpmath and numpy. The versions used for every recorded output are pinned:

```
python -m pip install -r repro/requirements.txt
```

From the repository root:

```
python -P repro/check_regressions.py -v  # table comparison, level 7 and the cutoff
python -P repro/run_all.py --list      # the steps and what each one supports in the paper
python -P repro/run_all.py --quick     # 7 steps, about 7 minutes
python -P repro/run_all.py             # everything (15 steps), about 38 minutes
```

The driver reruns each step in a new folder `repro/rerun/<timestamp>/` and compares the outputs with the recorded
ones. `repro/README.md` maps each statement of the paper to its program, its recorded output and its driver step. The
[latest verification record](repro/full_run_2026-12-23.txt) covers all 15 steps and the three regression tests.

## Layout

| Path | What |
|---|---|
| `writeup/` | the paper (`paper.tex`, `sec/`, `paper.pdf`) and the supplement with the row tables (`supplement.tex`, `supplement.pdf`); `make_tables.py` writes the tables from `data/`; `hal_metadata.md` has the details for the HAL deposit; `make_arxiv.py` builds an arXiv package (`arxiv_metadata.md` has the submission details); `NOTES.md` and `PUBLICATION_PLAN.md` are the author's working notes |
| `scripts/` | all programs of the proofs (see the table below) |
| `data/` | inputs, outputs and logs: the rows as transcribed, the certificates, exact sign checks, the census |
| `proofs/` | the proofs as worked out during the project (`method_*.md`, `zero_residues.md`, `holomorphic_residues.md`), the list of certified rows, the literature check, and `review_findings.md` |
| `repro/` | the driver `run_all.py`, the pinned requirements, the certificates in plain CSV, and the logs of the recorded runs |
| `review_neg_finite/`, `review_holo/`, `review_row144/`, `review_round8/`, `review_round9/` | records of the reviews: the reviewers' own scripts, outputs and reports |
| `verify_independent/` | an independent checker, written from the paper alone |
| `table_html.txt` | Table 1 of arXiv:2409.07164v1 as transcribed from its HTML version |
| `PROJECT_LOG.md` | the working log of the project |

The main programs:

| Program | What |
|---|---|
| `scripts/parse_table.py` | parses the rows and headers of both versions of the table (`data/rows_pdf_*.txt`, `headers_pdf_*.txt`) |
| `scripts/signs.py`, `check_signs.py` | exact coefficients (python-flint) and the exact sign check of all 447 rows to 10⁴, the check the proofs use (`data/check_signs_10000.log`) |
| `scripts/verify_indep.py`, `verify_indep_all.py`, `exact_crt_all.py` | independent exact checks: a recurrence in plain integers, and a multimodular CRT computation |
| `scripts/cusps.py`, `landscape.py`, `predict.py` | growth rates at the cusps and the asymptotic sign prediction (heuristic, not a proof) |
| `scripts/certify_neg_finite.py`, `batch_certify_neg_finite.py` | certificates for weight ≤ −1/2 (`data/certify_w_neg_finite.csv`) |
| `scripts/certify_pos.py`, `batch_certify_pos.py` | certificates for weight ≥ 0 (`data/certify_w_pos.csv`) |
| `scripts/zero_proof.py`, `batch_zero.py` | proofs that the zero residue classes vanish identically (`data/zero_proofs.csv`) |
| `scripts/holo_identity.py`, `holo_row144.py` | the three rows with classes of polynomial growth: identities with Eisenstein series and θ³, and a Hecke decomposition with Deligne's bound |
| `scripts/v1_removed.py` | the 21 rows of the arXiv table that are not in the journal table (`data/v1_removed.{csv,log}`) |
| `scripts/discover.py`, `batch_discover.py` | discovery mode, without a conjectured period: all 468 rows of both tables and the census (`data/discover_table.*`, `data/census_S8*`) |
| `scripts/certify.py`, `batch_certify.py`, `zuckerman.py` | the first certificates for weight ≤ −1/2, which used Zuckerman's exact formula; kept as a cross-check only |

Not included: the PDFs of Bringmann–Han–Heim–Kane's paper (arXiv:2409.07164v1, and the 2025 version on G.-N. Han's
web page) and their text, from which the table was transcribed. They are other authors' work; both are public.

## Reviews

Every part of the proofs was checked by separate reviews. `proofs/review_findings.md` lists every finding and what
was done about it. The `review_*` folders and `verify_independent/` hold the reviewers' own programs and reports.
These reviews were done by AI agents (see below), not by human experts.

## Use of AI systems

The proofs, the programs and the text of the paper were developed with substantial assistance from the AI system
Claude (Anthropic). Separate instances reviewed that work. A further review with Codex (OpenAI) checked the two
versions of the table, revised the manuscript and code, and reran the computations. The author directed the project
and is responsible for its content.

## Licence

- Code (all `.py` files): MIT licence, see `LICENSE`.
- Everything else (the data, certificates, logs, notes, review records, and the paper and supplement, source and
  PDF): Creative Commons Attribution 4.0 International (CC BY 4.0), see `LICENSE-CC-BY-4.0.md`.

## Citation

See `CITATION.cff`. Version 1.0, a snapshot of commit 6c45e67, is archived on Zenodo with DOI
[10.5281/zenodo.25024136](https://doi.org/10.5281/zenodo.25024136). The DOI
[10.5281/zenodo.25024135](https://doi.org/10.5281/zenodo.25024135) covers all versions and resolves to the latest.

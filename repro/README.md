# Reproducibility package

This folder lets you rerun every computation that a proof in `writeup/paper.tex` depends on, and compare the new
outputs with the recorded ones in `data/` and `repro/certificates/`.

## Requirements

| item | version used for the recorded outputs |
|---|---|
| Python | 3.13.7 (Windows 11, x86-64) |
| python-flint | 0.9.0 (bundles FLINT 3.6.0, including Arb) |
| mpmath | 1.3.0 (numerical checks only; no proof uses floating point) |
| numpy | 2.3.2 (only `scripts/exact_check_ext.py`) |

```
python -m pip install -r repro/requirements.txt
```

No other packages are needed. The driver uses the programs in `scripts/`, plus
`review_neg_finite/exact_crt.py` and `repro/dump_certificates.py`.

## Regression checks

Run `python -P repro/check_regressions.py -v` from the repository root. This short check complements
the 15 steps of `run_all.py`.

- **Original patterns (§8.5).** [v1_patterns.csv](../data/v1_patterns.csv) records the quotient, printed
  pattern and page in [Table 1 of arXiv:2409.07164v1](https://arxiv.org/pdf/2409.07164v1#page=19), pp. 19–23.
  We used the positions of the entries between the printed rules to assign headers. The script compares all
  468 rows with [the revised table](https://irma.math.unistra.fr/~guoniu/papers/p122signch.pdf#page=19)
  as transcribed in `predict_v2025.csv`. It computes the first disagreeing coefficient for each of the 18
  retained rows with a different pattern. It also checks the assignments and failure count for the 21 omitted
  rows against `v1_removed.csv`. The `signs` and `v1` steps rerun the full coefficient checks for the two sets.
- **Cusp search (§9.1).** For `1^1 7^-1` only the divisor 7 of the input level gives a principal term.
  Discovery must return period 7, pattern `+--00+0` and last exception 12.
- **Cutoff (§5).** Both weight regimes require a positive integer `K0`. For `1^1 2^-4` the term with
  denominator 2 has squared rate 7/96, exceeding 1/24 for denominator 1. A fractional cutoff of 7/4
  would omit the faster term while using an invalid lower bound of 11/4 on its denominator.

The [2026-12-23 rerun](full_run_2026-12-23.txt) covers these tests and all 15 driver steps, including
the complete census after the round 9 changes.

## Running

From the project root (`etaquotients/`):

```
python -P repro/run_all.py --list          # the steps and what each supports
python -P repro/run_all.py --quick         # 7 steps, about 7 minutes
python -P repro/run_all.py                 # everything (15 steps), about 38 minutes
python -P repro/run_all.py --steps zero,holo_identity
```

The driver works in a new folder `repro/rerun/<timestamp>/`:

1. It copies the programs and the input data there.
2. It runs each step at idle priority.
3. It compares each new output with the recorded one, ignoring timings in the logs.

It prints PASS or FAIL for each step, then `RESULT: PASS` or `RESULT: FAIL`, and writes `summary.txt` in the work
folder. Nothing outside the work folder is changed; you can delete `repro/rerun/` at any time.

`--workers N` (default 4) sets how many chunks of the exact check run in parallel. The steps `discover` and
`census` run 8 processes of their own (`WORKERS` in `scripts/batch_discover.py`). Every other step is
single-threaded.

The steps `discover` and `census` write their CSV rows in the order the processes finish, so these two CSVs are
compared as sets of rows, without the column `seconds`.

Times from the full run of 2026-12-08 on a desktop PC (`RESULT: PASS`, about 19 minutes in all with 4 workers):

| step | time | step | time |
|---|---|---|---|
| `signs` | 33 s + 34 s (`check_signs`) | `row144` | 38 s |
| `zero` | 111 s | `row144_data` | 38 s |
| `cert_pos` | 49 s | `exact_crt` | 314 s with 4 workers (812 s for the five chunks together) |
| `cert_neg` | 149 s | `verify_indep` | 36 s |
| `holo_cert` | 1 s | `exact_ext` | 7 s |
| `holo_identity` | 25 s | `dump` | 171 s |
| `v1` | 177 s | | |

The summary of that run is kept in `full_run_2026-12-08.txt`.

Round 8 (2026-12-08, later) added the steps `discover` and `census`.
- A full run with the new driver passed steps 1–14 (`full_run_2026-12-08_round8_steps1-14.txt`). Times were within a
  few seconds of the table above, and `discover` took 38 s.
- That run was stopped during `census`, because `discover.py` had meanwhile gained the group checks of review 8.
- The steps `discover` and `census` were then rerun with the final code (`run_2026-12-08_round8_discover_census.txt`).
  `discover` passed, taking 38 s. `census` produced the same outputs, but the driver reported FAIL. The reason was a
  byte-for-byte comparison of `census_S8_unlisted_periodic.csv`, which contains timings. That comparison now ignores
  the column `seconds`, and the step was rerun: PASS (`run_2026-12-08_round8_census_rerun.txt`). That run took
  2263 s on 8 processes, against 1033 s for the recorded run, because the machine was busier.

Round 9 (2026-12-08, pre-submission read) changed `discover.py` and the census data:
- `discover.py` now stores the full pattern. Before, a pattern of period > 120 was stored as `(length p)`.
- The summarizer in `batch_discover.py` counts patterns with a 0 from the `classes` column, not from the pattern string.
- In the census exactly one quotient, `1^1 2^4 4^-2 5^-1` (period 200), has period > 120. It was recomputed with the
  new `discover.py`: every field except `pattern` and `seconds` equals the recorded row. Its line in `census_S8.csv`
  was patched to the full pattern.
- `census_S8_summary.log` was regenerated with `batch_discover.py census 8 --summary`. Only the zero-pattern count
  changed (197 → 196). The same line of `census_S8.log` was patched by hand.
- `run_all.py --steps discover` PASS (39 s) with the new code; `discover_table.csv` has no period > 15. The `census`
  step was deferred at the time. The 2026-12-23 rerun reproduced the patched files.
- Table `tab:comp` now gives the step times of the recorded `run_all.py` runs. `census` uses the 1046 s run, whose
  outputs matched.

Times vary with machine load: earlier runs of the same programs, made alongside other jobs, took up to three times
longer.

## What each claim rests on

Programs are in `scripts/` and outputs in `data/` unless a path is given. "Step" is the `run_all.py` step that
reruns the computation.

| statement in the paper | computation | program | recorded output | step |
|---|---|---|---|---|
| Table A.1 as transcribed (§8.2) | parse of the PDF text layer | `parse_table.py` | `rows_pdf_v2025.txt`, `headers_pdf_v2025.txt`, `predict_v2025.csv`, `pattern_provenance.csv` | input, not rerun |
| Thm thm:main, all rows: signs for n < n0 (the check the proofs use) | Comp. comp:exact (a) | `check_signs.py` (exact `fmpz` arithmetic, routines of `signs.py`); `signs.py` records the sign sequences | `check_signs_10000.log`, `rows_v2025_10000.csv` | `signs` |
| cross-check by a second code path (CRT; the size bound is checked only after reconstruction, so this is not used as a proof) | Comp. comp:exact (b) | `exact_crt_all.py` → `review_neg_finite/exact_crt.py` | `exact_crt_all_*.log` | `exact_crt` |
| cross-check by a third code path (n ≤ 1000) | Comp. comp:exact (c) | `verify_indep_all.py` (recurrence in `verify_indep.py`) | `verify_indep_1000.log` | `verify_indep` |
| Thm thm:cert, rows of weight w ≥ 0 | Comp. comp:cert | `batch_certify_pos.py` → `certify_pos.py` | `certify_w_pos.csv`, `.log` | `cert_pos` |
| Thm thm:cert, rows of weight w < 0 | Comp. comp:cert | `batch_certify_neg_finite.py` → `certify_neg_finite.py` | `certify_w_neg_finite.csv`, `.log` | `cert_neg` |
| Thm thm:cert for 1^5 2^2 3^-3, 1^2 2^1 3^-2 4^2 (classes n ≢ 2 mod 3) | Comp. comp:cert | `certify_pos.py` (two runs) | `certify_pos_holo_rows.log` | `holo_cert` |
| per-leaf certificates; Remark rem:closest | Comp. comp:cert (details) | `repro/dump_certificates.py` | `repro/certificates/rows.csv`, `subclasses.csv` | `dump` |
| Prop prop:zero (vanishing classes), Table tab:groups | Comp. comp:zero | `batch_zero.py` → `zero_proof.py` | `zero_proofs.csv`, `.log` | `zero` |
| Prop prop:holo1, Thm thm:formulas (a) | Comp. comp:holo1 | `holo_identity.py` | `holo_identity.log` | `holo_identity` |
| Prop prop:holo2, Thm thm:formulas (b), Cor cor:holo2sign | Comp. comp:holo2 | `holo_identity.py` | `holo_identity.log` | `holo_identity` |
| Thm thm:row144, Prop prop:row144 | Comp. comp:row144 | `holo_row144.py` | `holo_row144.log` | `row144` |
| Table tab:row144 | Comp. comp:row144 | `holo_row144_data.py` | `holo_row144_components.log` | `row144_data` |
| Prop prop:v1, Table tab:v1 (21 rows of arXiv v1) | Comp. comp:v1 | `v1_removed.py` | `v1_removed.csv`, `.log` | `v1` |
| Prop prop:discover, Table tab:v1 (eventual patterns, n1, last exception) | Comp. comp:discover | `batch_discover.py table` → `discover.py` | `discover_table.csv`, `.log` | `discover` |
| census of §sec:census (12896 quotients) | Comp. comp:discover | `batch_discover.py census 8` → `discover.py`; summary by `batch_discover.py census 8 --summary` | `census_S8.csv`, `.log`, `census_S8_summary.log`, `census_S8_unlisted_periodic.csv` | `census` |
| extra check, not needed for a proof: 1^3 2^2 3^-6 4^-9 5^-5 to n = 32768 | Comp. comp:exact, remark | `exact_check_ext.py` | `exact_check_ext.log` | `exact_ext` |

The supplementary tables and Table tab:v1 are generated from these CSVs by `writeup/make_tables.py`:

```
cd writeup
python -X utf8 make_tables.py
```

It writes `rows_table.tex`, `jyz_table.tex` and `v1_table.tex`.

## The certificate files (`repro/certificates/`)

Written by `repro/dump_certificates.py` (step `dump`), one line per row and one line per leaf of Computation
comp:cert. The paper does not describe the columns, so here they are; an independent checker inferred the same
meanings and confirmed them on all 3168 leaves (`verify_independent/FINDINGS.md`, F3).

`rows.csv`:

| column | meaning |
|---|---|
| `row`, `pattern`, `weight`, `alpha` | the quotient, its pattern in Table A.1, w and α |
| `r`, `s`, `K0` | the dissection parameters and K₀ |
| `C_w` | the Bessel constant of §4 (for half-integral w < 0, with μ_min over principal terms with c_t ≠ 0) |
| `S_max_upper`, `B_max_upper` | upper bounds for S_max (S′_max when w < 0) and B_max |
| `subclasses`, `n0`, `status` | number of leaves, threshold n₀ for the row, status |

`subclasses.csv`:

| column | meaning |
|---|---|
| `row`, `residue` | the quotient and the class r mod P of the pattern |
| `M`, `r2` | the leaf: n ≡ r2 (mod M) |
| `main_terms` | the terms of G_L (the main group without the terms that vanish on the leaf), as `k=…,mu=…,j=…`; `j` is the exponent digits j_d concatenated |
| `rate_sq` | R² for the main group |
| `Lambda_mid`, `Lambda_rad` | midpoint and radius of the ball for Λ |
| `faster_groups` | number of groups faster than the main group (all vanish on the leaf) |
| `faster_cancel_as_combination` | 1 if some faster group has terms that do not vanish on the leaf, so that it vanishes only by cancellation |
| `k_main_max`, `k_req` | the largest k in the whole main group G, and k_req |
| `n_error_terms` | number of error triples (T1)–(T4) |
| `N0`, `Phi_over_ell_at_N0_upper` | the threshold as a value of N = n + α, and an upper bound for Φ/ℓ there |

## Inputs that are not recomputed

| file | what it is |
|---|---|
| `source_2409.07164v1.pdf`, `source.txt` | arXiv v1 of Bringmann–Han–Heim–Kane and its `pdftotext -layout` text |
| `han_version/p122signch.pdf`, `p122.txt` | the 2025 version (447 rows) and its text |
| `table_html.txt` | the v1 table as transcribed from the arXiv HTML (assignment of rows to headers) |
| `data/rows_pdf_v1.txt`, `rows_pdf_v2025.txt`, `headers_pdf_v2025.txt` | rows and headers parsed by `scripts/parse_table.py` |
| `data/predict_v2025.csv` | the 447 rows with their patterns |
| `data/pattern_provenance.csv` | for each row, where its header comes from: the v1 HTML (368 rows) or the rendered 2025 PDF (79 rows, checked by eye; renders in `render/`) |
| `data/open_v2025.csv` | which rows were open and which were proved by Jin–Yao–Zhou |

The first two lines and `render/` are not in the git repository (material by other authors; see `.gitignore`).
The scripts that the driver runs do not read them: `parse_table.py` is the only one, and its output is in `data/`.

Assigning rows to headers involved reading the rendered PDF by eye, so it cannot be rerun. It is checked
indirectly: every row's exact signs for n ≤ 10^4 obey the assigned pattern (Comp. comp:exact).

## Checks that are not part of any proof

These tested the programs; `run_all.py` does not rerun them.

| check | program | output |
|---|---|---|
| principal terms vs exact a(n), sample rows, n ≤ 1500 | `scripts/validate_pos.py`, `scripts/validate_neg.py`, `review_neg_finite/run_validate.py` | `review_neg_finite/run_validate.log` |
| mutation tests of the §7 verifiers | `review_holo/mutations.py`, `review_row144/mutations.py` | `review_holo/mutations.out`, `review_row144/mutations.out` |
| w < 0 certificates with K0 ∈ {30, 100} and other (r, s) | `review_neg_finite/rerun_batch.py` | `review_neg_finite/rerun_*.log`, `.csv` |
| ray bounds vs numerical integration (2814 cases) | `review_neg_finite/ray_test.py` | `review_neg_finite/ray_test.log` |
| Bessel bounds vs mpmath (372 cases) | `review_neg_finite/check_bessel_bounds.py` | `review_neg_finite/check_bessel_bounds.log` |

## Notes

- `-P` keeps Python from putting the current folder on the import path. The programs import each other through
  explicit `sys.path` entries.
- The recorded CRT logs `data/exact_crt_all_*.log` are the five chunks of the full run of 2026-12-08. The logs of the
  first run (2026-12-07; one of them a full run that stopped after row 251) are kept in `data/superseded_2026-12-07/`.
  Every per-row line agrees between the two.
- On Windows the driver runs every program at idle priority (`IDLE_PRIORITY_CLASS`). On other systems it runs them at
  normal priority; use `nice` if needed.

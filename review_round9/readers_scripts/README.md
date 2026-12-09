# Scripts written by the round-9 readers

Readers A and B of the round-9 pre-submission read (2026-12-08) wrote these scripts to check parts of the paper
independently. Their reports are `../mathA_FINDINGS.md` and `../sectionsB_FINDINGS.md`.

- They are kept as the readers wrote them. They are a record, not part of the proofs; `repro/run_all.py` does not
  run them.
- Several scripts contain the absolute path of the project folder on the machine where they ran
  (`C:\Data\math_handoff\etaquotients`). To rerun them elsewhere, change that path to the repository root.
- `readB/appendix_check.py` reads `writeup/rows_table.tex` and `writeup/jyz_table.tex`. Those tables were then the
  appendix of the paper; since 2026-12-09 they are Tables S1 and S2 of `writeup/supplement.pdf`.
- `readB/late_check.py` and `readB/v1_spot.py` load `indep_coeffs.py` from the current folder, so run them from
  `readB/`.

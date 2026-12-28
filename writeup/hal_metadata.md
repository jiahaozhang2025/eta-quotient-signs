# HAL deposit: what to upload and what to type into the form

**Status: submitted on 2026-12-28 as hal-05923878v1, awaiting moderation.** The supplement went in as
"Supplementary data". HAL fills the form from the PDF on upload; for this paper it got the authors, title, abstract
and keywords wrong, so check every field against this sheet when depositing a new version.

HAL is at https://hal.science ("Déposer" / "Deposit"). You need a HAL account. Create it and log in yourself.
Release plan: `NOTES.md`, steps 4 and 5. The Zenodo record was published on 2026-12-27 and its DOI is back in the
paper, so the PDF on HAL cites the archived code.

What HAL's documentation says (doc.hal.science, read 2026-12-27):
- A deposit needs at least one author affiliation, the one at the time of publication. It goes only in the HAL
  record; the paper itself has none. The listed moderation checks are that the file has the title, the authors and
  the full text, and that the record matches the file. A failed check leads to a request for changes, not an
  automatic refusal.
- Moderation checks every deposit with a file before it goes online. That usually takes a few days.
- **A deposit cannot be deleted once it is online.** You can correct the metadata or add a new version. A deposit
  still waiting for moderation can be deleted.

## Files

| Role | File | Notes |
|---|---|---|
| Main file | `paper.pdf` | 40 pages, built from `paper.tex` |
| Annex | `supplement.pdf` | 11 pages, Tables S1 and S2; annex type "Other" if asked |

Rebuild both first (`NOTES.md`, "Build") so that they match the committed source.

## Form fields

| Field | Value |
|---|---|
| Document type | Preprint, working paper ("Pré-publication, Document de travail") |
| Language | English |
| Title | `Effective sign criteria for eta quotients and the conjectures of Bringmann, Han, Heim and Kane` |
| Abstract | the abstract in `arxiv_metadata.md`, section "Abstract" (the paper's abstract as plain text; HAL shows `$...$` as mathematics) |
| Domain | Mathematics [math] / Number Theory [math.NT] |
| Keywords | eta quotients; sign patterns; circle method; Farey dissection; ball arithmetic; computer-assisted proof |
| Classification (if asked) | MSC2020 11F20 (primary); 11F30, 11P55, 11P82, 11Y35 (secondary) |
| Date of production | the date of the PDF you upload (December 2026) |
| Pages | 40 |
| Author | Zhang, Jiahao; your affiliation, chosen from HAL's list of structures; the e-mail address in the paper |
| Licence | CC BY 4.0 (Attribution) |
| Comment | `40 pages, with an 11-page supplement of tables. Programs and data: https://github.com/jiahaozhang2025/eta-quotient-signs, archived at doi:10.5281/zenodo.25024136` |
| Related data or software (if offered) | the Zenodo DOI 10.5281/zenodo.25024136 and the GitHub URL |
| Transfer to arXiv | leave off |

## Before you submit

- The PDF opens and shows the title, your name and the full text.
- Title, author and abstract in the form match the PDF.
- The licence is CC BY 4.0.
- HAL asks you to confirm that you cannot delete the deposit yourself once it is accepted.

After HAL puts the paper online, add its identifier (`hal-0…`) to `README.md`, to `CITATION.cff`
(preferred-citation) and to the Zenodo record as a related identifier (`NOTES.md`, step 5).

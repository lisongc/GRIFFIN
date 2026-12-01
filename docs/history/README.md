# Historical records

These documents describe earlier versions. They are retained for provenance;
do not use their class names, build commands or accuracy statements as
instructions for the current library.

- [July implementation comparison](SMEFT_JACKSON_COMPARISON.md): older
  branches, including the removed linear SMEFT implementation and
  derivative/odd-projection diagnostics. Its reported disagreements do
  not describe the merged calculator.
- [Integration and regression log through 12 November 2026](REGRESSION_LOG_2026-11-12.md):
  dated merge, API, contact-alias, layout and amplitude-extension checks.
  Intermediate statements about a retained prediction engine apply only
  to those earlier stages; the engine was subsequently removed.
- [Pre-import regression chronology, 13–16 November 2026](REGRESSION_LOG_2026-11-16_PRE_IMPORT.md):
  source/interface cleanup checks, before/after hashes, fresh-checkout audit,
  historical amplitude-impact study and the last pre-import sanitizer run.
  Old v1.1 near-pole observations and header counts belong to those snapshots;
  the upstream v1.1.1/v1.2 import supersedes their current-behavior claims.
- [Regression audit, 16 November 2026](REGRESSION_REPORT_2026-11-16.md):
  upstream import, independent-reference comparisons, numerical tolerances,
  diagnostics and the subsequent example-layout verification.
- [Regression chronology, 17–30 November 2026](REGRESSION_LOG_2026-11-30.md):
  ownership checks, template precision choices, unified inputs and calculator
  removal; moved here from the repository README.

Dated JSON reports and diagnostic outputs are stored in `validation/`.
Their contents retain the commands and results recorded at the time of each run.
Personal absolute checkout paths have been normalized to `<merged-worktree>`,
`<sm-upstream-checkout>` and `<jackson-smeft-checkout>`; these describe the
original locations without requiring the author's directory layout. This
normalization does not change any numerical result.

Superseded per-change JSON receipts for helper renames, API cleanup and header
organization have been removed. The [pre-import chronology](REGRESSION_LOG_2026-11-16_PRE_IMPORT.md)
retains their dates, changes, test outcomes and numerical output hashes.
The fresh-checkout record and numerical comparison and diagnostic reports remain.

Eight dated report files contained two groups of byte-identical payloads.
Each group now has one canonical JSON file; the chronology links use that
shared payload while retaining their original report names and dates. The
two groups describe different checks and remain separate:

| Original report | Retained payload |
|---|---|
| `results_2026-11-03.json` | [12 November baseline](validation/results_2026-11-12.json) |
| `results_2026-11-06.json` | [12 November baseline](validation/results_2026-11-12.json) |
| `results_2026-11-08.json` | [12 November baseline](validation/results_2026-11-12.json) |
| `results_2026-11-09.json` | [12 November baseline](validation/results_2026-11-12.json) |
| `results_2026-11-12.json` | [12 November baseline](validation/results_2026-11-12.json) |
| `results_2026-11-12_layout.json` | [12 November baseline](validation/results_2026-11-12.json) |
| `results_2026-11-12_aas.json` | [12 November amplitude extension](validation/results_2026-11-12_aas.json) |
| `results_2026-11-13_docs.json` | [12 November amplitude extension](validation/results_2026-11-12_aas.json) |

For current behavior use the [documentation index](../README.md) and
[user guide](../USER_GUIDE.md). Current test commands are in the
[repository README](../../README.md#testing).

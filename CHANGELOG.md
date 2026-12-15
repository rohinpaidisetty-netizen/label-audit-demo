# Changelog

## 0.5.0 (2026-12-09)

- Add `import-mimic MICROBIOLOGYEVENTS PATIENTS --out RECORDS.csv`, which converts the MIMIC-IV hosp tables `microbiologyevents` and `patients` (.csv or .csv.gz) into the records CSV, with `--organism-map`, `--drug-map`, `--site` and `--standard`. It estimates each test's real year from MIMIC's shifted dates (about plus or minus 1 year) and writes an import summary. label-audit ships no MIMIC data.
- Records may have an optional `test_year` column. A value that is not a year from 1900 to 2100 gives a C6 FORMAT flag with the reason "unreadable test_year". Files without the column give the same outputs as before.
- Add the edition timeline to `run`: when records have a readable `test_year`, write `edition_timeline.csv` and a "Breakpoint editions by period" section in `report.html`, with verdicts CURRENT, BEHIND, AHEAD, NARROWED, MIXED, NO_FIT and UNDECIDED per group, period, standard, organism and drug. Records that fit no edition (C2) are counted in `n_no_edition` and left out of the consistent and best editions; a unit where every record fits no edition is NO_FIT. New options `--edition-dates`, `--period-years` (default 3) and `--period-start` (default 2008). With `--edition-dates`, `run` exits with an error if an edition used by the timeline has no date, or if the dates go down in table order for a unit's standard, organism and drug.
- `run_record.json` has an `edition_timeline` entry with the period settings and the edition dates file's path and SHA-256, or null.

## 0.4.0 (2026-11-28)

- Add C7 MIC calibration: `run --mic-reference REFERENCE.csv` compares each bioproject, species and drug's wild-type MIC mode with a user-supplied reference mode and flags units shifted two or more dilutions (`C7_MODE_SHIFT`), with too narrow a test range (`C7_TRUNCATED_RANGE`), too few MICs (`C7_INSUFFICIENT`) or no reference row (`C7_NO_REFERENCE`). C7 uses MIC values only.
- Add `run --c7-min-n` (default 50), the fewest MICs in the wild-type window needed to judge a unit.
- With `--mic-reference`, write `c7_units.csv`, add a MIC calibration section to `report.html`, and record the reference file's SHA-256, source, accessed date, `min_n` and thresholds in `run_record.json`.
- `run_record.json` always has a `c7` entry and says when C7 was skipped. Without `--mic-reference`, `flags.csv`, `bioproject_summary.csv` and `report.html` are unchanged.

## 0.3.0 (2026-11-28, released together with 0.4.0)

- Add `run --sdd-mapping {as-i,strict}` and an `sdd_mapping` parameter on `label_audit.cli.run` and `Table`. The default, `as-i`, keeps the current behaviour of matching SDD as I. `strict` matches a submitted SDD only to a middle category marked SDD and a submitted I only to one marked I. NS handling is unchanged.
- Breakpoint tables may have an optional `middle_category` column (I or SDD). A blank cell or a missing column means I.
- `run_record.json` records `sdd_mapping`, and `report.html` shows it in the header. `flags.csv` and `bioproject_summary.csv` are unchanged under the default.

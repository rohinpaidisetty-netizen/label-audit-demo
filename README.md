# label-audit

[![label-audit](https://rohinpaidisetty-netizen.github.io/label-audit-demo/badge.svg)](https://rohinpaidisetty-netizen.github.io/label-audit-demo/#ci)

This is a public copy of label-audit v0.5.0, made for the Arbiter Hacks V1 hackathon. The tool is developed in a private repository that I started in November 2026. Everything added during the hackathon comes after the "Import label-audit v0.5.0" commit.

## Try it in your browser

**https://rohinpaidisetty-netizen.github.io/label-audit-demo/**

The page runs this Python package inside the browser with [Pyodide](https://pyodide.org), in a background thread. Files you check are never uploaded. It adds:

- a one-click made-up example (`web/example_records.csv`, written by `web/make_example.py`) where every check fires;
- a "why was this flagged?" panel that draws the MIC against every EUCAST edition's S/I/R cutoffs;
- a grid for each lab whose S and R look reversed;
- a breakpoint time machine: the same MICs read under each EUCAST edition from 1.0 (2009) to 16.1 (2026);
- `labels_checked.csv`, the input with the letter each MIC implies and its flags added;
- live fetching from NCBI: paste BioSample accessions and the browser downloads their antibiograms from NCBI E-utilities and checks them;
- a self-test that plants three kinds of error (a wrong letter, a letter from an older table, one lab's S and R reversed) in the file's clean results and reports how many the rules and the AI each catch, with 95% Wilson intervals, and how many clean results get flagged;
- an antibiogram view (`web/impact.py`): percent S per organism and drug with 95% Wilson intervals, as submitted, with each MIC re-read under the newest EUCAST edition, and with flagged results left out (one result per isolate and drug, 30+ isolates, following CLSI M39; a dataset antibiogram, not a clinical one);
- a breakpoint change simulator: move the S and R cutoffs, or start from any EUCAST edition, and see how many results change letter;
- harmonized training labels: every result relabeled from its MIC under one chosen EUCAST edition, with flags kept in a column;
- a genome cross-check (`web/genome.py`), when you add genotypes (NCBI Pathogen Detection's `AMR_genotypes` column, or a CSV of BioSample and genes): a short list of strong gene-to-drug links (KPC, NDM, VIM and IMP carbapenemases; CTX-M ESBLs; CMY and DHA AmpC; 16S rRNA methyltransferases; AAC(3)-II/IV; two or more QRDR mutations) flags results with a gene that usually makes the drug fail but an S letter, and settles rule flags by siding with the MIC or the letter. A missing gene is never used as evidence, and OXA-48-like genes are left out for meropenem. The made-up example ships with made-up genotypes (`web/example_genotypes.csv`);
- your own breakpoint table: upload a licensed table (for example CLSI) in label-audit's format and the rules check those results too; it is merged with the EUCAST table in the browser and never uploaded (`web/adjudication.py`, blank template on the page);
- which table each lab is using: for every lab and standard, the editions that best fit its letters, and whether the newest edition fits, the breakpoint-currency question state AR programs ask;
- an adjudication report: one printable page with the input's sha256, the tool version and commit, each breakpoint table and its sha256, every check's fixed thresholds, the results, the per-lab table fit, limits and a sign-off line, for a validation study's methods or a quality file;
- a learned check (`web/learned.py`): for each standard, organism and drug, two logistic regressions on log2 MIC give P(not S) and P(R), with no breakpoint table. Each lab is scored by a model trained on the other labs (cross-validation grouped by lab), labs are weighted equally, and flags come from confident learning (Northcutt, Jiang and Chuang, *Journal of Artificial Intelligence Research* 70, 2021). Because it needs no table, it also covers results tested under CLSI. Drugs with fewer than 3 labs in a file use `web/public_model.json`, trained by `web/train_public_model.py` on public NCBI BioSample antibiograms; it holds model coefficients only, no data rows.

The page's code is in `web/`. `web/bridge.py` connects the page to the package without changing any check, and `tests/test_web_bridge.py` tests it. The EUCAST table is `web/breakpoints_eucast.csv` (EUCAST Clinical Breakpoint Tables v1.0 to v16.1, *E. coli* and *K. pneumoniae*, each row citing its source sheet). To run the page locally:

```bash
python web/build_site.py && python -m http.server -d _site 8000
```

label-audit checks antimicrobial susceptibility labels in public bacterial genome datasets such as NCBI Pathogen Detection, and in hospital microbiology data such as the MIMIC-IV hosp module. For each isolate and drug it compares the reported S/I/R letter with the recorded MIC and the EUCAST breakpoint table, and flags labels that are likely wrong.

## Check every pull request

`action.yml` makes label-audit a GitHub Action. In a repository that holds antibiotic test results, save this as `.github/workflows/label-audit.yml`:

```yaml
name: label-audit
on: [pull_request]
permissions:
  contents: read
  pull-requests: write
jobs:
  check:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v7
      - uses: rohinpaidisetty-netizen/label-audit-demo@main
        with:
          files: data/*.csv
```

Each pull request then gets:

- a pass or a fail, so a branch protection rule can keep bad labels out.
- an annotation on the line of each problem in the pull request's changed files, with one annotation for a lab whose S and R look reversed instead of one per result.
- a summary on the job page, also posted as one pull request comment that updates on each push.

It runs checks C1 to C6, the same rules as the web page, on all the matched files together. Letters from an older EUCAST table (C3) are notes and don't fail the check. The learned check and the genome cross-check don't run. Nothing is uploaded: the comment goes to the repository's own pull request through GitHub's API.

Inputs: `files` (required, glob patterns for NCBI BioSample antibiogram tables or label-audit records files), `breakpoints` (an extra table in label-audit's format, added to the bundled EUCAST table), `blank-standard` (`skip`, the default, or `eucast`), `fail-on-problems` (default `true`), `comment` (default `true`, needs `pull-requests: write`) and `badge` (a path for a status badge SVG and a shields.io endpoint file). Outputs: `problems`, `results`, `checked` and `passed`. Pin `@main` to a commit for stable runs.

This repository runs the Action on `ci-demo/`, which holds the made-up example's clean labs. The badge at the top of this README is that check, rebuilt with the web page. To run the same check on your own computer:

```bash
python action/run.py --files "data/*.csv"
```

## Install

```bash
pip install -e ".[dev]"
```

## Test

```bash
pytest
```

## Import NCBI antibiograms

```bash
label-audit import-ncbi INPUT --out RECORDS.csv [--organism-map MAP.csv]
```

INPUT is a CSV or TSV of NCBI BioSample antibiogram rows, one row per BioSample and antibiotic, with the columns BioSample, BioProject, Organism, Antibiotic, Resistance Phenotype, Measurement Sign, Measurement, Measurement Units, Laboratory Typing Method and Testing Standard. Laboratory Typing Platform, Vendor and Laboratory Typing Method Version or Reagent may also be present and are not used. Headers match case-insensitively, with spaces and underscores treated alike.

- Only MIC rows are kept: units mg/L, in any case. Rows with no measurement (blank or an NCBI missing token), typing method disk diffusion, units mm or any other units are dropped, each counted under the first of those reasons that applies.
- `drug` is the antibiotic lower-cased. `letter`, `mic_sign` and `mic_value` are copied as written; `label-audit run` normalises the letter.
- `standard` is EUCAST or CLSI when Testing Standard is one of those, in any case; blank for NCBI's missing tokens (missing, not determined, not applicable, not collected, not provided, or empty); anything else is kept as written. `standard_version` is blank.
- `record_id` is `biosample|drug|n`, where n counts the rows for that biosample and drug.
- With `--organism-map` (a CSV with columns `organism,organism_group`), an organism that matches the map, ignoring case, is replaced by its group, so it can match the breakpoint table. Unmapped organisms are kept and counted.

The import also writes `RECORDS.import_summary.json` next to the output: package version, input SHA-256, organism map SHA-256, rows read, rows written, drops by reason, Testing Standard values seen, organisms seen, and with a map, unmapped organisms, each with counts over the rows written.

## Import MIMIC-IV microbiology

```bash
label-audit import-mimic MICROBIOLOGYEVENTS PATIENTS --out RECORDS.csv [--organism-map MAP.csv] [--drug-map DRUGS.csv] [--site NAME] [--standard {CLSI,EUCAST}]
```

MICROBIOLOGYEVENTS and PATIENTS are the MIMIC-IV hosp tables `microbiologyevents` and `patients`, as `.csv` or `.csv.gz`. label-audit ships no MIMIC data: you get MIMIC-IV from PhysioNet under its license and run the import on your own copy. The columns used are `subject_id, micro_specimen_id, chartdate, org_name, isolate_num, ab_name, dilution_comparison, dilution_value, interpretation` from microbiologyevents and `subject_id, anchor_year, anchor_year_group` from patients. Headers match as in import-ncbi.

- Only rows with an `ab_name` are records. Rows without one (organism and culture rows) are counted as `rows_without_ab_name`. The rest are dropped, each counted under the first of these that applies: no dilution_value, no interpretation, subject not in patients, unreadable comparison.
- `mic_sign` comes from `dilution_comparison` with spaces removed: `<=` and `=<` give `<=`, `>=` and `=>` give `>=`, and `=`, `<` and `>` are kept. Any other value is an unreadable comparison. `mic_value` is `dilution_value` as written.
- `letter` is `interpretation` as written. `label-audit run` normalises it, and values it cannot read (such as P) become C6 flags there.
- `organism` is `org_name`, replaced by its group from `--organism-map` as in import-ncbi.
- `drug` is `ab_name`, replaced by the `drug` from `--drug-map` (a CSV with columns `ab_name,drug`) when it matches ignoring case, otherwise `ab_name` lower-cased.
- `standard` is `--standard` (default CLSI) and `standard_version` is blank.
- `biosample` is `subject_id-micro_specimen_id-isolate_num`, `bioproject` is `--site` (default `MIMIC-IV`), and `record_id` is `biosample|drug|n` as in import-ncbi.
- `test_year` estimates the real year of the test, as described below. It is blank if chartdate, anchor_year or anchor_year_group cannot be read.

MIMIC shifts every patient's dates into the future, and only tells you that the patient's `anchor_year` falls somewhere in the real three-year span `anchor_year_group`. The importer estimates the real year as

```
test_year = midpoint(anchor_year_group) + (year(chartdate) - anchor_year)
```

where the midpoint of `2011 - 2013` is 2012. This is approximate, about plus or minus 1 year. Bear that in mind when reading the edition timeline near a period boundary.

The import also writes `RECORDS.import_summary.json`: package version, SHA-256 of both inputs and of each map, rows read, rows without ab_name, rows written, drops by reason, interpretation values seen, organisms seen, drugs seen (by `ab_name`), test_year min, max and number blank, and with the maps, unmapped organisms and unmapped drugs. Counts are over the rows written.

## Run

```bash
label-audit run RECORDS.csv --breakpoints BREAKPOINTS.csv --out DIR [--blank-standard {eucast,skip}] [--sdd-mapping {as-i,strict}] [--mic-reference REFERENCE.csv] [--c7-min-n N] [--edition-dates DATES.csv] [--period-years N] [--period-start YEAR]
```

RECORDS.csv has the columns `record_id, biosample, bioproject, organism, drug, letter`, then either `mic` or `mic_sign` and `mic_value`, and optionally `standard` (EUCAST, CLSI or empty), `standard_version` and `test_year`.

`test_year` is the year the test was done: a four-digit year from 1900 to 2100, or blank. Any other value gives the record a C6 FORMAT flag with the reason "unreadable test_year" and leaves it out of the edition timeline; the other checks treat the record as usual. A file without the column gives the same outputs as before. A record is matched to breakpoint rows by standard, drug and organism, where `organism` must equal the row's `organism_group`.

`--blank-standard` says what to do with a record whose standard is blank. `eucast`, the default, reads it with EUCAST. `skip` leaves it not checkable, with the status "no standard recorded".

`--sdd-mapping` says how susceptible-dose dependent (SDD) letters are matched. `as-i`, the default, treats a submitted SDD as I. `strict` keeps them apart: a submitted SDD matches only an MIC in a middle category that the breakpoint row marks SDD, and a submitted I matches only one marked I. In strict mode the implied letter in `flags.csv` reads SDD for rows marked SDD. NS matches the middle category or R in both modes. The C4 letter table in `report.html` always counts SDD under I. From Python, pass `sdd_mapping="strict"` to `label_audit.cli.run` or to `Table`.

The breakpoint CSV may have an optional `middle_category` column, set to I or SDD (any case). A blank cell, or no column at all, means I, so tables without the column work unchanged. The column only matters with `--sdd-mapping strict`.

DIR gets four files, plus `edition_timeline.csv` when records have a readable `test_year` (see below) and `c7_units.csv` with `--mic-reference`:

- `flags.csv`: one row per flag, with the check code, submitted letter, MIC, implied letter, standard and version used, a reason, and `standard_recorded`, the standard named on the record (blank if none).
- `bioproject_summary.csv`: one row per bioproject and drug, with n, n decidable, agreement, swapped agreement and the C4 result.
- `report.html`: the SDD mapping used, flag rows per check, split by the standard recorded on the record (EUCAST, CLSI, blank or other), record status counts, and a submitted-by-implied letter table for each C4-flagged bioproject.
- `run_record.json`: package version, git commit, SHA-256 of each input, breakpoint editions loaded, C4 thresholds, the `--blank-standard` and `--sdd-mapping` choices, the edition timeline settings and a UTC timestamp.

The git commit comes from `git rev-parse HEAD` when the package sits in a label-audit git checkout. A copy made with `git archive`, including GitHub source zips, carries its commit in `src/label_audit/_commit.txt` instead. Otherwise it is null.

The checks are C1 LETTER_MIC, C2 NO_EDITION, C3 OLD_EDITION (info only), C4 SWAP, C5 DUPLICATE and C6 FORMAT. Records with an unrecognised standard, a standard with no rows in the breakpoint table, no MIC, or the letter "not defined" are counted as not checkable. So are records with a blank standard under `--blank-standard skip`. They are never flagged, with one exception: C5 DUPLICATE needs no breakpoints, so it still compares records whose only problem is that their standard has no rows in the breakpoint table or that no standard is recorded. C5 needs a biosample and a drug.

## Breakpoint editions by period

When any record has a readable `test_year`, `run` reports which breakpoint edition each group's letters follow in each period. It writes `edition_timeline.csv` and adds a "Breakpoint editions by period" section to `report.html`. Without a readable `test_year` neither appears and the other outputs are unchanged.

- Periods are bins of `--period-years` years (default 3) starting at `--period-start` (default 2008): 2008-2010, 2011-2013 and so on. Earlier years fall into earlier bins on the same grid (2005-2007, 2002-2004).
- A unit is a bioproject (the group), period, effective standard, organism and drug. Only checkable records count, as for the other checks.
- For each record, the editions it fits are those in the breakpoint table for its standard, organism and drug whose possible categories admit the submitted letter, with the same logic and SDD mapping as C2. A record that fits no edition at all (it already gets a C2 flag) is counted in `n_no_edition` and left out of everything below, so it cannot hide which edition the other letters follow. Among the remaining records, a record is discriminating if it does not fit every edition. The consistent editions of a unit are those every remaining record fits. When there are none, `best_editions` lists the edition(s) that fit the most remaining records and `best_share` gives their share of the remaining records.
- Consecutive editions (in table order) with the same `s_le`, `r_gt`, `r_ge` and `middle_category` for that organism and drug form one regime, since the letters cannot tell them apart.

`--edition-dates DATES.csv` places the regimes in time. It has the columns `standard, version, effective_date` (YYYY-MM-DD), for example the publication date of each edition. Every edition used by a timeline unit (that is, every edition for the standard, organism and drug of some unit) must have a date, or `run` stops with an error naming the missing editions. Those dates must also never go down in table order (natural version order) for each unit's standard, organism and drug; equal dates are allowed. Otherwise `run` stops with an error naming the standard and the out-of-order versions. Both errors exit with code 2 before any output is written. A regime starts at its earliest edition's date and ends when the next regime starts.

Verdicts:

- `MIXED`: the letters that fit some edition need different editions; no edition fits them all.
- `NO_FIT`: every record in the unit fits no edition.
- `UNDECIDED`: no record is discriminating, or (with dates) the consistent editions include both a regime in force during the period and one that ended before the period started.
- With dates:
  - `CURRENT`: the consistent editions include a regime in force at some time during the period, and none that ended before it.
  - `BEHIND`: every consistent regime ended before the period started.
  - `AHEAD`: every consistent regime starts after the period ends.
- Without dates, `NARROWED`: the consistent editions are some but not all of the editions.

BEHIND means the letters follow a breakpoint regime that was replaced before the period began, judged by the dates in DATES.csv (usually publication dates). It does not by itself mean a lab was out of compliance, because labs adopt revisions after a delay.

`edition_timeline.csv` has the columns `group, period, standard, organism, drug, n_records, n_discriminating, n_no_edition, consistent_editions, best_editions, best_share, in_force, verdict, reason`. Edition lists are joined with `;`. `in_force` lists the regimes in force during the period, separated by ` | `, and is filled only with dates. `n_records` counts every record in the unit, including those in `n_no_edition`. `reason` is a plain sentence, followed by a note on how many letters fit no edition when there are any. The report section shows the number of units per verdict (CURRENT, BEHIND, AHEAD, NARROWED, MIXED, NO_FIT, UNDECIDED) and a table of every unit that is not UNDECIDED, with the number that fit no edition. `run_record.json` always has an `edition_timeline` entry with whether it ran, `period_years`, `period_start` and the dates file's path and SHA-256 (or null).

## MIC calibration (C7)

The other checks re-derive a letter from the MIC, so they assume the MIC is right. NCBI does not vet submitted MIC values, and a lab whose MICs sit a few dilutions off will produce letters that agree with its own wrong MICs. EUCAST advises that a laboratory's wild-type MIC mode should be within one two-fold dilution of the EUCAST reference mode. C7 checks that rule for each bioproject, species (the record's `organism`) and drug. It uses MIC values and their signs only. It never reads S/I/R letters, breakpoints or genome data, and it adds no rows to `flags.csv`.

C7 runs only with `--mic-reference REFERENCE.csv`. Without it C7 is skipped, `run_record.json` says so, and the other outputs are the same as before. label-audit ships no reference table: you build `REFERENCE.csv` yourself from the EUCAST MIC distributions, one row per species and drug:

```csv
species,drug,ref_mode_mg_l,ecoff_mg_l,source,accessed
Synthetic species A,testdrug_a,0.25,1,invented example values,2026-01-01
```

- `species` must equal the records' `organism` (ignoring case), and `drug` the records' drug, as with the breakpoint table.
- `ref_mode_mg_l` is the reference wild-type MIC mode and `ecoff_mg_l` the ECOFF, both in mg/L and on the doubling-dilution scale (0.06, 0.125, 0.25 and so on are accepted).
- `source` and `accessed` say where and when you took the values. They are copied into `run_record.json`.

Keep this citation line with your reference file, filling in the date you read the values:

> The data/graph presented is from the EUCAST MIC and Zone diameter distribution website (https://mic.eucast.org), last accessed Day Month Year

How a unit is judged:

- Each MIC is put on the doubling-dilution grid: the nearest 2^k, if the value is within 5 percent of it. Values off the grid (1.5, 3, 0.19 and so on) are counted as `n_offgrid` and left out of the mode. `<` and `<=` values are left-censored, `>` and `>=` right-censored; censored values are also left out of the mode.
- The wild-type window is the uncensored on-grid MICs from ref_mode / 8 to 4 x ECOFF; their number is `n_window`.
- `unit_mode` is the lowest local maximum in the window (its count is at least the count one dilution below and one above) that holds at least 20 percent of `n_window`, ties going to the lower value. If no value qualifies it is the most frequent value in the window. Taking the lowest peak keeps a large resistant population from being read as the wild-type mode.
- `shift_log2` is round(log2(unit_mode / ref_mode)). `global_mode_shift_log2` is the same for the most frequent value in the window, for comparison.
- `share_left_censored_above_mode` is the share of the unit's MICs reported as <c or <=c with c above the reference mode: a test range that cannot show the wild-type mode.

Flags, checked in this order:

- `C7_NO_REFERENCE`: no reference row for the species and drug.
- `C7_TRUNCATED_RANGE`: `share_left_censored_above_mode` is 0.50 or more.
- `C7_INSUFFICIENT`: `n_window` is below `--c7-min-n` (default 50).
- `C7_MODE_SHIFT`: `shift_log2` is 2 or more dilutions away from the reference; the reason says whether the mode is shifted up or down.
- `C7_OK`: otherwise.

With `--mic-reference`, DIR also gets `c7_units.csv`, one row per unit with the columns `group, species, drug, n_mic, n_window, n_offgrid, unit_mode, ref_mode, ecoff, shift_log2, global_mode_shift_log2, share_left_censored_above_mode, flag, reason`, where `group` is the bioproject and `n_mic` counts the unit's records with a readable MIC. The reason is plain text, for example `wild-type mode 0.25 mg/L vs reference 0.03 mg/L (+3 dilutions), n = 84`. `report.html` gets a MIC calibration section with the number of units per flag, and `run_record.json` gets the reference file's path and SHA-256, its source and accessed values, `min_n` and the C7 thresholds.

## License

The code is licensed under the Apache License 2.0. See [LICENSE](LICENSE). The EUCAST breakpoint table in `web/breakpoints_eucast.csv` comes from EUCAST ([eucast.org](https://www.eucast.org/clinical_breakpoints)) and is not covered by this license.

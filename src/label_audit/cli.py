import argparse
import sys
from pathlib import Path

from label_audit import __version__, timeline
from label_audit.breakpoints import BreakpointFileError, load_breakpoints
from label_audit.checks import calibration, run_all
from label_audit.checks.common import BLANK_STANDARD_CHOICES, SDD_MAPPING_CHOICES, Table
from label_audit.mimic import DEFAULT_SITE, MIMICImportError, import_mimic
from label_audit.ncbi import NCBIImportError, import_ncbi, summary_path
from label_audit.records import RecordFileError, load_records
from label_audit.report import write_outputs


def _positive_int(text: str) -> int:
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not a whole number") from None
    if value < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return value


def _year(text: str) -> int:
    try:
        return int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r} is not a year") from None


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="label-audit")
    parser.add_argument(
        "--version", action="version", version=f"label-audit {__version__}"
    )
    sub = parser.add_subparsers(dest="command")
    run = sub.add_parser("run", help="check records against a breakpoint table")
    run.add_argument("records", type=Path, help="records CSV")
    run.add_argument("--breakpoints", type=Path, required=True, help="breakpoint CSV")
    run.add_argument("--out", type=Path, required=True, help="output directory")
    run.add_argument(
        "--blank-standard",
        choices=BLANK_STANDARD_CHOICES,
        default="eucast",
        help="records with no standard: read with EUCAST (default) or skip them",
    )
    run.add_argument(
        "--sdd-mapping",
        choices=SDD_MAPPING_CHOICES,
        default="as-i",
        help="SDD letters: match as I (default), or strict, where SDD and I "
        "match only the middle category the breakpoint row names",
    )
    run.add_argument(
        "--mic-reference",
        type=Path,
        help="CSV of reference wild-type MIC modes and ECOFFs; runs C7 MIC "
        "calibration (skipped without it)",
    )
    run.add_argument(
        "--c7-min-n",
        type=_positive_int,
        default=calibration.DEFAULT_MIN_N,
        help=f"C7: fewest MICs in the wild-type window to judge a unit "
        f"(default {calibration.DEFAULT_MIN_N})",
    )
    run.add_argument(
        "--edition-dates",
        type=Path,
        help="CSV with columns standard,version,effective_date (YYYY-MM-DD) "
        "for the edition timeline",
    )
    run.add_argument(
        "--period-years",
        type=_positive_int,
        default=timeline.DEFAULT_PERIOD_YEARS,
        help=f"edition timeline: years per period "
        f"(default {timeline.DEFAULT_PERIOD_YEARS})",
    )
    run.add_argument(
        "--period-start",
        type=_year,
        default=timeline.DEFAULT_PERIOD_START,
        help=f"edition timeline: first year of a period "
        f"(default {timeline.DEFAULT_PERIOD_START})",
    )
    imp = sub.add_parser(
        "import-ncbi", help="convert NCBI BioSample antibiogram rows to records CSV"
    )
    imp.add_argument("input", type=Path, help="NCBI antibiogram CSV or TSV")
    imp.add_argument("--out", type=Path, required=True, help="records CSV to write")
    imp.add_argument(
        "--organism-map",
        type=Path,
        help="CSV with columns organism,organism_group",
    )
    mim = sub.add_parser(
        "import-mimic",
        help="convert MIMIC-IV hosp microbiologyevents rows to records CSV",
    )
    mim.add_argument("events", type=Path, help="microbiologyevents .csv or .csv.gz")
    mim.add_argument("patients", type=Path, help="patients .csv or .csv.gz")
    mim.add_argument("--out", type=Path, required=True, help="records CSV to write")
    mim.add_argument(
        "--organism-map", type=Path, help="CSV with columns organism,organism_group"
    )
    mim.add_argument("--drug-map", type=Path, help="CSV with columns ab_name,drug")
    mim.add_argument(
        "--site",
        default=DEFAULT_SITE,
        help=f"written as the bioproject of every record (default {DEFAULT_SITE})",
    )
    mim.add_argument(
        "--standard",
        choices=("CLSI", "EUCAST"),
        default="CLSI",
        help="standard written on every record (default CLSI)",
    )
    return parser


def run_import_mimic(events: Path, patients: Path, out: Path,
                     organism_map: Path | None, drug_map: Path | None,
                     site: str, standard: str) -> int:
    try:
        summary = import_mimic(
            events, patients, out, organism_map, drug_map, site, standard
        )
    except MIMICImportError as exc:
        print(f"label-audit: {exc}", file=sys.stderr)
        return 2
    dropped = sum(summary["dropped"].values())
    line = (
        f"{summary['rows_read']} rows read, {summary['rows_without_ab_name']} "
        f"without ab_name, {summary['rows_written']} records written, "
        f"{dropped} rows dropped"
    )
    if "organisms_unmapped" in summary:
        line += f", {len(summary['organisms_unmapped'])} organisms not in the map"
    if "drugs_unmapped" in summary:
        line += f", {len(summary['drugs_unmapped'])} drugs not in the map"
    print(f"{line}, outputs {out} and {summary_path(out)}")
    return 0


def run_import(input_path: Path, out: Path, organism_map: Path | None) -> int:
    try:
        summary = import_ncbi(input_path, out, organism_map)
    except NCBIImportError as exc:
        print(f"label-audit: {exc}", file=sys.stderr)
        return 2
    dropped = sum(summary["dropped"].values())
    line = (
        f"{summary['rows_read']} rows read, {summary['rows_written']} records "
        f"written, {dropped} rows dropped"
    )
    if "organisms_unmapped" in summary:
        line += f", {len(summary['organisms_unmapped'])} organisms not in the map"
    print(f"{line}, outputs {out} and {summary_path(out)}")
    return 0


def run(records_path: Path, breakpoints_path: Path, out: Path,
        blank_standard: str = "eucast", sdd_mapping: str = "as-i",
        mic_reference: Path | None = None,
        c7_min_n: int = calibration.DEFAULT_MIN_N,
        edition_dates: Path | None = None,
        period_years: int = timeline.DEFAULT_PERIOD_YEARS,
        period_start: int = timeline.DEFAULT_PERIOD_START) -> int:
    try:
        table = Table(load_breakpoints(breakpoints_path), blank_standard, sdd_mapping)
        records = load_records(records_path)
        reference = (
            None if mic_reference is None
            else calibration.load_mic_reference(mic_reference)
        )
        dates = (
            None if edition_dates is None
            else timeline.load_edition_dates(edition_dates)
        )
        units = timeline.build(records, table, period_start, period_years, dates)
    except (BreakpointFileError, RecordFileError,
            calibration.MICReferenceError, timeline.EditionDatesError) as exc:
        print(f"label-audit: {exc}", file=sys.stderr)
        return 2
    result = run_all(records, table)
    result.timeline = units
    timeline_settings = {
        "edition_dates": edition_dates,
        "period_years": period_years,
        "period_start": period_start,
    }
    c7 = None
    if reference is not None:
        result.c7 = calibration.summarise(records, reference, c7_min_n)
        c7 = {"path": mic_reference, "reference": reference, "min_n": c7_min_n}
    write_outputs(out, result, records_path, breakpoints_path, table, c7,
                  timeline_settings)
    line = (
        f"{result.n_records} records, {len(result.flags)} flag rows, "
        f"{result.n_records_flagged} records with at least one flag"
    )
    if result.c7 is not None:
        line += f", {len(result.c7)} C7 units"
    if result.timeline is not None:
        line += f", {len(result.timeline)} timeline units"
    print(f"{line}, outputs in {out}")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "run":
        return run(
            args.records, args.breakpoints, args.out, args.blank_standard,
            args.sdd_mapping, args.mic_reference, args.c7_min_n,
            args.edition_dates, args.period_years, args.period_start,
        )
    if args.command == "import-ncbi":
        return run_import(args.input, args.out, args.organism_map)
    if args.command == "import-mimic":
        return run_import_mimic(
            args.events, args.patients, args.out, args.organism_map,
            args.drug_map, args.site, args.standard,
        )
    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Write web/example_records.csv, the made-up example for the web page.

Every lab, isolate and result in it is invented. The drugs and the EUCAST
breakpoints are real, so each problem below is one label-audit is built to
catch:

- Demo Lab North: 24 Klebsiella pneumoniae ceftazidime results whose S and R
  letters are reversed (C4 swap, plus C1 and C2 on each record).
- Demo Lab East: E. coli ciprofloxacin and gentamicin letters that fit an old
  EUCAST edition but not the current one (C3).
- Demo Lab South: a meropenem MIC of 16 called S (C1, C2), one isolate tested
  twice with different letters (C5), and a misspelled letter (C6).
- Demo Lab West, Central, Coast, Hill and Lake: clean labs, every letter right.
  They give the learned check enough labs to learn each drug from.

It also writes web/example_genotypes.csv: made-up AMRFinderPlus gene symbols
per isolate, in NCBI Pathogen Detection's column names. Genes follow the true
MIC, not the submitted letter, so the genome sides with the MIC for Demo Lab
North. One extra isolate, DEMO-S-009, has a KPC gene, a low meropenem MIC and
an R letter: the case where the genome sides with the letter.

Letters for the correct records come from label-audit itself, read against
the newest EUCAST edition in web/breakpoints_eucast.csv.

Run from the repository root:  python web/make_example.py
"""

import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from label_audit.breakpoints import interpret, load_breakpoints  # noqa: E402
from label_audit.mic import parse_mic  # noqa: E402

KPN = "Klebsiella pneumoniae"
ECO = "Escherichia coli"
NEWEST = "16.1"
COLUMNS = ("record_id", "biosample", "bioproject", "organism", "drug",
           "letter", "mic", "standard", "standard_version")
WORDS = {"S": "susceptible", "I": "intermediate", "R": "resistant"}


def main() -> None:
    rows = load_breakpoints(ROOT / "web" / "breakpoints_eucast.csv")
    newest = {(r.organism_group, r.drug): r for r in rows if r.version == NEWEST}

    def correct(organism: str, drug: str, mic: str) -> str:
        category = interpret(parse_mic(mic), newest[(organism, drug)]).category
        if category is None:
            raise ValueError(f"{organism} {drug} {mic} has no single letter")
        return WORDS[category]

    out = []
    counts: dict[tuple, int] = {}

    def add(lab, biosample, organism, drug, mic, letter=None, version=NEWEST):
        key = (biosample, drug)
        counts[key] = counts.get(key, 0) + 1
        out.append({
            "record_id": f"{biosample}|{drug}|{counts[key]}",
            "biosample": biosample,
            "bioproject": lab,
            "organism": organism,
            "drug": drug,
            "letter": letter if letter is not None else correct(organism, drug, mic),
            "mic": mic,
            "standard": "EUCAST",
            "standard_version": version,
        })

    # Demo Lab North: S and R reversed for ceftazidime; meropenem is fine.
    # 16 susceptible and 8 resistant MICs: like most labs, more S than R.
    north_mics = ["0.25", "0.5", "1", "<=0.25", "0.5", "1", "0.25", "0.5",
                  "1", "<=0.25", "0.5", "1", "0.25", "0.5", "<=0.25", "1",
                  "16", "32", ">32", "16", "32", "64", "16", ">32"]
    for i, mic in enumerate(north_mics, start=1):
        biosample = f"DEMO-N-{i:03d}"
        right = correct(KPN, "ceftazidime", mic)
        swapped = {"susceptible": "resistant", "resistant": "susceptible"}[right]
        add("Demo Lab North", biosample, KPN, "ceftazidime", mic, swapped)
        # Only isolates with a high ceftazidime MIC get a high meropenem MIC,
        # so a carbapenemase gene never sits beside a low ceftazidime MIC.
        mero = ["<=0.125", "0.25", "0.5"][i % 3] if i <= 16 else ["0.25", "16"][i % 2]
        add("Demo Lab North", biosample, KPN, "meropenem", mero)

    # Demo Lab East: letters from before EUCAST tightened these breakpoints.
    east = [("ciprofloxacin", "0.5", "susceptible"),
            ("ciprofloxacin", "0.5", "susceptible"),
            ("ciprofloxacin", "0.5", "susceptible"),
            ("ciprofloxacin", "0.125", None),
            ("ciprofloxacin", ">4", None),
            ("gentamicin", "4", "intermediate"),
            ("gentamicin", "4", "intermediate"),
            ("gentamicin", "1", None),
            ("gentamicin", "<=0.5", None),
            ("ciprofloxacin", "0.06", None)]
    for i, (drug, mic, letter) in enumerate(east, start=1):
        add("Demo Lab East", f"DEMO-E-{i:03d}", ECO, drug, mic, letter, version="")

    # Demo Lab South: one impossible letter, one conflicting duplicate,
    # one misspelled letter, the rest correct.
    add("Demo Lab South", "DEMO-S-001", KPN, "meropenem", "16", "susceptible")
    add("Demo Lab South", "DEMO-S-002", KPN, "meropenem", "0.25", "susceptible")
    add("Demo Lab South", "DEMO-S-002", KPN, "meropenem", "0.25", "resistant")
    add("Demo Lab South", "DEMO-S-003", KPN, "ciprofloxacin", "0.125", "suseptible")
    add("Demo Lab South", "DEMO-S-009", KPN, "meropenem", "0.5", "resistant")
    for i, (drug, mic) in enumerate([("meropenem", "0.5"), ("meropenem", ">16"),
                                     ("ciprofloxacin", "2"), ("amikacin", "4"),
                                     ("amikacin", "32")], start=4):
        add("Demo Lab South", f"DEMO-S-{i:03d}", KPN, drug, mic)

    # Demo Lab West: every letter right.
    west = [(KPN, "meropenem", "<=0.125"), (KPN, "meropenem", "8"),
            (KPN, "ceftazidime", "0.5"), (KPN, "ceftazidime", ">32"),
            (KPN, "ciprofloxacin", "0.06"), (KPN, "ciprofloxacin", ">4"),
            (KPN, "gentamicin", "1"), (KPN, "gentamicin", "16"),
            (ECO, "meropenem", "<=0.125"), (ECO, "ceftazidime", "0.25"),
            (ECO, "ceftazidime", "16"), (ECO, "ciprofloxacin", "0.015"),
            (ECO, "ciprofloxacin", "1"), (ECO, "gentamicin", "0.5"),
            (ECO, "amikacin", "2"), (ECO, "amikacin", "64")]
    for i, (organism, drug, mic) in enumerate(west, start=1):
        add("Demo Lab West", f"DEMO-W-{i:03d}", organism, drug, mic)

    # Four more clean labs, so the learned check has other labs to learn from.
    kpn = {
        # Same position, same isolate: a resistant meropenem MIC (positions 4
        # and 8) always comes with a resistant ceftazidime MIC.
        "ceftazidime": ["0.25", "0.5", "0.25", "1", "32", "16", "32", ">32", ">32", "2"],
        "meropenem": ["<=0.125", "0.25", "0.5", "<=0.125", "16", "0.25", "4", "0.5", ">16", "<=0.125"],
        "ciprofloxacin": ["0.06", "0.125", "<=0.06", "0.03", "2", ">4", "0.06", "0.5", "0.25", "4"],
        "gentamicin": ["0.5", "1", "<=0.5", "2", "8", "16", "0.5", "1", ">16", "0.5"],
    }
    eco = {
        "ciprofloxacin": ["0.015", "0.03", "0.06", "1", ">4", "0.015", "0.03", "0.25"],
        "gentamicin": ["0.5", "1", "2", "16", "0.5", "1", ">16", "0.5"],
        "ceftazidime": ["0.25", "0.5", "16", "0.25", ">32", "0.5", "1", "0.25"],
    }
    for j, lab in enumerate(["Central", "Coast", "Hill", "Lake"]):
        code = lab[0] + lab[-1].upper()
        for i in range(10):
            for drug, mics in kpn.items():
                add(f"Demo Lab {lab}", f"DEMO-{code}-K{i + 1:02d}", KPN, drug,
                    mics[(i + 3 * j) % len(mics)])
        for i in range(8):
            for drug, mics in eco.items():
                add(f"Demo Lab {lab}", f"DEMO-{code}-E{i + 1:02d}", ECO, drug,
                    mics[(i + 2 * j) % len(mics)])

    path = ROOT / "web" / "example_records.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    print(f"{len(out)} made-up records written to {path}")

    # Made-up genotypes that follow each isolate's true MIC.
    genes: dict[str, set] = {}
    for rec in out:
        organism, drug = rec["organism"], rec["drug"]
        g = genes.setdefault(rec["biosample"], {"fosA", "oqxA", "oqxB", "blaSHV-11"}
                             if organism == KPN else {"blaEC", "acrF", "mdtM"})
        letter = interpret(parse_mic(rec["mic"]), newest[(organism, drug)]).category
        if drug == "meropenem" and letter == "R":
            g.add("blaKPC-2")
        if drug == "ceftazidime" and letter in ("I", "R"):
            g.add("blaCTX-M-15")
        if drug == "ciprofloxacin" and letter == "R":
            g.update({"gyrA_S83L=POINT", "parC_S80I=POINT"})
        if drug == "ciprofloxacin" and letter == "I":
            g.add("gyrA_S83L=POINT")
        if drug == "gentamicin" and letter == "R":
            g.add("aac(3)-IIa")
    genes["DEMO-S-009"].add("blaKPC-2")   # a KPC isolate with a low meropenem MIC
    gpath = ROOT / "web" / "example_genotypes.csv"
    with gpath.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["biosample_acc", "AMR_genotypes"])
        for acc in sorted(genes):
            writer.writerow([acc, ",".join(sorted(genes[acc]))])
    print(f"{len(genes)} made-up genotypes written to {gpath}")


if __name__ == "__main__":
    main()

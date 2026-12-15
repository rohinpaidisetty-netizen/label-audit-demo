"""Genome cross-check: resistance genes against the submitted letter.

When a letter and its MIC disagree, the rules can't say which one is wrong.
A well-known resistance gene can break the tie. This module reads AMRFinderPlus
gene symbols per BioSample (as in NCBI Pathogen Detection's AMR_genotypes
column) and applies a short list of strong gene-to-drug links.

It only ever says "a gene that usually makes this drug fail is present".
The absence of a gene says nothing, because resistance has other causes
(porin loss, efflux, unknown genes). Links that often test susceptible, such
as OXA-48-like carbapenemases for meropenem, are left out on purpose.
"""

import csv
import io
import re
from collections import Counter, defaultdict
from pathlib import Path

CODE = "G1_GENE_CONFLICT"

CARBAPENEMS = ("meropenem", "imipenem", "ertapenem")
CEPHALOSPORINS_3G = ("cefotaxime", "ceftriaxone", "ceftazidime")
AMINOGLYCOSIDES = ("gentamicin", "tobramycin", "amikacin")
FLUOROQUINOLONES = ("ciprofloxacin", "levofloxacin")

# (what the gene is, its AMRFinderPlus symbols as a pattern, drugs it usually
# defeats, the symbols as shown on the page)
RULES = [
    ("KPC carbapenemase", r"blaKPC(-\d+)?", CARBAPENEMS + CEPHALOSPORINS_3G, "blaKPC"),
    ("NDM carbapenemase", r"blaNDM(-\d+)?", CARBAPENEMS + CEPHALOSPORINS_3G, "blaNDM"),
    ("VIM carbapenemase", r"blaVIM(-\d+)?", CARBAPENEMS + CEPHALOSPORINS_3G, "blaVIM"),
    ("IMP carbapenemase", r"blaIMP(-\d+)?", CARBAPENEMS + CEPHALOSPORINS_3G, "blaIMP"),
    ("CTX-M-15 ESBL", r"blaCTX-M-15", ("ceftazidime",), "blaCTX-M-15"),
    ("CTX-M ESBL", r"blaCTX-M(-\d+)?", ("cefotaxime", "ceftriaxone"), "blaCTX-M"),
    ("CMY AmpC", r"blaCMY(-\d+)?", CEPHALOSPORINS_3G, "blaCMY"),
    ("DHA AmpC", r"blaDHA(-\d+)?", CEPHALOSPORINS_3G, "blaDHA"),
    ("16S rRNA methyltransferase", r"armA|rmt[A-H]\d*", AMINOGLYCOSIDES, "armA, rmtA to rmtH"),
    ("AAC(3)-II or AAC(3)-IV", r"aac\(3\)-(II|IV)[a-e]?", ("gentamicin", "tobramycin"),
     "aac(3)-II, aac(3)-IV"),
]
_COMPILED = [(label, re.compile(rf"^(?:{pattern})$"), drugs) for label, pattern, drugs, _ in RULES]
QRDR = ("gyrA_", "parC_", "parE_")   # two or more point mutations: fluoroquinolone resistance
GENE_COLUMNS = ("AMR_genotypes", "AMR genotypes", "amr_genotypes", "genes")
SAMPLE_COLUMNS = ("biosample_acc", "BioSample", "biosample", "#BioSample")


def tokens(text: str) -> set[str]:
    """Gene symbols that count as present.

    A symbol with no status is a complete gene, and "=POINT" is a point
    mutation. Partial, split or broken genes ("=PARTIAL_END_OF_CONTIG",
    "=MISTRANSLATION" and so on) are left out.
    """
    out = set()
    for raw in re.split(r"[,;]", text.strip().strip('"')):
        raw = raw.strip()
        if not raw:
            continue
        symbol, _, status = raw.partition("=")
        if status in ("", "POINT"):
            out.add(symbol.strip() + ("=POINT" if status else ""))
    return out


def load(path: str | Path) -> dict[str, set[str]]:
    """BioSample accession to gene symbols, from a CSV or TSV with a header."""
    text = Path(path).read_text(encoding="utf-8-sig", errors="replace")
    first = text.splitlines()[0] if text else ""
    delim = "\t" if first.count("\t") > first.count(",") else ","
    reader = csv.DictReader(io.StringIO(text), delimiter=delim)
    names = reader.fieldnames or []
    sample = next((c for c in SAMPLE_COLUMNS if c in names), None)
    genes = next((c for c in GENE_COLUMNS if c in names), None)
    if not sample or not genes:
        raise ValueError(
            "the genotype file needs a BioSample column (biosample_acc or BioSample) "
            "and a genes column (AMR_genotypes or AMR genotypes)")
    out: dict[str, set[str]] = {}
    for row in reader:
        acc = (row.get(sample) or "").strip()
        if acc:
            out.setdefault(acc, set()).update(tokens(row.get(genes) or ""))
    return out


def predicting(genes: set[str], drug: str) -> list[str]:
    """The genes in this set that usually make this drug fail."""
    drug = drug.casefold()
    hits = []
    for label, pattern, drugs in _COMPILED:
        if drug in drugs:
            hits += [g for g in genes if not g.endswith("=POINT") and pattern.match(g)]
    if drug in FLUOROQUINOLONES:
        qrdr = sorted(g for g in genes if g.endswith("=POINT") and g.startswith(QRDR))
        if len(qrdr) >= 2:
            hits += [g.removesuffix("=POINT") for g in qrdr]
    return sorted(set(hits))


def audit(records, genotypes: dict[str, set[str]], implied: dict[str, str]) -> dict:
    """Per-record genome view, G1 conflicts and how rule flags are settled.

    implied maps record_id to the letter its MIC gives under the rules (only
    for records the rules can read).
    """
    per = {}
    lab_conflicts = defaultdict(Counter)
    settle = Counter()
    for rec in records:
        genes = genotypes.get(rec.biosample)
        if genes is None:
            continue
        hits = predicting(genes, rec.drug)
        view = {"genes": hits, "conflict": bool(hits) and rec.letter == "S",
                "verdict": None}
        mic_letter = implied.get(rec.record_id)
        if hits and mic_letter and rec.letter in ("S", "I", "R", "NS") and mic_letter != rec.letter:
            mic_ns = mic_letter in ("I", "R")
            letter_ns = rec.letter in ("I", "R", "NS")
            if mic_ns and not letter_ns:
                view["verdict"] = "supports_mic"
            elif letter_ns and not mic_ns:
                view["verdict"] = "supports_letter"
            if view["verdict"]:
                settle[view["verdict"]] += 1
        per[rec.record_id] = view
        if hits:
            lab_conflicts[rec.bioproject]["predicted"] += 1
            lab_conflicts[rec.bioproject]["conflicts"] += view["conflict"]
    labs = [{"bioproject": lab, "predicted": c["predicted"], "conflicts": c["conflicts"]}
            for lab, c in lab_conflicts.items()]
    labs.sort(key=lambda d: (-d["conflicts"], -d["predicted"], d["bioproject"]))
    return {
        "per": per,
        "summary": {
            "n_with_genotype": len(per),
            "n_samples": len({r.biosample for r in records if r.biosample in genotypes}),
            "n_predicted": sum(1 for v in per.values() if v["genes"]),
            "n_conflicts": sum(1 for v in per.values() if v["conflict"]),
            "supports_mic": settle["supports_mic"],
            "supports_letter": settle["supports_letter"],
            "labs": labs[:20],
            "rules": [{"gene": label, "symbol": shown, "drugs": list(drugs)}
                      for label, _, drugs, shown in RULES]
                     + [{"gene": "two or more QRDR point mutations", "symbol": "gyrA, parC, parE",
                         "drugs": list(FLUOROQUINOLONES)}],
        },
    }

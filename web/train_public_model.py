"""Train the public model the page falls back on, and write web/public_model.json.

Input: a label-audit records CSV built from public NCBI BioSample antibiograms
(E. coli and K. pneumoniae). The JSON holds, for each testing standard,
organism and drug with results from at least 5 labs, the two logistic
regressions on log2 MIC and the confident-learning thresholds. It holds no
data rows and no breakpoint table.

Run from the repository root:
    python web/train_public_model.py RECORDS.csv
"""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "web"))

import learned  # noqa: E402
from label_audit.records import load_records  # noqa: E402


def main(path: str) -> None:
    records = load_records(path)
    model = learned.train_public(records)
    model["source"] = {
        "description": "label-audit records from public NCBI BioSample antibiograms, "
                       "Escherichia coli and Klebsiella pneumoniae",
        "input_sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        "records": len(records),
        "labs": len({r.bioproject for r in records}),
        "method": "per standard, organism and drug: lab-balanced logistic regressions "
                  "on log2 MIC for P(not S) and P(R), ridge on the slope; groups need "
                  f"{learned.MIN_RESULTS}+ results from 5+ labs",
    }
    out = ROOT / "web" / "public_model.json"
    out.write_text(json.dumps(model, indent=1) + "\n", encoding="utf-8")
    print(f"{len(model['models'])} models from {len(records)} records written to {out}")


if __name__ == "__main__":
    main(sys.argv[1])

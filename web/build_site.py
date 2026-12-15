"""Build the static web page into a folder (default _site).

Copies the page files, the EUCAST table and the made-up example, and zips
the label_audit package together with bridge.py so the browser can load
them into Pyodide. GitHub Pages serves the result; to try it locally:

    python web/build_site.py && python -m http.server -d _site 8000
"""

import json
import os
import shutil
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WEB = ROOT / "web"
PAGE_FILES = ("index.html", "style.css", "app.js", "worker.js",
              "breakpoints_eucast.csv", "example_records.csv", "example_genotypes.csv",
              "public_model.json")

sys.path.insert(0, str(ROOT / "src"))
from label_audit import __version__  # noqa: E402


def build(out: Path) -> None:
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for name in PAGE_FILES:
        shutil.copy2(WEB / name, out / name)
    with zipfile.ZipFile(out / "label_audit.zip", "w", zipfile.ZIP_DEFLATED) as zf:
        for path in sorted((ROOT / "src" / "label_audit").rglob("*.py")):
            zf.write(path, path.relative_to(ROOT / "src"))
        # GitHub Actions sets GITHUB_SHA; the run record then names the commit.
        commit = os.environ.get("GITHUB_SHA", "")
        if commit:
            zf.writestr("label_audit/_commit.txt", commit + "\n")
        else:
            zf.write(ROOT / "src" / "label_audit" / "_commit.txt", "label_audit/_commit.txt")
        zf.write(WEB / "bridge.py", "bridge.py")
        zf.write(WEB / "learned.py", "learned.py")
        zf.write(WEB / "impact.py", "impact.py")
        zf.write(WEB / "genome.py", "genome.py")
        zf.write(WEB / "adjudication.py", "adjudication.py")
    (out / "version.json").write_text(json.dumps({"version": __version__}) + "\n")
    print(f"built {out} (label-audit {__version__})")


if __name__ == "__main__":
    build(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "_site")

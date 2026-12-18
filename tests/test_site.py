"""The page's hero plate is read by the same check that runs on pull requests."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "web"))

import build_site  # noqa: E402


def test_plate_rows_follow_the_rules():
    rows = {r["name"]: r for r in build_site.plate_rows()}
    assert {n: r["reads"] for n, r in rows.items()} == {"A": "S", "B": "R", "C": "I", "D": "S"}
    assert {n for n, r in rows.items() if r["flagged"]} == {"B", "D"}
    for r in rows.values():
        assert r["flagged"] == (r["letter"] != r["reads"])


def test_plate_html_shows_growth_up_to_each_mic():
    page = build_site.plate()
    assert page.count('class="pl-row') == 4
    assert page.count('class="pl-row bad"') == 2
    assert page.count('class="well ') == 32
    assert page.count('class="well g"') == 2 + 7 + 5 + 1
    assert page.count(" mic\"") == 4
    assert page.count("<li>Row ") == 4
    assert "Rows B and D have letters their MICs" in page


def test_build_fills_both_placeholders(tmp_path):
    out = tmp_path / "site"
    build_site.build(out)
    text = (out / "index.html").read_text(encoding="utf-8")
    assert "<!-- PLATE -->" not in text and "<!-- CI_PREVIEW -->" not in text
    assert 'class="plate"' in text and 'class="pr-top"' in text

"""The GitHub Action's script, run here on the made-up example and small files."""

import csv
import json
import sys
import urllib.error
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "action"))

import run  # noqa: E402

EXAMPLE = ROOT / "web" / "example_records.csv"
NCBI_COLUMNS = ["BioSample", "BioProject", "Organism", "Antibiotic", "Resistance Phenotype",
                "Measurement Sign", "Measurement", "Measurement Units",
                "Laboratory Typing Method", "Testing Standard"]


def _split_example(tmp_path):
    rows = list(csv.DictReader(EXAMPLE.open(newline="", encoding="utf-8")))
    clean = [r for r in rows if r["bioproject"] in
             ("Demo Lab West", "Demo Lab Central", "Demo Lab Coast", "Demo Lab Hill", "Demo Lab Lake")]
    bad = [r for r in rows if r["bioproject"] in ("Demo Lab North", "Demo Lab South")]
    for name, part in (("results.csv", clean), ("batch.csv", bad)):
        with (tmp_path / name).open("w", newline="", encoding="utf-8") as handle:
            w = csv.DictWriter(handle, rows[0].keys())
            w.writeheader()
            w.writerows(part)
    return clean, bad


def _main(tmp_path, *args, env=None):
    summary = tmp_path / "summary.md"
    code = run.main(["--root", str(tmp_path), "--summary", str(summary), *args],
                    env=env or {})
    return code, summary.read_text(encoding="utf-8")


def test_clean_results_pass(tmp_path, capsys):
    _split_example(tmp_path)
    code, md = _main(tmp_path, "--files", "results.csv", "--badge", str(tmp_path / "b.svg"))
    assert code == 0
    assert "passed, 272 results checked in 1 file" in md
    assert "::error" not in capsys.readouterr().out
    assert ">passing<" in (tmp_path / "b.svg").read_text()
    assert json.loads((tmp_path / "b.json").read_text())["message"] == "passing"


def test_bad_batch_fails_with_line_annotations(tmp_path, capsys):
    _, bad = _split_example(tmp_path)
    code, md = _main(tmp_path, "--files", "results.csv batch.csv", "--badge", str(tmp_path / "b.svg"))
    printed = capsys.readouterr().out
    assert code == 1
    assert "29 results with problems in 2 files" in md
    assert "Demo Lab North, ceftazidime: 24 results" in md
    # One annotation for the reversed lab, on the first of its lines.
    first_north = 2 + next(i for i, r in enumerate(bad)
                           if r["bioproject"] == "Demo Lab North" and r["drug"] == "ceftazidime")
    assert f"::error file=batch.csv,line={first_north},title=label-audit%3A S and R look reversed::" in printed
    assert printed.count("S and R look reversed::") == 1
    # The misspelled letter is annotated on its own line.
    typo = 2 + next(i for i, r in enumerate(bad) if r["letter"] == "suseptible")
    assert f"file=batch.csv,line={typo},title=label-audit%3A Can't be read::" in printed
    # File prefixes used to keep ids unique never reach the reader.
    assert "batch.csv::" not in md and "batch.csv::" not in printed
    assert ">29 problems<" in (tmp_path / "b.svg").read_text()


def test_fail_can_be_turned_off(tmp_path):
    _split_example(tmp_path)
    code, _ = _main(tmp_path, "--files", "batch.csv", "--fail", "false")
    assert code == 0


def test_old_table_letters_are_notes_not_problems(tmp_path, capsys):
    rows = list(csv.DictReader(EXAMPLE.open(newline="", encoding="utf-8")))
    east = [r for r in rows if r["bioproject"] == "Demo Lab East"]
    with (tmp_path / "east.csv").open("w", newline="", encoding="utf-8") as handle:
        w = csv.DictWriter(handle, rows[0].keys())
        w.writeheader()
        w.writerows(east)
    code, md = _main(tmp_path, "--files", "east.csv")
    assert code == 0
    assert "0 with problems, 5 with notes" in md
    assert "::notice file=east.csv" in capsys.readouterr().out


def test_ncbi_format_lines(tmp_path, capsys):
    rows = [
        ["SAMN1", "PRJ1", "Escherichia coli", "ciprofloxacin", "susceptible", "", "4", "mg/L", "MIC", "EUCAST"],
        ["SAMN1", "PRJ1", "Escherichia coli", "ampicillin", "resistant", "", "", "mg/L", "MIC", "EUCAST"],
        ["SAMN2", "PRJ1", "Escherichia coli", "ciprofloxacin", "susceptible", "<=", "0.06", "mg/L", "MIC", "EUCAST"],
        ["SAMN3", "PRJ1", "Escherichia coli", "ciprofloxacin", "resistant", "", "0.03", "mg/L", "MIC", "EUCAST"],
    ]
    with (tmp_path / "ncbi.tsv").open("w", newline="", encoding="utf-8") as handle:
        w = csv.writer(handle, delimiter="\t")
        w.writerow(NCBI_COLUMNS)
        w.writerows(rows)
    code, md = _main(tmp_path, "--files", "*.tsv")
    printed = capsys.readouterr().out
    assert code == 1
    assert "3 results read" in md                      # the row with no MIC is dropped
    assert "file=ncbi.tsv,line=2," in printed           # MIC 4 called S
    assert "file=ncbi.tsv,line=5," in printed           # MIC 0.03 called R, after the dropped row
    assert "line=4," not in printed


def test_unreadable_file_is_an_error(tmp_path, capsys):
    (tmp_path / "junk.csv").write_text("a,b\n1,2\n", encoding="utf-8")
    code, md = _main(tmp_path, "--files", "junk.csv")
    assert code == 1
    assert "could not read 1 file" in md
    assert "::error file=junk.csv,line=1" in capsys.readouterr().out


def test_no_matching_files(tmp_path, capsys):
    assert run.main(["--root", str(tmp_path), "--files", "nothing/*.csv"], env={}) == 1
    assert "No files match" in capsys.readouterr().out


def test_extra_breakpoint_table_is_merged(tmp_path):
    table = tmp_path / "mine.csv"
    table.write_text("standard,version,organism_group,drug,s_le,r_gt,r_ge,source\n"
                     "CLSI,fake-1,Escherichia coli,notrealmycin,1,,4,synthetic test row\n",
                     encoding="utf-8")
    (tmp_path / "us.csv").write_text(
        "record_id,biosample,bioproject,organism,drug,letter,mic,standard\n"
        "a,B1,P,Escherichia coli,notrealmycin,S,8,CLSI\n", encoding="utf-8")
    code, md = _main(tmp_path, "--files", "us.csv", "--breakpoints", "mine.csv")
    assert code == 1 and "1 checked" in md


class FakeGitHub:
    def __init__(self, existing=(), fail=None):
        self.existing, self.fail, self.calls = list(existing), fail, []

    def __call__(self, method, url, token, body=None):
        self.calls.append((method, url, body))
        if self.fail:
            raise urllib.error.HTTPError(url, self.fail, "no", {}, None)
        return self.existing if method == "GET" else {}


def _event(tmp_path, number=7):
    path = tmp_path / "event.json"
    path.write_text(json.dumps({"pull_request": {"number": number, "head": {"sha": "abc"}}}))
    return {"GITHUB_TOKEN": "t", "GITHUB_EVENT_PATH": str(path), "GITHUB_REPOSITORY": "o/r",
            "GITHUB_API_URL": "https://api.example"}


def test_comment_created_then_updated(tmp_path):
    env = _event(tmp_path)
    gh = FakeGitHub()
    assert run.comment("hello", env, gh) == "created"
    assert gh.calls[-1] == ("POST", "https://api.example/repos/o/r/issues/7/comments", {"body": "hello"})
    gh = FakeGitHub(existing=[{"id": 5, "body": "someone else", "user": {"type": "User"}},
                              {"id": 9, "body": run.MARKER + " old", "user": {"type": "Bot"}}])
    assert run.comment("new", env, gh) == "updated"
    assert gh.calls[-1] == ("PATCH", "https://api.example/repos/o/r/issues/comments/9", {"body": "new"})


def test_comment_skipped_outside_pull_requests_and_on_forbidden(tmp_path):
    assert run.comment("x", {}, FakeGitHub()) == "skipped: no token or event"
    env = _event(tmp_path)
    Path(env["GITHUB_EVENT_PATH"]).write_text(json.dumps({"ref": "refs/heads/main"}))
    assert run.comment("x", env, FakeGitHub()) == "skipped: not a pull request"
    env = _event(tmp_path)
    assert run.comment("x", env, FakeGitHub(fail=403)) == "skipped: GitHub answered 403"


def test_summary_links_to_lines_on_github(tmp_path):
    _split_example(tmp_path)
    env = _event(tmp_path)
    env.update(GITHUB_SERVER_URL="https://github.com", GITHUB_TOKEN="")
    code, md = _main(tmp_path, "--files", "batch.csv", env=env)
    assert "[batch.csv:2](https://github.com/o/r/blob/abc/batch.csv#L2)" in md


def test_action_yml_matches_the_script():
    text = (ROOT / "action.yml").read_text(encoding="utf-8")
    for name in ("files", "breakpoints", "blank-standard", "fail-on-problems", "comment",
                 "badge", "github-token"):
        assert f"\n  {name}:\n" in text
        assert f"INPUT_{name.upper().replace('-', '_')}: ${{{{ inputs.{name} }}}}" in text
    assert "${{ inputs." not in text.split("run: python \"$GITHUB_ACTION_PATH/action/run.py\"")[1]


@pytest.mark.parametrize("name", ["results.csv"])
def test_demo_data_is_clean(name):
    code = run.main(["--root", str(ROOT), "--files", f"ci-demo/{name}", "--summary", "/dev/null"], env={})
    assert code == 0

"""git_commit() inside and outside a label-audit git checkout."""

import io
import shutil
import subprocess
import tarfile
from pathlib import Path

import pytest

import label_audit
from label_audit.report import git_commit

PACKAGE_DIR = Path(label_audit.__file__).resolve().parent
FAKE_SHA = "0123456789abcdef0123456789abcdef01234567"

needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="git not installed")


def _git(cwd, *args):
    return subprocess.run(
        ["git", "-c", "user.name=test", "-c", "user.email=test@example.invalid",
         "-c", "commit.gpgsign=false", *args],
        cwd=cwd, check=True, capture_output=True, text=True,
    ).stdout.strip()


def _checkout_top():
    try:
        top = _git(PACKAGE_DIR, "rev-parse", "--show-toplevel")
    except (OSError, subprocess.CalledProcessError):
        return None
    return Path(top) if (Path(top) / "pyproject.toml").is_file() else None


def _package(where, stamp):
    pkg = where / "label_audit"
    pkg.mkdir(parents=True)
    if stamp is not None:
        (pkg / "_commit.txt").write_text(stamp + "\n", encoding="utf-8")
    return pkg


def _other_repo(tmp_path, pyproject):
    repo = tmp_path / "other"
    repo.mkdir()
    _git(repo, "init", "-q")
    if pyproject is not None:
        (repo / "pyproject.toml").write_text(pyproject, encoding="utf-8")
    (repo / "README").write_text("unrelated\n", encoding="utf-8")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "unrelated")
    return repo, _git(repo, "rev-parse", "HEAD")


@needs_git
def test_label_audit_checkout_uses_head():
    top = _checkout_top()
    if top is None:
        pytest.skip("package is not inside a git checkout")
    assert git_commit() == _git(top, "rev-parse", "HEAD")


def test_outside_git_uses_stamped_commit(tmp_path):
    assert git_commit(_package(tmp_path, FAKE_SHA)) == FAKE_SHA


@pytest.mark.parametrize("stamp", ["$Format:%H$", "", "not-a-sha", FAKE_SHA.upper(), None])
def test_outside_git_without_stamp_is_none(tmp_path, stamp):
    assert git_commit(_package(tmp_path, stamp)) is None


@needs_git
@pytest.mark.parametrize(
    "pyproject",
    [None, '[project]\nname = "something-else"\n', "not toml ["],
)
@pytest.mark.parametrize("stamp", [FAKE_SHA, "$Format:%H$"])
def test_unrelated_repository_head_is_never_used(tmp_path, pyproject, stamp):
    repo, other_head = _other_repo(tmp_path, pyproject)
    pkg = _package(repo / "vendor", stamp)
    commit = git_commit(pkg)
    assert commit != other_head
    assert commit == (FAKE_SHA if stamp == FAKE_SHA else None)


@needs_git
def test_git_archive_stamps_commit_file():
    top = _checkout_top()
    if top is None:
        pytest.skip("package is not inside a git checkout")
    path = "src/label_audit/_commit.txt"
    try:
        tracked = _git(top, "ls-tree", "--name-only", "HEAD", path)
    except subprocess.CalledProcessError:
        tracked = ""
    if tracked != path:
        pytest.skip("_commit.txt is not committed yet")
    data = subprocess.run(
        ["git", "archive", "--format=tar", "HEAD", path],
        cwd=top, check=True, capture_output=True,
    ).stdout
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        stamped = tar.extractfile(path).read().decode().strip()
    assert stamped == _git(top, "rev-parse", "HEAD")

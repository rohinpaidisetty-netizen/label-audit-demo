import shutil
import subprocess

import pytest

from label_audit import __version__
from label_audit.cli import main


def test_version_string():
    assert __version__ == "0.5.0"


def test_cli_version(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert capsys.readouterr().out.strip() == "label-audit 0.5.0"


def test_console_script_version():
    exe = shutil.which("label-audit")
    assert exe is not None, "label-audit console script not installed"
    result = subprocess.run([exe, "--version"], capture_output=True, text=True)
    assert result.returncode == 0
    assert result.stdout.strip() == "label-audit 0.5.0"

"""Execute the code and expected output printed on the bilingual entry pages."""

import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("language", ["", ".zh-CN"])
@pytest.mark.parametrize(
    "page",
    [
        "README",
        "docs/tutorials/first-reconstruction",
        "docs/usage/diagnostics",
        "docs/reference/api",
    ],
)
def test_documented_output(page, language, tmp_path):
    path = ROOT / (page + language + ".md")
    blocks = re.findall(
        r"^```(python|text)\n(.*?)^```$", path.read_text(encoding="utf-8"), re.M | re.S
    )
    if "tutorials" in page:
        shutil.copyfile(ROOT / "tests/data/xyz/338-S.xyz", tmp_path / "338-S.xyz")
    runs = 0
    for (kind, code), (next_kind, expected) in zip(blocks, blocks[1:]):
        if kind != "python":
            continue
        assert next_kind == "text", f"Missing expected output in {path.name}"
        result = subprocess.run(
            [sys.executable, "-c", code],
            cwd=tmp_path,
            text=True,
            capture_output=True,
            timeout=90,
            check=False,
        )
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == expected.strip()
        runs += 1
    assert runs and runs == sum(kind == "python" for kind, _ in blocks)
    if "tutorials" in page:
        assert "<svg" in (tmp_path / "338-S.svg").read_text(encoding="utf-8")

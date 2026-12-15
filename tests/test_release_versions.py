"""Keep the release workflow, documentation catalog and PyPI links in sync."""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.pypi_readme import dynamic_metadata


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    ("version", "ref", "site"),
    [
        ("0.1.12", "v0.1.12", "v0.1.12"),
        ("0.1.12.post1", "v0.1.12.post1", "v0.1.12.post1"),
        ("0.1.12.post10", "v0.1.12.post10", "v0.1.12.post10"),
        ("0.1.12.post1.dev2", "main", "dev"),
        ("0.1.13rc1", "main", "dev"),
        ("0.1.13.dev1+g1234", "main", "dev"),
    ],
)
def test_pypi_links(tmp_path, monkeypatch, version, ref, site):
    monkeypatch.chdir(tmp_path)
    Path("README.md").write_text(
        "[API](docs/reference/api.zh-CN.md#example)\n"
        "![Figure](docs/assets/figure.svg)\n"
        "[Source](scripts/example.py)\n"
        "[External](https://example.org/)\n",
        encoding="utf-8",
    )
    text = dynamic_metadata({}, {"version": version})["readme"]["text"]
    assert f"MolGR/{site}/zh-CN/docs/reference/api.html#example" in text
    assert f"MolGR/{ref}/docs/assets/figure.svg" in text
    assert f"MolGR/blob/{ref}/scripts/example.py" in text
    assert "[External](https://example.org/)" in text


@pytest.mark.skipif(sys.platform != "linux" or not shutil.which("jq"), reason="Linux release tools")
@pytest.mark.parametrize(
    ("versions", "expected"),
    [
        (["dev", "v1.0.0rc1", "v1.0.0r1", "v1.0.0.post", "v1.0.0.post01"], ""),
        (["v0.1.12.post1", "v0.1.12", "v0.1.13.dev1"], "v0.1.12.post1"),
        (["v0.1.12.post10", "v0.1.12.post2", "v0.1.12.post11.dev1"], "v0.1.12.post10"),
        (["v0.1.12.post99", "v0.1.13"], "v0.1.13"),
    ],
)
def test_latest_documentation_version(versions, expected):
    result = subprocess.run(
        ["bash", "-euo", "pipefail", "-c", "source scripts/release_tags.sh; latest_release_tag"],
        cwd=ROOT,
        input=json.dumps([{"version": v} for v in versions]),
        capture_output=True,
        text=True,
        check=True,
    )
    assert result.stdout.strip() == expected

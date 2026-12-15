"""Build the PyPI description from the repository README for this distribution."""

import re
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit, urlunsplit


def dynamic_metadata(settings, project):
    version = project["version"]
    stable = re.fullmatch(r"\d+\.\d+\.\d+(?:\.post\d+)?", version)
    ref = f"v{version}" if stable else "main"
    site = "https://gentle1999.github.io/MolGR/" + (ref if stable else "dev")

    def published_link(match):
        target = urlsplit(match[1])
        if target.scheme or target.netloc:
            return match[0]
        path = PurePosixPath(target.path)
        if not target.path:
            url = f"{site}/index.html"
        elif path.suffix == ".md":
            locale = "zh-CN/" if path.name.endswith(".zh-CN.md") else ""
            name = path.stem.split(".zh-CN")[0]
            page = path.with_name(("index" if name == "README" else name) + ".html")
            url = f"{site}/{locale}{page}"
        elif path.suffix == ".svg":
            url = f"https://raw.githubusercontent.com/gentle1999/MolGR/{ref}/{path}"
        else:
            url = f"https://github.com/gentle1999/MolGR/blob/{ref}/{path}"
        parts = urlsplit(url)
        return "](" + urlunsplit(parts._replace(query=target.query, fragment=target.fragment)) + ")"

    readme = Path("README.md").read_text(encoding="utf-8")
    text = re.sub(r"\]\(([^\s()]+)\)", published_link, readme)
    return {"readme": {"content-type": "text/markdown", "text": text}}

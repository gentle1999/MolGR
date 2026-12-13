"""Keep repository-relative documentation links usable in the built site."""

import os
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit, urlunsplit

from markdown.extensions import Extension
from markdown.treeprocessors import Treeprocessor
from mkdocs.structure.files import File
from mkdocs.utils import get_relative_url


ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
BENCHMARKS = ROOT / "benchmarks"


def external_sources():
    """Pages and downloadable inputs maintained outside docs/."""
    yield from ROOT.glob("README*.md")
    yield from BENCHMARKS.glob("README*.md")
    yield from BENCHMARKS.glob("versions*.md")
    yield BENCHMARKS / "versions.csv"
    yield from BENCHMARKS.glob("*_benchmark/README*.md")
    yield from (BENCHMARKS / "dataset_xyz_benchmark/manifests").glob("*.csv.gz")
    yield ROOT / "tests/data/xyz/338-S.xyz"


def on_files(files, config):
    # Use repository paths for site files so links work both here and on GitHub.
    sources = list(external_sources())
    for file in list(files):
        if Path(file.src_dir) == DOCS:
            files.remove(file)
            sources.append(Path(file.abs_src_path))
    for source in sources:
        files.append(
            File(
                source.relative_to(ROOT).as_posix(),
                str(ROOT),
                config.site_dir,
                config.use_directory_urls,
            )
        )
    # i18n resolves this curated list against docs_dir when it pairs translations.
    config.docs_dir = str(ROOT)
    return files


def on_nav(nav, config, files):
    # Restore the directory MkDocs scans and watches before its next build.
    config.docs_dir = str(DOCS)


class AlternateLinks(Treeprocessor):
    """Restore links to pages in the other locale after MkDocs resolves local links."""

    def run(self, root):
        for anchor in root.iter("a"):
            if "data-molgr-alternate" in anchor.attrib:
                anchor.set("href", anchor.attrib.pop("data-molgr-alternate"))


class RepositoryLinks(Treeprocessor, Extension):
    """Point links to non-published source files at the configured repository."""

    def extendMarkdown(self, md):
        md.treeprocessors.register(self, "repository-links", 1)
        md.treeprocessors.register(AlternateLinks(md), "molgr-alternate-links", -1)

    def run(self, root):
        for anchor in root.iter("a"):
            href = anchor.get("href")
            if not href:
                continue
            url = urlsplit(href)
            if url.scheme or url.netloc or not url.path or url.path.startswith("/"):
                continue
            target = (self.source.parent / unquote(url.path)).resolve()
            if not target.is_relative_to(ROOT) or not target.exists():
                continue
            path = target.relative_to(ROOT).as_posix()
            file = self.files.get_file_from_path(path)
            if file is None and target.suffix == ".md":
                # A suffixed link in an English README can point into the Chinese build.
                base, _, locale = target.stem.rpartition(".")
                if locale in self.page.alternates:
                    default_path = target.with_name(base + ".md").relative_to(ROOT)
                    file = self.files.get_file_from_path(default_path.as_posix())
            if file:
                if file.src_uri != path:
                    for alternate in file.alternates.values():
                        if alternate.src_uri == path:
                            dest = get_relative_url(alternate.url, self.page.url)
                            alternate_url = urlunsplit(("", "", dest, url.query, url.fragment))
                            anchor.set("data-molgr-alternate", alternate_url)
                            anchor.set("href", "")
                            break
                continue
            kind = "tree" if target.is_dir() else "blob"
            dest = f"{self.repository}/{kind}/{self.revision}/{quote(path)}"
            anchor.set("href", urlunsplit(("", "", dest, url.query, url.fragment)))


links = RepositoryLinks()


def on_config(config):
    links.repository = config.repo_url.rstrip("/")
    links.revision = os.environ.get("MOLGR_DOCS_COMMIT", "main")
    if links not in config.markdown_extensions:
        config.markdown_extensions.append(links)


def on_page_markdown(markdown, page, files, **kwargs):
    links.page = page.file
    links.source = Path(page.file.abs_src_path)
    links.files = files


def on_serve(server, **kwargs):
    for source in external_sources():
        server.watch(str(source))

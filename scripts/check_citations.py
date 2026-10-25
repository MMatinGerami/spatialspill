"""Verify that every DOI mentioned in the repository resolves AND is the work it is cited as.

Usage: uv run python scripts/check_citations.py [paths...] [--no-title-check] [--min-overlap 0.5]

Scans markdown, tex and bib files for ``doi:`` / ``10.xxxx/...`` patterns and queries
https://api.crossref.org/works/<doi>. Dataset DOIs (Zenodo, figshare) are registered with
DataCite, not Crossref, so a Crossref miss falls back to the DataCite API.

Resolving is not enough: a mistyped or misremembered DOI usually resolves, to the wrong paper.
So the registered title is also matched against the text around every mention of that DOI in the
repository (the reference list entry is normally one of them). A DOI whose registered title
shares fewer than ``--min-overlap`` of its content words with any of its contexts is reported as
MISMATCH. Prose mentions that carry no title are fine as long as the DOI is also written out in a
reference list somewhere. Exits non-zero if any DOI fails to resolve or mismatches.
"""

from __future__ import annotations

import argparse
import re
import time
from pathlib import Path

import requests

DOI_RE = re.compile(r"10\.\d{4,9}/[^\s\"'<>\]\)},;]+")
SKIP_MARK = "citation-check: skip"
CONTEXT_LINES = 3
DEFAULT_PATHS = [
    "docs",
    "paper",
    "README.md",
    "NOTEBOOK.md",
    "DECISIONS.md",
    "CRITIQUE.md",
    "STATUS.md",
    "data/README.md",
]
# words carrying no identifying information for a title match
STOP = {
    "a",
    "an",
    "and",
    "are",
    "as",
    "at",
    "be",
    "by",
    "for",
    "from",
    "in",
    "is",
    "it",
    "its",
    "of",
    "on",
    "or",
    "that",
    "the",
    "to",
    "with",
    "under",
    "using",
    "via",
    "when",
    "which",
    "within",
}


def collect(paths: list[str]) -> dict[str, list[str]]:
    """DOI -> list of context snippets (the matching line plus a few lines either side)."""
    found: dict[str, list[str]] = {}
    for p in paths:
        pp = Path(p)
        files = (
            [pp]
            if pp.is_file()
            else sorted(pp.rglob("*.md")) + sorted(pp.rglob("*.tex")) + sorted(pp.rglob("*.bib"))
        )
        for f in files:
            if not f.exists():
                continue
            lines = f.read_text(errors="ignore").splitlines()
            for i, line in enumerate(lines):
                if SKIP_MARK in line:  # a line that quotes a DOI on purpose, e.g. a recorded error
                    continue
                for m in DOI_RE.finditer(line):
                    doi = m.group(0).rstrip(".").rstrip(",")
                    lo = max(0, i - CONTEXT_LINES)
                    hi = min(len(lines), i + CONTEXT_LINES + 1)
                    found.setdefault(doi, []).append(" ".join(lines[lo:hi]))
    return found


HEADERS = {"User-Agent": "spatialspill-citation-check (mailto:mmatin.gerami@gmail.com)"}


def resolve(doi: str) -> tuple[bool, str, str]:
    """(resolved, registered title, source)."""
    r = requests.get(f"https://api.crossref.org/works/{doi}", timeout=30, headers=HEADERS)
    if r.status_code == 200:
        return True, (r.json()["message"].get("title") or [""])[0], "Crossref"
    d = requests.get(f"https://api.datacite.org/dois/{doi}", timeout=30, headers=HEADERS)
    if d.status_code == 200:
        titles = d.json()["data"]["attributes"].get("titles") or [{}]
        return True, titles[0].get("title", ""), "DataCite"
    return False, f"HTTP {r.status_code} (Crossref), {d.status_code} (DataCite)", ""


def words(text: str) -> set[str]:
    return {w for w in re.findall(r"[a-z0-9]+", text.lower()) if w not in STOP and len(w) > 2}


def title_overlap(title: str, contexts: list[str]) -> float:
    """Best fraction of the title's content words present in any one context.

    Reference lists often shorten a title at the colon ("Controlling the false discovery rate."
    for a paper registered as "Controlling the False Discovery Rate: A Practical and Powerful
    Approach to Multiple Testing"), so the leading clause counts as a match too.
    """
    best = 0.0
    for cand in {title, title.split(":")[0], title.split(",")[0]}:
        tw = words(cand)
        if not tw:
            continue
        best = max(best, max((len(tw & words(c)) / len(tw) for c in contexts), default=0.0))
    return best if words(title) else 1.0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="*", default=None)
    ap.add_argument("--no-title-check", action="store_true")
    ap.add_argument("--min-overlap", type=float, default=0.5)
    a = ap.parse_args()
    found = collect(a.paths or DEFAULT_PATHS)
    bad = 0
    for doi in sorted(found):
        ok, info, src = resolve(doi)
        if not ok:
            print(f"BAD      {doi}  {info}")
            bad += 1
        else:
            cov = title_overlap(info, found[doi])
            if a.no_title_check or cov >= a.min_overlap:
                tag = "OK      " if not src == "DataCite" else "OK (DC) "
                print(f"{tag} {doi}  {info[:88]}")
            else:
                print(f"MISMATCH {doi}  registered as: {info[:70]!r} (title overlap {cov:.2f})")
                bad += 1
        time.sleep(0.2)
    print(f"{len(found)} DOIs checked, {bad} failed")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())

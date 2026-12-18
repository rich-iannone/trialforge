"""The docs homepage (`docs/index.qmd`): its numbers match the package, and its links go to pages
that exist."""

import re
from pathlib import Path

import trialforge as tf

ROOT = Path(__file__).resolve().parents[2]
DOCS = ROOT / "python" / "docs"
HOMEPAGE = (DOCS / "index.qmd").read_text(encoding="utf-8")


def _stat(label: str) -> int:
    match = re.search(
        rf'data-count="(\d+)"[^<]*<[^<]*<span class="gdh-stat-label">{label}<', HOMEPAGE
    )
    assert match, label
    return int(match.group(1))


def test_numbers() -> None:
    archetypes = tf.archetypes()
    assert _stat("study archetypes") == len(archetypes)

    # (Every dataset some archetype generates; a small study of each has them all)
    sdtm: set[str] = set()
    adam: set[str] = set()
    for archetype in archetypes:
        trial = tf.study(archetype, n=40, seed=1)
        sdtm.update(trial.sdtm)
        adam.update(trial.adam)
    assert _stat("SDTM datasets") == len(sdtm)
    assert _stat("ADaM datasets") == len(adam)

    # (The defect types are listed in the Rust catalogue, which has no binding)
    source = (ROOT / "crates" / "trialforge-defects" / "src" / "lib.rs").read_text(encoding="utf-8")
    catalogue = source.split("pub const CATALOGUE", 1)[1].split("\n];", 1)[0]
    assert _stat("kinds of seeded defect") == len(re.findall(r'\bid: "\w+"', catalogue))


def test_links() -> None:
    links = re.findall(r"\]\(([^)#]+\.qmd)(?:#[^)]*)?\)", HOMEPAGE)
    assert links
    missing: list[str] = []
    for link in links:
        if link.startswith("reference/"):
            # (The reference pages are written when the site is built: one per public name, and
            # one per method listed, such as `Study.score`)
            name = link.removeprefix("reference/").removesuffix(".qmd")
            obj: object = tf
            for part in name.split("."):
                obj = getattr(obj, part, None)
            if name != "index" and obj is None:
                missing.append(link)
        elif not (DOCS / link).is_file():
            missing.append(link)
    assert missing == []

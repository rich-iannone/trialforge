#!/usr/bin/env python3
# ruff: noqa: E501 (the SVG markup reads best a line per element)
"""Draws the README's figures into `assets/readme/`, a light and a dark SVG of each.

The truth figure goes into `python/docs/assets/homepage/` as well, for the docs site's homepage.

The figures: the wordmark over a swimmer plot of a study enrolling and running, one call
building a whole study, a gallery of the thirteen archetypes, an oncology study's targets next
to what it realized, and seeded defects being injected and found. A README image can't run a
script, but it does play the CSS animations in its own <style>, so that's all they use (with
system fonts, since it can't load any). Every lane, curve, count and number is from a study
trialforge generates here. Every animation finishes on (or loops back to) the still picture,
so with reduced motion (or wherever nothing animates) the figures are complete as they stand.

Run it again after changing anything here, or after a change to the generated data (from the
repo root, after `make py-install`):

    .venv/bin/python scripts/readme_graphics.py
"""

from __future__ import annotations

import datetime as dt
import math
from functools import cache
from html import escape
from pathlib import Path

import numpy as np
import polars as pl

import trialforge as tf

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "assets" / "readme"
# The figures the docs site's homepage shows too (it can only use files under its own assets/)
SITE = ROOT / "python" / "docs" / "assets" / "homepage"
ON_SITE = {"truth"}

SANS = "ui-sans-serif, system-ui, -apple-system, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif"
MONO = "ui-monospace, SFMono-Regular, 'SF Mono', Menlo, Consolas, 'Liberation Mono', monospace"
NBSP = " "
MINUS = "−"
DAYS_PER_MONTH = 30.4375

THEMES = {
    "light": {
        "ink": "#1c1f26",
        "muted": "#646b78",
        "faint": "#a0a6b1",
        "panel": "#ffffff",
        "surface": "#f6f7f9",
        "border": "#e2e5ea",
        "grid": "#eceef2",
        "ember": "#e0531f",
        "amber": "#e8940c",
        "steel": "#3f72b5",
        "teal": "#14899a",
        "violet": "#7353d6",
        "green": "#2f8a46",
        "crimson": "#c8235a",
        "code": "#2f855a",
    },
    "dark": {
        "ink": "#e6edf3",
        "muted": "#8b949e",
        "faint": "#6e7681",
        "panel": "#0d1117",
        "surface": "#161b22",
        "border": "#30363d",
        "grid": "#21262d",
        "ember": "#ff8a50",
        "amber": "#f5b544",
        "steel": "#79a8f0",
        "teal": "#4cc6d6",
        "violet": "#a990f7",
        "green": "#5ccf7a",
        "crimson": "#ff6f9e",
        "code": "#6fcf97",
    },
}

# Arm colors, control first. Two arms are steel and ember; more go through the ramp.
RAMP = ("steel", "teal", "green", "amber", "ember", "crimson")


def arm_colors(n: int) -> list[str]:
    if n == 2:
        return ["steel", "ember"]
    if n == 3:
        return ["steel", "amber", "ember"]
    return [RAMP[round(i * (len(RAMP) - 1) / max(n - 1, 1))] for i in range(n)]


# What every figure's animations are built from. `.draw` strokes a path in (it needs
# pathLength="1"), and `--t` and `--d` set when and for how long.
BASE_CSS = f"""
text {{ font-family: {SANS}; }}
.mono {{ font-family: {MONO}; }}
.draw {{ stroke-dasharray: 1 2; animation: draw var(--d, 0.6s) cubic-bezier(0.65, 0, 0.35, 1) var(--t, 0s) both; }}
@keyframes draw {{ from {{ stroke-dashoffset: 1.01; }} to {{ stroke-dashoffset: 0; }} }}
.rise {{ animation: rise 0.7s cubic-bezier(0.2, 0.8, 0.2, 1) var(--t, 0s) both; }}
@keyframes rise {{ from {{ opacity: 0; transform: translateY(8px); }} }}
.fade {{ animation: fade 0.8s ease-out var(--t, 0s) both; }}
@keyframes fade {{ from {{ opacity: 0; }} }}
.loop {{ animation: var(--k) var(--c) linear infinite; }}
"""
STILL_CSS = "@media (prefers-reduced-motion: reduce) { * { animation: none !important; } }\n"


def num(v: float) -> str:
    return f"{v:.1f}".rstrip("0").rstrip(".")


def signed(v: float, digits: int = 1) -> str:
    """A number with a true minus sign."""
    s = f"{v:.{digits}f}"
    return s.replace("-", MINUS)


def svg(
    t: dict, width: int, height: int, title: str, css: str, defs: list[str], body: list[str]
) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img" aria-label="{escape(title)}">\n'
        f"<title>{escape(title)}</title>\n"
        f"<style>{BASE_CSS}{css}{STILL_CSS}</style>\n"
        f"<defs>{''.join(defs)}</defs>\n"
        f'<rect x="0.5" y="0.5" width="{width - 1}" height="{height - 1}" rx="14" '
        f'fill="{t["panel"]}" stroke="{t["border"]}"/>\n' + "\n".join(body) + "\n</svg>\n"
    )


def keyframes(name: str, cycle: float, stops: list[tuple[float, str]]) -> str:
    """A @keyframes rule from (seconds into the cycle, declarations) pairs."""
    body = " ".join(f"{min(100, max(0, 100 * s / cycle)):.2f}% {{ {css} }}" for s, css in stops)
    return f"@keyframes {name} {{ {body} }}\n"


def shown(
    name: str,
    cycle: float,
    spans: list[tuple[float, float]],
    fade: float = 0.4,
    prop: str = "opacity",
) -> str:
    """Keyframes showing a thing (opacity 1) over each (on, off) span of the cycle, fading in
    and out over `fade` seconds, and hiding it (opacity 0) the rest of the time. (A <tspan>
    can't fade by its opacity, so `prop` can be "fill-opacity" instead.)"""
    off_, on_ = f"{prop}: 0;", f"{prop}: 1;"
    stops = [(0.0, off_)]
    for on, off in spans:
        stops += [(max(0, on - fade), off_), (on, on_), (off, on_), (min(cycle, off + fade), off_)]
    stops.append((cycle, off_))
    return keyframes(name, cycle, stops)


def traced(name: str, cycle: float, on: float, done: float, off: float, fade: float = 0.4) -> str:
    """Keyframes drawing a `.draw` path in from `on` to `done`, then fading it out at `off`."""
    return keyframes(
        name,
        cycle,
        [
            (0, "stroke-dashoffset: 1.01; opacity: 1;"),
            (on, "stroke-dashoffset: 1.01; opacity: 1;"),
            (done, "stroke-dashoffset: 0; opacity: 1;"),
            (off, "stroke-dashoffset: 0; opacity: 1;"),
            (off + fade, "stroke-dashoffset: 0; opacity: 0;"),
            (cycle, "stroke-dashoffset: 0; opacity: 0;"),
        ],
    )


def looped(name: str, cycle: float) -> str:
    """The style attribute running a `.loop` element on keyframes `name`."""
    return f'style="--k:{name};--c:{cycle}s"'


class Scale:
    """A linear map from data to pixels."""

    def __init__(self, lo: float, hi: float, a: float, b: float):
        self.lo, self.hi, self.a, self.b = lo, hi, a, b

    def __call__(self, v):
        return self.a + (np.asarray(v, dtype=float) - self.lo) / (self.hi - self.lo) * (
            self.b - self.a
        )


def line(xs, ys) -> str:
    """A polyline's path."""
    return "M" + " L".join(f"{num(x)},{num(y)}" for x, y in zip(xs, ys, strict=True))


def steps(xs, ys) -> str:
    """A step function's path (a Kaplan-Meier curve): flat to each x, then down to its y."""
    d = f"M{num(xs[0])},{num(ys[0])}"
    for x, y in zip(xs[1:], ys[1:], strict=True):
        d += f" H{num(x)} V{num(y)}"
    return d


def dots(xs, ys, r: float) -> str:
    """Circles at the points, as one path (much smaller than a <circle> each)."""
    return "".join(
        f"M{num(x - r)},{num(y)}a{r},{r} 0 1 0 {2 * r},0a{r},{r} 0 1 0 {-2 * r},0"
        for x, y in zip(xs, ys, strict=True)
    )


def diamonds(xs, ys, r: float) -> str:
    """Diamonds at the points, as one path."""
    return "".join(
        f"M{num(x)},{num(y - r)}l{r},{r} l{-r},{r} l{-r},{-r}Z" for x, y in zip(xs, ys, strict=True)
    )


def code(
    t: dict,
    x: float,
    y: float,
    size: float,
    runs,
    fill: str | None = None,
    extra: str = "",
    cls: str = "mono",
) -> str:
    """A line of monospace text (its spaces kept) from (color key or None, text) runs."""
    spans = "".join(
        escape(text.replace(" ", NBSP))
        if key is None
        else f'<tspan fill="{t[key]}">{escape(text.replace(" ", NBSP))}</tspan>'
        for key, text in runs
    )
    return f'<text class="{cls}" x="{num(x)}" y="{num(y)}" font-size="{size}" fill="{fill or t["ink"]}"{extra}>{spans}</text>'


def label(
    t: dict,
    x: float,
    y: float,
    text: str,
    size: float = 12,
    color: str = "muted",
    extra: str = "",
    cls: str = "",
) -> str:
    """A line of sans text."""
    c = f' class="{cls}"' if cls else ""
    return f'<text{c} x="{num(x)}" y="{num(y)}" font-size="{size}" fill="{t[color]}"{extra}>{escape(text)}</text>'


def window(t: dict, x: float, y: float, w: float, h: float, r: float = 10) -> str:
    """A rounded inset panel."""
    return f'<rect x="{num(x)}" y="{num(y)}" width="{num(w)}" height="{num(h)}" rx="{r}" fill="{t["surface"]}" stroke="{t["border"]}"/>'


def heading(t: dict, title: str, note: str) -> list[str]:
    """A figure's title, and a note at the right."""
    return [
        f'<text class="fade" x="32" y="42" font-size="17" font-weight="650" fill="{t["ink"]}">{escape(title)}</text>',
        f'<text class="fade" x="928" y="42" text-anchor="end" font-size="13" fill="{t["muted"]}">{escape(note)}</text>',
    ]


def call(t: dict, x: float, y: float, size: float, text: str, extra: str = "") -> str:
    """A line of Python, with its strings and the trialforge function colored."""
    runs: list[tuple[str | None, str]] = []
    i = 0
    while i < len(text):
        if text[i] == '"':
            j = text.index('"', i + 1) + 1
            runs.append(("code", text[i:j]))
            i = j
        elif text.startswith("tf.", i):
            j = text.index("(", i)
            runs += [(None, "tf."), ("ember", text[i + 3 : j])]
            i = j
        else:
            j = i
            while j < len(text) and text[j] != '"' and not text.startswith("tf.", j):
                j += 1
            runs.append((None, text[i:j]))
            i = j
    return code(t, x, y, size, runs, extra=extra, cls="mono fade")


def date(v) -> dt.date:
    return v if isinstance(v, dt.date) else dt.date.fromisoformat(str(v)[:10])


def week(visit: str | None) -> float | None:
    """The week of a visit label ("Baseline" is week 0), or None for any other visit."""
    if visit is None:
        return None
    v = visit.lower()
    if v == "baseline":
        return 0.0
    if v.startswith("week "):
        return float(v.split()[1])
    return None


def kaplan_meier(time: np.ndarray, event: np.ndarray):
    """The Kaplan-Meier curve's steps (from (0, 1)), and its censored points."""
    order = np.argsort(time, kind="stable")
    time, event = time[order], event[order]
    xs, ys, s = [0.0], [1.0], 1.0
    cx, cy = [], []
    at_risk = len(time)
    i = 0
    while i < len(time):
        j = i
        while j < len(time) and time[j] == time[i]:
            j += 1
        d = int(event[i:j].sum())
        if d:
            s *= 1 - d / at_risk
            xs.append(float(time[i]))
            ys.append(s)
        for k in range(i, j):
            if not event[k]:
                cx.append(float(time[k]))
                cy.append(s)
        at_risk -= j - i
        i = j
    xs.append(float(time.max()))
    ys.append(s)
    return np.array(xs), np.array(ys), np.array(cx), np.array(cy)


# ── The studies ──────────────────────────────────────────────────────────────────────────────


@cache
def hypertension() -> tf.Study:
    return tf.study("parallel_continuous", n=300, seed=1, indication="hypertension", weeks=12)


ONCOLOGY = 'tf.study("oncology_solid_tumor", n=400, seed=1, os_hr=0.7, orr=[0.4, 0.2])'


@cache
def oncology() -> tf.Study:
    return tf.study("oncology_solid_tumor", n=400, seed=1, os_hr=0.7, orr=[0.4, 0.2])


@cache
def dirty() -> tf.Study:
    return tf.study("parallel_continuous", n=300, seed=1, defects="realistic")


# ── The hero: the wordmark over a study running ──────────────────────────────────────────────


@cache
def hero_lanes():
    """A swimmer lane for some of the oncology study's subjects: from randomization to death
    or the last contact, with their visits, progression and death, in calendar days."""
    trial = oncology()
    adsl = trial.adam["ADSL"].sort("RANDDT", "USUBJID")
    tte = trial.adam["ADTTE"]
    os_ = {r["USUBJID"]: r for r in tte.filter(pl.col("PARAMCD") == "OS").iter_rows(named=True)}
    pfs = {r["USUBJID"]: r for r in tte.filter(pl.col("PARAMCD") == "PFS").iter_rows(named=True)}
    sv = trial.sdtm["SV"]
    visits: dict[str, list[dt.date]] = {}
    for r in sv.iter_rows(named=True):
        visits.setdefault(r["USUBJID"], []).append(date(r["SVSTDTC"]))
    rows = list(adsl.iter_rows(named=True))
    picks = np.unique(np.linspace(0, len(rows) - 1, 74).round().astype(int))
    start = min(date(r["RANDDT"]) for r in rows)
    cutoff = date(trial.cutoff)
    lanes = []
    for i in picks:
        r = rows[int(i)]
        u = r["USUBJID"]
        rand, end = date(r["RANDDT"]), date(os_[u]["ADT"])
        p = pfs[u]
        lanes.append(
            {
                "arm": r["ARM"],
                "start": (rand - start).days,
                "end": (end - start).days,
                "visits": [(d - start).days for d in visits[u] if rand < d <= end],
                "progression": (date(p["ADT"]) - start).days
                if p["CNSR"] == 0 and "Progression" in p["EVNTDESC"]
                else None,
                "death": (end - start).days if os_[u]["CNSR"] == 0 else None,
            }
        )
    # (Shuffled, so the lanes make an even texture rather than a staircase)
    order = np.random.default_rng(3).permutation(len(lanes))
    return [lanes[i] for i in order], (cutoff - start).days, start, cutoff


def hero(t: dict) -> str:
    W, H = 960, 340
    lanes, span, start, cutoff = hero_lanes()
    x0, x1 = 20.0, 940.0
    sx = Scale(0, span, x0, x1)
    pitch = (H - 24) / len(lanes)
    cycle, first, sweep = 16.0, 0.3, 9.0
    hold = cycle - 1.2

    def at(day: float) -> float:
        return first + day / span * sweep

    css = ""
    defs = [
        '<radialGradient id="hush" gradientUnits="userSpaceOnUse" cx="480" cy="172" r="520" '
        'gradientTransform="translate(480 172) scale(1 0.46) translate(-480 -172)">'
        '<stop offset="0.42" stop-color="#000"/><stop offset="0.92" stop-color="#fff"/></radialGradient>',
        f'<mask id="clearing"><rect width="{W}" height="{H}" fill="url(#hush)"/></mask>',
        f'<clipPath id="panel"><rect x="1" y="1" width="{W - 2}" height="{H - 2}" rx="13"/></clipPath>',
    ]
    body = ['<g clip-path="url(#panel)" mask="url(#clearing)">']
    # Each lane draws in as the study's calendar sweeps across, from randomization on
    marks: dict[int, dict[str, list[tuple[float, float]]]] = {}
    buckets = 36
    for i, lane in enumerate(lanes):
        y = 12 + (i + 0.5) * pitch
        color = t["ember"] if lane["arm"] == "Drug A" else t["steel"]
        a, b = float(sx(lane["start"])), float(sx(lane["end"]))
        name = f"lane{i}"
        css += traced(name, cycle, at(lane["start"]), at(lane["end"]), hold, fade=0.8)
        body.append(
            f'<path class="draw loop" pathLength="1" d="M{num(a)},{num(y)} H{num(b)}" stroke="{color}" stroke-width="2.4" '
            f'stroke-opacity="0.5" stroke-linecap="round" {looped(name, cycle)}/>'
        )
        for kind in ("visits", "progression", "death"):
            days = lane[kind] if kind == "visits" else [lane[kind]] if lane[kind] else []
            for d in days:
                k = min(buckets - 1, int(d / span * buckets))
                marks.setdefault(k, {}).setdefault(kind, []).append((float(sx(d)), y))
    # The marks, in batches by when the sweep reaches them
    for k in sorted(marks):
        name = f"marks{k}"
        css += shown(name, cycle, [(at((k + 1) * span / buckets), hold)], fade=0.25)
        group = marks[k]
        parts = []
        if "visits" in group:
            xs, ys = zip(*group["visits"], strict=True)
            parts.append(f'<path d="{dots(xs, ys, 0.9)}" fill="{t["panel"]}"/>')
        if "progression" in group:
            xs, ys = zip(*group["progression"], strict=True)
            parts.append(f'<path d="{diamonds(xs, ys, 2.6)}" fill="{t["amber"]}"/>')
        if "death" in group:
            xs, ys = zip(*group["death"], strict=True)
            parts.append(f'<path d="{dots(xs, ys, 2.0)}" fill="{t["crimson"]}"/>')
        body.append(f'<g class="loop" {looped(name, cycle)}>{"".join(parts)}</g>')
    # The calendar's front, which comes to rest at the data cutoff
    css += keyframes(
        "front",
        cycle,
        [
            (0, f"transform: translateX({num(x0 - x1)}px); opacity: 0;"),
            (first, f"transform: translateX({num(x0 - x1)}px); opacity: 1;"),
            (first + sweep, "transform: translateX(0px); opacity: 1;"),
            (hold, "transform: translateX(0px); opacity: 1;"),
            (hold + 0.8, "transform: translateX(0px); opacity: 0;"),
            (cycle, "transform: translateX(0px); opacity: 0;"),
        ],
    )
    body.append(
        f'<line class="loop" x1="{num(x1)}" y1="8" x2="{num(x1)}" y2="{H - 8}" stroke="{t["muted"]}" stroke-width="1" '
        f'stroke-dasharray="3 4" {looped("front", cycle)}/>'
    )
    body.append("</g>")

    # The wordmark
    body.append(
        f'<text class="rise" x="480" y="140" text-anchor="middle" font-size="84" font-weight="800" letter-spacing="-3" style="--t:0.5s">'
        f'<tspan fill="{t["ink"]}">trial</tspan><tspan fill="{t["ember"]}">forge</tspan></text>'
    )
    body.append(
        f'<text class="rise" x="480" y="186" text-anchor="middle" font-size="19" font-weight="500" '
        f'fill="{t["muted"]}" style="--t:0.9s">Synthetic CDISC clinical trials, from the protocol to define.xml</text>'
    )
    facts = [
        ("13", "study archetypes"),
        ("SDTM", "+ ADaM"),
        ("verified", "against admiral and PKNCA"),
        ("identical", "in Python and R"),
    ]
    spans = f'<tspan fill="{t["faint"]}">{NBSP * 2}·{NBSP * 2}</tspan>'.join(
        f'<tspan fill="{t["ember"]}" font-weight="700">{escape(a)}</tspan>{NBSP}{escape(b)}'
        for a, b in facts
    )
    body.append(
        f'<text class="rise" x="480" y="224" text-anchor="middle" font-size="14.5" font-weight="550" fill="{t["ink"]}" style="--t:1.1s">{spans}</text>'
    )
    pip = 'pip install "trialforge[pl]"'
    w = len(pip) * 8.4 + 44
    body.append(
        f'<g class="rise" style="--t:1.3s"><rect x="{num(480 - w / 2)}" y="250" width="{num(w)}" height="34" rx="17" '
        f'fill="{t["surface"]}" stroke="{t["border"]}"/>'
        + code(t, 480, 272, 14, [("ember", "$ "), (None, pip)], extra=' text-anchor="middle"')
        + "</g>"
    )
    title = (
        "The trialforge wordmark over a swimmer plot of a generated oncology study: one lane per subject, drawn in as the "
        "study's calendar runs from the first randomization to the data cutoff, with visits, progressions and deaths along "
        "them. Below it: 'Synthetic CDISC clinical trials, from the protocol to define.xml', then 13 study archetypes, "
        'SDTM and ADaM, verified against admiral and PKNCA, identical in Python and R, and pip install "trialforge[pl]".'
    )
    return svg(t, W, H, title, css, defs, body)


# ── One call, a whole study ──────────────────────────────────────────────────────────────────

DESIGN = ("TA", "TE", "TV", "TI", "TS")
SDTM = ("DM", "SE", "SV", "EX", "CM", "AE", "SUPPAE", "DS", "MH", "LB", "VS")
ADAM = ("ADSL", "ADAE", "ADLB", "ADVS")


@cache
def pipeline_lanes():
    """Lanes for some of the hypertension study's subjects, in enrollment order: their visits
    and the onsets of their adverse events, in calendar days."""
    trial = hypertension()
    dm = trial.sdtm["DM"].sort("RFSTDTC", "USUBJID")
    visits: dict[str, list[dt.date]] = {}
    for r in trial.sdtm["SV"].iter_rows(named=True):
        visits.setdefault(r["USUBJID"], []).append(date(r["SVSTDTC"]))
    aes: dict[str, list[dt.date]] = {}
    for r in trial.sdtm["AE"].iter_rows(named=True):
        aes.setdefault(r["USUBJID"], []).append(date(r["AESTDTC"]))
    rows = list(dm.iter_rows(named=True))
    picks = np.unique(np.linspace(0, len(rows) - 1, 34).round().astype(int))
    chosen = [rows[int(i)] for i in picks]
    start = min(min(visits[r["USUBJID"]]) for r in chosen)
    out = []
    for r in chosen:
        v = sorted(visits[r["USUBJID"]])
        out.append(
            {
                "arm": r["ARM"],
                "visits": [(d - start).days for d in v],
                "aes": [(d - start).days for d in aes.get(r["USUBJID"], [])],
            }
        )
    span = max(lane["visits"][-1] for lane in out)
    return out, span, len(rows)


def pipeline(t: dict) -> str:
    W, H = 960, 466
    trial = hypertension()
    rows = {name: frame.height for name, frame in (trial.sdtm | trial.adam).items()}
    truth = trial.truth["endpoint"]
    report = trial.verify()
    cycle = 14.0
    hold = cycle - 1.4

    css = ""
    body = heading(t, "One call, a whole study", "a 12-week hypertension study, 300 subjects")
    body.append(
        call(
            t,
            32,
            74,
            13,
            'trial = tf.study("parallel_continuous", n=300, seed=1, indication="hypertension", weeks=12)',
        )
    )

    top = 126
    cols = {
        "design": (32, 120),
        "subjects": (176, 184),
        "sdtm": (384, 176),
        "adam": (584, 148),
        "checks": (756, 172),
    }
    heads = {
        "design": ("TRIAL DESIGN", "violet"),
        "subjects": ("SUBJECTS", "steel"),
        "sdtm": ("SDTM", "teal"),
        "adam": ("ADaM", "ember"),
        "checks": ("VERIFIED", "green"),
    }
    starts = {"design": 0.3, "subjects": 1.0, "sdtm": 3.6, "adam": 5.2, "checks": 6.4}
    keys = list(cols)
    for k, key in enumerate(keys):
        x, w = cols[key]
        text, color = heads[key]
        name = f"head{k}"
        css += shown(name, cycle, [(starts[key], hold)])
        body.append(
            f'<g class="loop" {looped(name, cycle)}>'
            f'<rect x="{x}" y="{top - 22}" width="3" height="14" rx="1.5" fill="{t[color]}"/>'
            + label(
                t,
                x + 10,
                top - 11,
                text,
                11,
                "muted",
                ' font-weight="650" letter-spacing="1.2"',
            )
            + "</g>"
        )
        if k:
            px, pw = cols[keys[k - 1]]
            mid = (px + pw + x) / 2
            body.append(
                f'<path class="loop" d="M{num(mid - 4)},{top - 20} l5,5 l-5,5" fill="none" stroke="{t["faint"]}" stroke-width="1.6" '
                f'stroke-linecap="round" stroke-linejoin="round" {looped(name, cycle)}/>'
            )

    def chip(
        x: float, y: float, w: float, name: str, n: int, color: str, on: float, h: float = 24
    ) -> None:
        nonlocal css
        key = f"chip{name}"
        css += shown(key, cycle, [(on, hold)], fade=0.3)
        frac = math.log10(n + 1) / math.log10(max(rows.values()) + 1)
        body.append(
            f'<g class="loop" {looped(key, cycle)}>'
            + window(t, x, y, w, h, 6)
            + f'<rect x="{num(x)}" y="{num(y + h - 3)}" width="{num(w * frac)}" height="3" rx="1.5" fill="{t[color]}" fill-opacity="0.7"/>'
            + code(t, x + 9, y + 16, 11.5, [(None, name)], extra=' font-weight="650"')
            + code(t, x + w - 9, y + 16, 11.5, [(None, f"{n:,}")], t["muted"], ' text-anchor="end"')
            + "</g>"
        )

    # Trial design
    x, w = cols["design"]
    for i, name in enumerate(DESIGN):
        chip(x, top + i * 31, w, name, rows[name], "violet", starts["design"] + 0.1 * i)

    # Subjects: their visits and adverse events, as the study's calendar runs
    lanes, span, n_subjects = pipeline_lanes()
    x, w = cols["subjects"]
    wh = 302
    css += shown("subjects", cycle, [(starts["subjects"], hold)], fade=0.3)
    body.append(f'<g class="loop" {looped("subjects", cycle)}>' + window(t, x, top, w, wh) + "</g>")
    lsx = Scale(0, span, x + 12, x + w - 12)
    pitch = (wh - 44) / len(lanes)
    sweep = 2.4
    begin = starts["subjects"] + 0.2
    buckets = 16
    marks: dict[int, dict[str, list[tuple[float, float]]]] = {}
    for i, lane in enumerate(lanes):
        y = top + 14 + (i + 0.5) * pitch
        color = t["ember"] if lane["arm"] != "Placebo" else t["steel"]
        a, b = lane["visits"][0], lane["visits"][-1]
        name = f"lane{i}"
        css += traced(name, cycle, begin + a / span * sweep, begin + b / span * sweep, hold)
        body.append(
            f'<path class="draw loop" pathLength="1" d="M{num(float(lsx(a)))},{num(y)} H{num(float(lsx(b)))}" stroke="{color}" '
            f'stroke-width="1.6" stroke-opacity="0.45" {looped(name, cycle)}/>'
        )
        for kind in ("visits", "aes"):
            for d in lane[kind]:
                k = min(buckets - 1, int(d / span * buckets))
                marks.setdefault(k, {}).setdefault(kind, []).append((float(lsx(d)), y, color))
    for k in sorted(marks):
        name = f"pmarks{k}"
        css += shown(name, cycle, [(begin + (k + 1) / buckets * sweep, hold)], fade=0.2)
        parts = []
        for color in (t["steel"], t["ember"]):
            pts = [(px, py) for px, py, c in marks[k].get("visits", []) if c == color]
            if pts:
                xs, ys = zip(*pts, strict=True)
                parts.append(f'<path d="{dots(xs, ys, 1.7)}" fill="{color}"/>')
        if "aes" in marks[k]:
            xs, ys, _ = zip(*marks[k]["aes"], strict=True)
            parts.append(f'<path d="{diamonds(xs, ys, 2.8)}" fill="{t["crimson"]}"/>')
        body.append(f'<g class="loop" {looped(name, cycle)}>{"".join(parts)}</g>')
    legend_y = top + wh - 14
    css += shown("sublegend", cycle, [(begin + sweep, hold)])
    body.append(
        f'<g class="loop" {looped("sublegend", cycle)}>'
        + f'<path d="{dots([x + 16], [legend_y - 4], 3)}" fill="{t["steel"]}"/>'
        + label(t, x + 23, legend_y, "Placebo", 10.5)
        + f'<path d="{dots([x + 76], [legend_y - 4], 3)}" fill="{t["ember"]}"/>'
        + label(t, x + 83, legend_y, "Drug A", 10.5)
        + f'<path d="{diamonds([x + 133], [legend_y - 4], 3.4)}" fill="{t["crimson"]}"/>'
        + label(t, x + 140, legend_y, "AE", 10.5)
        + "</g>"
    )
    css += shown("subnote", cycle, [(starts["subjects"], hold)])
    body.append(
        code(
            t,
            x + w / 2,
            top + wh + 20,
            10.5,
            [(None, f"{len(lanes)} of {n_subjects} subjects")],
            t["faint"],
            f' text-anchor="middle" {looped("subnote", cycle)}',
            "mono loop",
        )
    )

    # SDTM
    x, w = cols["sdtm"]
    for i, name in enumerate(SDTM):
        chip(x, top + i * 27.6, w, name, rows[name], "teal", starts["sdtm"] + 0.1 * i, h=23)

    # ADaM, and the define.xml of each standard
    x, w = cols["adam"]
    for i, name in enumerate(ADAM):
        chip(x, top + i * 31, w, name, rows[name], "ember", starts["adam"] + 0.15 * i)
    on = starts["adam"] + 0.8
    for i, path in enumerate(("sdtm/define.xml", "adam/define.xml")):
        y = top + 150 + i * 31
        name = f"define{i}"
        css += shown(name, cycle, [(on + 0.15 * i, hold)], fade=0.3)
        body.append(
            f'<g class="loop" {looped(name, cycle)}>'
            f'<rect x="{x}" y="{y}" width="{w}" height="24" rx="6" fill="none" stroke="{t["faint"]}" stroke-dasharray="3 3"/>'
            + code(t, x + 9, y + 16, 11, [(None, path)], t["muted"])
            + "</g>"
        )
    css += shown("formats", cycle, [(on + 0.4, hold)])
    body.append(
        f'<g class="loop" {looped("formats", cycle)}>'
        + label(t, x, top + 232, "XPT, CSV, Dataset-JSON", 11, "faint")
        + label(t, x, top + 248, "or Parquet", 11, "faint")
        + "</g>"
    )

    # The checks, and the truth manifest
    x, w = cols["checks"]
    checks = (
        ("L0", "structure, CT, --SEQ"),
        ("L1", "references, dates, --DY"),
        ("L2", "ADaM recomputed"),
    )
    on = starts["checks"]
    css += shown("checkcard", cycle, [(on, hold)], fade=0.3)
    body.append(f'<g class="loop" {looped("checkcard", cycle)}>' + window(t, x, top, w, 134))
    body.append(code(t, x + 14, top + 22, 11.5, [(None, "trial.verify()")], t["muted"]) + "</g>")
    for i, (level, what) in enumerate(checks):
        y = top + 46 + i * 22
        name = f"check{i}"
        css += shown(name, cycle, [(on + 0.4 + 0.3 * i, hold)], fade=0.2)
        body.append(
            f'<g class="loop" {looped(name, cycle)}>'
            f'<path d="M{x + 14},{y - 4} l3.5,3.5 l6.5,-7" fill="none" stroke="{t["green"]}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>'
            + code(t, x + 32, y, 11.5, [(None, level)], extra=' font-weight="650"')
            + label(t, x + 54, y, what, 11)
            + "</g>"
        )
    css += shown("passed", cycle, [(on + 1.5, hold)], fade=0.3)
    findings = len(report.findings)
    body.append(
        f'<g class="loop" {looped("passed", cycle)}>'
        + code(
            t,
            x + 14,
            top + 118,
            12.5,
            [("green", f"{findings} findings")],
            extra=' font-weight="650"',
        )
        + "</g>"
    )
    y = top + 152
    on += 1.9
    css += shown("truth", cycle, [(on, hold)], fade=0.3)
    target, realized = truth["target_difference"], truth["realized_difference"]
    body.append(
        f'<g class="loop" {looped("truth", cycle)}>'
        + window(t, x, y, w, 150)
        + code(t, x + 14, y + 22, 11.5, [(None, "trial.truth")], t["muted"])
        + label(t, x + 14, y + 46, "Systolic BP change,", 11.5, "ink")
        + label(t, x + 14, y + 62, "Drug A vs. placebo", 11.5, "ink")
        + label(t, x + 14, y + 90, "target", 11)
        + code(
            t,
            x + w - 14,
            y + 90,
            13,
            [(None, f"{signed(target)} mmHg")],
            extra=' text-anchor="end"',
        )
        + label(t, x + 14, y + 116, "realized", 11)
        + code(
            t,
            x + w - 14,
            y + 116,
            13,
            [("ember", f"{signed(realized, 2)} mmHg")],
            extra=' text-anchor="end" font-weight="700"',
        )
        + label(t, x + 14, y + 138, "the endpoint, as built", 10.5, "faint")
        + "</g>"
    )
    title = (
        'One call, tf.study("parallel_continuous", n=300, seed=1, indication="hypertension", weeks=12), building a whole '
        f"study: the trial design datasets ({', '.join(f'{d} {rows[d]}' for d in DESIGN)} rows), the subjects' visits and "
        f"adverse events as the study runs, the SDTM datasets ({', '.join(f'{d} {rows[d]:,}' for d in SDTM)}), the ADaM "
        f"datasets ({', '.join(f'{d} {rows[d]:,}' for d in ADAM)}) and a define.xml for each, then the L0 to L2 checks "
        f"with {findings} findings, and the truth manifest: a target difference in systolic blood pressure change of "
        f"{target} mmHg, and a realized one of {realized:.2f}."
    )
    return svg(t, W, H, title, css, [], body)


# ── Thirteen archetypes ──────────────────────────────────────────────────────────────────────


def mean_by_week(frame: pl.DataFrame, paramcd: str, value: str = "CHG") -> dict[str, tuple]:
    """Each arm's mean of `value` at each week, from a BDS dataset's analysis records."""
    f = frame.filter(pl.col("PARAMCD") == paramcd, pl.col("ANL01FL") == "Y")
    f = f.with_columns(
        pl.col("AVISIT").map_elements(week, return_dtype=pl.Float64).alias("WEEK")
    ).filter(pl.col("WEEK").is_not_null())
    if value == "CHG":
        f = f.with_columns(
            pl.when(pl.col("WEEK") == 0).then(0.0).otherwise(pl.col("CHG")).alias("CHG")
        )
    out = {}
    for (arm,), g in f.group_by("TRTP", maintain_order=True):
        m = g.group_by("WEEK").agg(pl.col(value).mean()).sort("WEEK")
        out[arm] = (m["WEEK"].to_numpy(), m[value].to_numpy())
    return out


def tte(trial: tf.Study, paramcd: str):
    """Each arm's time-to-event data, in months, from ADTTE."""
    f = trial.adam["ADTTE"].filter(pl.col("PARAMCD") == paramcd)
    out = {}
    for (arm,), g in f.group_by("ARM", maintain_order=True):
        out[arm] = (g["AVAL"].to_numpy() / DAYS_PER_MONTH, (g["CNSR"] == 0).to_numpy())
    return out


def ordered(arms, first: str | None = None) -> list[str]:
    """Arm names with the control first."""
    arms = list(arms)
    controls = [
        a
        for a in arms
        if a == first
        or a.lower().startswith(("placebo", "control", "comparator", "somatropin", "investigator"))
    ]
    return controls + sorted((a for a in arms if a not in controls), key=dose_of)


def dose_of(arm: str) -> float:
    for word in arm.replace("mg", " mg").split():
        try:
            return float(word)
        except ValueError:
            continue
    return 0.0


@cache
def tile_data(name: str) -> dict:
    """What a tile draws: its kind, its series and their ranges, and its truth chip."""
    if name == "parallel_continuous":
        trial = hypertension()
        means = mean_by_week(trial.adam["ADVS"], "SYSBP")
        e = trial.truth["endpoint"]
        return {
            "kind": "lines",
            "series": [(a, *means[a]) for a in ordered(means)],
            "zero": True,
            "chip": (
                f"{signed(e['realized_difference'])} mmHg",
                f"target {signed(e['target_difference'], 0)}",
            ),
            "note": "SBP change by week",
        }
    if name == "dose_ranging_ph2":
        trial = tf.study("dose_ranging_ph2", n=300, seed=1)
        dr = trial.truth["dose_response"]
        doses = np.array([a["dose"] for a in dr["arms"]])
        means = np.array([a["mean_change"] for a in dr["arms"]])
        f = dr["fitted"]
        grid = np.linspace(0, doses.max(), 80)
        fit = f["e0"] + f["emax"] * grid / (f["ed50"] + grid)
        return {
            "kind": "emax",
            "doses": doses,
            "means": means,
            "grid": grid,
            "fit": fit,
            "chip": (f"ED50 {f['ed50']:.1f}", f"target {dr['target']['ed50']}"),
            "note": "HbA1c change by dose",
        }
    if name == "cv_outcomes":
        trial = tf.study("cv_outcomes", n=1500, seed=1)
        data = tte(trial, "MACE")
        o = trial.truth["outcomes"]
        return {
            "kind": "incidence",
            "series": [(a, *kaplan_meier(*data[a])) for a in ordered(data)],
            "chip": (
                f"{o['realized_first_mace_events']} MACE",
                f"target {o['target']['first_mace_events']}",
            ),
            "note": "first MACE",
        }
    if name == "cns_alzheimers":
        trial = tf.study("cns_alzheimers", n=300, seed=6)
        means = mean_by_week(trial.adam["ADADAS"], "ACTOT")
        a = trial.truth["adas_cog"]
        return {
            "kind": "lines",
            "series": [(arm, *means[arm]) for arm in ordered(means)],
            "zero": True,
            "chip": (
                f"+{a['realized_change_locf']['Placebo']['mean_change']:.1f} pts",
                f"target +{a['target_change']['Placebo']}",
            ),
            "note": "ADAS-Cog change",
        }
    if name == "oncology_solid_tumor":
        trial = oncology()
        data = tte(trial, "OS")
        hr = trial.truth["overall_survival"]["stratified_cox_hr"]["hr"]
        return {
            "kind": "survival",
            "series": [(a, *kaplan_meier(*data[a])) for a in ordered(data)],
            "chip": (f"HR {hr:.2f}", f"target {trial.truth['targets']['os_hr']:.2f}"),
            "note": "overall survival",
        }
    if name in ("phase1_sad_mad", "crossover_be"):
        trial = tf.study(name, seed=1)
        pc = trial.adam["ADPC"].filter(
            pl.col("PARAMCD") == "TFX101",
            pl.col("DTYPE").is_null(),
            pl.col("AVAL").is_not_null(),
            pl.col("NRRLT") <= (24 if name == "crossover_be" else 48),
        )
        out = {}
        for (arm,), g in pc.group_by("TRTA", maintain_order=True):
            m = g.group_by("NRRLT").agg(pl.col("AVAL").log().mean().exp()).sort("NRRLT")
            out[arm] = (m["NRRLT"].to_numpy(), m["AVAL"].to_numpy())
        if name == "phase1_sad_mad":
            pm = trial.truth["pk"]["power_model"]["CMAX"]
            return {
                "kind": "pk",
                "log": True,
                "series": [(a, *out[a]) for a in sorted(out, key=dose_of)],
                "chip": (f"slope {pm['slope']:.3f}", f"target {pm['target']:g}"),
                "note": "concentration by dose",
            }
        be = trial.truth["bioequivalence"]["AUCIFO"]
        return {
            "kind": "pk",
            "log": False,
            "series": [(a, *out[a]) for a in sorted(out, key=lambda a: "test" in a)],
            "chip": (
                f"GMR {be['gmr']:.2f}",
                f"target {trial.truth['bioequivalence']['target']['gmr_auc']}",
            ),
            "note": "test vs. reference",
        }
    if name == "dose_escalation":
        trial = tf.study("dose_escalation", n=30, seed=1)
        e = trial.truth["escalation"]
        adsl = trial.adam["ADSL"].sort("TRTSDT", "USUBJID")
        dlt = set(trial.adam["ADAE"].filter(pl.col("DLTFL") == "Y")["USUBJID"].to_list())
        levels = [f"Drug A {d:g} mg" for d in trial.truth["controls"]["doses"]]
        subjects = list(adsl.iter_rows(named=True))
        cohorts = []
        for i, c in enumerate(e["cohorts"]):
            group = subjects[3 * i : 3 * i + 3]
            assert all(s["TRT01A"] == c["dose"] for s in group), "cohorts out of order"
            cohorts.append((levels.index(c["dose"]), [s["USUBJID"] in dlt for s in group]))
        return {
            "kind": "ladder",
            "cohorts": cohorts,
            "levels": levels,
            "mtd": levels.index(e["selected_mtd"]),
            "chip": (
                f"MTD {e['selected_mtd'].removeprefix('Drug A ')}",
                f"true {e['true_mtd'].removeprefix('Drug A ')}",
            ),
            "note": "BOIN cohorts, DLTs",
        }
    if name == "heme_lymphoma":
        trial = tf.study("heme_lymphoma", n=300, seed=1)
        bor = trial.adam["ADRS"].filter(pl.col("PARAMCD") == "BOR")
        cats = ("CR", "PR", "SD", "PD", "NE")
        arms = ordered(bor["ARM"].unique().to_list())
        shares = {}
        for arm in arms:
            g = bor.filter(pl.col("ARM") == arm)
            counts = [g.filter(pl.col("AVALC") == c).height for c in cats[:-1]]
            shares[arm] = [n / g.height for n in [*counts, g.height - sum(counts)]]
        orr = trial.truth["orr"]["Drug A"]["proportion"]
        return {
            "kind": "stacked",
            "arms": arms,
            "cats": cats,
            "shares": shares,
            "chip": (f"ORR {orr:.0%}", f"target {trial.truth['targets']['orr']['Drug A']:.0%}"),
            "note": "Lugano best response",
        }
    if name == "pediatric_growth":
        trial = tf.study("pediatric_growth", n=300, seed=1)
        h = trial.adam["ADVS"].filter(pl.col("PARAMCD") == "HEIGHT", pl.col("ANL01FL") == "Y")
        ids = h["USUBJID"].unique(maintain_order=True).to_list()[::10][:28]
        series = []
        for u in ids:
            g = h.filter(pl.col("USUBJID") == u).sort("AAGECUR")
            series.append((g["TRTP"][0], g["AAGECUR"].to_numpy() / 365.25, g["AVAL"].to_numpy()))
        hv = trial.truth["height_velocity"]
        arm = "Drug A 0.24 mg/kg/week"
        return {
            "kind": "spaghetti",
            "series": series,
            "arms": ordered({s[0] for s in series}),
            "chip": (
                f"{hv['realized'][arm]['mean']:.1f} cm/yr",
                f"target {hv['target_mean'][arm]}",
            ),
            "note": "height by age",
        }
    if name == "respiratory_exacerbation":
        trial = tf.study("respiratory_exacerbation", n=300, seed=1)
        ex = trial.adam["ADEXAC"].filter(pl.col("PARAMCD") == "EXACN")
        arms = ordered(ex["TRTP"].unique().to_list())
        shares = {}
        for arm in arms:
            v = ex.filter(pl.col("TRTP") == arm)["AVAL"].to_numpy()
            shares[arm] = [float(np.mean(np.minimum(v, 4) == k)) for k in range(5)]
        rr = trial.truth["exacerbations"]
        return {
            "kind": "bars",
            "arms": arms,
            "cats": ("0", "1", "2", "3", "4+"),
            "shares": shares,
            "chip": (
                f"RR {rr['rate_ratio']['estimate']:.2f}",
                f"target {rr['target']['rate_ratio']}",
            ),
            "note": "exacerbations per subject",
        }
    if name == "vaccine":
        trial = tf.study("vaccine", n=300, seed=1)
        i = trial.adam["ADIS"].filter(pl.col("PARAMCD") == "MBNAB")
        out = {}
        for (arm,), g in i.group_by("TRTP", maintain_order=True):
            m = (
                g.with_columns(
                    pl.col("AVISIT").str.extract(r"Day (\d+)").cast(pl.Float64).alias("DAY")
                )
                .group_by("DAY")
                .agg(pl.col("AVAL").log().mean().exp())
                .sort("DAY")
            )
            out[arm] = (m["DAY"].to_numpy(), m["AVAL"].to_numpy())
        v = trial.truth["vaccine"]
        return {
            "kind": "titers",
            "series": [(a, *out[a]) for a in ordered(out)],
            "chip": (
                f"GMT {v['realized']['Vaccine A']['gmt']:.0f}",
                f"target {v['target']['gmt']['Vaccine A']:.0f}",
            ),
            "note": "antibody titers",
        }
    if name == "ophthalmology":
        trial = tf.study("ophthalmology", n=300, seed=1)
        means = mean_by_week(trial.adam["ADBCVA"], "SBCVA")
        b = trial.truth["bcva"]
        arm = "Drug A 6 mg"
        return {
            "kind": "lines",
            "series": [(a, *means[a]) for a in ordered(means)],
            "zero": True,
            "chip": (
                f"+{b['realized'][arm]['mean_change']:.1f} letters",
                f"target +{b['target_mean_change'][arm]:.0f}",
            ),
            "note": "study eye BCVA change",
        }
    raise ValueError(name)


ARCHETYPES = (
    "parallel_continuous",
    "dose_ranging_ph2",
    "cv_outcomes",
    "cns_alzheimers",
    "oncology_solid_tumor",
    "heme_lymphoma",
    "phase1_sad_mad",
    "crossover_be",
    "dose_escalation",
    "pediatric_growth",
    "respiratory_exacerbation",
    "vaccine",
    "ophthalmology",
)


def tile(t: dict, name: str, x: float, y: float, w: float, h: float, at: float) -> list[str]:
    """A tile's drawing, in the box (x, y, w, h), drawn in from `at` seconds."""
    data = tile_data(name)
    kind = data["kind"]
    pad, out = 12, []
    left, right, top, bottom = x + pad, x + w - pad, y + 12, y + h - 8

    def stroke(d: str, color: str, k: int = 0, width: float = 2.0, opacity: float = 1.0) -> str:
        return (
            f'<path class="draw" pathLength="1" d="{d}" fill="none" stroke="{t[color]}" stroke-width="{width}" stroke-opacity="{opacity}" '
            f'stroke-linecap="round" stroke-linejoin="round" style="--t:{at + 0.12 * k:.2f}s;--d:1.1s"/>'
        )

    def hline(yy: float, dashed: bool = True) -> str:
        dash = ' stroke-dasharray="3 3"' if dashed else ""
        return f'<line x1="{left}" y1="{num(yy)}" x2="{right}" y2="{num(yy)}" stroke="{t["border"]}"{dash}/>'

    if kind in ("lines", "pk", "titers"):
        series = data["series"]
        colors = arm_colors(len(series))
        xs = np.concatenate([s[1] for s in series])
        ys = np.concatenate([s[2] for s in series])
        log = kind == "titers" or data.get("log", False)
        if log:
            ys = np.log10(ys)
        lo, hi = float(ys.min()), float(ys.max())
        if data.get("zero"):
            lo, hi = min(lo, 0.0), max(hi, 0.0)
        span = hi - lo
        sx = Scale(float(xs.min()), float(xs.max()), left, right)
        sy = Scale(lo - 0.08 * span, hi + 0.08 * span, bottom, top)
        if data.get("zero"):
            out.append(hline(float(sy(0))))
        for k, (_, px, py) in enumerate(series):
            vy = np.log10(py) if log else py
            out.append(stroke(line(sx(px), sy(vy)), colors[k], k, 1.8 if kind == "pk" else 2.0))
            if kind != "pk":
                out.append(
                    f'<path class="fade" d="{dots(sx(px), sy(vy), 2.2)}" fill="{t[colors[k]]}" style="--t:{at + 0.6 + 0.12 * k:.2f}s"/>'
                )
    elif kind == "emax":
        sx = Scale(0, float(data["doses"].max()), left, right)
        ys = np.concatenate([data["means"], data["fit"]])
        span = float(ys.max() - ys.min())
        sy = Scale(float(ys.min()) - 0.1 * span, float(ys.max()) + 0.1 * span, bottom, top)
        out.append(stroke(line(sx(data["grid"]), sy(data["fit"])), "ember", 0, 2.0))
        colors = arm_colors(len(data["doses"]))
        for k, (d, m) in enumerate(zip(data["doses"], data["means"], strict=True)):
            out.append(
                f'<path class="fade" d="{dots([float(sx(d))], [float(sy(m))], 3.2)}" fill="{t[colors[k]]}" style="--t:{at + 0.1 * k:.2f}s"/>'
            )
    elif kind in ("survival", "incidence"):
        series = data["series"]
        colors = arm_colors(len(series))
        tmax = max(float(s[1].max()) for s in series)
        sx = Scale(0, tmax, left, right)
        if kind == "survival":
            sy = Scale(0, 1, bottom, top)
            out.append(hline(float(sy(0.5))))
        else:
            hi = max(1 - float(s[2].min()) for s in series) * 1.1
            sy = Scale(0, hi, bottom, top)
            out.append(hline(float(sy(0)), dashed=False))
        for k, (_, kx, ky, _cx, _cy) in enumerate(series):
            vy = ky if kind == "survival" else 1 - ky
            out.append(stroke(steps(sx(kx), sy(vy)), colors[k], k, 1.8))
    elif kind == "ladder":
        levels, cohorts = data["levels"], data["cohorts"]
        sx = Scale(0, len(cohorts) - 1, left + 8, right - 8)
        sy = Scale(0, len(levels) - 1, bottom - 6, top + 6)
        for lv in range(len(levels)):
            out.append(hline(float(sy(lv))))
        mtd = float(sy(data["mtd"]))
        out.append(
            f'<line class="fade" x1="{left}" y1="{num(mtd)}" x2="{right}" y2="{num(mtd)}" stroke="{t["ember"]}" stroke-opacity="0.5" style="--t:{at + 1.4:.2f}s"/>'
        )
        path = line(sx(range(len(cohorts))), sy([c[0] for c in cohorts]))
        out.append(stroke(path, "faint", 0, 1.2))
        for k, (lv, flags) in enumerate(cohorts):
            cx, cy = float(sx(k)), float(sy(lv))
            for j, dlt in enumerate(flags):
                px = cx + (j - 1) * 4.2
                fill = t["crimson"] if dlt else t["panel"]
                out.append(
                    f'<circle class="fade" cx="{num(px)}" cy="{num(cy)}" r="2.3" fill="{fill}" stroke="{t["crimson"] if dlt else t["steel"]}" '
                    f'stroke-width="1.2" style="--t:{at + 0.1 * k:.2f}s"/>'
                )
    elif kind == "stacked":
        arms, cats, shares = data["arms"], data["cats"], data["shares"]
        colors = ("green", "teal", "faint", "crimson", "border")
        bar_h = 17
        for k, arm in enumerate(arms):
            by = top + 16 + k * (bar_h + 23)
            out.append(
                label(
                    t,
                    left,
                    by - 4,
                    "Drug A" if arm == "Drug A" else "Control",
                    10,
                    "muted",
                    cls="fade",
                    extra=f' style="--t:{at:.2f}s"',
                )
            )
            cx = left
            for c, share in enumerate(shares[arm]):
                bw = share * (right - left)
                out.append(
                    f'<rect class="rise" x="{num(cx)}" y="{num(by)}" width="{num(max(bw - 1.5, 0))}" height="{bar_h}" rx="2.5" fill="{t[colors[c]]}" '
                    f'fill-opacity="0.85" style="--t:{at + 0.1 * c + 0.2 * k:.2f}s"/>'
                )
                if share > 0.09:
                    out.append(
                        f'<text class="fade" x="{num(cx + bw / 2)}" y="{num(by + 12.4)}" text-anchor="middle" font-size="9" font-weight="650" '
                        f'fill="{t["panel"]}" style="--t:{at + 0.4 + 0.2 * k:.2f}s">{cats[c]}</text>'
                    )
                cx += bw
    elif kind == "bars":
        arms, cats, shares = data["arms"], data["cats"], data["shares"]
        colors = arm_colors(len(arms))
        hi = max(max(s) for s in shares.values()) * 1.08
        sy = Scale(0, hi, bottom - 12, top)
        slot = (right - left) / len(cats)
        bw = slot * 0.34
        for c, cat in enumerate(cats):
            sx0 = left + c * slot + slot / 2
            for k, arm in enumerate(arms):
                v = shares[arm][c]
                bx = sx0 + (k - len(arms) / 2) * bw
                yy = float(sy(v))
                out.append(
                    f'<rect class="rise" x="{num(bx)}" y="{num(yy)}" width="{num(bw - 1.5)}" height="{num(bottom - 12 - yy)}" rx="1.5" '
                    f'fill="{t[colors[k]]}" fill-opacity="0.85" style="--t:{at + 0.08 * c + 0.1 * k:.2f}s"/>'
                )
            out.append(
                f'<text class="fade" x="{num(sx0)}" y="{num(bottom)}" text-anchor="middle" font-size="9.5" fill="{t["faint"]}" style="--t:{at:.2f}s">{cat}</text>'
            )
    elif kind == "spaghetti":
        series, arms = data["series"], data["arms"]
        colors = dict(zip(arms, arm_colors(len(arms)), strict=True))
        xs = np.concatenate([s[1] for s in series])
        ys = np.concatenate([s[2] for s in series])
        sx = Scale(float(xs.min()), float(xs.max()), left, right)
        sy = Scale(float(ys.min()) - 2, float(ys.max()) + 2, bottom, top)
        for k, (arm, px, py) in enumerate(series):
            out.append(stroke(line(sx(px), sy(py)), colors[arm], k // 4, 1.4, 0.8))
    return out


def archetypes(t: dict) -> str:
    W = 960
    cols, gap = 5, 14
    tw = (W - 64 - gap * (cols - 1)) / cols
    th, foot = 104, 50
    top = 66
    rows = math.ceil((len(ARCHETYPES) + 2) / cols)
    pitch = th + foot + gap
    H = round(top + rows * pitch + 4)
    cycle = 1.0 * len(ARCHETYPES)

    css = ""
    body = heading(
        t, "Thirteen kinds of study", "each tile is a real study, and the target it was built to"
    )
    for i, name in enumerate(ARCHETYPES):
        r, c = divmod(i, cols)
        x, y = 32 + c * (tw + gap), top + r * pitch
        at = 0.2 + 0.1 * i
        body.append(
            f'<g class="rise" style="--t:{at:.2f}s">' + window(t, x, y, tw, th + foot) + "</g>"
        )
        lit = f"lit{i}"
        css += shown(
            lit,
            cycle,
            [(i * cycle / len(ARCHETYPES) + 0.3, (i + 1) * cycle / len(ARCHETYPES))],
            fade=0.3,
        )
        body.append(
            f'<rect class="loop" opacity="0" x="{num(x)}" y="{y}" width="{num(tw)}" height="{th + foot}" rx="10" fill="{t["ember"]}" fill-opacity="0.05" '
            f'stroke="{t["ember"]}" stroke-width="1.6" {looped(lit, cycle)}/>'
        )
        body.append(
            label(
                t,
                x + 12,
                y + 18,
                tile_data(name)["note"],
                10,
                "faint",
                cls="fade",
                extra=f' style="--t:{at + 0.3:.2f}s"',
            )
        )
        body += tile(t, name, x, y + 16, tw, th - 16, at + 0.3)
        realized, target = tile_data(name)["chip"]
        body.append(
            f'<g class="fade" style="--t:{at + 0.3:.2f}s"><line x1="{num(x)}" y1="{y + th}" x2="{num(x + tw)}" y2="{y + th}" stroke="{t["border"]}"/>'
            + code(
                t,
                x + 12,
                y + th + 20,
                min(11.0, round((tw - 22) / (0.6 * len(name)), 1)),
                [(None, name)],
                extra=' font-weight="650"',
            )
            + code(
                t,
                x + 12,
                y + th + 38,
                10.5,
                [("ember", realized), ("faint", " · "), ("muted", target)],
            )
            + "</g>"
        )
    # The last two slots: how to see every control
    i = len(ARCHETYPES)
    r, c = divmod(i, cols)
    x, y = 32 + c * (tw + gap), top + r * pitch
    ww = 2 * tw + gap
    at = 0.2 + 0.1 * i
    lines = [
        [(None, "tf."), ("ember", "archetypes"), (None, "()")],
        [(None, "tf."), ("ember", "controls"), (None, "("), ("code", '"vaccine"'), (None, ")")],
        [("faint", "# doses, interval_days, gmt, titer_sd,")],
        [("faint", "# fever_rate, followup_days, ...")],
    ]
    body.append(f'<g class="rise" style="--t:{at:.2f}s">' + window(t, x, y, ww, th + foot))
    body.append(
        label(
            t,
            x + 16,
            y + 26,
            "Every archetype has typed controls,",
            13,
            "ink",
            ' font-weight="600"',
        )
    )
    body.append(
        label(
            t,
            x + 16,
            y + 44,
            "each with a default and a description",
            13,
            "ink",
            ' font-weight="600"',
        )
    )
    for k, runs in enumerate(lines):
        body.append(code(t, x + 16, y + 76 + k * 19, 12, runs))
    body.append("</g>")
    title = (
        "A gallery of trialforge's thirteen archetypes, each tile drawn from a generated study, with the value it realized "
        "and its target: "
        + "; ".join(
            f"{n}, {tile_data(n)['note']} ({tile_data(n)['chip'][0]}, {tile_data(n)['chip'][1]})"
            for n in ARCHETYPES
        )
        + ". The last tile shows tf.archetypes() and tf.controls()."
    )
    return svg(t, W, H, title, css, [], body)


# ── Built to a target ────────────────────────────────────────────────────────────────────────


@cache
def waterfall():
    """Each subject's best percentage change in the sum of target lesion diameters."""
    tr = (
        oncology()
        .adam["ADTR"]
        .filter(
            pl.col("PARAMCD") == "SDIAM", pl.col("ANL01FL") == "Y", pl.col("AVISIT") != "BASELINE"
        )
    )
    best = (
        tr.group_by("USUBJID", "TRT01P")
        .agg(pl.col("PCHG").min())
        .sort("PCHG", "USUBJID", descending=[True, False])
    )
    return best["TRT01P"].to_list(), np.clip(best["PCHG"].to_numpy(), -100, 100)


def truth_figure(t: dict) -> str:
    W, H = 960, 452
    trial = oncology()
    truth = trial.truth
    targets = truth["targets"]
    x0, x1, y0, y1 = 70, 556, 118, 392
    cycle, each = 18.0, 6.0
    still = 0

    css = ""
    body = heading(
        t, "Built to a target, reported as realized", "the truth manifest of an oncology study"
    )
    body.append(call(t, 32, 74, 13, "trial = " + ONCOLOGY))
    arms = ("Control", "Drug A")
    colors = {"Control": "steel", "Drug A": "ember"}
    # The legend
    lx = x0
    for arm in arms:
        body.append(
            f'<rect class="fade" x="{lx}" y="96" width="12" height="4" rx="2" fill="{t[colors[arm]]}"/>'
        )
        body.append(label(t, lx + 18, 101, arm, 12, "muted", cls="fade"))
        lx += 92

    states = [
        (key, ylabel, tte(trial, paramcd))
        for paramcd, key, ylabel in (
            ("OS", "overall_survival", "overall survival"),
            ("PFS", "progression_free_survival", "progression-free survival"),
        )
    ]
    horizon = 6 * math.ceil(
        max(float(time.max()) for _, _, d in states for time, _ in d.values()) / 6
    )
    sx = Scale(0, horizon, x0, x1)
    sy = Scale(0, 1, y1, y0)
    for k, (key, ylabel, data) in enumerate(states):
        name = f"state{k}"
        on = k * each
        if k == 0:
            # (The first state is the still picture, so it's showing as the cycle starts)
            css += keyframes(
                name,
                cycle,
                [
                    (0, "opacity: 1;"),
                    (each - 0.4, "opacity: 1;"),
                    (each, "opacity: 0;"),
                    (cycle - 0.4, "opacity: 0;"),
                    (cycle, "opacity: 1;"),
                ],
            )
        else:
            css += shown(name, cycle, [(on, (k + 1) * each - 0.4)], fade=0.4)
        hidden = "" if k == still else ' opacity="0"'
        parts = []
        for v in (0, 0.25, 0.5, 0.75, 1):
            yy = float(sy(v))
            parts.append(
                f'<line x1="{x0}" y1="{num(yy)}" x2="{x1}" y2="{num(yy)}" stroke="{t["grid"]}"/>'
            )
            parts.append(
                code(t, x0 - 8, yy + 4, 11, [(None, f"{v:.0%}")], t["faint"], ' text-anchor="end"')
            )
        for m in range(0, horizon + 1, 6):
            parts.append(
                code(
                    t,
                    float(sx(m)),
                    y1 + 18,
                    11,
                    [(None, str(m))],
                    t["faint"],
                    ' text-anchor="middle"',
                )
            )
        parts.append(label(t, x1, y1 + 36, "months", 11, "faint", ' text-anchor="end"'))
        parts.append(
            f'<text x="{x0 - 50}" y="{num((y0 + y1) / 2)}" font-size="11" fill="{t["faint"]}" text-anchor="middle" transform="rotate(-90 {x0 - 50} {num((y0 + y1) / 2)})">{escape(ylabel)}</text>'
        )
        for j, arm in enumerate(arms):
            time, event = data[arm]
            kx, ky, cx, cy = kaplan_meier(time, event)
            keep = kx <= horizon
            kx, ky = np.append(kx[keep], min(horizon, kx.max())), np.append(ky[keep], ky[keep][-1])
            c = t[colors[arm]]
            draw = f"curve{k}{j}"
            css += traced(
                draw,
                cycle,
                on + 0.3 + 0.2 * j,
                on + 2.0 + 0.2 * j,
                (k + 1) * each - 0.4 if k else cycle,
                fade=0.4,
            )
            parts.append(
                f'<path class="draw loop" pathLength="1" d="{steps(sx(kx), sy(ky))}" fill="none" stroke="{c}" stroke-width="2.4" '
                f'stroke-linejoin="round" {looped(draw, cycle)}/>'
            )
            ck = cx <= horizon
            ticks = "".join(
                f"M{num(float(sx(a)))},{num(float(sy(b)) - 3)} v6"
                for a, b in zip(cx[ck], cy[ck], strict=True)
            )
            parts.append(f'<path d="{ticks}" stroke="{c}" stroke-width="1" stroke-opacity="0.6"/>')
            median = truth[key]["by_arm"][arm]["km_median_months"]
            mx, my = float(sx(median)), float(sy(0.5))
            parts.append(
                f'<path d="M{num(x0)},{num(my)} H{num(mx)} V{y1}" fill="none" stroke="{c}" stroke-width="1.1" stroke-dasharray="3 3" stroke-opacity="0.8"/>'
            )
            parts.append(
                code(
                    t,
                    mx + 5,
                    y1 - 8 - 16 * j,
                    11.5,
                    [(colors[arm], f"{median:.1f} mo")],
                    extra=' font-weight="650"',
                )
            )
        body.append(f'<g class="loop"{hidden} {looped(name, cycle)}>' + "".join(parts) + "</g>")

    # The waterfall of best tumor shrinkage
    k = 2
    name = f"state{k}"
    css += shown(name, cycle, [(k * each, cycle - 0.4)], fade=0.4)
    arm_of, best = waterfall()
    wy = Scale(-100, 100, y1, y0)
    bw = (x1 - x0) / len(best)
    parts = []
    for v in (-100, -50, 0, 50, 100):
        yy = float(wy(v))
        parts.append(
            f'<line x1="{x0}" y1="{num(yy)}" x2="{x1}" y2="{num(yy)}" stroke="{t["grid"]}"/>'
        )
        parts.append(
            code(
                t,
                x0 - 8,
                yy + 4,
                11,
                [(None, signed(v, 0) + "%" if v else "0")],
                t["faint"],
                ' text-anchor="end"',
            )
        )
    for arm in arms:
        d = "".join(
            f"M{num(x0 + i * bw)},{num(float(wy(0)))} V{num(float(wy(v)))}"
            for i, (a, v) in enumerate(zip(arm_of, best, strict=True))
            if a == arm
        )
        parts.append(f'<path d="{d}" stroke="{t[colors[arm]]}" stroke-width="{num(bw * 0.8)}"/>')
    yy = float(wy(-30))
    parts.append(
        f'<line x1="{x0}" y1="{num(yy)}" x2="{x1}" y2="{num(yy)}" stroke="{t["ink"]}" stroke-opacity="0.5" stroke-dasharray="4 3"/>'
    )
    parts.append(label(t, x0 + 8, yy + 16, "−30%: partial response", 11, "muted"))
    parts.append(
        f'<text x="{x0 - 50}" y="{num((y0 + y1) / 2)}" font-size="11" fill="{t["faint"]}" text-anchor="middle" transform="rotate(-90 {x0 - 50} {num((y0 + y1) / 2)})">best change in tumor size</text>'
    )
    parts.append(
        label(
            t,
            x1,
            y1 + 36,
            f"{len(best)} subjects with a post-baseline scan",
            11,
            "faint",
            ' text-anchor="end"',
        )
    )
    body.append(f'<g class="loop" opacity="0" {looped(name, cycle)}>' + "".join(parts) + "</g>")

    # Target vs. realized, a card for each state
    os_, pfs = truth["overall_survival"], truth["progression_free_survival"]
    orr = truth["confirmed_orr"]
    cards = [
        (
            "Overall survival",
            [
                (
                    "hazard ratio",
                    f"{targets['os_hr']:.2f}",
                    f"{os_['stratified_cox_hr']['hr']:.2f}",
                ),
                (
                    "Control median",
                    f"{targets['os_median_months_control']:.1f} mo",
                    f"{os_['by_arm']['Control']['km_median_months']:.1f} mo",
                ),
            ],
            "95% CI {:.2f} to {:.2f}".format(*os_["stratified_cox_hr"]["ci95"]),
        ),
        (
            "Progression-free survival",
            [
                (
                    "hazard ratio",
                    f"{targets['pfs_hr']:.2f}",
                    f"{pfs['stratified_cox_hr']['hr']:.2f}",
                ),
                (
                    "Control median",
                    f"{targets['pfs_median_months_control']:.1f} mo",
                    f"{pfs['by_arm']['Control']['km_median_months']:.1f} mo",
                ),
            ],
            "95% CI {:.2f} to {:.2f}".format(*pfs["stratified_cox_hr"]["ci95"]),
        ),
        (
            "Confirmed response (RECIST 1.1)",
            [
                (
                    "Drug A",
                    f"{targets['confirmed_orr']['Drug A']:.0%}",
                    f"{orr['Drug A']['proportion']:.0%}",
                ),
                (
                    "Control",
                    f"{targets['confirmed_orr']['Control']:.0%}",
                    f"{orr['Control']['proportion']:.0%}",
                ),
            ],
            f"{orr['Drug A']['responders']} and {orr['Control']['responders']} responders",
        ),
    ]
    cx, cw, ch, cpitch, ctop = 604, 324, 98, 108, 104
    body.append(
        label(t, cx + 222, ctop - 8, "target", 11, "faint", ' text-anchor="end" class="fade"')
    )
    body.append(
        label(t, cx + cw - 16, ctop - 8, "realized", 11, "faint", ' text-anchor="end" class="fade"')
    )
    for k, (head, rows, note) in enumerate(cards):
        y = ctop + k * cpitch
        name = f"card{k}"
        span = [(k * each, (k + 1) * each - 0.4)]
        css += shown(name, cycle, span, fade=0.3)
        hidden = "" if k == still else ' opacity="0"'
        body.append(f'<g class="rise" style="--t:{0.3 + 0.1 * k:.1f}s">' + window(t, cx, y, cw, ch))
        body.append(
            f'<rect class="loop"{hidden} x="{cx}" y="{y}" width="{cw}" height="{ch}" rx="10" fill="{t["ember"]}" fill-opacity="0.06" '
            f'stroke="{t["ember"]}" stroke-width="1.6" {looped(name, cycle)}/>'
        )
        body.append(label(t, cx + 16, y + 24, head, 13.5, "ink", ' font-weight="650"'))
        for j, (what, target, realized) in enumerate(rows):
            ry = y + 50 + j * 22
            body.append(label(t, cx + 16, ry, what, 12))
            body.append(
                code(t, cx + 222, ry, 12.5, [(None, target)], t["muted"], ' text-anchor="end"')
            )
            body.append(
                code(
                    t,
                    cx + cw - 16,
                    ry,
                    12.5,
                    [("ember", realized)],
                    extra=' text-anchor="end" font-weight="700"',
                )
            )
        body.append(label(t, cx + cw - 16, y + ch - 8, note, 10.5, "faint", ' text-anchor="end"'))
        body.append("</g>")
    ohr = os_["stratified_cox_hr"]
    title = (
        f"The truth manifest of {ONCOLOGY}: Kaplan-Meier curves of overall and progression-free survival by arm, with "
        f"their medians, and a waterfall plot of each subject's best change in tumor size. Beside them, each target next "
        f"to what the study realized: an overall survival hazard ratio of {targets['os_hr']} (realized {ohr['hr']:.2f}, 95% CI "
        f"{ohr['ci95'][0]:.2f} to {ohr['ci95'][1]:.2f}), a control median of {targets['os_median_months_control']} months "
        f"({os_['by_arm']['Control']['km_median_months']:.1f}), a progression-free survival hazard ratio of {targets['pfs_hr']} "
        f"({pfs['stratified_cox_hr']['hr']:.2f}) and control median of {targets['pfs_median_months_control']} months "
        f"({pfs['by_arm']['Control']['km_median_months']:.1f}), and confirmed response rates of "
        f"{targets['confirmed_orr']['Drug A']:.0%} and {targets['confirmed_orr']['Control']:.0%} "
        f"({orr['Drug A']['proportion']:.0%} and {orr['Control']['proportion']:.0%})."
    )
    return svg(t, W, H, title, css, [], body)


# ── Seeded defects ───────────────────────────────────────────────────────────────────────────


@cache
def defect_rows():
    """One example of each injected defect type, with how many there are and what caught it."""
    study = dirty()
    manifest = study.defects
    counts = manifest.group_by("id", maintain_order=True).len()
    out = []
    for kind, n in counts.iter_rows():
        rows = manifest.filter(pl.col("id") == kind)
        # (A case-only CT difference shows how subtle a defect can be)
        if kind == "out_of_ct":
            subtle = rows.filter(
                pl.col("original").str.to_uppercase() == pl.col("injected").str.to_uppercase()
            )
            rows = subtle if subtle.height else rows
        r = rows.row(0, named=True)
        rules = []
        for part in r["expected"].split("; "):
            rule = part.split()[0]
            if rule not in rules:
                rules.append(rule)
        out.append(
            {
                "id": kind,
                "n": n,
                "where": f"{r['dataset']}.{r['variable']}",
                "original": r["original"] if r["original"] is not None else "null",
                "injected": r["injected"] if r["injected"] is not None else "null",
                "rules": rules,
            }
        )
    score = study.score(study.verify())
    return out, score


def defects(t: dict) -> str:
    W = 960
    rows, score = defect_rows()
    pitch = 34
    top = 150
    H = top + len(rows) * pitch + 36
    cycle = 15.0
    hold = cycle - 1.4
    first, every = 0.8, 0.55
    caught = first + len(rows) * every + 0.4
    scored = caught + len(rows) * 0.2 + 0.4

    css = ""
    body = heading(t, "Seeded defects, every one found", "a verified study, corrupted on purpose")
    body.append(
        call(
            t,
            32,
            74,
            13,
            'dirty = tf.study("parallel_continuous", n=300, seed=1, defects="realistic")',
        )
    )
    tx0, tx1 = 32, 708
    body.append(
        f'<g class="fade">{window(t, tx0, top - 50, tx1 - tx0, len(rows) * pitch + 60)}</g>'
    )
    cols = {"type": 48, "where": 220, "original": 322, "injected": 458, "caught": 576}
    for key, text in (
        ("type", "defect"),
        ("where", "variable"),
        ("original", "original"),
        ("injected", "injected"),
        ("caught", "found by"),
    ):
        body.append(
            label(
                t,
                cols[key],
                top - 26,
                text.upper(),
                10.5,
                "faint",
                ' font-weight="650" letter-spacing="1" class="fade"',
            )
        )
    for i, r in enumerate(rows):
        y = top + i * pitch
        if i:
            body.append(
                f'<line x1="{tx0 + 12}" y1="{y - 21}" x2="{tx1 - 12}" y2="{y - 21}" stroke="{t["border"]}"/>'
            )
        body.append(code(t, cols["type"], y, 11.5, [(None, r["id"])], extra=' font-weight="600"'))
        body.append(
            code(
                t,
                cols["type"] + 156,
                y,
                11,
                [(None, f"×{r['n']}")],
                t["faint"],
                ' text-anchor="end"',
            )
        )
        body.append(code(t, cols["where"], y, 11.5, [(None, r["where"])], t["muted"]))
        original = r["original"]
        body.append(code(t, cols["original"], y, 11.5, [(None, original)], t["muted"]))
        # The corruption: the original struck through, and the injected value
        on = first + i * every
        name = f"inject{i}"
        css += shown(name, cycle, [(on, hold)], fade=0.25)
        width = len(original) * 6.95
        body.append(
            f'<g class="loop" {looped(name, cycle)}>'
            f'<line x1="{cols["original"] - 2}" y1="{y - 4}" x2="{num(cols["original"] + width + 2)}" y2="{y - 4}" stroke="{t["crimson"]}" stroke-width="1.4"/>'
            + code(t, cols["injected"] - 22, y, 11.5, [(None, "→")], t["faint"])
            + f'<rect x="{cols["injected"] - 5}" y="{y - 14}" width="{num(len(r["injected"]) * 6.95 + 10)}" height="19" rx="4" fill="{t["crimson"]}" fill-opacity="0.12"/>'
            + code(
                t,
                cols["injected"],
                y,
                11.5,
                [("crimson", r["injected"])],
                extra=' font-weight="650"',
            )
            + "</g>"
        )
        # What found it
        name = f"caught{i}"
        css += shown(name, cycle, [(caught + i * 0.2, hold)], fade=0.2)
        body.append(
            f'<g class="loop" {looped(name, cycle)}>'
            f'<path d="M{cols["caught"]},{y - 4} l3.5,3.5 l6.5,-7" fill="none" stroke="{t["green"]}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>'
            + code(t, cols["caught"] + 16, y, 10.5, [(None, " ".join(r["rules"]))], t["green"])
            + "</g>"
        )

    # The score
    sx0, sw = 728, 200
    css += shown("score", cycle, [(scored, hold)], fade=0.4)
    sy0 = top - 50
    sh = len(rows) * pitch + 60
    body.append(f'<g class="loop" {looped("score", cycle)}>' + window(t, sx0, sy0, sw, sh))
    body.append(
        code(t, sx0 + 16, sy0 + 24, 10.5, [(None, "dirty.score(dirty.verify())")], t["muted"])
    )
    for k, (what, value, note) in enumerate(
        (
            ("recall", score.recall, f"{score.detected} of {score.injected} defects found"),
            ("precision", score.precision, f"{score.matched} of {score.findings} findings real"),
        )
    ):
        y = sy0 + 76 + k * 112
        body.append(label(t, sx0 + 16, y, what, 12.5))
        body.append(
            f'<text x="{sx0 + 16}" y="{y + 40}" font-size="38" font-weight="750" fill="{t["green"]}">{value:.0%}</text>'
        )
        body.append(label(t, sx0 + 16, y + 60, note, 11.5))
    body.append(
        label(
            t,
            sx0 + 16,
            sy0 + sh - 16,
            f"{len(rows)} defect types, realistic profile",
            10.5,
            "faint",
        )
    )
    body.append("</g>")
    title = (
        f'Seeded defects in dirty = tf.study("parallel_continuous", n=300, seed=1, defects="realistic"): one example of '
        f"each of the {len(rows)} defect types injected, "
        + "; ".join(
            f"{r['id']} (×{r['n']}), {r['where']} {r['original']} → {r['injected']}, found by {', '.join(r['rules'])}"
            for r in rows
        )
        + f". Then the score: recall {score.recall:.0%} ({score.detected} of {score.injected} defects) and precision "
        f"{score.precision:.0%} ({score.matched} of {score.findings} findings)."
    )
    return svg(t, W, H, title, css, [], body)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    SITE.mkdir(parents=True, exist_ok=True)
    for name, draw in (
        ("hero", hero),
        ("pipeline", pipeline),
        ("archetypes", archetypes),
        ("truth", truth_figure),
        ("defects", defects),
    ):
        for theme, t in THEMES.items():
            drawn = draw(t)
            for folder in (OUT, SITE) if name in ON_SITE else (OUT,):
                path = folder / f"{name}.{theme}.svg"
                path.write_text(drawn, encoding="utf-8")
                print(f"wrote {path.relative_to(ROOT)} ({path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()

"""Illustrated report: a two-lens tube with its clearances and the tolerance yield of the relay it holds."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from opticalagent_core.figure import SERIES, Figure, to_svg
from opticalagent_core.report import Svg, render

from . import __version__
from .assembly import Element, build
from .engines import RELAY_TOLERANCE, relay_study

REFERENCE = Path(__file__).resolve().parent / "reference"
COLOURS = {"cell": SERIES[0], "lens": SERIES[2], "ring": SERIES[3], "spacer": SERIES[6], "tube": SERIES[1]}


def section_figure(asm: dict) -> Svg:
    series = []
    for part in asm["parts"]:
        outline = part["profile"] + part["profile"][:1]
        series.append({"x": [p[1] for p in outline], "y": [p[0] for p in outline], "color": COLOURS[part["kind"]]})
    env = asm["beam"]["envelope"]
    series.append({"x": [p[0] for p in env], "y": [p[1] for p in env], "color": SERIES[7], "dash": True})
    return Svg(to_svg(Figure("Half section with the 1/e^2 beam radius (dashed)", "z (mm)", "r (mm)", series=series,
                             width=760.0)))


def histogram(title: str, values, limit: float, unit: str) -> Svg:
    n, edges = np.histogram(values, 40)
    bars = [{"x0": float(a), "x1": float(b), "y": int(k)} for k, a, b in zip(n, edges, edges[1:])]
    return Svg(to_svg(Figure(title, unit, "samples", bars=bars, vlines=[(limit, "limit")])))


def demo(out_dir: Path) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tube = json.loads((REFERENCE / "lens_tube_two_lenses.json").read_text(encoding="utf-8"))["inputs"]
    asm = build([Element(**e) for e in tube["lenses"]], tube["wavelength_nm"], tube["input_diameter_mm"])
    given = json.loads((REFERENCE / "relay_tolerance_fixed.json").read_text(encoding="utf-8"))["inputs"]
    x = {k: v["default"] for k, v in RELAY_TOLERANCE.inputs.items() if "default" in v} | given
    fixed, adjusted = relay_study(x), relay_study(x | {"focus_adjusted": True})
    keys = ("samples", "seed", "passed", "yield", "wilson95", "failure_counts")
    metric = fixed["sample_metrics"]
    sections = [("Lens tube", section_figure(asm)), ("Tube metrics", asm["metrics"]),
                ("Beam clearances (mm)", {c["name"]: c["distance_mm"] for c in asm["clearances"] if c["kind"] == "beam"}),
                ("Relay tolerances and limits", x),
                ("Yield, spacing as built", {k: fixed[k] for k in keys}),
                ("Yield, spacing adjusted for focus", {k: adjusted[k] for k in keys}),
                ("Defocus, spacing as built",
                 histogram("Defocus of the simulated relays", metric["defocus_waves"], x["max_defocus_waves"], "waves")),
                ("Pointing",
                 histogram("Pointing of the simulated relays", metric["pointing_mrad"], x["max_pointing_mrad"], "mrad"))]
    path = out_dir / "REPORT.html"
    path.write_text(render("OptoMechanicalDesigner demonstration", sections,
                           assumptions=["Synthetic lenses, tolerances and limits; no real part is described.",
                                        "The focus adjustment is ideal (no residual setting error)."],
                           validity=["envelope geometry, not a manufacturing drawing", "first-order thin-lens relay"],
                           reproducibility={"command": "python -m optomechanicaldesigner demo",
                                            "package_version": __version__}), encoding="utf-8", newline="\n")
    return path

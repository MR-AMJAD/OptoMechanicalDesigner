"""Synthetic two-lens afocal relay used to demonstrate tolerance analysis (first order, thin lenses).

A collimated Gaussian beam with its waist at lens 1 passes lens 1 (focal length f1), a spacing s and lens 2 (f2).
Lens decentres d1, d2 deflect the axial ray by d / f.  Metrics:

* ``output_diameter_mm``  1/e^2 beam diameter at lens 2;
* ``defocus_waves``       magnitude of the wavefront sag w^2 / (2 R) at the beam radius w, in waves;
* ``pointing_mrad``       magnitude of the output beam angle; for s = f1 + f2 it equals |d2 - d1| / f2.
"""
from __future__ import annotations

from opticalagent_core import gaussian as g


def evaluate(p: dict) -> dict:
    f1, f2, s = p["f1_mm"], p["f2_mm"], p["spacing_mm"]
    lam = g.nm_to_mm(p["wavelength_nm"])
    q = g.lens(g.propagate(g.lens(g.q_at_waist(p["input_diameter_mm"] / 2, lam), f1), s), f2)
    w = g.radius(q, lam)
    u = p["decentre_1_mm"] / f1
    u -= (s * u - p["decentre_2_mm"]) / f2
    return {"output_diameter_mm": 2 * w, "defocus_waves": abs(w * w * g.curvature(q) / (2 * lam)),
            "pointing_mrad": 1e3 * abs(u)}


def focus(p: dict) -> dict:
    """Compensator: the spacing is set to the afocal value of the actual focal lengths."""
    return p | {"spacing_mm": p["f1_mm"] + p["f2_mm"]}

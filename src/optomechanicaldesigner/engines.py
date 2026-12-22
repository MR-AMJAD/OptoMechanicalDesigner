"""Typed engines of this package (inputs with units and defaults, plain-data outputs)."""
from __future__ import annotations

from dataclasses import fields

from opticalagent_core.registry import EngineSpec, optional, required

from . import assembly, relay
from .lenscell import LensCell, summary
from .montecarlo import Toleranced, recompute_yield, run


def run_lenscell(x: dict) -> dict:
    return summary(LensCell(**{k: v for k, v in x.items() if k in {f.name for f in fields(LensCell)}}))


LENS_CELL = EngineSpec("lens_cell", "Parametric lens cell geometry", run_lenscell,
            {"lens_diameter_mm": required("mm"), "lens_edge_thickness_mm": optional("mm", 4.0),
             "wall_mm": optional("mm", 2.5), "seat_lip_mm": optional("mm", 1.0)},
            ("dimensions", "volume", "mass"), ("solid of revolution",))


def run_lens_tube(x: dict) -> dict:
    lenses = [assembly.Element(**e) for e in x["lenses"]]
    a = assembly.build(lenses, x["wavelength_nm"], x["input_diameter_mm"], min_clearance_mm=x["min_clearance_mm"])
    return {"metrics": a["metrics"], "ok": a["ok"],
            "clearances": [{k: c[k] for k in ("name", "distance_mm", "state")} for c in a["clearances"]],
            "parts": [{k: p[k] for k in ("id", "label", "volume_mm3", "mass_g")} for p in a["parts"]]}


LENS_TUBE = EngineSpec("lens_tube", "Coaxial lens tube: parts, clearances and mass", run_lens_tube,
            {"lenses": required("mm"), "wavelength_nm": required("nm"), "input_diameter_mm": required("mm"),
             "min_clearance_mm": optional("mm", 0.5)},
            ("metrics", "clearances", "parts"),
            ("solids of revolution", "lenses are equi-curved envelopes", "threads modelled as plain cylinders"),
            ("numpy",))


def relay_study(x: dict) -> dict:
    """Monte Carlo result including every sample."""
    rel = x["focal_tolerance_rel"]
    params = [Toleranced("f1_mm", x["f1_mm"], abs(x["f1_mm"]) * rel, unit="mm"),
              Toleranced("f2_mm", x["f2_mm"], abs(x["f2_mm"]) * rel, unit="mm"),
              Toleranced("spacing_mm", x["f1_mm"] + x["f2_mm"], x["spacing_tolerance_mm"], unit="mm"),
              Toleranced("decentre_1_mm", 0.0, x["decentre_tolerance_mm"], unit="mm"),
              Toleranced("decentre_2_mm", 0.0, x["decentre_tolerance_mm"], unit="mm")]
    fixed = {"wavelength_nm": x["wavelength_nm"], "input_diameter_mm": x["input_diameter_mm"]}
    limits = {"defocus_waves": (None, x["max_defocus_waves"]), "pointing_mrad": (None, x["max_pointing_mrad"])}
    return run(relay.evaluate, params, limits, x["samples"], x["seed"], fixed,
               relay.focus if x["focus_adjusted"] else None)


def run_relay_tolerance(x: dict) -> dict:
    r = relay_study(x)
    r["recomputed"] = recompute_yield(r)
    for k in ("sample_values", "sample_metrics", "sample_pass"):
        r.pop(k)
    return r


RELAY_TOLERANCE = EngineSpec("relay_tolerance", "Monte Carlo yield of a synthetic two-lens relay", run_relay_tolerance,
            {"wavelength_nm": required("nm"), "input_diameter_mm": required("mm"), "f1_mm": required("mm"),
             "f2_mm": required("mm"), "focal_tolerance_rel": optional("", 0.01),
             "spacing_tolerance_mm": optional("mm", 0.2), "decentre_tolerance_mm": optional("mm", 0.05),
             "max_defocus_waves": optional("", 0.1), "max_pointing_mrad": optional("mrad", 0.5),
             "focus_adjusted": optional("", False), "samples": optional("", 2000), "seed": optional("", 7)},
            ("yield", "wilson95", "failure counts"),
            ("first-order thin lenses", "tolerances are assumptions", "independent normal distributions"), ("numpy",))


ENGINES = (LENS_CELL, LENS_TUBE, RELAY_TOLERANCE)

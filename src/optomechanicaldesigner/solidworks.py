"""SOLIDWORKS adapter contract (optional; requires the user's own licensed installation).

The public package describes parts as typed parameter sets (for example ``optomechanicaldesigner.lenscell.LensCell``) and
exports neutral STEP geometry through CadQuery.  This module produces the parameter table a native-CAD session needs
(named driving dimensions with units) and checks a returned measurement record against the analytic geometry.  It
never starts the application, never reads or writes vendor files and ships no vendor templates.
"""
from __future__ import annotations

from .lenscell import LensCell, pappus_volume

TOOL = "SOLIDWORKS"
PROGIDS = ("SldWorks.Application",)


def driving_dimensions(cell: LensCell) -> list[dict]:
    return [
        {"name": "D_bore", "value_mm": 2 * cell.bore_radius},
        {"name": "D_aperture", "value_mm": 2 * cell.aperture_radius},
        {"name": "D_outer", "value_mm": 2 * cell.outer_radius},
        {"name": "L_total", "value_mm": cell.length},
        {"name": "L_seat", "value_mm": cell.seat_depth_mm},
        {"name": "L_lens", "value_mm": cell.lens_edge_thickness_mm},
        {"name": "D_thread", "value_mm": 2 * (cell.bore_radius + cell.ring_thread_depth_mm)},
    ]


def check_record(cell: LensCell, record: dict, rel_tol: float = 1e-6) -> dict:
    """Compare a user-supplied native-CAD measurement record {'volume_mm3': ...} with the analytic volume."""
    v_an = pappus_volume(cell.profile())
    v = float(record["volume_mm3"])
    rel = abs(v / v_an - 1)
    return {"volume_analytic_mm3": v_an, "volume_record_mm3": v, "relative_difference": rel, "pass": rel <= rel_tol}

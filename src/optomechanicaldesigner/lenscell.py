"""Parametric lens cell (barrel with seat shoulder and retaining-ring thread), analytic geometry and optional STEP.

The cell is a solid of revolution.  Its half cross-section is a closed polygon in (r, z) built from the parameters;
volume and mass follow from Pappus' theorem applied to the polygon (exact for straight-edged profiles), so every CAD
export can be checked against an independent analytic value.  CadQuery is optional: ``export_step`` raises
``CadUnavailable`` when it is not installed.  Default material properties are generic (aluminium 2.70 g/cm^3).
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass


class CadUnavailable(RuntimeError):
    pass


@dataclass(frozen=True)
class LensCell:
    lens_diameter_mm: float = 25.4
    lens_edge_thickness_mm: float = 4.0
    radial_clearance_mm: float = 0.05
    seat_lip_mm: float = 1.0                 # radial width of the shoulder supporting the lens
    seat_depth_mm: float = 2.0               # axial thickness of the shoulder
    wall_mm: float = 2.5
    ring_thread_length_mm: float = 4.0       # axial length reserved for the retaining ring
    ring_thread_depth_mm: float = 0.6        # radial thread depth (modelled as a plain counterbore)
    density_g_cm3: float = 2.70
    min_wall_mm: float = 1.0

    def validate(self) -> list[str]:
        errs = [f"{k} must be positive" for k, v in asdict(self).items() if not (math.isfinite(v) and v > 0)]
        if self.seat_lip_mm >= self.lens_diameter_mm / 2:
            errs.append("seat lip larger than the lens radius")
        if self.wall_mm - self.ring_thread_depth_mm < self.min_wall_mm:
            errs.append(f"wall under the thread {self.wall_mm - self.ring_thread_depth_mm:.2f} mm < minimum "
                        f"{self.min_wall_mm:.2f} mm")
        return errs

    # derived dimensions -------------------------------------------------------------------------------------------
    @property
    def bore_radius(self) -> float:
        return self.lens_diameter_mm / 2 + self.radial_clearance_mm

    @property
    def aperture_radius(self) -> float:
        return self.lens_diameter_mm / 2 - self.seat_lip_mm

    @property
    def outer_radius(self) -> float:
        return self.bore_radius + self.wall_mm

    @property
    def length(self) -> float:
        return self.seat_depth_mm + self.lens_edge_thickness_mm + self.ring_thread_length_mm

    def profile(self) -> list[tuple[float, float]]:
        """Closed (r, z) polygon, counter-clockwise; z = 0 at the shoulder face away from the lens."""
        ra, rb, ro = self.aperture_radius, self.bore_radius, self.outer_radius
        rt = rb + self.ring_thread_depth_mm
        z1 = self.seat_depth_mm
        z2 = z1 + self.lens_edge_thickness_mm
        z3 = self.length
        return [(ra, 0.0), (ro, 0.0), (ro, z3), (rt, z3), (rt, z2), (rb, z2), (rb, z1), (ra, z1)]


def pappus_volume(profile: list[tuple[float, float]]) -> float:
    """Volume (mm^3) of the solid swept by a closed polygon in (r, z) about the z axis: 2 pi * A * r_centroid."""
    a = 0.0
    cr = 0.0
    n = len(profile)
    for i in range(n):
        r0, z0 = profile[i]
        r1, z1 = profile[(i + 1) % n]
        cross = r0 * z1 - r1 * z0
        a += cross
        cr += (r0 + r1) * cross
    a *= 0.5
    cr /= 6.0
    return abs(2 * math.pi * cr)


def summary(cell: LensCell) -> dict:
    errs = cell.validate()
    v = pappus_volume(cell.profile())
    return {"valid": not errs, "errors": errs, "bore_diameter_mm": 2 * cell.bore_radius,
            "clear_aperture_diameter_mm": 2 * cell.aperture_radius, "outer_diameter_mm": 2 * cell.outer_radius,
            "length_mm": cell.length, "volume_mm3": v, "mass_g": v * 1e-3 * cell.density_g_cm3,
            "profile_rz_mm": cell.profile(), "parameters": asdict(cell),
            "model": "solid of revolution; thread modelled as a plain counterbore"}


def cadquery_available() -> bool:
    try:
        import cadquery  # noqa: F401
        return True
    except Exception:
        return False


def export_step(cell: LensCell, path) -> dict:
    """Revolve the profile with CadQuery and write a STEP file; returns the CAD and analytic volumes."""
    try:
        import cadquery as cq
    except Exception as exc:  # pragma: no cover - optional dependency
        raise CadUnavailable("CadQuery is not installed; install the 'cad' extra") from exc
    errs = cell.validate()
    if errs:
        raise ValueError("; ".join(errs))
    pts = cell.profile()
    solid = cq.Workplane("XZ").polyline(pts).close().revolve(360, (0, 0, 0), (0, 1, 0))
    cq.exporters.export(solid, str(path))
    v_cad = solid.val().Volume()
    v_an = pappus_volume(pts)
    return {"path": str(path), "volume_cad_mm3": v_cad, "volume_analytic_mm3": v_an,
            "relative_difference": abs(v_cad / v_an - 1)}

"""Coaxial lens-tube assembly built from parametric lens cells: geometry, clearances and optional CAD verification.

Every part is a solid of revolution given by a closed (r, z) polygon.  For coaxial solids of revolution the smallest
distance between two parts equals the smallest distance between their polygons in one half-plane, so clearances and
interferences follow exactly from plane geometry (curved lens faces are polylines with a stated chord error).
Volumes come from Pappus' theorem.  When CadQuery is installed, ``cad_check`` revolves the same polygons into B-rep
solids and compares volumes and distances independently, and ``export_step`` writes the assembly as STEP.

Lens faces are equi-curved spheres from the thin-lens relation R = 2 (n - 1) f; a real lens has its own radii, centre
thickness and principal planes, so these solids are envelopes for packaging studies, not manufacturing geometry.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from opticalagent_core import gaussian as g
from .lenscell import CadUnavailable, LensCell, pappus_volume

FACE_SEGMENTS = 32
CONTACT_TOL = 1e-6
CONTACT_LABEL = 1e-3          # gaps up to 1 um (chord error of the faceted lens faces) are listed as contact
LENS_DENSITY = 2.5


@dataclass(frozen=True)
class Element:
    label: str
    f_mm: float
    diameter_mm: float
    edge_mm: float = 4.0
    gap_after_mm: float = 0.0      # distance between lens mid-planes (thin-lens spacing)


def _face(radius: float, semi: float, z_edge: float, sign: float) -> list[tuple[float, float]]:
    """Points (r, z) from the edge to the axis of a face displaced by sign * sag at the centre."""
    pts = []
    s_edge = radius - math.sqrt(radius * radius - semi * semi)
    for i in range(FACE_SEGMENTS + 1):
        r = semi * (1 - i / FACE_SEGMENTS)
        s = radius - math.sqrt(radius * radius - r * r)
        pts.append((r, z_edge + sign * (s_edge - s)))
    return pts


def _segments(poly):
    p = np.asarray(poly, float)
    return p, np.roll(p, -1, axis=0)


def _point_segment(p, a, b):
    d = b - a
    length2 = np.maximum((d * d).sum(-1), 1e-300)
    t = np.clip(((p[:, None, :] - a[None]) * d[None]).sum(-1) / length2, 0, 1)
    q = a[None] + t[..., None] * d[None]
    return np.hypot(*(p[:, None, :] - q).transpose(2, 0, 1)), q


def _inside(p, poly) -> np.ndarray:
    a, b = _segments(poly)
    x, y = p[:, 0:1], p[:, 1:2]
    cond = (a[None, :, 1] > y) != (b[None, :, 1] > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = (b[None, :, 0] - a[None, :, 0]) * (y - a[None, :, 1]) / (b[None, :, 1] - a[None, :, 1]) + a[None, :, 0]
        hit = cond & (x < xi)
    return (np.sum(hit, axis=1) % 2) == 1


def polygon_distance(pa, pb) -> dict:
    """Signed separation of two polygons: > 0 distance, 0 contact, < 0 penetration depth; with the closest points."""
    A0, A1 = _segments(pa)
    B0, B1 = _segments(pb)

    def dense(a, b):
        return np.concatenate([a + (b - a) * t for t in (0.0, 0.25, 0.5, 0.75)])
    worst, where = 0.0, None
    for P, other, s0, s1 in ((dense(A0, A1), pb, B0, B1), (dense(B0, B1), pa, A0, A1)):
        ins = _inside(P, other)
        if ins.any():
            d, q = _point_segment(P[ins], s0, s1)
            k = d.min(1)
            i = int(np.argmax(k))
            if k[i] > max(worst, CONTACT_TOL):
                worst, where = float(k[i]), [P[ins][i].tolist(), q[i, int(np.argmin(d[i]))].tolist()]
    if where:
        return {"distance_mm": -worst, "points": where}
    best, pts = math.inf, None
    for P, s0, s1 in ((A0, B0, B1), (B0, A0, A1)):
        d, q = _point_segment(P, s0, s1)
        i, j = np.unravel_index(int(np.argmin(d)), d.shape)
        if d[i, j] < best:
            best, pts = float(d[i, j]), [P[i].tolist(), q[i, j].tolist()]
    return {"distance_mm": 0.0 if best < CONTACT_TOL else best, "points": pts}


def _cells(elements, index, wall_mm, seat_lip_mm, radial_clearance_mm, density):
    """Lens and cell data per element; raises ValueError listing every impossible lens or cell."""
    cells, errors = [], []
    od = max(e.diameter_mm for e in elements) / 2 + radial_clearance_mm + wall_mm
    for e in elements:
        semi = e.diameter_mm / 2
        R = 2 * (index - 1) * abs(e.f_mm)
        if R <= semi:
            errors.append(f"{e.label}: face radius {R:.2f} mm does not cover a {e.diameter_mm:g} mm lens "
                          "(focal length too short for this diameter)")
            continue
        sag = R - math.sqrt(R * R - semi * semi)
        centre = e.edge_mm + (2 * sag if e.f_mm > 0 else -2 * sag)
        if centre < 0.8:
            errors.append(f"{e.label}: centre thickness {centre:.2f} mm is below 0.8 mm; increase the edge thickness")
            continue
        cell = LensCell(lens_diameter_mm=e.diameter_mm, lens_edge_thickness_mm=e.edge_mm,
                        radial_clearance_mm=radial_clearance_mm, seat_lip_mm=seat_lip_mm,
                        wall_mm=od - semi - radial_clearance_mm, density_g_cm3=density)
        errors += [f"{e.label}: {m}" for m in cell.validate()]
        cells.append((e, cell, R, sag))
    if errors:
        raise ValueError("; ".join(errors))
    return od, cells


def _envelope(elements, wavelength_nm, input_diameter_mm, z_start, z_end):
    """Gaussian 1/e^2 radius through thin lenses at the lens mid-planes (waist at the start plane)."""
    lam = g.nm_to_mm(wavelength_nm)
    q = g.q_at_waist(input_diameter_mm / 2, lam)
    planes = [0.0]
    for e in elements[:-1]:
        planes.append(planes[-1] + e.gap_after_mm)
    env, z = [], z_start
    for i, zt in enumerate(planes + [z_end]):
        for j in range(25):
            d = (zt - z) * j / 24
            env.append([z + d, g.radius(g.propagate(q, d), lam)])
        q = g.propagate(q, zt - z)
        z = zt
        if i < len(elements):
            q = g.lens(q, elements[i].f_mm)
    return env


def build(elements: list[Element], wavelength_nm: float, input_diameter_mm: float, index: float = 1.5,
          wall_mm: float = 2.5, seat_lip_mm: float = 1.0, radial_clearance_mm: float = 0.05,
          tube_clearance_mm: float = 0.05, tube_wall_mm: float = 2.5, beam_factor: float = 1.5,
          min_clearance_mm: float = 0.5, density_g_cm3: float = 2.70, lead_mm: float = 20.0) -> dict:
    """Geometry of all parts, clearance table and mass budget.  Raises ValueError with the reason when impossible."""
    if not elements:
        raise ValueError("at least one lens is needed")
    od, cells = _cells(elements, index, wall_mm, seat_lip_mm, radial_clearance_mm, density_g_cm3)
    parts, spans, z_mid = [], [], 0.0

    def add(pid, kind, label, group, poly, density):
        v = pappus_volume(poly)
        parts.append({"id": pid, "kind": kind, "label": label, "group": group, "profile": [list(p) for p in poly],
                      "volume_mm3": v, "mass_g": v * 1e-3 * density})
    for k, (e, cell, R, sag) in enumerate(cells, 1):
        semi, ra = e.diameter_mm / 2, cell.aperture_radius
        shift = sag - (R - math.sqrt(R * R - ra * ra)) if e.f_mm > 0 else 0.0   # convex: rests on the seat corner
        z1 = cell.seat_depth_mm + shift               # start of the lens edge in the cell frame
        z0 = z_mid - (z1 + e.edge_mm / 2)             # cell origin that puts the lens mid-plane at z_mid
        sgn = 1.0 if e.f_mm > 0 else -1.0
        front = _face(R, semi, z0 + z1, -sgn)
        back = _face(R, semi, z0 + z1 + e.edge_mm, sgn)
        ring_z = z0 + z1 + e.edge_mm + shift
        ring_ro = cell.bore_radius + cell.ring_thread_depth_mm - 0.05
        ring_len = min(2.5, z0 + cell.length - ring_z)
        if ring_len < 1.0:
            raise ValueError(f"{e.label}: only {ring_len:.2f} mm is left for the retaining ring")
        add(f"cell{k}", "cell", f"Cell {k}", k, [(r, z + z0) for r, z in cell.profile()], density_g_cm3)
        add(f"lens{k}", "lens", e.label, k, front[::-1] + back, LENS_DENSITY)
        add(f"ring{k}", "ring", f"Retaining ring {k}", k,
            [(ra, ring_z), (ring_ro, ring_z), (ring_ro, ring_z + ring_len), (ra, ring_z + ring_len)], density_g_cm3)
        spans.append((z0, z0 + cell.length))
        z_mid += e.gap_after_mm
    for i in range(len(spans) - 1):
        a, b = spans[i][1], spans[i + 1][0]
        if b - a < 0.5:
            raise ValueError(f"cells {i + 1} and {i + 2} leave {b - a:.2f} mm for the spacer (0.5 mm needed): the lens "
                             "spacing is too short for this mechanical design")
        add(f"spacer{i + 1}", "spacer", f"Spacer {i + 1}", 0,
            [(od - wall_mm, a), (od, a), (od, b), (od - wall_mm, b)], density_g_cm3)
    rt, za, zb = od + tube_clearance_mm, spans[0][0], spans[-1][1]
    add("tube", "tube", "Lens tube", 0, [(rt, za), (rt + tube_wall_mm, za), (rt + tube_wall_mm, zb), (rt, zb)],
        density_g_cm3)
    env = _envelope(elements, wavelength_nm, input_diameter_mm, za - lead_mm, zb + lead_mm)
    beam = [[0.0, env[0][0]]] + [[beam_factor * w, z] for z, w in env] + [[0.0, env[-1][0]]]
    clear = []
    for i, a in enumerate(parts):
        for b in parts[i + 1:]:
            r = polygon_distance(a["profile"], b["profile"])
            d = r["distance_mm"]
            if d <= 5.0:
                clear.append({"a": a["id"], "b": b["id"], "name": f"{a['label']} / {b['label']}", "distance_mm": d,
                              "state": "interference" if d < 0 else ("contact" if d <= CONTACT_LABEL else "clear"),
                              "points": r["points"], "kind": "part"})
    beam_rows = []
    for a in parts:
        if a["kind"] == "lens":          # the beam passes through the glass: margin to the lens edge
            semi = max(p[0] for p in a["profile"])
            zs = [p[1] for p in a["profile"]]
            zc = 0.5 * (min(zs) + max(zs))
            r_beam = beam_factor * float(np.interp(zc, [p[0] for p in env], [p[1] for p in env]))
            d, pts = semi - r_beam, [[semi, zc], [r_beam, zc]]
        else:
            r = polygon_distance(a["profile"], beam)
            d, pts = r["distance_mm"], r["points"]
        beam_rows.append({"a": a["id"], "b": "beam", "name": f"{a['label']} / beam envelope", "distance_mm": d,
                          "state": "clipping" if d <= 0 else ("tight" if d < min_clearance_mm else "clear"),
                          "points": pts, "kind": "beam"})
    chord = max(R - math.sqrt(R * R - (e.diameter_mm / 4 / FACE_SEGMENTS) ** 2) for e, _, R, _ in cells)
    worst = min(r["distance_mm"] for r in beam_rows)
    n_bad = sum(r["state"] == "interference" for r in clear)
    return {"parts": parts, "beam": {"envelope": env, "factor": beam_factor, "profile": beam},
            "clearances": sorted(beam_rows, key=lambda r: r["distance_mm"])
            + sorted(clear, key=lambda r: r["distance_mm"]),
            "metrics": {"length_mm": zb - za, "outer_diameter_mm": 2 * (rt + tube_wall_mm), "cell_diameter_mm": 2 * od,
                        "mass_metal_g": sum(p["mass_g"] for p in parts if p["kind"] != "lens"),
                        "mass_total_g": sum(p["mass_g"] for p in parts), "parts": len(parts),
                        "min_beam_clearance_mm": worst, "interferences": n_bad,
                        "lens_face_chord_error_um": 1e3 * chord},
            "min_clearance_mm": min_clearance_mm, "ok": n_bad == 0 and worst >= min_clearance_mm}


def _solids(asm: dict):
    try:
        import cadquery as cq
    except Exception as exc:  # optional dependency
        raise CadUnavailable("CadQuery is not installed; install the 'cad' extra") from exc
    out = {}
    for p in asm["parts"]:
        pts = [tuple(v) for v in p["profile"]]
        pts = [q for i, q in enumerate(pts) if i == 0 or math.dist(q, pts[i - 1]) > 1e-9]
        out[p["id"]] = cq.Workplane("XZ").polyline(pts).close().revolve(360, (0, 0, 0), (0, 1, 0)).val()
    return cq, out


def cad_check(asm: dict) -> dict:
    """Independent B-rep check: volume of every part and distance of every listed part pair."""
    _, solids = _solids(asm)
    vol = []
    for p in asm["parts"]:
        v = solids[p["id"]].Volume()
        vol.append({"part": p["label"], "analytic_mm3": p["volume_mm3"], "cad_mm3": v,
                    "rel_diff": abs(v / p["volume_mm3"] - 1)})
    dist = []
    for c in asm["clearances"]:
        if c["kind"] == "part":
            d = solids[c["a"]].distance(solids[c["b"]])
            dist.append({"pair": c["name"], "analytic_mm": c["distance_mm"], "cad_mm": d,
                         "abs_diff_mm": abs(max(c["distance_mm"], 0.0) - d)})
    return {"volumes": vol, "distances": dist, "max_volume_rel_diff": max(v["rel_diff"] for v in vol),
            "max_distance_diff_mm": max((d["abs_diff_mm"] for d in dist), default=0.0),
            "pass": all(v["rel_diff"] < 1e-6 for v in vol) and all(d["abs_diff_mm"] < 1e-5 for d in dist)}


def export_step(asm: dict, path) -> None:
    cq, solids = _solids(asm)
    a = cq.Assembly(name="lens_tube")
    for p in asm["parts"]:
        a.add(solids[p["id"]], name=p["id"])
    a.export(str(path), exportType="STEP")

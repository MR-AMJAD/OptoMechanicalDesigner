"""Figures of the README, calculated with the installed package.   python docs/figures/readme_figures.py

Needs matplotlib and the 'cad' extra: the assembly is drawn from the CadQuery solids that the package builds and exports.
"""
from pathlib import Path

import cadquery as cq
import numpy as np
import vtk
from optomechanicaldesigner.assembly import Element, _solids, build, cad_check
from optomechanicaldesigner.engines import RELAY_TOLERANCE, relay_study
from style import BAD, INK, LINE, MUTED, SERIES, SURFACE, figure, plt, save
from vtk.util.numpy_support import vtk_to_numpy

OUT = Path(__file__).resolve().parents[1] / "images"
ACCENT = "#e76624"
METAL = {"tube": (0.36, 0.42, 0.48), "cell": (0.91, 0.40, 0.14), "ring": (0.95, 0.72, 0.25), "spacer": (0.62, 0.68, 0.74), "lens": (0.55, 0.80, 1.0)}
LENSES = [Element("Lens 1", 50.0, 25.4, gap_after_mm=150.0), Element("Lens 2", 100.0, 25.4)]
RELAY = {k: v["default"] for k, v in RELAY_TOLERANCE.inputs.items() if "default" in v} | dict(
    wavelength_nm=1064.0, input_diameter_mm=3.0, f1_mm=50.0, f2_mm=100.0, samples=20000, seed=7)


def actor(shape, color, opacity=1.0):
    pts, tri = shape.tessellate(0.02, 0.08)
    p, c = vtk.vtkPoints(), vtk.vtkCellArray()
    for v in pts:
        p.InsertNextPoint(v.x, v.y, v.z)
    for t in tri:
        c.InsertNextCell(3)
        for i in t:
            c.InsertCellPoint(i)
    data = vtk.vtkPolyData()
    data.SetPoints(p)
    data.SetPolys(c)
    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(data)
    normals.SetFeatureAngle(30)
    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputConnection(normals.GetOutputPort())
    a = vtk.vtkActor()
    a.SetMapper(mapper)
    q = a.GetProperty()
    q.SetColor(*color)
    q.SetOpacity(opacity)
    q.SetAmbient(0.22)
    q.SetDiffuse(0.75)
    q.SetSpecular(0.35)
    q.SetSpecularPower(30)
    return a


def render(asm, width=2000, height=760, turns=(0,)):
    """Images of the assembly, turned about the vertical axis, with a quarter of every metal part cut away; lenses and beam are complete."""
    _, solids = _solids(asm)
    cutter = cq.Workplane("XY").box(400, 400, 1000, centered=(False, False, True)).translate((-400, 0, 0)).val()
    ren = vtk.vtkRenderer()
    ren.SetBackground(*(int(SURFACE[i:i + 2], 16) / 255 for i in (1, 3, 5)))
    for p in asm["parts"]:
        s = solids[p["id"]]
        glass = p["kind"] == "lens"
        ren.AddActor(actor(s if glass else s.cut(cutter), METAL[p["kind"]], 0.5 if glass else 1.0))
    env = [(w, z) for z, w in asm["beam"]["envelope"]]
    env = [q for i, q in enumerate(env) if i == 0 or q[1] - env[i - 1][1] > 1e-9]
    beam = cq.Workplane("XZ").polyline([(0, env[0][1]), *env, (0, env[-1][1])]).close().revolve(360, (0, 0, 0), (0, 1, 0)).val()
    ren.AddActor(actor(beam, (0.92, 0.25, 0.25), 0.75))
    win = vtk.vtkRenderWindow()
    win.SetOffScreenRendering(1)
    win.SetMultiSamples(8)
    win.SetAlphaBitPlanes(1)
    win.SetSize(width, height)
    win.AddRenderer(ren)
    ren.SetUseDepthPeeling(1)
    ren.SetMaximumNumberOfPeels(20)
    cam = ren.GetActiveCamera()
    mid = 0.5 * (env[0][1] + env[-1][1])
    cam.SetFocalPoint(0, 0, mid)
    cam.SetPosition(-150, 75, mid - 62)
    cam.SetViewUp(0, 1, 0)
    cam.ParallelProjectionOn()
    ren.ResetCamera()
    cam.SetParallelScale(38)
    ren.ResetCameraClippingRange()
    kit = vtk.vtkLightKit()
    kit.AddLightsToRenderer(ren)
    images, now = [], 0
    for angle in turns:
        cam.Azimuth(angle - now)
        now = angle
        ren.ResetCameraClippingRange()
        win.Render()
        grab = vtk.vtkWindowToImageFilter()
        grab.SetInput(win)
        grab.ReadFrontBufferOff()
        grab.Update()
        img = grab.GetOutput()
        w, h, _ = img.GetDimensions()
        images.append(vtk_to_numpy(img.GetPointData().GetScalars()).reshape(h, w, -1)[::-1, :, :3].copy())
    return images


def hero():
    asm = build(LENSES, wavelength_nm=1064, input_diameter_mm=3.0)
    k, check = asm["metrics"], cad_check(asm)
    if not (check["pass"] and asm["ok"]):
        raise SystemExit("the CAD check or a clearance failed")
    fixed, adjusted = relay_study(RELAY), relay_study(RELAY | {"focus_adjusted": True})
    fig = figure(6.6, "From lens data to a mount that can be checked",
                 "Two-lens relay, f = 50 mm and 100 mm: CAD solids generated from parameters, one quarter cut away", ACCENT)
    ax = fig.add_axes((0.02, 0.45, 0.96, 0.44))
    ax.imshow(render(asm)[0])
    ax.axis("off")
    x = 0.034
    for part, name in (("tube", "tube"), ("cell", "lens cell"), ("ring", "retaining ring"), ("spacer", "spacer"), ("lens", "lens"), (None, "laser beam")):
        fig.text(x, 0.425, "■", color=METAL[part] if part else (0.92, 0.25, 0.25), fontsize=11)
        fig.text(x + 0.018, 0.427, name, fontsize=9.5, color=INK)
        x += 0.036 + 0.0066 * len(name)
    fig.text(0.966, 0.427, f"{k['parts']} parts, {k['length_mm']:.1f} mm long, {k['mass_total_g']:.0f} g, beam clearance {k['min_beam_clearance_mm']:.2f} mm",
             ha="right", fontsize=9.5, color=MUTED)
    grid = fig.add_gridspec(1, 3, left=0.065, right=0.975, top=0.345, bottom=0.085, wspace=0.28)
    for i, (key, name, unit, limit) in enumerate((("defocus_waves", "Defocus, as built", "waves", RELAY["max_defocus_waves"]),
                                                  ("pointing_mrad", "Pointing error", "mrad", RELAY["max_pointing_mrad"]))):
        ax, v = fig.add_subplot(grid[i]), np.asarray(fixed["sample_metrics"][key])
        n, e = np.histogram(v, np.arange(0, np.quantile(v, 0.999), limit / 8))
        ax.bar(e[:-1], n / v.size * 100, np.diff(e) * 0.88, align="edge", color=[SERIES[0] if a < limit - 1e-9 else BAD for a in e[:-1]])
        ax.axvline(limit, color=INK, lw=1.2, ls=(0, (4, 3)))
        ax.text(limit, ax.get_ylim()[1], "  limit", va="top", fontsize=9)
        ax.set(title=name, xlabel=unit, ylabel="simulated builds (%)" if i == 0 else "")
    ax = fig.add_subplot(grid[2])
    for y, (name, r) in enumerate((("spacing\nas built", fixed), ("focus\nadjusted", adjusted))):
        ax.barh(y, r["yield"] * 100, 0.5, color=SERIES[0])
        ax.text(r["yield"] * 100 - 3, y, f"{r['yield']:.1%}", va="center", ha="right", color="white", fontweight="bold")
    ax.set(title="Yield, 20 000 builds", xlabel="builds inside both limits (%)", xlim=(0, 100), yticks=[0, 1])
    ax.set_yticklabels(["spacing\nas built", "focus\nadjusted"])
    ax.invert_yaxis()
    save(fig, OUT / "hero.png")
    print("max volume difference", check["max_volume_rel_diff"], "max distance difference (mm)", check["max_distance_diff_mm"])


def section():
    asm = build(LENSES, wavelength_nm=1064, input_diameter_mm=3.0)
    fig = figure(3.7, "Every clearance is calculated", "Half section around lens 1 of the same assembly, and the smallest distance of each part to the beam envelope", ACCENT)
    grid = fig.add_gridspec(1, 2, left=0.065, right=0.975, top=0.73, bottom=0.145, wspace=0.42, width_ratios=[1.2, 1])
    ax = fig.add_subplot(grid[0])
    for p in asm["parts"]:
        r, z = np.array(p["profile"]).T
        ax.fill(z, r, color=METAL[p["kind"]], alpha=0.55 if p["kind"] == "lens" else 1, lw=0.8, ec=SURFACE)
    r, z = np.array(asm["beam"]["profile"]).T
    ax.fill(z, r, color=(0.92, 0.25, 0.25), alpha=0.6, lw=0)
    ax.set(xlim=(-8, 24), ylim=(0, 19), xlabel="z (mm)", ylabel="radius (mm)", title="Half section, drawn to scale", aspect="equal", anchor="W")
    for text, xy in (("tube", (13, 16.6)), ("spacer", (13, 14.0)), ("lens 1", (0, 7.5)), ("beam, 1.5 x radius", (14.5, 2.4))):
        ax.text(*xy, text, ha="center", va="center", fontsize=9, color="#0b1218" if text == "spacer" else INK)
    ax = fig.add_subplot(grid[1])
    rows = [(c["name"].split(" / ")[0], c["distance_mm"]) for c in asm["clearances"] if c["kind"] == "beam"][::-1]
    ax.barh(range(len(rows)), [d for _, d in rows], 0.62, color=SERIES[0])
    for y, (_, d) in enumerate(rows):
        ax.text(d + 0.2, y, f"{d:.2f}", va="center", fontsize=9)
    ax.set_yticks(range(len(rows)), [n for n, _ in rows])
    ax.set(title="Distance to the beam envelope", xlabel="mm", xlim=(0, max(d for _, d in rows) * 1.14))
    save(fig, OUT / "clearances.png")


if __name__ == "__main__":
    hero()
    section()

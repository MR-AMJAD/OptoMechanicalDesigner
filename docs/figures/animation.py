"""Animations for docs/DEMONSTRATION.md, calculated with the installed package.   python docs/figures/animation.py

``assembly_turn.png`` needs the 'cad' extra: the CadQuery solids of the README figure, turned to both sides.  ``yield_growth.png`` shows the Monte
Carlo yield while the number of simulated builds grows.  Both need matplotlib.
"""
import sys

import numpy as np
from optomechanicaldesigner.assembly import build, cad_check
from optomechanicaldesigner.engines import relay_study
from optomechanicaldesigner.montecarlo import wilson
from readme_figures import ACCENT, LENSES, OUT, RELAY, render
from style import BAD, INK, MUTED, SERIES, animate, figure, pixels


def turn(steps=40):
    asm = build(LENSES, wavelength_nm=1064, input_diameter_mm=3.0)
    if not (asm["ok"] and cad_check(asm)["pass"]):
        raise SystemExit("the CAD check or a clearance failed")
    k, frames = asm["metrics"], []
    for n, img in enumerate(render(asm, 1000, 400, [8 - 18 * np.cos(2 * np.pi * n / steps) for n in range(steps)])):
        fig = figure(4.7, "Generated from lens data, checked against a CAD kernel",
                     f"{k['parts']} parts, {k['length_mm']:.1f} mm long, {k['mass_total_g']:.0f} g, smallest beam clearance {k['min_beam_clearance_mm']:.2f} mm", ACCENT)
        ax = fig.add_axes((0.0, 0.0, 1.0, 0.851))
        ax.imshow(img, interpolation="none", aspect="auto")
        ax.axis("off")
        frames.append(pixels(fig))
    animate(frames, [0.12] * steps, OUT / "assembly_turn.png")


def growth():
    studies = [("spacing as built", relay_study(RELAY), SERIES[1]), ("focus adjusted", relay_study(RELAY | {"focus_adjusted": True}), SERIES[0])]
    counts = np.unique(np.geomspace(20, RELAY["samples"], 28).round().astype(int))
    limits, shown, frames = (RELAY["max_defocus_waves"], RELAY["max_pointing_mrad"]), 1500, []
    for n in counts:
        fig = figure(4.9, "How many builds will meet the specification?",
                     "Two-lens relay with assumed tolerances. Every point is one simulated build; the box holds the builds inside both limits", ACCENT)
        grid = fig.add_gridspec(1, 3, left=0.065, right=0.975, top=0.77, bottom=0.12, wspace=0.27, width_ratios=[1, 1, 1.35])
        for i, (name, r, _) in enumerate(studies):
            ax, m, ok = fig.add_subplot(grid[i]), min(n, shown), np.array(r["sample_pass"])
            x, y = (np.array(r["sample_metrics"][q])[:m] for q in ("defocus_waves", "pointing_mrad"))
            ax.scatter(x, y, s=5, c=[SERIES[0] if q else BAD for q in ok[:m]], lw=0)
            ax.plot([limits[0], limits[0], 0], [0, limits[1], limits[1]], color=INK, lw=1.2, ls=(0, (4, 3)))
            ax.set(title=name[0].upper() + name[1:], xlabel="defocus (waves)", ylabel="pointing error (mrad)" if not i else "", xlim=(-0.01, 0.4), ylim=(0, 0.9))
        ax = fig.add_subplot(grid[2])
        for name, r, color in studies:
            done = counts[counts <= n]
            passed = np.cumsum(r["sample_pass"])[done - 1]
            lo, hi = np.array([wilson(int(a), int(b)) for a, b in zip(passed, done)]).T * 100
            ax.fill_between(done, lo, hi, color=color, alpha=0.35, lw=0)
            ax.plot(done, passed / done * 100, color=color)
            ax.text(24, {"spacing as built": 5, "focus adjusted": 13}[name], f"{name}: {passed[-1] / n:.1%}  ({lo[-1]:.1f} to {hi[-1]:.1f} %)", fontsize=9.5, color=color, fontweight="bold")
        ax.set(title=f"Yield after {n:,} builds".replace(",", " "), xlabel="simulated builds", ylabel="inside both limits (%)", xscale="log", xlim=(20, RELAY["samples"]), ylim=(0, 100))
        ax.grid()
        frames.append(pixels(fig))
    animate(frames, [0.8] + [0.28] * (len(counts) - 2) + [3.0], OUT / "yield_growth.png")
    for name, r, _ in studies:
        print(name, r["yield"], r["wilson95"])


if __name__ == "__main__":
    if "--turn" not in sys.argv:
        growth()
    if "--no-cad" not in sys.argv:
        turn()

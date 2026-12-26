# OptoMechanicalDesigner

**Turn lens data into a parametric mount, check every clearance, and predict how many builds will meet the specification.**

Public Preview 0.9.0 · MIT licence · Python 3.10 or newer · simulation only, no measured data

![Cut-away lens tube with two lenses and the laser beam, histograms of defocus and pointing, and the yield with and without focus adjustment](https://raw.githubusercontent.com/MR-AMJAD/OptoMechanicalDesigner/main/docs/images/hero.png)

*The solids are the ones the package exports as STEP. Lenses, tolerances and limits are synthetic. Red bars are simulated builds outside the limit.*

* **Parametric hardware**: lens cells, retaining rings, spacers and a tube around given lenses
* **Clearances** between neighbouring parts and to the laser beam, with volume and mass
* **CAD**: STEP export and a check of the geometry against a CAD kernel (optional CadQuery)
* **Tolerance yield** by Monte Carlo, with a confidence interval and the gain from a focus adjustment

## Quick start

Install the release from PyPI in a virtual environment.

```bash
python -m pip install optomechanicaldesigner
```

To install from source instead, put this repository and [OpticalAgent](https://github.com/MR-AMJAD/OpticalAgent), which contains the
shared package `opticalagent-core`, side by side in one folder and run there:

```
python -m pip install ./OpticalAgent/packages/opticalagent-core ./OptoMechanicalDesigner
python -m optomechanicaldesigner demo --out demo_report
```

The second command writes an illustrated report, `demo_report/REPORT.html`. STEP export needs CadQuery: install
`"./OptoMechanicalDesigner[cad]"` instead of `./OptoMechanicalDesigner`. Or calculate directly:

A tube for two lenses, and the yield of the relay with and without a focus adjustment. Assumed tolerances (three standard
deviations): 1 % focal length, 0.2 mm spacing, 0.05 mm decentre. Limits: 0.1 waves of defocus and 0.5 mrad pointing.

```python
from optomechanicaldesigner.assembly import Element, build
from optomechanicaldesigner.engines import run_relay_tolerance

lenses = [Element("Lens 1", 50.0, 25.4, gap_after_mm=150.0), Element("Lens 2", 100.0, 25.4)]
tube = build(lenses, wavelength_nm=1064, input_diameter_mm=3.0)["metrics"]
print("length {length_mm:.1f} mm, mass {mass_total_g:.0f} g, beam clearance {min_beam_clearance_mm:.2f} mm".format(**tube))

relay = dict(wavelength_nm=1064, input_diameter_mm=3.0, f1_mm=50.0, f2_mm=100.0, focal_tolerance_rel=0.01,
             spacing_tolerance_mm=0.2, decentre_tolerance_mm=0.05, max_defocus_waves=0.1, max_pointing_mrad=0.5,
             samples=20000, seed=7)
for adjusted in (False, True):
    r = run_relay_tolerance(relay | {"focus_adjusted": adjusted})
    low, high = r["wilson95"]
    print(f"focus adjusted {adjusted!s:5}  yield {r['yield']:.1%}  (95 % interval {low:.1%} to {high:.1%})")
```

```text
length 160.1 mm, mass 222 g, beam clearance 7.20 mm
focus adjusted False  yield 45.1%  (95 % interval 44.4% to 45.8%)
focus adjusted True   yield 96.7%  (95 % interval 96.4% to 96.9%)
```

Focus adjustment removes the defocus failures; the rest fails on pointing. The two yields can be checked by hand, see
below.

## Clearances

![Half section of a lens cell and the distance of every part to the beam envelope](https://raw.githubusercontent.com/MR-AMJAD/OptoMechanicalDesigner/main/docs/images/clearances.png)

*Same assembly as above. The beam envelope is 1.5 times the calculated beam radius. The smallest distance decides whether the design passes.*

## The assembly and its yield

![Animation: the cut-away lens tube turns from side to side](https://raw.githubusercontent.com/MR-AMJAD/OptoMechanicalDesigner/main/docs/images/assembly_turn.png)

*The CAD solids of the assembly above, turned. The script stops if they disagree with the calculated geometry.*

![Animation: simulated builds fill the scatter plots while the confidence interval of the yield narrows](https://raw.githubusercontent.com/MR-AMJAD/OptoMechanicalDesigner/main/docs/images/yield_growth.png)

*The yield of the quick start while the number of builds grows from 20 to 20 000. With 20 builds the interval is tens of per cent wide, too wide
for a decision. The plots show the first 1500 builds.*

## The engineering problem

A lens pair that works on paper must still be held, aligned and built from parts with tolerances. Two questions
decide whether it can be made: does every part clear the beam and its neighbours, and how many assemblies meet the
specification? This package calculates both from one set of parameters, before any CAD work starts:

* lens cells, retaining rings, spacers and a tube around given lenses,
* the distance between every pair of neighbouring parts and between each part and the beam,
* the yield of an assembly with a confidence interval, and what an adjustment gains.

## More commands

```
python -m optomechanicaldesigner run lens_cell --set lens_diameter_mm=25.4
python -m optomechanicaldesigner examples --out example_runs
```

`run` prints one result. `examples` writes result folders with inputs, outputs and SHA-256 hashes, which `verify` can check and recalculate.
Development installs, offline installation and the whole family are described in `docs/INSTALL.md` of the OpticalAgent repository.

## Mathematical foundations

*Volume and mass.* Every part is a solid of revolution. Its volume follows from Pappus' theorem for the closed profile with
area $A$ and centroid radius $\bar r$: $V = 2\pi \bar r A$.

*Clearance.* The distance of two parts is the shortest distance of their profile polygons, negative when they overlap.
The beam envelope is 1.5 times the $1/e^2$ radius $w(z)$ of a Gaussian beam traced through the thin lenses.

*Relay errors.* A spacing error $e$ behind the relay and lens decentres $d_1, d_2$ give, to first order,

$$
W = \frac{w^2\, |e|}{2 \lambda f_2^2} \quad \text{(waves)}, \qquad \theta = \frac{|d_2 - d_1|}{f_2} .
$$

*Yield.* $k$ passing samples out of $N$ give the yield $k/N$ with a Wilson 95 % interval. For this relay $e$ and $d_2 - d_1$ are
normal, so the expected yield is a product of two error functions: 45.2 % as built and 96.6 % with focus adjustment.

## Validation evidence

| check | result |
|---|---|
| Relay yield with 20 000 samples against the closed form (45.2 % and 96.6 %) | inside the 95 % interval in both cases |
| Defocus and pointing of single errors against the formulas above | within 5 % and 1e-12 |
| Volumes of all 8 parts of the example tube against CadQuery solids | relative difference below 1e-12 |
| 18 part-to-part distances of the same tube against CadQuery solids | difference below 1e-12 mm |
| Yield recalculated from the stored samples | identical |

The CAD checks run when CadQuery is installed and are skipped otherwise. No part has been made or measured.

## Known limitations

* Envelope geometry, not manufacturing drawings: threads are plain cylinders, with no fits, chamfers or surface finish.
* Parts are coaxial solids of revolution. Lenses are equi-curved shapes with the given focal length.
* No stress, thermal expansion, vibration or assembly sequence.
* The relay is a first-order thin-lens model with independent normal errors. The tolerances are assumptions, so a yield is
  only as good as they are.
* The focus adjustment is ideal and leaves no setting error.

## Status

Tested on Windows 11 with Python 3.12 and 3.13. Python 3.10 and 3.11, Linux and macOS are not tested yet, and the workflow in
`.github/workflows` has not run on GitHub. The interface can still change before version 1.0.

## Tests

With the package installed, from this folder:

```
python -m unittest discover -s tests
```

The tests recalculate the stored results in `examples/results`, run the Python examples of this page and compare their
output with the text shown.

## Figures

The figures on this page are calculated, not drawn: `python docs/figures/readme_figures.py` makes them again with the installed package,
and `python docs/figures/animation.py` makes the animations. Both need matplotlib and the `cad` extra.

## The four repositories

| repository | what it does |
|---|---|
| [OpticalAgent](https://github.com/MR-AMJAD/OpticalAgent) | the application: requirement, selection, diagnosis, correction, verification, report |
| [ThreePhotonSim](https://github.com/MR-AMJAD/ThreePhotonSim) | vectorial focusing and multiphoton excitation |
| [WavefrontLab](https://github.com/MR-AMJAD/WavefrontLab) | aberrations, sensorless adaptive optics, modulator calibration |
| [OptoMechanicalDesigner](https://github.com/MR-AMJAD/OptoMechanicalDesigner) | lens mounts, clearances, CAD export, tolerance yield |

## References

* P. Yoder and D. Vukobratovich, *Opto-Mechanical Systems Design*, 4th ed. (CRC Press, 2015). [doi:10.1201/b18424](https://doi.org/10.1201/b18424)
* D. Vukobratovich and P. Yoder, *Fundamentals of Optomechanics* (CRC Press, 2018). [doi:10.1201/9781351210867](https://doi.org/10.1201/9781351210867)
* E. B. Wilson, J. Am. Stat. Assoc. 22, 209-212 (1927). [doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953)
* H. Kogelnik and T. Li, Appl. Opt. 5, 1550 (1966). [doi:10.1364/AO.5.001550](https://doi.org/10.1364/AO.5.001550)

The full list is in [REFERENCES.md](https://github.com/MR-AMJAD/OptoMechanicalDesigner/blob/main/REFERENCES.md), the dependencies are in [DEPENDENCIES.md](https://github.com/MR-AMJAD/OptoMechanicalDesigner/blob/main/DEPENDENCIES.md).

## Licence

MIT. See [LICENSE](https://github.com/MR-AMJAD/OptoMechanicalDesigner/blob/main/LICENSE).

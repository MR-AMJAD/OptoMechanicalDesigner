import math
import tempfile
import unittest
from pathlib import Path

from optomechanicaldesigner import assembly as asm
from optomechanicaldesigner import montecarlo as mc
from optomechanicaldesigner import relay, solidworks
from optomechanicaldesigner.engines import RELAY_TOLERANCE, relay_study
from optomechanicaldesigner.lenscell import LensCell, cadquery_available, export_step, pappus_volume, summary


class Tolerance(unittest.TestCase):
    def model(self, p):
        return {"y": p["a"] + 2 * p["b"]}

    def test_yield_and_recompute(self):
        params = [mc.Toleranced("a", 0.0, 0.3), mc.Toleranced("b", 0.0, 0.3, "uniform")]
        r = mc.run(self.model, params, {"y": (-0.5, 0.5)}, 3000, seed=11)
        self.assertTrue(0.5 < r["yield"] < 1.0)
        self.assertTrue(mc.recompute_yield(r)["matches_stored"])
        lo, hi = r["wilson95"]
        self.assertLess(lo, r["yield"])
        self.assertGreater(hi, r["yield"])
        r2 = mc.run(self.model, params, {"y": (-0.5, 0.5)}, 3000, seed=11)
        self.assertEqual(r["sample_pass"], r2["sample_pass"])

    def test_sensitivity_and_compensator(self):
        params = [mc.Toleranced("a", 0.0, 0.3), mc.Toleranced("b", 0.0, 0.3)]
        s = mc.sensitivities(self.model, params)
        d = {r["parameter"]: r["derivative"] for r in s}
        self.assertAlmostEqual(d["a"], 1.0, places=6)
        self.assertAlmostEqual(d["b"], 2.0, places=6)
        comp = mc.run(self.model, params, {"y": (-0.5, 0.5)}, 500, 3, compensator=lambda p: p | {"a": -2 * p["b"]})
        self.assertEqual(comp["yield"], 1.0)

    def test_wilson(self):
        lo, hi = mc.wilson(9705, 10000)
        self.assertLess(lo, 0.9705)
        self.assertGreater(hi, 0.9705)


class Cad(unittest.TestCase):
    def test_lens_cell(self):
        s = summary(LensCell(25.4))
        self.assertTrue(s["valid"])
        self.assertAlmostEqual(s["bore_diameter_mm"], 25.5)
        # simple annulus check of the Pappus routine
        self.assertAlmostEqual(pappus_volume([(1, 0), (2, 0), (2, 1), (1, 1)]), math.pi * 3, places=12)
        bad = summary(LensCell(25.4, wall_mm=1.2))
        self.assertFalse(bad["valid"])

    def test_solidworks_record_check(self):
        c = LensCell(25.4)
        self.assertTrue(solidworks.check_record(c, {"volume_mm3": pappus_volume(c.profile())})["pass"])
        self.assertFalse(solidworks.check_record(c, {"volume_mm3": 1.0})["pass"])
        self.assertEqual(len(solidworks.driving_dimensions(c)), 7)


class Relay(unittest.TestCase):
    BASE = {"wavelength_nm": 1064.0, "input_diameter_mm": 3.0, "f1_mm": 50.0, "f2_mm": 100.0, "spacing_mm": 150.0,
            "decentre_1_mm": 0.0, "decentre_2_mm": 0.0}

    def test_closed_forms(self):
        r = relay.evaluate(self.BASE | {"decentre_1_mm": 0.02, "decentre_2_mm": -0.03})
        self.assertAlmostEqual(r["pointing_mrad"], 1e3 * 0.05 / 100.0, places=12)
        self.assertAlmostEqual(r["output_diameter_mm"], 6.0, places=2)
        self.assertLess(r["defocus_waves"], 0.01)
        # a small spacing error e gives a wavefront curvature of e / f2^2
        d = relay.evaluate(self.BASE | {"spacing_mm": 150.5})["defocus_waves"]
        self.assertAlmostEqual(d / (3.0 ** 2 * 0.5 / 100.0 ** 2 / (2 * 1064e-6)), 1.0, delta=0.05)

    def test_focus_adjustment_raises_yield(self):
        x = {k: m["default"] for k, m in RELAY_TOLERANCE.inputs.items() if "default" in m}
        x |= {"wavelength_nm": 1064.0, "input_diameter_mm": 3.0, "f1_mm": 50.0, "f2_mm": 100.0}
        a, b = relay_study(x), relay_study(x | {"focus_adjusted": True})
        self.assertLess(a["yield"], b["yield"])
        self.assertEqual(b["failure_counts"]["defocus_waves"], 0)
        self.assertTrue(mc.recompute_yield(a)["matches_stored"])


class Tube(unittest.TestCase):
    LENSES = [asm.Element("Lens 1", 50.0, 25.4, gap_after_mm=150.0), asm.Element("Lens 2", 100.0, 25.4)]

    def test_clearances_and_mass(self):
        a = asm.build(self.LENSES, 1064.0, 3.0)
        self.assertTrue(a["ok"])
        self.assertEqual(a["metrics"]["interferences"], 0)
        self.assertAlmostEqual(a["metrics"]["mass_total_g"], sum(p["mass_g"] for p in a["parts"]))
        self.assertFalse(asm.build(self.LENSES, 1064.0, 14.0)["ok"])          # beam too wide for the second cell
        with self.assertRaises(ValueError):
            asm.build([asm.Element("a", 50.0, 25.4, gap_after_mm=5.0), self.LENSES[1]], 1064.0, 3.0)

    def test_cad_kernel_agrees(self):
        if not cadquery_available():
            self.skipTest("CadQuery not installed")
        self.assertTrue(asm.cad_check(asm.build(self.LENSES, 1064.0, 3.0))["pass"])
        with tempfile.TemporaryDirectory() as d:
            s = export_step(LensCell(25.4), Path(d) / "cell.step")
            self.assertGreater((Path(d) / "cell.step").stat().st_size, 1000)
        self.assertLess(s["relative_difference"], 1e-9)


if __name__ == "__main__":
    unittest.main()

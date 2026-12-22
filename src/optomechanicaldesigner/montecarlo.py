"""Tolerance analysis: first-order sensitivities and Monte Carlo yield with optional compensators.

A model is any function ``model(params: dict) -> dict of metrics``.  Each toleranced parameter has a nominal value, a
tolerance (half-width) and a distribution: 'normal' (tolerance = k sigma, default k = 3), 'uniform' or 'fixed'.
Limits map a metric to (low, high) bounds (None = open).  Yield is the passing fraction with a Wilson 95 % interval.
Samples are reproducible from the seed (numpy PCG64) and are always returned, so yields can be recomputed.
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Callable

import numpy as np


@dataclass(frozen=True)
class Toleranced:
    name: str
    nominal: float
    tolerance: float
    distribution: str = "normal"
    sigma_k: float = 3.0
    unit: str = ""

    def sample(self, rng, n: int) -> np.ndarray:
        if self.distribution == "fixed" or self.tolerance == 0:
            return np.full(n, self.nominal)
        if self.distribution == "normal":
            return self.nominal + rng.standard_normal(n) * self.tolerance / self.sigma_k
        if self.distribution == "uniform":
            return self.nominal + rng.uniform(-self.tolerance, self.tolerance, n)
        raise ValueError(f"unknown distribution {self.distribution!r}")


def wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def _passes(metrics: dict, limits: dict) -> dict:
    out = {}
    for k, (lo, hi) in limits.items():
        v = metrics[k]
        out[k] = (lo is None or v >= lo) and (hi is None or v <= hi)
    return out


def sensitivities(model: Callable, params: list[Toleranced], fixed: dict | None = None, rel_step: float = 1e-3,
                  limits: dict | None = None) -> list:
    """Central-difference derivatives of every metric with respect to each parameter and the effect of a
    full-tolerance change.  With ``limits`` the effect is also divided by the nominal margin to the nearest limit
    (``margin_fraction``: 1.0 = one tolerance consumes the whole margin) and rows are ranked by it; otherwise rows are
    ranked by |effect| within each metric."""
    base = {p.name: p.nominal for p in params} | (fixed or {})
    m0 = model(base)
    rows = []
    for p in params:
        h = max(abs(p.nominal) * rel_step, 1e-9) if p.tolerance == 0 else p.tolerance * rel_step * 10
        up = model(base | {p.name: p.nominal + h})
        dn = model(base | {p.name: p.nominal - h})
        for k in m0:
            d = (up[k] - dn[k]) / (2 * h)
            row = {"parameter": p.name, "metric": k, "derivative": d, "effect_at_tolerance": d * p.tolerance}
            if limits and k in limits:
                lo, hi = limits[k]
                margins = [abs(m0[k] - b) for b in (lo, hi) if b is not None]
                row["margin_fraction"] = abs(row["effect_at_tolerance"]) / max(min(margins), 1e-300)
            rows.append(row)
    if limits:
        rows = [r for r in rows if "margin_fraction" in r]
        return sorted(rows, key=lambda r: -r["margin_fraction"])
    return sorted(rows, key=lambda r: (r["metric"], -abs(r["effect_at_tolerance"])))


def run(model: Callable, params: list[Toleranced], limits: dict, samples: int, seed: int,
        fixed: dict | None = None, compensator: Callable | None = None) -> dict:
    """Monte Carlo yield.  ``compensator(params) -> params`` may adjust compensator variables before evaluation."""
    rng = np.random.default_rng(seed)
    cols = {p.name: p.sample(rng, samples) for p in params}
    metric_rows = []
    pass_all = np.zeros(samples, bool)
    fail_counts = {k: 0 for k in limits}
    for i in range(samples):
        pr = {k: float(v[i]) for k, v in cols.items()} | (fixed or {})
        if compensator is not None:
            pr = compensator(pr)
        m = model(pr)
        ok = _passes(m, limits)
        for k, v in ok.items():
            fail_counts[k] += 0 if v else 1
        pass_all[i] = all(ok.values())
        metric_rows.append({k: float(m[k]) for k in limits})
    k = int(pass_all.sum())
    return {"samples": samples, "seed": seed, "passed": k, "yield": k / samples, "wilson95": wilson(k, samples),
            "failure_counts": fail_counts, "parameters": [asdict(p) for p in params], "limits": limits,
            "compensated": compensator is not None,
            "sample_values": {k: v.tolist() for k, v in cols.items()},
            "sample_metrics": {k: [r[k] for r in metric_rows] for k in limits},
            "sample_pass": pass_all.tolist()}


def recompute_yield(result: dict) -> dict:
    """Independent recomputation of the yield from the stored per-sample metrics and limits."""
    n = result["samples"]
    ok = np.ones(n, bool)
    for k, (lo, hi) in result["limits"].items():
        v = np.asarray(result["sample_metrics"][k])
        if lo is not None:
            ok &= v >= lo
        if hi is not None:
            ok &= v <= hi
    return {"passed": int(ok.sum()), "yield": float(ok.mean()), "matches_stored": int(ok.sum()) == result["passed"]}

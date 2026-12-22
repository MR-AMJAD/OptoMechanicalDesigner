"""Command line: ``python -m optomechanicaldesigner <engines|run|examples|verify|demo|tools>``."""
from __future__ import annotations

from pathlib import Path

from opticalagent_core import capability, runs
from opticalagent_core.cli import run_cli
from opticalagent_core.registry import Registry

from . import __version__
from .demo import demo
from .engines import ENGINES
from .solidworks import PROGIDS, TOOL

REFERENCE_DIR = Path(__file__).resolve().parent / "reference"


def registry() -> Registry:
    reg = Registry("optomechanicaldesigner", __version__)
    for spec in ENGINES:
        reg.register(spec)
    return reg


def regenerate_examples(out_dir: Path) -> list[Path]:
    return runs.regenerate_examples(registry(), REFERENCE_DIR, out_dir, "OptoMechanicalDesigner examples",
                                    "python -m optomechanicaldesigner examples")


def tools(records: Path | None = None) -> list[dict]:
    return capability.all_tools({"solidworks": (TOOL, PROGIDS)}, records)


def main(argv: list[str] | None = None) -> int:
    return run_cli(argv, "optomechanicaldesigner", registry, regenerate_examples, demo=demo, tools=tools)

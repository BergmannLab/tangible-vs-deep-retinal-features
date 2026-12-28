"""How the figure scripts start Python, R and the programs they need, with or without pixi.

Author: Michael Beyeler (github.com/mjbeyeler)

Inside pixi, Python and R live in two environments, so each command goes through `pixi run`,
which also sets the variables below. Without pixi (environment.yml), everything is in the one
environment that is active, and the variables are set here instead.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


def in_pixi():
    return "PIXI_PROJECT_ROOT" in os.environ


def python_command():
    return ["pixi", "run", "python"] if in_pixi() else [sys.executable]


def r_command():
    return ["pixi", "run", "-e", "r", "Rscript"] if in_pixi() else ["Rscript"]


def prepare_environment():
    """Without pixi, set what pixi.toml's [activation.env] sets. pixi.toml says why."""
    if in_pixi():
        return
    os.environ["PYTHONNOUSERSITE"] = "1"
    os.environ["XDG_DATA_HOME"] = str(REPO_ROOT / "05_figures" / "lib")
    if os.name != "nt":
        os.environ["LANG"] = os.environ["LC_ALL"] = "C.UTF-8"

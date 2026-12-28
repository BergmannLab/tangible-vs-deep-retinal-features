#!/usr/bin/env python
"""Build all six main figures with one command.

    pixi run figures          # everything
    pixi run figures 3 5      # only Figures 3 and 5

Without pixi, in the environment that environment.yml describes:

    python 05_figures/main/build_all.py 3 5

Author: Michael Beyeler (github.com/mjbeyeler)

Deletes the figures an earlier run built, so that what you find afterwards comes from this
run. Only files with the names these scripts write are deleted; the downloaded data stays.
Then checks that everything it needs is there and runs each figure's own script. Every script
downloads its data from the public Zenodo record the first time and uses the
downloaded copy after that. What the scripts print goes to results/logs/, one file per
figure. The command ends by saying where the figures are, or what failed.
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))
from src.toolchain import in_pixi, prepare_environment  # noqa: E402

MAIN = "05_figures/main/"
# figure -> (script and its options, name of the finished figure without extension)
FIGURES = {
    1: ([MAIN + "fig1.py"], "fig1"),
    2: ([MAIN + "fig2_lv.py"], "fig2_lv"),
    3: ([MAIN + "fig3_build.py", "--png"], "fig3"),
    4: ([MAIN + "fig4_per_tif.py"], "fig4_per_tif"),
    5: ([MAIN + "fig5_disease.py"], "fig5_disease"),
    6: ([MAIN + "fig6_feature_combinations.py"], "fig6_feature_combinations"),
}
# Every file name the scripts write, per figure. Exact on purpose: a file you saved in the
# same folder under another name is never deleted.
WRITES = {
    1: r"fig1\.(pdf|png)",
    2: r"fig2_lv\.(pdf|png)",
    3: r"fig3(_[a-f]|_panel_(1_snp|2_gene|3_ghij|4_k))?(\.pdf|(__docs)?\.png)",
    4: r"fig4_per_tif(\.pdf|(__docs)?\.png)",
    5: r"fig5_disease\.(pdf|png)",
    6: r"fig6_feature_combinations(_folds)?((_legend|_panel_[a-c])?\.(pdf|png)|_values\.csv)",
}
# Command-line programs the figure scripts call.
PROGRAMS = ["rsvg-convert", "qpdf", "gs", "pdftoppm", "pdfinfo", "pdffonts"]


def stop(message):
    raise SystemExit("\nSTOPPED: " + message)


def check_programs():
    needed = PROGRAMS + (["pixi"] if in_pixi() else ["Rscript"])
    missing = [name for name in needed if shutil.which(name) is None]
    if missing:
        stop("these programs were not found: {}.\nStart the build with `pixi run figures`, "
             "which installs them. Without pixi, type `conda activate tif-figures` first."
             .format(", ".join(missing)))


def check_zenodo():
    """Fail now, with one plain sentence, rather than five times further down."""
    from src.config import load_config
    from src.fetch_data import FetchError, resolve_record

    sources = load_config(REPO_ROOT / "config.yaml")["data_sources"]["sources"]
    try:
        resolve_record(sources["figure_intermediates"]["concept_doi"])
    except (FetchError, OSError) as error:
        stop("the figure data could not be reached on Zenodo.\n{}\nCheck your internet "
             "connection, or try again later.".format(error))


def install_r():
    print("Preparing R for Figure 3 (the first time, this downloads about 1 GB) ...", flush=True)
    if subprocess.run(["pixi", "install", "-e", "r"], cwd=str(REPO_ROOT)).returncode != 0:
        stop("the R environment could not be installed; the reason is printed above.")


def delete_built(number, out_dir):
    """Delete one figure's files, if there are any. Returns how many."""
    files = [p for p in out_dir.iterdir() if p.is_file() and re.fullmatch(WRITES[number], p.name)]
    for path in files:
        try:
            path.unlink()
        except OSError as error:
            stop("{} could not be deleted ({}).\nIf it is open in another program, close it "
                 "and run this again.".format(path, error.strerror))
    return len(files)


def build(number, out_dir, log_dir):
    """Run one figure's script. True if it finished and wrote its PDF and PNG."""
    command, name = FIGURES[number]
    log = log_dir / "fig{}.log".format(number)
    outputs = [out_dir / (name + extension) for extension in (".pdf", ".png")]
    print("Figure {} ... ".format(number), end="", flush=True)
    started = time.time()
    with open(str(log), "w", encoding="utf-8") as handle:
        code = subprocess.run([sys.executable] + command, cwd=str(REPO_ROOT),
                              stdout=handle, stderr=subprocess.STDOUT).returncode
    ok = code == 0 and all(p.is_file() for p in outputs)
    print("{} ({:.0f} s)".format("done" if ok else "FAILED", time.time() - started), flush=True)
    if not ok:
        lines = log.read_text(encoding="utf-8", errors="replace").splitlines()
        print("\n".join("    " + line for line in lines[-15:]))
        print("    Full output: {}".format(log))
        delete_built(number, out_dir)       # nothing half-finished stays behind
    return ok


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="pixi run figures" if in_pixi() else "python 05_figures/main/build_all.py",
        description="Build the main figures of the paper.")
    parser.add_argument("figure", nargs="*", type=int,
                        help="figure numbers to build, 1 to 6 (default: all)")
    wanted = sorted(set(parser.parse_args(argv).figure)) or list(FIGURES)
    unknown = [n for n in wanted if n not in FIGURES]
    if unknown:
        parser.error("there is no main Figure {}; choose from 1 to 6".format(unknown[0]))

    from src.display_item import figure_dir
    out_dir = Path(figure_dir("main_figures"))
    log_dir = out_dir.parent / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    if sum(delete_built(n, out_dir) for n in wanted):
        print("Deleted the figures from your last run. They are now built again from scratch.",
              flush=True)

    check_programs()
    # Figure 1 is a drawing and needs no data; src/fetch_data.py explains the variable.
    if wanted != [1] and not os.environ.get("MVP_INTERMEDIATES_DIR"):
        check_zenodo()
    prepare_environment()
    if 3 in wanted and in_pixi():
        install_r()

    print("\nBuilding {} figure(s). Some take several minutes.\n".format(len(wanted)), flush=True)
    failed = [n for n in wanted if not build(n, out_dir, log_dir)]
    built = [n for n in wanted if n not in failed]

    if built:
        print("\nFinished figures, each as PDF and PNG, in {}:".format(out_dir))
        for n in built:
            print("  Figure {}   {}.pdf".format(n, FIGURES[n][1]))
    if failed:
        print("\nNOT built: Figure {}. The reason is above.".format(
            ", ".join(str(n) for n in failed)))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

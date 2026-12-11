#!/usr/bin/env python3
import glob
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")

STEPS = [
    ("fit_elastic_energies.py", [], {}),
    ("figure_1.py", [], {"Figure_1_schematic": "Figure_1"}),
    ("figure_2a.py", [], {"Figure_2c": "Figure_2a"}),
    ("figure_2b.py", [], {"Figure_1b": "Figure_2b"}),
    ("figure_3a.py", [], {"Figure_3": "Figure_3a"}),
    ("figure_3b_S1.py", [], {"Figure_5a": "Figure_3b", "Figure_5b": "Figure_S1a",
                             "fig4d": "Figure_S1b"}),
    ("figure_4.py", [], {"Figure_4": "Figure_4"}),
    ("figure_5.py", [], {"Figure_5": "Figure_5"}),
    ("figure_S2.py", [], {"figs3a": "Figure_S2"}),
    ("figure_S3.py", [], {"figs4": "Figure_S3"}),
    ("figure_S4.py", ["dEel_all_cases.dat", "figS4_parity"], {"figS4_parity": "Figure_S4"}),
    ("figure_S5.py", ["dEel_all_cases_stiffness.dat", "figS5_parity"], {"figS5_parity": "Figure_S5"}),
    ("figure_S6_S7.py", [], {"Figure_S10": "Figure_S6", "Figure_S11": "Figure_S7"}),
    ("figure_S8.py", [], {"fig_dgchem_DSC": "Figure_S8"}),
]

CSV_NAMES = {"Figure_S10_data.csv": "figure_S6_data.csv",
             "Figure_S11_data.csv": "figure_S7_data.csv"}


def main():
    os.makedirs(RESULTS, exist_ok=True)
    os.makedirs(FIGURES, exist_ok=True)
    env = dict(os.environ, MPLBACKEND="Agg")
    for script, args, rename in STEPS:
        print(f"== {script}")
        subprocess.run([sys.executable, os.path.join(HERE, script), *args],
                       cwd=RESULTS, env=env, check=True)
        for src, dst in rename.items():
            for ext in ("png", "pdf"):
                f = os.path.join(RESULTS, f"{src}.{ext}")
                if os.path.exists(f):
                    shutil.move(f, os.path.join(FIGURES, f"{dst}.{ext}"))
        for f in glob.glob(os.path.join(RESULTS, "*")):
            if f.endswith((".png", ".pdf", ".eps", ".npy")):
                os.remove(f)
    for src, dst in CSV_NAMES.items():
        f = os.path.join(RESULTS, src)
        if os.path.exists(f):
            shutil.move(f, os.path.join(RESULTS, dst))
    print("figures written to", FIGURES)


if __name__ == "__main__":
    main()

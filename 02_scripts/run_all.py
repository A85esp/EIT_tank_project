"""
Runs the six steps in order.
    python run_all.py --ct "path/to/CT DICOM data" [--icrp "path/to/sj-zip-1-ani-49-1.zip"]
Without --ct, steps 4 and 5 are skipped and the lung results already saved in 04_results are used.
"""
import argparse
import subprocess
import sys
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--ct"); p.add_argument("--icrp")
a = p.parse_args()
steps = [["01_shape_model.py"], ["02_first_model_superellipse.py"],
         ["03_other_thoraces.py"] + (["--icrp", a.icrp] if a.icrp else [])]
if a.ct:
    steps += [["04_lung_area_belt.py", "--ct", a.ct], ["05_lung_volume.py", "--ct", a.ct]]
steps += [["06_tank_design.py"]]
here = Path(__file__).resolve().parent
for s in steps:
    print("\n=====", s[0], flush=True)
    subprocess.run([sys.executable, str(here / s[0]), *s[1:]], check=True)
print("\nDone. The results are in 04_results.")

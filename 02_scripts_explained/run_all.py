"""
Runs the six steps in order.
    python run_all.py --ct "path/to/CT DICOM data" [--icrp "path/to/sj-zip-1-ani-49-1.zip"]

Without --ct, steps 4 and 5 are skipped and the lung results already saved in 04_results are used.
Without --icrp, step 3 keeps the phantom results already saved in 04_results.
"""
import argparse                  # reads the options written after the name of the script
import subprocess                # starts another program from Python
import sys                                           # sys: tells which Python is running
from pathlib import Path                             # Path: finds the folder of the scripts

parser = argparse.ArgumentParser()                   # object that understands the command line
parser.add_argument("--ct", help='folder "CT DICOM data" (patient images, not included)')    # optional: folder of the CT
# optional: file of the phantom
parser.add_argument("--icrp", help="zip file of the ICRP 143 supplement (not included)")
args = parser.parse_args()       # an option that is not given has the value None

# Extra words for the command line of the steps that need external files.
ct = ["--ct", args.ct] if args.ct else []
icrp = ["--icrp", args.icrp] if args.icrp else []    # the same for the phantom, used only by step 3

# Each step is a list: name of the script + its options. The order matters: step 6 reads 1, 4 and 5.
steps = [["01_shape_model.py"],
         ["02_first_model_superellipse.py"],
         ["03_other_thoraces.py", *icrp]]
if args.ct:                      # steps 4 and 5 are impossible without the CT
    steps.append(["04_lung_area_belt.py", *ct])      # area of the lungs at belt level
    steps.append(["05_lung_volume.py", *ct])         # volume of the lungs
steps.append(["06_tank_design.py"])                  # always the last one: it puts all the results together

folder = Path(__file__).resolve().parent             # the scripts are in the same folder as this file
for script, *options in steps:                       # script = first word, options = the rest of the list
    print("\n=====", script, flush=True)       # flush: show the title before the output of the step
    # sys.executable = the same Python that runs this file, so the same libraries are used.
    # check=True: stop if a step fails, because the next steps would use wrong data.
    subprocess.run([sys.executable, str(folder / script), *options], check=True)
print("\nDone. The results are in 04_results.")      # this line is reached only if no step has failed

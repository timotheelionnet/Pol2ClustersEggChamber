import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

pairs_txt = "background_pairs.txt"  # Your input file

input_dir = None
output_dir = None
bw_pairs = []

with open(pairs_txt, "r") as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("input_dir"):
            input_dir = line.split(" ", 1)[1].strip()
        elif line.startswith("output_dir"):
            output_dir = line.split(" ", 1)[1].strip()
        else:
            parts = line.split()
            if len(parts) == 2:
                bw_pairs.append(tuple(parts))

if input_dir is None or output_dir is None:
    raise ValueError("Input/output directories must be specified in the .txt file!")

os.makedirs(output_dir, exist_ok=True)

def subtract_bw(pair):
    exp_bw, ctrl_bw = pair
    exp_path = os.path.join(input_dir, exp_bw)
    ctrl_path = os.path.join(input_dir, ctrl_bw)
    out_path = os.path.join(output_dir, f"{os.path.splitext(exp_bw)[0]}_bg_corrected.bw")
    
    cmd = [
        "bigwigCompare",
        "-b1", exp_path,
        "-b2", ctrl_path,
        "--operation", "subtract",
        "--binSize", "1",
        "-o", out_path,
        "--skipZeroOverZero"
    ]
    print(f"Running: {' '.join(cmd)}")
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as e:
        print(f"Error processing {exp_bw} vs {ctrl_bw}: {e}")

with ThreadPoolExecutor() as executor:
    executor.map(subtract_bw, bw_pairs)
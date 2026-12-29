"""Runs all the programs, writes their output in results/output.txt and draws the figures. Usage: python3 run_all.py"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PROGRAMS = ("symbolic_checks", "table3_direct_expansion", "table4_first_scale", "table5_all_times", "table6_frequency", "table7_local_equation", "stability", "second_method")

if __name__ == "__main__":
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "output.txt"), "w") as out:
        for p in PROGRAMS:
            start = time.time(); r = subprocess.run([sys.executable, os.path.join(HERE, "programs", p + ".py")], capture_output=True, text=True)
            if r.returncode:
                sys.exit(p + ".py failed\n" + r.stdout + r.stderr)
            block = "==== %s.py\n%s\n" % (p, r.stdout); out.write(block); print(block + "(%.0f s)\n" % (time.time() - start), flush=True)
    subprocess.run([sys.executable, os.path.join(HERE, "figures.py")], check=True)

"""Search every index in selected smooth progressions below a fixed height."""

import math
import subprocess
from pathlib import Path


HERE = Path(__file__).resolve().parent
height = 10**22
for y in (29, 31, 37, 41, 43, 47, 23):
    step = math.lcm(*range(1, y+1))
    two = 2**(y.bit_length()-1)
    five = 25 if y >= 25 else 5
    for c2, c5 in ((0, 0), (-8, -30)):
        a = (c2*(step//two)*pow(step//two, -1, two)
             + c5*(step//five)*pow(step//five, -1, five)) % step
        start = 0 if a > 24 else 1
        last = (height-a)//step
        print("template", y, c2, c5, flush=True)
        subprocess.run([str(HERE/".joint_progression"), str(step), str(start), str(last-start+1),
                        "12742", "2003", str(a), "fast"], check=True)

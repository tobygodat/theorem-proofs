"""Search signed CRT templates using the complete joint count, one process at a time."""

import math
import subprocess
from pathlib import Path


HERE = Path(__file__).resolve().parent
for y in (31, 37, 41):
    step = math.lcm(*range(1, y + 1))
    p2 = 2 ** (y.bit_length() - 1)
    p5 = 25
    for c2, c5 in ((0, 0), (-8, -30), (-8, 0)):
        t2 = c2 * (step // p2) * pow(step // p2, -1, p2)
        t5 = c5 * (step // p5) * pow(step // p5, -1, p5)
        intercept = (t2 + t5) % step
        print("template", y, c2, c5, flush=True)
        subprocess.run([str(HERE / ".joint_progression"), str(step), "1", "100000000",
                        "12742", "3001", str(intercept)], check=True)

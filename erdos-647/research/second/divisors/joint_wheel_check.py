"""Cross-check both enumerations of the arithmetic progression."""

import subprocess
from pathlib import Path


PROGRAM = Path(__file__).resolve().parent / ".joint_progression"
CASES = (
    (27720, 3608, 36075000, 115, 997, 0),
    (360360, 0, 2775000, 259, 997, 138600),
    (219060189739591200, 50000, 1100000, 1585, 997, 76671066408856920),
    (360360, 277500277500, 25000000000, 12742, 997, 0),
)

for case in CASES:
    runs = [subprocess.check_output([str(PROGRAM), *map(str, case), *mode], text=True).splitlines()
            for mode in ([], ["fast"])]
    records = [[line for line in run if line and line[0].isdigit()] for run in runs]
    filtered = [int(run[-1].split("filters ")[1].split()[0]) for run in runs]
    assert records[0] == records[1] and filtered[0] == filtered[1]
    print("inputs", *case, "surviving modular filters", filtered[0], "records", records[0])

"""Run the finite CRT experiments. See README.md for commands."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from math import prod
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
BASE_PRIMES = (7,11,13,17,19,23,29,31,37,41)
BATCH_BOUNDS = {3:(10**22+1,6*10**23), 4:(6*10**23+1,25*10**23)}


def fixed_jobs():
    for stage, pairs, count, forms, bound in [
        (1, [(29,56),(31,0),(37,56),(41,0)], 10**10, 10, 1009),
        (2, [(23,56),(29,56),(31,56),(37,56)], 15*10**10, 13, 701),
    ]:
        for b, branch in pairs:
            odd = 27 * 25 * prod(p for p in BASE_PRIMES if p <= b)
            m = odd * 64
            r = odd * (branch * pow(odd,-1,64) % 64)
            start = (10**22 - r)//m + 1
            if stage == 2 and b in (29,37):
                start += 10**10
            yield stage, b, branch, m, r, start, count, forms, bound


def run_tasks(binary, out, stages, workers):
    jobs = []
    for stage, b, branch, _, _, start, count, forms, cutoff in fixed_jobs():
        if stage in stages:
            jobs.append((f"pass{stage}_b{b}_r{branch}",
                         [b,start,count,forms,cutoff,branch], None))
    for stage, limits in BATCH_BOUNDS.items():
        if stage in stages:
            for shard in range(4):
                jobs.append((f"pass{stage}_s{shard}", ["--batch",41,13,701,56,7,10],
                             [sys.executable, str(ROOT/"crt.py"), str(shard),"4",*map(str,limits)]))
    if 5 in stages:
        for shard in range(4):
            generator = [sys.executable,str(ROOT/"frontier.py"),str(shard),"4",
                         str(10**22+1),str(10**22+10**18)]
            jobs.append((f"frontier_s{shard}",["--batch",23,13,701,-1,1,10],generator))
    def execute(job):
        name, args, generator = job
        with (out/(name+".log")).open("w") as log, (out/(name+".txt")).open("w") as found:
            gen = subprocess.Popen(generator,stdout=subprocess.PIPE) if generator else None
            try:
                subprocess.run([str(binary), *map(str,args)],stdin=gen.stdout if gen else None,
                               stdout=found,stderr=log,check=True)
            finally:
                if gen:
                    gen.stdout.close()
                    if gen.wait() != 0:
                        raise RuntimeError("class generation failed")
        return name
    out.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(workers) as pool:
        for name in pool.map(execute,jobs):
            print(name, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, default=ROOT/"search")
    parser.add_argument("--out", type=Path, default=ROOT/"replay")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--stages", nargs="+", type=int, default=[1,2,3,4,5])
    args = parser.parse_args()
    run_tasks(args.binary.resolve(),args.out,args.stages,args.jobs)

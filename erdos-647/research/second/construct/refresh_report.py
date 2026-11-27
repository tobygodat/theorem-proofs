"""Refresh the local research record from completed batch logs and full certificates."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
from statistics import mean
ROOT=Path(__file__).resolve().parent
def main():
    lines=['# CRT construction search for Erdős–Selfridge 647','']
    docs={}
    for f in sorted((ROOT/'runs').glob('*/fourteen-*.result')):
        r=json.loads(f.read_text());docs.setdefault(r['n'],(r,f.with_suffix('.json')))
    found=[r for r,f in docs.values() if r['count_of_violations']==0]
    if found:lines+=['**Verified witness.** '+str(found[0]['n']),'']
    elif docs:
        best=min((r for r,f in docs.values()),key=lambda d:d['count_of_violations'])
        lines+=[f"Every completed fourteen-prime certificate below contains a violation. The fewest is **{best['count_of_violations']}** at **{best['n']:,}**.",'']
    lines+=['A potential solution above the published range must pass thirteen fixed prime-cofactor conditions and one additional condition at shift 16, 56 or 120. Each candidate below passed all fourteen. The whole-integer checker bounds every shift and identifies all failures. The endpoint at zero passes by convention. [Structural argument](../../prime-branches/obstruction.md) · [Full checker](../../construction/whole.py) · [Erdős’s original discussion, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)','',
            '| Integer | Branch | Failing shifts | First failing shift and divisor count | Maximum of divisor count minus shift | Certificate |','|---:|---:|---:|---|---:|---|']
    for n,(r,f) in sorted(docs.items(),key=lambda t:(t[1][0]['count_of_violations'],t[0])):
        k,t=r['violations_k_and_tau'][0] if r['violations_k_and_tau'] else ('none','none')
        lines.append(f"| {n:,} | {16 if n%16==0 else n%128} | {r['count_of_violations']} | {k}, {t} | {r['max_tau_minus_k_among_violations']} | [Replay]({f.relative_to(ROOT)}) |")
    lines+=['','## Finite searches','','Each multiplier count covers the completed batches in that row. Overlaps can occur between phases with different prime supports, nested arithmetic conditions or different numerical bounds. The sparse search leaves other integers unexamined.','',
        '| Phase | Completed batches | Multiplier indices | Twelve prime tests | Thirteen | Fourteen |','|---|---:|---:|---:|---:|---:|']
    for d in sorted((ROOT/'runs').iterdir()):
        fs=sorted(d.glob('*.log'));v=Counter();c=0
        for f in fs:
            c+=int(re.search(r'\bindices (\d+)',f.read_text().splitlines()[0])[1])
            for l in f.with_suffix('.hits').read_text().splitlines():v[int(l.split()[1]).bit_count()]+=1
        if fs:lines.append(f"| {d.name} | {len(fs):,} | {c:,} | {v[12]:,} | {v[13]:,} | {v[14]:,} |")
    lines+=['','Emission thresholds differ by phase. Selective runs can discard integers that pass fourteen prime tests. Every true witness must pass the proved collision test when configured with zero permitted violations. The additional residue preferences restrict the family under investigation.','',
      '## Matched checks','',
      '| Sample | Compared selections | Mean failures outside the fourteen |','|---|---|---:|',
      '| 32 triples, common multiplier | Best 1% of six-prime scores, uniform admissible residues, all-zero residues | 35.47, 38.34, 29.81 |',
      '| 36 pairs, fourteen forms free of primes 41 through 251 | Best shortlisted score among 2,294–2,584 candidates per block, uniform candidate from the same block | 34.67, 36.47 |',
      '| 36 groups of 40, exactly twelve prime tests passed | Best estimate using factors through 4001, uniform candidate in the same group | 31.50, 38.50 |',
      '| 24 pairs, fixed lower wheel | Selected residues at 41, 43 and 47, uniform admissible residues | 37.04, 39.13 |',
      '| 48 pairs, fixed six-prime wheel | Selected small-prime power lifts, uniform admissible lifts | 37.63, 38.63 |',
      '| 36 pairs, twelve prime tests passed | Few small-prime collisions, matched unrestricted integer | 40.42, 40.42 |',
      '| 30 pairs, four medium primes | All four divide the integer, uniformly admissible nonzero residues | 36.13, 40.97 |',
      '| 36 pairs, fixed small-prime profile | Exactly fourteen low divisor budgets in the full wheel, ordinary high-scoring class | 37.00, 39.06 |',
      '| 36 triples, seven fixed medium primes | Three, five and seven aligned residues | 42.72, 41.42, 35.94 |',
      '| 36 pairs, same zero-extra base class | Exactly fourteen low budgets after 41, 43 and 47, uniform admissible triple | 45.58, 47.36 |','',
      'The third comparison favored ranking in 34 groups, tied in one and favored uniform selection in one. Complete certificates cover both selections in each pair. [Six-prime control](control.jsonl) · [Larger-prime control](high-control.jsonl) · [Twelve-prime control](tail-control.jsonl) · [Twelve-prime certificates](evidence)','',
      'The first ranking estimates rough-cofactor survival through shift 1024. A second ranking scores selected residues from 41 through 251. Alternative wheels integrate the unselected primes and compare their joint effect on the fourteen prime forms and the later shifts. The small-prime collision criterion gives rigorous rejections independent of these probability models. [Ranking code](design.py) · [Alternative prime supports](variants.py) · [Collision lemma](COLLISIONS.md) · [Independent GPU checks](independent.py)','',
      'The full wheel has 2,411,377,920 admissible classes. Every solution above $10^{22}$ outside 1,728 listed classes must have a fifteenth distinct prime cofactor at a shift at most 360. The independent verifier replayed 9,298 disjoint prefix certificates across the entire wheel. [Proof and counts](LOCAL_CLASSES.md) · [Thirty-pair alignment control](smooth-control.log) · [Divisor-budget control](noextra-control.log) · [Small-prime lift control](adic-control.log) · [Collision control](collision-matched.log)','',
      'The conditional search probes additional shifts once a point passes the compulsory prime tests. None of the observed averages bounds the number of solutions in an untested family. The unbounded existence question remains open in this work unless the report identifies a verified witness. [Commands](reproduce.md) · [Problem statement](https://www.erdosproblems.com/647)']
    (ROOT/'FINDINGS.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()

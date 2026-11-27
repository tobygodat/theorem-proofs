"""Replay the same factors using the separate exact divisor-envelope verifier."""
import json
from pathlib import Path
import sys
import certificate

sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'construction'))
import whole


def crosscheck(path):
    doc=json.loads(Path(path).read_text())
    own=certificate.check(doc)
    n=doc['n']
    ceiling,needs=whole.ambiguous(n)
    fs={str(k):doc['rough_factors'][str(k)] for k in needs}
    independent=whole.replay({'n':n,'small_prime_bound':whole.B,'ceiling':ceiling,
                              'primes':doc['pminus1'],'factors':fs})
    if independent['violations_k_and_tau']!=own['violations']:
        raise ValueError('the two all-shift classifications disagree')
    print(n,'same',own['count'],'violations via exact global maximum tau',ceiling,
          'and H1 last shift',own['last_shift_requiring_H1_check'])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('the independent checker uses assertions')
    for path in sys.argv[1:]:
        crosscheck(path)

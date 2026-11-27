"""Square-residue gap restrictions in each of the 1,728 exceptional wheel classes."""
import ast
from collections import Counter
from functools import lru_cache
from math import gcd, prod
from pathlib import Path
import struct
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
VARIANTS = HERE.parent / 'construct/variants'
POWERS = (128, 27, 25, 49, 11, 13, 17, 19, 23, 29, 31, 37)
MODULUS = prod(POWERS)
PAIRS = ((7, 14), (15, 30), (21, 42))
LIMIT = 8192


def array_data(z, name):
    data = z.read(name + '.npy')
    assert data[:8] == b'\x93NUMPY\x01\x00'
    offset = 10 + int.from_bytes(data[8:10], 'little')
    header = ast.literal_eval(data[10:offset].decode('ascii').strip())
    assert header['descr'] == '<u8' and header['fortran_order'] is False
    return struct.unpack_from(f'<{header["shape"][0]}Q', data, offset)


def exceptional():
    result = {}
    for branch in (16, 56, 120):
        for version in (62, 64):
            with ZipFile(VARIANTS / f'{branch}-{version}.npz') as z:
                assert array_data(z, 'modulus') == (MODULUS,)
                for r in array_data(z, 'residues'):
                    assert r not in result
                    result[r] = branch
    assert Counter(result.values()) == {16: 1488, 56: 84, 120: 156}
    return result


@lru_cache(None)
def allowed(modulus, shift):
    squares = {i*i % modulus for i in range(modulus)}
    one_period = sum(1 << s for s in range(modulus)
                     if (s*s - 1 + shift) % modulus in squares)
    # Repeat its bit pattern to cover the whole range of half-gaps.
    bits = one_period
    length = modulus
    while length <= LIMIT:
        bits |= bits << length
        length *= 2
    return bits & ((1 << (LIMIT + 1)) - 1)


def admissible(r, h, powers):
    bits = (1 << (LIMIT + 1)) - 2
    for m in powers:
        modulus = m // gcd(m, h)
        bits &= allowed(modulus, r // h % modulus)
    return bits


def first(bits):
    return (bits & -bits).bit_length() - 1 if bits else LIMIT + 1


def necessary_three(values):
    # One split per pair is required when all six bounded-prime cases are absent.
    groups = [values[a] | values[b] for a, b in PAIRS]
    maxima = []
    for twin_group in range(-1, 3):
        if twin_group >= 0 and not groups[twin_group] & 2:
            continue
        maxima.append(max(1 if i == twin_group else first(group & ~2)
                          for i, group in enumerate(groups)))
    return min(maxima)


def main():
    residues = exceptional()
    h_values = [h for pair in PAIRS for h in pair]
    coarse_powers = (8, 9, 5, 7, 11, 13, 17, 19, 23)
    print('n divisible by', prod(coarse_powers), 'least nontwin half-gaps',
          {h: first(admissible(0, h, coarse_powers) & ~2) for h in h_values})
    bounds = Counter()
    with (HERE / 'build/exceptional-gaps.tsv').open('w') as out:
        for r, branch in sorted(residues.items()):
            assert r % prod(coarse_powers) == 0
            sets = {h: admissible(r, h, POWERS) for h in h_values}
            bound = necessary_three(sets)
            bounds[bound] += 1
            print(branch, r, *(first(sets[h] & ~2) for h in h_values),
                  bound, sep='\t', file=out)
    for quantile in (0, .25, .5, .75, 1):
        ordered = sorted(bounds.elements())
        index = int(quantile * (len(ordered) - 1))
        print(f'{quantile:.2f} quantile of maximum required half-gap: {ordered[index]}')
    print('residues with lower bound above', LIMIT, ':', bounds[LIMIT + 1])
    print('smallest lower bound multiplicity:', bounds[min(bounds)])


if __name__ == '__main__':
    main()

"""Inspect the 1,728 exceptional classes and the 23-24 low-budget shifts (tau(C_h) <= 7)."""
import ast
import json
import math
import struct
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
CONSTRUCT = ROOT / "research/second/construct"
VARIANTS = CONSTRUCT / "variants"

POWERS = (128, 27, 25, 49, 11, 13, 17, 19, 23, 29, 31, 37)
M_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
PP = list(zip(M_PRIMES, POWERS))
MODULUS = math.prod(POWERS)

def array_data(z, name):
    data = z.read(name + '.npy')
    offset = 10 + int.from_bytes(data[8:10], 'little')
    header = ast.literal_eval(data[10:offset].decode('ascii').strip())
    return struct.unpack_from(f'<{header["shape"][0]}Q', data, offset)

def exceptional():
    result = {}
    for branch in (16, 56, 120):
        for version in (62, 64):
            with ZipFile(VARIANTS / f'{branch}-{version}.npz') as z:
                for r in array_data(z, 'residues'):
                    result[r] = branch
    return result

def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e

def tau_mod(x):
    t = 1
    for p, pe in PP:
        g = math.gcd(abs(x), pe)
        t *= (vp(g, p) + 1)
    return t

def is_sq_mod_pe(val, p, e):
    pe = p ** e
    v = val % pe
    if v == 0: return True
    if p == 2:
        if e == 1: return True
        if e == 2: return v % 4 == 1
        return v % 8 == 1
    return pow(v, (p - 1) // 2, p) == 1

def square_escape_masks(r, h, max_tau_c=7):
    """Return all (upgrade_parity_mask_over_M_primes, min_tau_D) where C_h can be a square
    (unit: 1*tau(D) <= h+2, or prime square: 3*tau(D) <= h+2) compatible with mod M."""
    # Find d = gcd(r - h, MODULUS)
    free_idx = []
    fixed_tau = 1
    base_parity = 0
    rem_pp = []
    diff = r - h
    d = math.gcd(abs(diff), MODULUS)
    for i, (p, pe) in enumerate(PP):
        g = math.gcd(abs(diff), pe)
        e_g = vp(g, p)
        if e_g % 2 == 1:
            base_parity |= (1 << i)
        if g == pe:
            free_idx.append((i, p, e_g))
        else:
            fixed_tau *= (e_g + 1)
            rem_pp.append((p, pe // g, vp(pe // g, p)))
    # Enumerate actual upgrade exponent tuples (j_0, ...) with tau(D) <= h+2 (unit) or 3*tau(D) <= h+2 (sq)
    # Wait: even just unit requires tau(D) <= h+2.
    # Let's track unit-allowed parity vectors and square-allowed parity vectors separately!
    unit_vecs = set()
    sq_vecs = set()
    def dfs(idx, cur_tau, cur_par):
        if cur_tau > h + 2:
            return
        if idx == len(free_idx):
            # Check quadratic residue for cur_par XOR base_parity (wait: upgrade mask is cur_par ^ base_parity)
            upg_mask = cur_par ^ base_parity
            ok = True
            for p, q_pe, q_e in rem_pp:
                val = (diff // d) % q_pe
                for _, fp, _ in free_idx:
                    # find prime index
                    pass
                for i2, (p2, _) in enumerate(PP):
                    if (upg_mask >> i2) & 1:
                        val = (val * pow(p2, -1, q_pe)) % q_pe
                if not is_sq_mod_pe(val, p, q_e):
                    ok = False
                    break
            if ok:
                unit_vecs.add(cur_par)
                if 3 * cur_tau <= h + 2:
                    sq_vecs.add(cur_par)
            return
        i, p, e0 = free_idx[idx]
        j = 0
        while True:
            nt = cur_tau * (e0 + j + 1)
            if nt > h + 2:
                break
            dfs(idx + 1, nt, cur_par ^ ((j & 1) << i))
            j += 1
    dfs(0, fixed_tau, base_parity)
    return unit_vecs, sq_vecs

exc = exceptional()
print(f"Loaded {len(exc)} exceptional classes.")

# Check common shifts across all 1,728 exceptional classes
# Specifically, for each exceptional class, find all h <= 400 with 8*tau_mod(r - h) > h + 2 (outside compulsory 14)
CORE = {1,2,3,4,5,6,8,9,10,12,18,20,24}
sq_escape_counts = Counter()
unit_escape_counts = Counter()
max_sq_escapes = 0
max_unit_escapes = 0
example_sq = None
shift_freq_b6 = Counter()
shift_freq_b8 = Counter()

for idx, (r, br) in enumerate(exc.items()):
    K = CORE | {br}
    b6 = []
    b8 = []
    sq_shifts = []
    unit_shifts = []
    for h in range(1, 365):
        if h in K: continue
        td = tau_mod(r - h)
        if 8 * td > h + 2:
            if 6 * td > h + 2:
                b6.append(h)
                shift_freq_b6[h] += 1
            else:
                b8.append(h)
            shift_freq_b8[h] += 1
            uvecs, svecs = square_escape_masks(r, h)
            if svecs:
                sq_shifts.append((h, svecs))
            if uvecs:
                unit_shifts.append((h, uvecs))
    sq_escape_counts[len(sq_shifts)] += 1
    unit_escape_counts[len(unit_shifts)] += 1
    if len(sq_shifts) > max_sq_escapes:
        max_sq_escapes = len(sq_shifts)
        example_sq = (r, br, sq_shifts)
    if len(unit_shifts) > max_unit_escapes:
        max_unit_escapes = len(unit_shifts)

print("Across ALL 1,728 exceptional classes (shifts h <= 364 with tau(C_h) <= 7):")
print("  Number of shifts with local PRIME-SQUARE escape:", dict(sorted(sq_escape_counts.items())))
print("  Number of shifts with local UNIT/SQUARE escape: ", dict(sorted(unit_escape_counts.items())))
if example_sq:
    r, br, sqs = example_sq
    print(f"  Max sq escapes example: branch={br}, r={r}, shifts={[h for h,_ in sqs]}")

print("\nShifts present in ALL 1,728 exceptional classes with tau(C_h) <= 5 (6*tau > h+2):")
print(" ", sorted(h for h, c in shift_freq_b6.items() if c == 1728))
print("Shifts present in ALL 1,728 exceptional classes with tau(C_h) <= 7 (8*tau > h+2):")
print(" ", sorted(h for h, c in shift_freq_b8.items() if c == 1728))

# Also inspect almost-minima JSONs!
print("\nInspecting almost-minima-{16,56,120}.json:")
for br in (16, 56, 120):
    data = json.loads((CONSTRUCT / f"almost-minima-{br}.json").read_text())
    lens = Counter(len(v) for v in data.values())
    print(f"  Branch {br}: {len(data)} classes, len dist={dict(sorted(lens.items()))}")
    # show one minimum class
    min_len = min(lens)
    r_str, hs = next((k, v) for k, v in data.items() if len(v) == min_len)
    print(f"    Example min ({min_len}) r={r_str}: shifts={hs}")

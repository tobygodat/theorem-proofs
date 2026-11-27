"""Check ALL 1,728 exceptional classes for local cubic feasibility and check almost-minima/certificates for square escapes."""
import ast
import gzip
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

exc = exceptional()

# 1. On each of the 1,728 exceptional classes, for each h in {7,14,15,21,28,30,36,42,60}:
#    Can n = h*(p^3 + 1) lie in residue class r mod M (with p coprime to M, and (p-1)/2, p^2+p+1 coprime to M)?
B6_exact = [7, 14, 15, 21, 28, 30, 36, 42, 60]

# Precompute for each (p_mod, pe) the allowed values of (p^3 + 1) mod pe for p coprime to p_mod
# (and optionally (p-1)/2, p^2+p+1 coprime to p_mod for p_mod > 2)
def allowed_cube_vals(p_mod, pe, use_cp=True):
    vals = set()
    for p in range(pe):
        if math.gcd(p, p_mod) != 1: continue
        if use_cp and p_mod > 2:
            if (p - 1) % p_mod == 0: continue
            if (p*p + p + 1) % p_mod == 0: continue
        vals.add((p**3 + 1) % pe)
    return vals

allowed_plain = {(p, pe): allowed_cube_vals(p, pe, False) for p, pe in PP}
allowed_cp = {(p, pe): allowed_cube_vals(p, pe, True) for p, pe in PP}

def cube_admissible(r, h, allowed_dict):
    for p, pe in PP:
        # need h * (p^3 + 1) == r (mod pe)
        g = math.gcd(h, pe)
        if r % g != 0:
            return False
        mod = pe // g
        h_inv = pow(h // g, -1, mod)
        target = ((r // g) * h_inv) % mod
        # check if any v in allowed_dict[(p, pe)] satisfies v % mod == target
        if not any(v % mod == target for v in allowed_dict[(p, pe)]):
            return False
    return True

print("=== CUBIC ADMISSIBILITY ON ALL 1,728 EXCEPTIONAL CLASSES ===")
for label, ad in [("plain (gcd(p,M)=1)", allowed_plain), ("with cube_primes ((p-1)/2, p^2+p+1 coprime to M)", allowed_cp)]:
    counts_per_h = Counter()
    max_cubes_in_class = Counter()
    max_cubes_in_6 = Counter()
    for r, br in exc.items():
        c9 = 0
        c6 = 0
        for h in B6_exact:
            if cube_admissible(r, h, ad):
                counts_per_h[h] += 1
                c9 += 1
                if h in (7, 14, 15, 21, 30, 42):
                    c6 += 1
        max_cubes_in_class[c9] += 1
        max_cubes_in_6[c6] += 1
    print(f"\n  {label}:")
    print("    Classes admitting CubeAt(h):", {h: counts_per_h[h] for h in B6_exact})
    print("    # of B6_exact shifts locally admitting cube:", dict(sorted(max_cubes_in_class.items())))
    print("    # of 6-set shifts locally admitting cube:   ", dict(sorted(max_cubes_in_6.items())))

# 2. Check square escapes on ALL classes in almost-minima-{16,56,120}.json (and B10 shifts on the 1,728 classes)!
def vp(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e

def is_sq_mod_pe(val, p, e):
    pe = p ** e
    v = val % pe
    if v == 0: return True
    if p == 2:
        if e == 1: return True
        if e == 2: return v % 4 == 1
        return v % 8 == 1
    return pow(v, (p - 1) // 2, p) == 1

def has_square_escape(r, h):
    diff = r - h
    d = math.gcd(abs(diff), MODULUS)
    free_idx = []
    fixed_tau = 1
    rem_pp = []
    for i, (p, pe) in enumerate(PP):
        g = math.gcd(abs(diff), pe)
        eg = vp(g, p)
        if g == pe:
            free_idx.append((i, p, eg))
        else:
            fixed_tau *= (eg + 1)
            rem_pp.append((p, pe // g, vp(pe // g, p)))
    found = [False]
    def dfs(idx, cur_tau, upg_mask):
        if found[0] or cur_tau > h + 2: return
        if idx == len(free_idx):
            ok = True
            for p, q_pe, q_e in rem_pp:
                val = (diff // d) % q_pe
                for i2, (p2, _) in enumerate(PP):
                    if (upg_mask >> i2) & 1:
                        val = (val * pow(p2, -1, q_pe)) % q_pe
                if not is_sq_mod_pe(val, p, q_e):
                    ok = False
                    break
            if ok:
                found[0] = True
            return
        i, p, e0 = free_idx[idx]
        j = 0
        while True:
            nt = cur_tau * (e0 + j + 1)
            if nt > h + 2: break
            dfs(idx + 1, nt, upg_mask ^ ((j & 1) << i))
            j += 1
    dfs(0, fixed_tau, 0)
    return found[0]

print("\n=== CHECKING SQUARE ESCAPES ON almost-minima-{16,56,120}.json ===")
for br in (16, 56, 120):
    data = json.loads((CONSTRUCT / f"almost-minima-{br}.json").read_text())
    sq_cnt = Counter()
    for r_str, hs in data.items():
        r = int(r_str)
        n_sq = sum(1 for h in hs if has_square_escape(r, h))
        sq_cnt[n_sq] += 1
    print(f"  Branch {br} ({len(data)} minimal classes): # of shifts with local unit/sq escape = {dict(sorted(sq_cnt.items()))}")

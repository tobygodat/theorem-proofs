"""Independently recover 2520 | n for solutions with n > 6,350,464."""

LIMIT = 64


def lift():
    residues = [0]
    old = 1
    tables = []
    for p, e in ((2,6),(3,4),(5,2),(7,2)):
        cap = p**e
        mod = old*cap
        vals = []
        for x in range(cap):
            if x == 0:
                vals.append((e+1,False))
            else:
                a = 0
                while x%p==0:
                    x//=p
                    a+=1
                vals.append((a+1,True))
        tables.append((cap,vals))
        def survives(r):
            for k in range(1,LIMIT+1):
                count = 1
                exact = True
                for q, v in tables:
                    t, ok = v[(r-k)%q]
                    count*=t
                    exact &= ok
                # With exact exponents the smooth part is <=mod<n-k, so the
                # coprime cofactor is greater than one and has two divisors.
                if count*(2 if exact else 1)>k+2:
                    return False
            return True
        residues = [r for s in residues for r in range(s,mod,old) if survives(r)]
        print(mod, len(residues))
        old = mod
    assert old == 6350400 and len(residues) == 2205
    assert all(r%2520==0 for r in residues)
    return residues


if __name__ == "__main__":
    lift()

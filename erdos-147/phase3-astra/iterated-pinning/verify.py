"""Finite enumeration and exact exponent checks for the iterated-pinning report."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, comb, factorial, log, prod
from random import Random


def degrees(edges):
    return Counter(a for a, b in edges), Counter(b for a, b in edges)


def maximum(counts):
    return max(counts.values(), default=0)


def delta(edges):
    return max(map(maximum, degrees(edges)))


def vertices(edges):
    return {(side, v) for edge in edges for side, v in enumerate(edge)}


def matchings(edges, t):
    return {tuple(sorted(y)) for y in combinations(edges, t) if len(vertices(y)) == 2*t}


def transpose(edges):
    return {(b, a) for a, b in edges}


def opposite(host, e, f):
    a, b = e
    c, d = f
    return a != c and b != d and (a, d) in host and (c, b) in host


def cycle_load(host):
    return {e: sum(opposite(host, e, f) for f in host) for e in host}


def bucket(k):
    return 1 << (k.bit_length()-1) if k else 0


def neighbors(host):
    adj = defaultdict(set)
    for a, b in host:
        adj[a].add(b)
    return adj


def local_loads(adj):
    return Counter(v for y in adj for v in vertices(y[1]))


def rule2(graph, denom):
    """Peel a symmetric matching graph, recording the endpoint of each deletion."""
    current = {y: set(nbrs) for y, nbrs in graph.items()}
    cover = defaultdict(set)
    while True:
        choice = None
        for y, nbrs in current.items():
            for v, count in local_loads(nbrs).items():
                if denom*count > len(nbrs):
                    choice = y, v
                    break
            if choice is not None:
                break
        if choice is None:
            break
        y, v = choice
        cover[y].add(v)
        for z in list(current[y]):
            if v in vertices(z[1]):
                current[y].remove(z)
                current[z].remove(y)
    for y, nbrs in graph.items():
        assert denom*maximum(local_loads(current[y])) <= len(current[y])
        assert len(cover[y]) <= ceil(denom*(1+log(max(1, len(graph)))))
        for z in nbrs-current[y]:
            assert vertices(z[1]) & cover[y] or vertices(y[1]) & cover[z]
    return any(current.values())


def audit_star_payload(host, groups):
    for (side, scales, s), entries in groups.items():
        oriented = transpose(host) if side else host
        adj = neighbors(oriented)
        mass = sum(h*h for _, _, h in entries)
        tuples = {(c, aa) for c, aa, _ in entries}
        d1, d2 = scales
        assert 16*s*s*d1*d2*len(tuples) >= mass
        counts = Counter(c for c, aa in tuples)
        c = max(counts, key=lambda v: F(counts[v], len(adj[v])))
        hood = adj[c]
        classes = [{(v, w) for v in adj.keys()-{c} if bucket(len(adj[v] & hood)) == d
                    for w in adj[v] & hood} for d in scales]
        z = sum(opposite(oriented, e, f) for e in classes[0] for f in classes[1])
        # In an equal bucket each rectangle supplies four ordered opposite pairs.
        assert z >= 2*counts[c]*comb(s, 2)
        assert 32*z*len(host)*d1*d2 >= len(hood)*mass


def audit_relation(host, first, second, t=2, diagonals=None, peel=False):
    """Compute both directions independently, including all empty fibers."""
    if diagonals:
        rows, cols = neighbors(host), neighbors(transpose(host))

    def related(e, f):
        if not opposite(host, e, f):
            return False
        if not diagonals:
            return True
        u = len(rows[e[0]] & rows[f[0]])
        w = len(cols[e[1]] & cols[f[1]])
        return (bucket(u), bucket(w)) == diagonals

    spectra = []
    graph = {}
    for i, (src, dst) in enumerate(((first, second), (second, first))):
        rel = {e: {f for f in dst if related(e, f)} for e in src}
        reverse = {f: {e for e in src if f in rel[e]} for f in dst}
        z = sum(map(len, reverse.values()))
        xs = []
        star_groups = defaultdict(list)
        adj = [neighbors(host), neighbors(transpose(host))]
        for y in matchings(src, t):
            fiber = set.intersection(*(rel[e] for e in y))
            x, h = len(fiber), delta(fiber)
            nbrs = {(1-i, yp) for yp in matchings(fiber, t)}
            graph[i, y] = nbrs
            assert factorial(t)*len(nbrs) >= x**t-t*(t-1)*h*x**(t-1)
            assert factorial(t-1)*maximum(local_loads(nbrs)) <= h*x**(t-1)
            if t == 2 and h >= 2:
                side, c = next((side, c) for side, deg in enumerate(degrees(fiber))
                               for c, value in deg.items() if value == h)
                aa = tuple(sorted(e[side] for e in y))
                scales = tuple(bucket(len(adj[side][c] & adj[side][a])) for a in aa)
                assert len(adj[side][c].intersection(*(adj[side][a] for a in aa))) >= h
                star_groups[side, scales, bucket(h)].append((c, aa, h))
            spectra.append((x, h))
            xs.append(x)
        audit_star_payload(host, star_groups)
        assert sum(xs) == sum(len(matchings(j, t)) for j in reverse.values())
        e = len(src)
        dr, dc = map(maximum, degrees(src))
        active = sum(x > 0 for x in xs)
        sr, sc = degrees(src)
        tr, tc = degrees(dst)
        ij = {(a, b) for a, b in host if a in sr and b in tc}
        ji = {(a, b) for a, b in host if a in tr and b in sc}
        k_ij, d_ji = maximum(degrees(ij)[1]), maximum(degrees(ji)[0])
        assert factorial(t)*active <= min(e**t, dr**t*k_ij**(t-1)*len(ij),
                                          dc**t*d_ji**(t-1)*len(ji))
        if z and 2*t*(t-1)*delta(src)*len(dst) <= z:
            assert 2*factorial(t)*sum(xs)*len(dst)**(t-1) >= z**t
        assert sum(x**t for x in xs)*active >= sum(x**(t-1) for x in xs)*sum(xs)

    for y, nbrs in graph.items():
        assert all(y in graph[z] for z in nbrs)
    edges = sum(map(len, graph.values()))//2
    conflicts = sum(maximum(local_loads(n)) for n in graph.values())
    for limit in (1, 2*t):
        if edges <= limit*conflicts and spectra:
            c = t*(t-1)+2*t*limit
            a = sum(x**t for x, h in spectra)
            den = sum(x**(t-1) for x, h in spectra)
            assert a <= c*sum(h*x**(t-1) for x, h in spectra)
            high = sum(h**t for x, h in spectra if 2*c*h*den >= a)
            assert high*(2*c)**t >= a
    if peel:
        rule2(graph, 2*t)
    return graph


def audit_pins(host, t):
    adj = neighbors(host)
    loads = cycle_load(host)
    u = max(loads.values(), default=0)
    mass = defaultdict(Counter)
    link_payload = Counter()
    for c, hood in adj.items():
        classes = defaultdict(set)
        for a in adj.keys()-{c}:
            classes[bucket(len(adj[a] & hood))].add(a)
        classes = {d: aa for d, aa in classes.items() if d >= 2}
        slices = {}
        for d, aa in classes.items():
            child = {(a, b) for a in aa for b in adj[a] & hood}
            slices[d] = child
            dr, dc = map(maximum, degrees(child))
            assert dr < 2*d and dc*(d-1) <= u and len(child) <= len(hood)*dc
            for w in hood:
                link = {(a, b) for a, b in child if (a, w) in child and b != w}
                assert len(link) <= loads[c, w]
                assert all(d-1 <= k < 2*d for k in degrees(link)[0].values())
        for ds in product(classes, repeat=t):
            counts, tagged_links = Counter(), Counter()
            for aa in product(*(classes[d] for d in ds)):
                if len(set(aa)) != t:
                    continue
                common = hood.intersection(*(adj[a] for a in aa))
                s = bucket(len(common))
                if s < 2:
                    continue
                counts[s] += 1
                for w in common:
                    tagged_links[w, s] += (len(common)-1)*(len(common)-2)
            union = set().union(*(slices[d] for d in ds))
            q = sum(cycle_load(union).values())//4
            k = maximum(degrees(union)[1])
            for s, tc in counts.items():
                mass[ds, s][c] = tc
                assert tc*comb(s, 2) <= 2*q*k**(t-2)
                for i, j in combinations(range(t), 2):
                    z = sum(opposite(host, e, f) for e in slices[ds[i]] for f in slices[ds[j]])
                    lost = prod(maximum(degrees(slices[ds[l]])[1]) for l in range(t)
                                if l not in (i, j))
                    assert lost*z >= 2*tc*comb(s, 2)
                    for w in hood:
                        links = [{(a, b) for a, b in slices[d] if b != w and (a, w) in slices[d]}
                                 for d in ds]
                        zl = sum(opposite(host, e, f) for e in links[i] for f in links[j])
                        lost_l = prod(maximum(degrees(links[l])[1]) for l in range(t)
                                      if l not in (i, j))
                        assert zl*lost_l >= tagged_links[w, s]
                for w in hood:
                    link_payload[ds, s, c, w] = tagged_links[w, s]
    for (ds, s), weights in mass.items():
        total = sum(weights.values())
        assert max(F(tc, len(adj[c])) for c, tc in weights.items()) >= F(total, len(host))
        payload = sum(v for (dp, sp, _, _), v in link_payload.items() if (dp, sp) == (ds, s))
        assert payload >= total*s*(s-1)*(s-2)


def audit_nested(host, selectors):
    live = set(host)
    pins = [set(), set()]
    for side, c, d in selectors:
        oriented = live if side == 0 else transpose(live)
        adj = neighbors(oriented)
        assert c in adj
        hood = adj[c]
        aa = {a for a in adj.keys()-{c} if bucket(len(adj[a] & hood)) == d}
        oriented = {(a, b) for a in aa for b in adj[a] & hood}
        live = oriented if side == 0 else transpose(oriented)
        assert c not in pins[side]
        pins[side].add(c)
        assert set(product(*pins)) <= host
        for a, b in live:
            assert a not in pins[0] and b not in pins[1]
            assert all((v, b) in host for v in pins[0])
            assert all((a, v) in host for v in pins[1])
    return live, pins


def exhaustive():
    grid = list(product(range(3), repeat=2))
    for mask in range(1 << len(grid)):
        host = {e for i, e in enumerate(grid) if (mask >> i) & 1}
        audit_relation(host, host, host)
        audit_pins(host, 2)
    print("PASS  all 512 labeled 3-by-3 hosts, exact fiber and pin counts")


def benchmarks():
    rng = Random(147)
    base = {(a, b) for a in range(7) for b in range(4) if rng.random() < .62}
    blow = {(a, 2*b+j) for a, b in base for j in (0, 1)}
    # Each column block samples its own row support, then samples edges inside it.
    cluster = set()
    for j in range(3):
        support = rng.sample(range(8), 5)
        cluster.update((a, 3*j+i) for a in support for i in range(3) if rng.random() < .7)
    crown = {(a, b) for a, b in product(range(6), repeat=2) if a != b}
    for name, graph in (("G_blowW", blow), ("G_cluster", cluster), ("crown", crown)):
        for host in (graph, transpose(graph)):
            audit_pins(host, 2)
            audit_pins(host, 3)
            audit_relation(host, host, host, peel=True)
            for du, dw in product((2, 4), repeat=2):
                audit_relation(host, host, host, diagonals=(du, dw))
            a = {e for e in host if e[0] % 2}
            audit_relation(host, a, host-a, t=3, peel=True)
        print(f"PASS  {name}, {len(graph)} edges, two orientations and colored relations")

    asym = {(0, j) for j in range(5)} | {(a, j) for a in (1, 2) for j in range(2)}
    asym |= {(a, j) for a in (3, 4) for j in range(4)}
    audit_pins(asym, 2)
    mixed = {(0, j) for j in range(9)}
    mixed.update((a, j) for a in (1, 2) for j in range(4))
    mixed.update((3, j) for j in range(8))
    audit_pins(mixed, 3)
    a = {e for e in asym if e[0] in (1, 2)}
    b = {e for e in asym if e[0] in (3, 4)}
    assert sum(opposite(asym, e, f) for e in a for f in b) == 8
    audit_relation(asym, a, b, peel=True)
    # Arbitrary source colors can have tiny degrees even when all matchings are active.
    ambient = set(product(range(6), repeat=2))
    diagonal = {(j, j) for j in range(5)}
    audit_relation(ambient, diagonal, {(5, 5)})
    for m in (5, 9, 14):
        flat = set(product(range(3), range(m)))
        for y in matchings(flat, 2):
            fiber = {f for f in flat if all(opposite(flat, e, f) for e in y)}
            assert len(fiber) == delta(fiber) == m-2 and not matchings(fiber, 2)
        link = {(a, b) for a, b in flat if a != 0 and b != 0}
        assert all(not matchings({f for f in link if opposite(link, e, f)}, 2) for e in link)
        assert sum(cycle_load(link).values()) == 4*comb(m-1, 2)
    complete = set(product(range(9), repeat=2))
    live, pins = audit_nested(complete, [(0, 0, 8), (1, 0, 8), (0, 1, 8)])
    assert len(live) == 56 and pins == [{0, 1}, {0}]
    for i in range(3):
        remaining, _ = audit_nested(crown, [(0, j, bucket(6-j-2)) for j in range(i+1)])
        assert len(remaining) == (5-i)*(4-i)
    print("PASS  unequal pin buckets, alternating and same-side nested pins")

    # Actual p=2, s=20 norm graph as a bipartite double cover, exact by symmetry.
    size = 2**19
    for omitted in range(4):
        m = size-omitted
        # The opposite row avoids both endpoint indices. Its column avoids all three.
        e, load = m*(m-1), (m-2)*(m-3)
        assert e*load == 4*comb(m, 2)*comb(m-2, 2)
        low = (m-4)*(m-5)  # any 2-matching fiber contains a crown on >=m-4 indices
        assert low > 100*(m-1)
    # Two copies share row 0 and column 0, with their diagonal edge absent.
    # A mixed 4-cycle would have to use odd paths joining these two vertices
    # in different copies. Both paths have length at least three.
    small_crown = {(a, b) for a, b in product(range(5), repeat=2) if a != b}
    copied = {(a+4 if a else 0, b+4 if b else 0) for a, b in small_crown}
    overlay = small_crown | copied
    assert set(cycle_load(overlay).values()) == {6}
    audit_relation(overlay, overlay, overlay, peel=True)
    audit_pins(overlay, 2)
    size_exponent = F(9, 20)
    degree = size_exponent*F(19, 20)
    components = F(8, 5)-size_exponent-degree
    assert (size_exponent+components, degree) == (F("1.1725"), F(".4275"))
    assert components+size_exponent*F(76, 20) == F("2.4325")
    assert size_exponent*F(18, 20) == F(".405")
    assert size_exponent*F(17, 20) == F(".3825")
    s3 = size_exponent*F(17, 20)
    assert s3-F(".30") == F(".0825")
    assert s3-F(3, 4)*F(".405") == F(".07875")
    print("PASS  Test #19 characteristic-two component, overlap and scale requirements")


def clean_demo():
    # Many isolated edges make the cleaning threshold fall below each core load.
    host = set(product(range(4), repeat=2))
    padding = {(20+i, 20+i) for i in range(4000)}
    original = len(host)+len(padding)
    while host:
        loads = cycle_load(host)
        q = sum(loads.values())//4
        e = max(host, key=loads.get)
        if loads[e]*(len(host)+len(padding)) <= 16*log(8008)*q:
            break
        host.remove(e)
    assert sum(cycle_load(host).values()) == 0
    assert len(host)+len(padding) >= original/2
    e0, pad, degree, q0 = F(5, 3), F(41, 24), F(2, 3), F(8, 3)
    assert (q0-degree-pad, 2*q0-3*pad) == (F(7, 24), F(5, 24))
    assert e0 < pad and 2*degree-pad == -F(3, 8) and 16-F(64, 3) < 0
    # Compressed exact instance: one actual characteristic-two crown and many K_{3,D}.
    m = 2**19
    d = m//2
    core_e = m*(m-1)
    core_q = comb(m, 2)*comb(m-2, 2)
    copies = (1024*core_e+3*d-1)//(3*d)
    pad_e, pad_q = copies*3*d, copies*3*comb(d, 2)
    e, q = core_e+pad_e, core_q+pad_q
    assert q > (m-1)*e and q*q > e**3 and 2*pad_e >= e
    assert pad_q*pad_q < pad_e**3
    # The padding alone meets the returned cap (all its edge loads are equal).
    assert 2*(d-1)*pad_e == 4*pad_q
    vcount = 2*m+copies*(3+d)
    # Every output with >=e/2 surviving edges has <= half its cycle incidences
    # on the core: 16 log(vcount) * core_e/(e/2) <= 2.
    assert 16*vcount.bit_length()*core_e <= e
    # Hence Q(F)<=2*pad_q, for every returned F.
    assert 32*pad_q*pad_q < e**3
    print("PASS  heavy-edge cleaning, compressed all-active example and asymptotic exponents")


def exponents():
    v, root = F(".8"), F(".6")
    for j in range(201, 334):
        d = F(j, 1000)
        for ss in (1, 30, 65, 100):
            s = F(ss, 1000)
            assert 2*s+v-d-min(root, 2*d) == max(2*s+F(".2")-d, 2*s+v-3*d)
    assert v-3*F(".25") == F(".05")
    feedback = F(9, 35)
    assert v-3*feedback == (feedback-F(".2"))/2
    for tau in (F(".05"), F(".15"), F(".3")):
        assert tau-3*tau/2 == -tau/2
        assert F(".6")+tau/2-3*tau/2 == F(".6")-tau
    d, s = F(".32"), F(".065")
    k1, e1, q1 = v-d, root+v-d, s+root+2*v-2*d
    v1, s2 = q1-e1, 2*q1-3*e1
    assert (k1, e1, q1, v1, s2) == tuple(map(F, (".48", "1.08", "1.625", ".545", ".010")))
    d2 = F(".23")
    k2 = min(d, v1-d2)
    e2 = k1+k2
    q2 = s2+k1+2*v1-2*d2
    active = min(2*e2, 2*d2+k2+e2, 2*k2+d2+e2)
    assert q2-e2-max(d2, k2) == F(".010")
    assert 2*q2-e2-active == -F(".125")
    sl = F(".13")
    assert 4*sl+v-4*d == F(".04") and d-2*sl == F(".06")
    eps, lower = F(".0001"), F(".03")
    assert 5*eps < lower < (d-F(".2"))/2
    assert 2*lower+v+3*eps-d-min(root+eps, 2*d) < 0
    assert F("1.40")+4*eps-d < F("1.20")-eps/2
    # Check cancellation (6) at rank >2 and both directions of (7).
    for t in (2, 3, 4, 5, 10):
        q = s+root+2*v-2*d
        e = root+v-d
        active = min(t*e, root+t*v)
        assert t*q-(t-1)*e-active == t*s+v-d-min((t-1)*root, t*d)
    for t in range(2, 9):
        for di, dj in ((F(".24"), F(".32")), (F(".32"), F(".24"))):
            z = s+root+2*v-di-dj
            ei, ej = root+v-di, root+v-dj
            assert t*z-(t-1)*ej-min(t*ei, root+t*v) == t*s+v-dj-min((t-1)*root, t*di)
            zl = 2*s+2*v-di-dj
            assert t*zl-(2*t-1)*v == 2*t*s+v-t*(di+dj)
            assert (v-di)+v-zl == dj-2*s
    print("PASS  zero-slack corner, lower strip, link collisions and odd-degree formulas")


if __name__ == "__main__":
    exhaustive()
    benchmarks()
    clean_demo()
    exponents()
    print("100% PASS")

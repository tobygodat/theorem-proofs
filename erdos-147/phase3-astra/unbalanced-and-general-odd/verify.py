"""Exact checks for the dyadic envelopes and the matching and star counts."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial
from random import Random


def profile(t, alpha, eps=F(0)):
    h = (1 + alpha) * F(2*t, 2*t+1) + eps
    return h, h-1, h-alpha


def support_pieces(t, x, y, eps):
    """Lines bounding log partner count, on each closed codegree interval."""
    h, _, _ = profile(t, x+y-1, eps)
    u, v = h-x, h-y
    basic = [(x, 0), (u+v, -1)]
    z0 = eps + F(t-1, t)*u
    z1 = eps + F(t, t+1)*u
    for lo, hi, extra in (
        (0, z0, []),
        (z0, z1, [((2*t+1)*eps+2*t*u, -(2*t+1))]),
        (z1, u, [(t*(eps+u), -t)]),
    ):
        if lo <= min(hi, u):
            yield F(lo), min(hi, u), basic+extra


def vertices(t, x, y, eps=F(0)):
    for lo, hi, lines in support_pieces(t, x, y, eps):
        points = {lo, hi}
        for (b, m), (c, k) in combinations(lines, 2):
            if m != k:
                z = F(c-b, m-k)
                if lo <= z <= hi:
                    points.add(z)
        for z in points:
            yield z, min(b+m*z for b, m in lines)


def moment(t, x, y, k, eps=F(0)):
    return max(x+s+k*z for z, s in vertices(t, x, y, eps))


def threshold(t, eps=F(0), delta=F(0)):
    h, u, _ = profile(t, F(1), eps)
    ell = 2*t-2
    base = 2*t*(t-1)*h + moment(t, F(1), F(1), t+1, eps) + t*delta
    z0 = eps+F(t-1,t)*u
    c = 1+(2*t+1)*eps+2*t*u
    return max((base+ell*z0)/t**2,
               ((2*t-1)*base+ell*c)/((2*t-1)*t*t+ell))


def oriented_threshold(t, x, y, eps=F(0), delta=F(0)):
    h = profile(t, x+y-1, eps)[0]
    base = 2*t*(t-1)*h + moment(t,y,x,t+1,eps) + t*delta
    best = []
    for lo, hi, lines in support_pieces(t,x,y,eps):
        qlines = [(x+b, 2+m) for b,m in lines]
        qlines.append((base/t**2, F(2*t-2,t**2)))
        points = {lo, hi}
        for (b,m),(c,k) in combinations(qlines,2):
            if m != k and lo <= (z := F(c-b,m-k)) <= hi:
                points.add(z)
        best.extend(min(b+m*z for b,m in qlines) for z in points)
    return max(best)


def leaf_terms(t):
    # Bound a sum of powers after intersecting with more leaf neighborhoods.
    terms = {(F(t),F(0),F(0))}
    for _ in range(t-2):
        next_terms = set()
        for k,b,l in terms:
            w = (k-1)/(2*t)
            next_terms.add((1+(k-1)*(1-F(1,t)),b+1,l+k-1))
            next_terms.add((k-w,b+1-w,l+(2*t+1)*w))
            next_terms.add((k,b+(t-k)/(t-1),l+t*(k-1)/(t-1)))
        terms = next_terms
    return terms


def rooted_threshold(t,eps=F(0),delta=F(0)):
    h,d,_ = profile(t,F(1),eps)
    z0 = eps+F(t-1,t)*d
    c = 1+(2*t+1)*eps+2*t*d
    moments = {}
    best = F(0)
    for k,b,l in leaf_terms(t):
        if k not in moments:
            moments[k] = moment(t,F(1),F(1),1+k,eps)
        base = 2*t*(t-1)*h+moments[k]+l*eps+t*delta
        ell = t+b
        best=max(best,(base+ell*z0)/t**2,
                 ((2*t-1)*base+ell*c)/((2*t-1)*t*t+ell))
    return best


def show():
    for t in (2, 3, 4, 5, 10):
        d = F(2*t-1, 2*t+1)
        peak = F((t-1)*(2*t-1), 2*t*t+t-2)
        old4 = (1+(t+1)*d+(2*t-2)*peak+2*t*(t-1)*(1+d))/t**2
        print('balanced',t,'floor, cap, threshold, H2, rooted',
              4*d, moment(t,F(1),F(1),2),threshold(t),old4,rooted_threshold(t))
    for i in range(11):
        a = 1+F(i,20)
        print('r=5',a,'Q cap, K_A, K_B',min(moment(2,x,y,2) for x,y
              in [(F(1),a),(a,F(1))]),moment(2,a,F(1),3),moment(2,F(1),a,3))


def check_exponents():
    cases = 0
    reference = {2:F(86,35), 3:F(79,27), 4:F(919,288), 5:F(4613,1375), 10:F(5527,1500)}
    reference_h2 = {2:F(199,80), 3:F(3529,1197), 4:F(7843,2448),
                    5:F(49013,14575), 10:F(805039,218400)}
    reference_rooted = {2:F(86,35), 3:F(8927,3087), 4:F(28967,9216),
                        5:F(567841,171875), 10:F(7650148903619,2100000000000)}
    for t,cutoff in reference_rooted.items():
        assert rooted_threshold(t) == cutoff
        h,d,_ = profile(t,F(1))
        z = 2*d-1
        degree_moment = max(moment(t,F(1),F(1),1+k)+(b+t)*z
                            for k,b,_ in leaf_terms(t))
        if t == 3:
            assert degree_moment - t*h == F(8,63)
            assert 1+(3-F(1,t))*d-cutoff == F(40,3087)
            for eps in (F(1,100000),F(1,10000)):
                for delta in (F(0),eps/10,eps/4):
                    assert rooted_threshold(t,eps,delta) == (
                        cutoff+F(2761,882)*eps+F(15,49)*delta)
    for t in reference:
        r = 2*t+1
        d = F(2*t-1,r)
        assert threshold(t) == reference[t]
        peak = F((t-1)*(2*t-1), 2*t*t+t-2)
        assert (1+(t+1)*d+(2*t-2)*peak+2*t*(t-1)*(1+d))/t**2 == reference_h2[t]
        balanced_cap = 1+(3-F(1,t))*d
        assert balanced_cap-4*d == F(1,t*r)
        first_branch_gap = (1+(t+1)*d + 2*t*(t-1)*(1+d)
                            + (2*t-2)*(1-F(1,t))*d - t*t*balanced_cap)
        assert first_branch_gap*t*r == 2*t*(t-2)**2-2
        assert 4*d-1-F(3*t,t+1)*d == F(4*t-5,r*(t+1))
        for eps in [F(0), F(1,10000), F(1,1000)]:
            delta = eps/4
            if t == 2:
                assert threshold(t,eps,delta) == F(86,35)+F(93,28)*eps+F(3,7)*delta
            aspects = {1+F(j,100*t) for j in range(101)}
            aspects.update(1+m*eps for m in (F(1,2),F(1),F(3,2)))
            for alpha in sorted(aspects):
                L = 1+alpha
                h0, U, V = profile(t,alpha)
                h = h0+eps
                K0 = (alpha+t*V+U,1+(t+1)*U)
                g = alpha-1
                floor = 4*h0-2*L
                cap = L*balanced_cap/2+(4-F(1,2*t))*eps
                assert cap-floor-(4-F(1,2*t))*eps == L/(2*t*r)
                assert min(moment(t,x,y,2,eps) for x,y in
                           ((1,alpha),(alpha,1))) == cap
                assert floor-(h0+U) == 1-2*L/r >= 0
                assert t*(floor+4*eps)-(2*t-1)*h == r*eps
                for idx,(x,y) in enumerate(((F(1),alpha),(alpha,F(1)))):
                    u, v = h-x, h-y
                    z = y-2*L/r
                    assert z >= 0
                    assert y+2*v+z+2*eps == floor+4*eps
                    assert K0[idx]+t*z-t*h0 == (0 if idx else g)
                    k = moment(t,y,x,t+1,eps)
                    assert k == K0[idx]+(2*t+1)*eps+max(F(0),(eps-g)/2)
                    need = t*t*(floor+4*eps)-2*t*(t-1)*h-t*delta
                    assert need-t*(z+2*eps)-k == (
                        (2*t*t-2*t-1)*eps-max(F(0),(eps-g)/2)
                        -t*delta-(0 if idx else g))
                    for eta in (F(0),F(1,100)):
                        xi = delta
                        w = floor+4*eps+eta-h
                        star = t*(floor+4*eps+eta)-(2*t-1)*h-delta
                        first = xi+F(r*(t-1),2*t)*eps + F(t+1,2*t)*w-v-star
                        second = F(t,2*t-1)*(xi+(t-1)*eps+w-star)-v
                        assert first == (y-F(t*t+1,t*r)*L
                                         -(t+1-F(1,t))*eps
                                         -(t-F(t+1,2*t))*eta+xi+delta)
                        if t == 2 and alpha == 1:
                            assert first == -F(5,2)*eps-F(5,4)*eta+2*delta
                            assert second == -F(1,15)-F(5,3)*eps-F(2,3)*eta+F(4,3)*delta
                    cases += 1
    expected = [(F(86,35),F(86,35)),(F(1821,700),F(517,200)),
                (F(961,350),F(68,25)),(F(23,8),F(571,200)),
                (F(3),F(299,100)),(F(25,8),F(25,8))]
    for i, pair in enumerate(expected):
        alpha = 1+F(i,10)
        assert pair == tuple(oriented_threshold(2,x,y) for x,y in
                             ((F(1),alpha),(alpha,F(1))))
    return cases


def check_sampling_and_pins():
    cases = 0
    for t in (2,3,4,5,10):
        r=2*t+1
        for step in range(1,21):
            alpha=1+F(step,20*t)
            L=1+alpha
            for kappa in (F(1),(1+alpha)/2):
                eps=(alpha-kappa)/(2*r)
                p=eps-L/r
                assert p+(1+kappa)/r == -eps
                assert (1+1/kappa)*F(2*t,r) >= 1
                biclique_size=int(L/(-p))+1
                assert biclique_size*L+biclique_size**2*p < 0
            eps=F(1,10000)
            h,U,V=profile(t,alpha,eps)
            for x,u,v in ((F(1),U,V),(alpha,V,U)):
                for mx in (x/2,x):
                    # Every upper-envelope branch loses at least this power on shrinking X.
                    y=L-x
                    rhs=max(F(2*t,r)*(mx+y),mx+(1-F(1,t))*y,y+(1-F(1,t))*mx)
                    assert rhs <= h-eps+(1-F(1,t))*(mx-x)
                q=4*h-2*L
                w=q-h
                for z in (w/3,w/2,3*w/5):
                    j=max(0,2*z-w)
                    for star in (F(1,10),u/2):
                        qh=star+2*q-x-h-2*z
                        eh=u+w-z
                        dh=w-z+j
                        assert dh+eh-qh == j-star
                        assert t*qh-(2*t-1)*eh-dh == t*star-(t-1)*u-j
                cases+=1
    return cases


def check_blocks():
    count = 0
    for t in (2,3,4,5,10):
        r = 2*t+1
        coefficient = t*(t+1)-1
        for eps in (F(0),F(1,1000)):
            for i_alpha in range(11):
                alpha = 1+F(i_alpha,10*t)
                h0 = profile(t,alpha)[0]
                for x,y in ((F(1),alpha),(alpha,F(1))):
                    u,v = h0-x,h0-y
                    L = x+y
                    assert t*v-x-t*(t-2)*L/r == (t-1)*((t+1)*x-t*y)/r >= 0
                    assert t*v-(t-1)*u == (2*t-1)*((t+1)*x-t*y)/r >= 0
                    for ii in range(21):
                        i=x*ii/20
                        for jj in range(21):
                            j=y*jj/20
                            gamma=max(F(0),i-v-eps,j-u-eps,min((i+j)/r,i/t,j/t)-eps)
                            exponent=t*i+(t-1)*j-coefficient*gamma
                            assert exponent <= t*v+coefficient*eps
                            count+=1
    return count


def matchings(edges, t):
    for chosen in combinations(sorted(edges), t):
        if all(len({e[i] for e in chosen}) == t for i in (0,1)):
            yield chosen


def oriented_bicliques(edges, t, side):
    """Count unlabelled (t+1,2) by pairs on the other side."""
    opposite = {e[1-side] for e in edges}
    adj = {b:{e[side] for e in edges if e[1-side] == b} for b in opposite}
    return sum(comb(len(adj[b] & adj[c]), t+1) for b,c in combinations(opposite,2))


def check_graph(edges, t, filtered):
    adj = {e:set() for e in edges}
    cap = [0,0]
    for e,f in combinations(sorted(edges), 2):
        if e[0]==f[0] or e[1]==f[1] or (e[0],f[1]) not in edges or (f[0],e[1]) not in edges:
            continue
        if filtered and (sum(e)+sum(f)) % 3 == 0:
            continue
        adj[e].add(f)
        adj[f].add(e)
        for side in range(2):
            ne = {b[1-side] for b in edges if b[side]==e[side]}
            nf = {b[1-side] for b in edges if b[side]==f[side]}
            cap[side] = max(cap[side],len(ne & nf))
    links = {}
    charges = [0,0]
    for y in matchings(edges,t):
        common = set.intersection(*(adj[e] for e in y))
        links[y]=common
        deg, side = max(((sum(e[i]==v for e in common), i)
                         for i in range(2) for v in {e[i] for e in common}),
                        default=(0,0))
        if deg >= 2:
            charges[side] += comb(deg,2)
            assert deg <= cap[side]
    assert sum(map(len,links.values())) == sum(sum(1 for _ in matchings(ne,t))
                                                for ne in adj.values())
    for y,common in links.items():
        for f in matchings(common,t):
            assert set(y) <= links[f]
    for side in (0,1):
        assert charges[side] <= (t+1)*cap[side]**t*oriented_bicliques(edges,t,side)


def check_pinned_count(edges,t,side,cap):
    rows = {e[side] for e in edges}
    adj = {x:{e[1-side] for e in edges if e[side]==x} for x in rows}
    direct = expanded = 0
    for c in rows:
        eligible = {x for x in rows-{c} if len(adj[c] & adj[x]) <= cap}
        for partners in combinations(eligible,t):
            common = set.intersection(adj[c],*(adj[x] for x in partners))
            direct += comb(len(common),t)
        for w1,w2 in combinations(adj[c],2):
            pool = {x for x in eligible if {w1,w2} <= adj[x]}
            leaves = adj[c]-{w1,w2}
            for extra in combinations(leaves,t-2):
                expanded += comb(sum(set(extra) <= adj[x] for x in pool),t)
    assert comb(t,2)*direct == expanded


def check_artifacts():
    hosts=0
    grid=list(product(range(3),repeat=2))
    for mask in range(1<<len(grid)):
        edges={e for j,e in enumerate(grid) if mask & (1<<j)}
        for filtered in (False,True):
            check_graph(edges,2,filtered)
            hosts+=1
    rng=Random(147)
    for t in (2,3,4):
        for m,n in ((4,5),(5,6)):
            for _ in range(3):
                e={(x,y) for x,y in product(range(m),range(n)) if rng.random()<.65}
                check_graph(e,t,True)
                for side in (0,1):
                    check_pinned_count(e,t,side,4)
                hosts+=1
    for t in (2,3,4,5):
        full = set(product(range(t+1),range(t+2)))
        check_pinned_count(full,t,0,t+2)
    # All edges and stars of the asymmetric matching links have closed counts.
    for t in (2,3,4,5,10):
        m,n=t+1,t+2
        total=comb(m,t)*comb(n,t)*factorial(t)
        link_edges=(m-t)*(n-t)
        assert total*link_edges == m*n*comb(m-1,t)*comb(n-1,t)*factorial(t)
        assert total*comb(n-t,2) <= (t+1)*n**t*comb(m,t+1)*comb(n,2)
        m=n=2*t+1
        assert comb(m-t,t)*comb(n-t,t)*factorial(t) == (t+1)**2*factorial(t)
    # Enumerate both unrestricted and balanced normalized maxima in K_{4,8}.
    profiles=[(i,j) for i in range(1,5) for j in range(1,9)]
    assert max((i*j)**5//(i*j)**4 for i,j in profiles)==32
    assert max((i*j)**5//(i*j)**4 for i,j in profiles if i==j)==16
    return hosts


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions execute.')
    show()
    print('orientation/surplus cases:',check_exponents())
    print('sampling and pin profiles:',check_sampling_and_pins())
    print('block profiles:',check_blocks())
    print('finite auxiliary graph checks:',check_artifacts())
    print('100% PASS (implemented checks)')

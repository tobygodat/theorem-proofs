"""Run with python3. No inputs or writes. SciPy is used only for the LP check."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product, permutations
from math import comb, ceil, log
from random import Random

pair = lambda a, b: tuple(sorted((a, b)))


def ends(y):
    return {item for edge in y for item in enumerate(edge)}


def disjoint(e, f):
    return e[0] != f[0] and e[1] != f[1]


def matchings(edges):
    return {pair(e, f) for e, f in combinations(edges, 2) if disjoint(e, f)}


def konig(edges):
    nbr = defaultdict(set)
    for u, v in edges:
        nbr[u].add(v)
    mate = {}

    def augment(u, seen):
        for v in sorted(nbr[u] - seen):
            if v in seen:
                continue
            seen.add(v)
            if v not in mate or augment(mate[v], seen):
                mate[v] = u
                return True
        return False

    for u in sorted(nbr):
        augment(u, set())
    m = {(u, v) for v, u in mate.items()}
    left = set(nbr) - set(mate.values())
    right = set()
    todo = list(left)
    while todo:
        u = todo.pop()
        for v in nbr[u] - right:
            right.add(v)
            assert v in mate
            if mate[v] not in left:
                left.add(mate[v])
                todo.append(mate[v])
    cover = {(0, u) for u in set(nbr) - left} | {(1, v) for v in right}
    assert len({u for u, _ in m}) == len(m) == len(cover)
    assert all((0, u) in cover or (1, v) in cover for u, v in edges)
    return m, cover


def data(edges, bucket=None):
    nbh = [defaultdict(set), defaultdict(set)]
    for u, v in edges:
        nbh[0][u].add(v)
        nbh[1][v].add(u)
    ys = matchings(edges)
    gamma = defaultdict(set)
    q2 = 0
    for e, f in ys:
        if (e[0], f[1]) in edges and (f[0], e[1]) in edges:
            q2 += 1
            ds = [len(nbh[i][e[i]] & nbh[i][f[i]]) for i in range(2)]
            if bucket is None or all(lo <= d < 2*lo for d, lo in zip(ds, bucket)):
                gamma[e].add(f)
                gamma[f].add(e)
    assert q2 % 2 == 0
    links = {y: gamma[y[0]] & gamma[y[1]] for y in ys}
    return links, gamma, nbh, q2//2


def auxiliary(links):
    adj = {y: matchings(h) for y, h in links.items()}
    for y, nbr in adj.items():
        assert all(y in adj[z] for z in nbr)
    return adj


def certify(adj, covers):
    return all(ends(z) & covers[y] or ends(y) & covers[z]
               for y, nbr in adj.items() for z in nbr)


def audit(name, edges, bucket=None):
    links, gamma, nbh, q = data(edges, bucket)
    full = links if bucket is None else data(edges)[0]
    adj = auxiliary(links)
    rank = {y: len(konig(h)[0]) for y, h in links.items()}
    full_rank = rank if full is links else {y: len(konig(h)[0]) for y, h in full.items()}
    covers = {}
    for y, h in links.items():
        m, c = konig(h)
        # One omitted cover vertex leaves a star, so still hits every two-matching.
        covers[y] = set(sorted(c)[1:])
        if not m:
            continue
        for k in range(min(len(m), 4) + 1):
            removed = set(sorted(c)[:k])
            survivors = {e for e in h if not (set(enumerate(e)) & removed)}
            assert len(matchings(survivors)) >= comb(len(m)-k, 2)
    assert certify(adj, covers)
    # Root-dependent proposal weights test incoming loads, including rows with zero outgoing weight.
    budget = max(map(len,covers.values()), default=0)
    incoming = defaultdict(Counter)
    lower = F(0)
    for y,h in links.items():
        m = konig(h)[0]
        if len(m)<2:
            continue
        mass = 1 + len(h)
        lower += mass*max(0,1-F(2*budget,len(m)))
        for z in matchings(m):
            for v in ends(y):
                incoming[z][v] += F(mass,comb(len(m),2))
    upper = sum(sum(sorted(counts.values(),reverse=True)[:budget]) for counts in incoming.values())
    assert lower <= upper
    s1 = sum(map(len, links.values()))
    degree = max(len(s) for side in nbh for s in side.values())
    dcap = degree if bucket is None else min(degree, 2*max(bucket)-1)
    paths = {y for y in full if (y[0][0], y[1][1]) in edges or (y[1][0], y[0][1]) in edges}
    for k, t in product([1, 2], [3, 4, 5]):
        rich = sum(len(h) for y, h in links.items() if rank[y] > k)
        path_mass = sum(len(full[y]) for y in paths if full_rank[y] > k)
        bound = rich + (t+1)*k*len(links) + k*degree*(8*q+2*len(edges)*degree)
        assert (s1-bound)*t <= 4*dcap*path_mass
    # Test the matching trace on deterministic sampled host matchings.
    rng = Random(450)
    for _ in range(16):
        order = sorted(edges)
        rng.shuffle(order)
        m = []
        for e in order:
            if all(disjoint(e,f) for f in m):
                m.append(e)
        ds = [len(gamma[e] & gamma[f] & set(m)) for e,f in combinations(m,2)]
        cost = max(map(len,covers.values()),default=0)
        assert sum(d*(d-1) for d in ds) <= 4*cost*sum(ds)
        assert sum(ds) <= (4*cost+1)*comb(len(m),2)
    # Exact count of the two-sided extensions of a central square.
    marked = 0
    for (u,w),(c,v) in matchings(edges):
        if u<c and (u,v) in edges and (c,w) in edges:
            marked += (len(nbh[0][u]&nbh[0][c])-2)*(len(nbh[1][w]&nbh[1][v])-2)
    path_incidences = sum(len(full[y])*sum(e in edges for e in
                          ((y[0][0],y[1][1]),(y[1][0],y[0][1]))) for y in paths)
    assert 2*marked == path_incidences  # Each square has two diagonal matchings.
    # Reconstruct EACH switching, also in a filtered source.
    for y, h in links.items():
        for side in range(2):
            for e, f in permutations(y):
                for central in h:
                    x, b = central[side], central[1-side]
                    c, z = e[side], f[1-side]
                    def oriented(a, w):
                        return (a, w) if side == 0 else (w, a)
                    root = pair(oriented(c, b), oriented(x, z))
                    assert root in paths
                    assert {oriented(f[side], v[1-side]) for v in h if v[side] == x and v[1-side] != b} <= full[root]
    print(f'{name:18} edges={len(edges):3} C4={q:4} A={sum(map(len,adj.values()))//2:5} '
          f'S1={s1:5} S1[nu<=1]={sum(len(h) for y,h in links.items() if rank[y]<=1):5} '
          f'max_nu={max(rank.values(),default=0):2} cover={max(map(len,covers.values()),default=0):2}')
    return links, adj, gamma


def reverse_switch_check(edges,bucket,covers,t,override=None):
    links,_,nbh,q=data(edges,bucket)
    if override is not None:
        links=override
    full=data(edges)[0]
    k=max(map(len,covers.values()))
    assert t>=k+2
    path_us=defaultdict(set)
    endpoints={}
    rich=0
    for y,h in links.items():
        if len(konig(h)[0])>k:
            rich+=len(h)
            continue
        for side in (0,1):
            for first,last in permutations(y):
                c,u=first[side],last[side]
                w=last[1-side]
                for central in h:
                    x,b=central[side],central[1-side]
                    if sum(e[side]==x for e in h)<=t:
                        continue
                    orient=lambda a,v: (a,v) if side==0 else (v,a)
                    z=pair(orient(c,b),orient(x,w))
                    if (side,u) not in covers[z]:
                        key=(side,c,b,x,w)
                        path_us[key].add(u)
                        endpoints[key]=z
    degree=max(len(s) for part in nbh for s in part.values())
    d=min(degree,2*max(bucket)-1) if bucket else degree
    total=sum(map(len,path_us.values()))
    assert d*total>=sum(map(len,links.values()))-rich-(t+1)*k*len(links)-k*degree*(8*q+2*len(edges)*degree)
    paths=Counter()
    ret=0
    for z,h in full.items():
        num_cross=sum(e in edges for e in ((z[0][0],z[1][1]),(z[1][0],z[0][1])))
        paths[z]=2*num_cross
        if not num_cross:
            continue
        for y in matchings(h):
            if not ends(y)&covers[z]:
                assert not set(y)<=links[z] or ends(z)&covers[y]
                ret+=1
    for key,us in path_us.items():
        side=key[0]
        z=endpoints[key]
        rem=[e for e in full[z] if not set(enumerate(e))&covers[z]]
        assert all(sum(e[side]==u for e in rem)>=t-k for u in us)
    half=sum(comb(len(us),2) for us in path_us.values())
    count=sum(paths.values())
    assert count<=2*len(edges)*degree**2 and 2*half*count>=total**2-total*count
    assert 4*ret>=(t-k)*(t-k-1)*half
    return total,half,ret


def transverse(links, block_size):
    clean = {y:{e for e in h if len({w//block_size for u,w in (*y,e)})==3}
             for y,h in links.items()}
    proposals = [(y,z) for y,h in clean.items() for z in matchings(h)]
    good = {(y,z) for y,z in proposals if z[0][1]//block_size != z[1][1]//block_size}
    assert all((z,y) in good for y,z in good)
    mass = sum(map(len,clean.values()))
    degree_cap = max((n for h in clean.values() for side in (0,1)
                      for n in Counter(e[side] for e in h).values()),default=0)
    assert len(proposals) >= F(mass**2,2*len(clean))-degree_cap*mass
    loads = Counter((y,v) for y,z in good for v in ends(z))
    assert all(val<=degree_cap*len(clean[y]) for (y,v),val in loads.items())


def exact_lp(adj):
    import numpy as np
    from scipy.optimize import linprog
    edges = sorted({pair(y,z) for y in adj for z in adj[y]})
    labels = sorted({(y,v) for y in adj for z in adj[y] for v in ends(z)})
    rows = sorted({y for y,v in labels})
    a = np.zeros((len(edges)+len(rows), len(labels)+1))
    idx = {p:i for i,p in enumerate(labels)}
    for i,(y,z) in enumerate(edges):
        for s,h in ((y,z),(z,y)):
            for v in ends(h):
                a[i,idx[s,v]] = -1
    for j,(y,v) in enumerate(labels):
        a[len(edges)+rows.index(y),j] = 1
    a[len(edges):,-1] = -1
    res = linprog([0]*len(labels)+[1], A_ub=a, b_ub=[-1]*len(edges)+[0]*len(rows))
    assert res.success
    rat = lambda x: F(float(x)).limit_denominator(10**6)
    primal = dict(zip(labels,map(rat,res.x[:-1])))
    budget = rat(res.x[-1])
    weights = list(map(lambda x: -rat(x),res.ineqlin.marginals[:len(edges)]))
    loads = Counter()
    assert all(x>=0 for x in [*weights,*primal.values()])
    for (y,z),w in zip(edges,weights):
        assert sum(primal[s,v] for s,h in ((y,z),(z,y)) for v in ends(h)) >= 1
        for s,h in ((y,z),(z,y)):
            for v in ends(h):
                loads[s,v] += w
    assert all(sum(primal[s,v] for s,v in labels if s==y)<=budget for y in rows)
    norm = sum(max(loads[s,v] for s,v in labels if s==y) for y in rows)
    assert norm > 0 and sum(weights) == norm*budget
    rounded = {y:{v for (s,v),x in primal.items() if s==y and x>=F(1,8)} for y in adj}
    assert certify(adj,rounded) and max(map(len,rounded.values())) <= 8*budget
    return budget


def cluster(n, m, a, p, seed, left=None):
    rng = Random(seed)
    return {(u,v) for lo in range(0,n,m) for u in rng.sample(range(left or n),a)
            for v in range(lo,min(lo+m,n)) if rng.random()<p}


def book(s, extra=0):
    anchors = {(0,0),(1,1)}
    g = anchors | {(i,i) for i in range(2,s+2)}
    for a,i in product(range(2),range(2,s+2)):
        g.update([(a,i),(i,a)])
        for j in range(extra):
            u = s+2+((a*s+i-2)*extra+j)
            g.update([(u,a),(u,i)])
    return g


def test_torus():
    pts = [(i,j,b) for i,j,b in product(range(6),range(6),range(2)) if (i+j)%2==0]
    g = set()
    for i,j,b in pts:
        if (i+b)%2:
            continue
        for x in [(i,j,1-b)]+[((i+d)%6,(j+h)%6,b) for d,h in product([-1,1],repeat=2)]:
            g.add((pts.index((i,j,b)),pts.index(x)))
    links,adj,gamma = audit('torus(3,3)',g)
    assert len(g)==90 and all(len({u for u,v in h})<=5 for h in links.values())
    spokes = [next(e for e in g if set(e)=={pts.index((i,i,0)),pts.index((i,i,1))}) for i in range(6)]
    assert all(spokes[(i+1)%6] in gamma[spokes[i]] for i in range(6))


def algebra():
    for k in range(1,100):
        assert comb(k,2) < F((2*k)**2,8)
        for s in range(max(4,2*k),max(4,2*k)+20):
            assert comb(s-k,2)>=F(s*s,16)
    # Check every nontrivial partition of the three W roles of an S1-incidence.
    roles = [{0,2},{1,2},{0,1,2}]
    for merged in [[(0,1),(2,)],[(0,2),(1,)],[(1,2),(0,)],[(0,1,2)]]:
        saved = 7-sum(len(set.union(*(roles[i] for i in block))) for block in merged)
        loss = 3-len(merged)
        assert saved<=2*loss
    cube_roles = [set(range(4))-{i} for i in range(4)]
    assert all(len(a&b)==2 for a,b in combinations(cube_roles,2))
    for tau,eps in product([F(0),F(1,40),F(1,5),F(2,5)],[F(0),F(1,200),F(1,40)]):
        alpha=F(2,5)-tau/2-eps
        assert -(1-tau)+2*alpha==-F(1,5)-2*eps
        assert 6+7*(-F(2,5)+eps)==F(16,5)+7*eps
        assert 8+12*(-F(2,5)+eps)==F(16,5)+12*eps
    assert F(86,35)+F(3,5)<F(16,5)
    assert F(9,20)*(1-4*F(1,20))==F(9,25)
    assert F(9,20)*(1-5*F(1,20))==F(27,80)
    for tau in (F(1,10),F(1,5),F(2,5)):
        for eps in (tau/16,tau/8):
            for beta in (tau/2,tau/2-eps):
                alpha=F(1,2)-eps-beta
                assert F(-3,2)+3*(alpha+beta)/2<0
                assert -(1-tau)+3*alpha/2<0 and -tau+3*beta/2<0
                assert tau-3*beta<0 and F(-1,2)+3*eps<0
                assert F(15,2)-7*(alpha+beta)==4+7*eps
                assert 10-12*(alpha+beta)==4+12*eps
    for tau in [F(1,20),F(1,10),F(3,20)]:
        eps=tau/8
        assert -(1-tau)+2*(F(2,5)-eps)<0
        assert 2-tau+5*(-F(2,5)+eps)==5*eps-tau<0
        assert 1+3*(-F(2,5)+eps)<0
    n=48
    assert F(n-2,4)>8 and F(2,n-2)<=F(1,8) and n-2<=ceil(32*log(n))
    m=2**19
    assert (m-4)//4 > ceil(16*(m**(20/9))**0.001*log(m**(20/9)))
    # Exact finite-field specialization by counting disjoint-index assignments.
    for m in (8,9,2**19):
        s=m-4
        d=2*comb(s,2)*comb(s-2,2)
        load=2*(s-1)*comb(s-2,2)
        assert F(d,2*load)==F(s,4)


if __name__=='__main__':
    algebra()
    for mask in range(512):
        e={(i//3,i%3) for i in range(9) if mask>>i&1}
        m,c=konig(e)
        exact=max([0]+[r for r in range(1,4) for z in combinations(e,r)
                        if len({u for u,v in z})==len({v for u,v in z})==r])
        assert len(m)==exact
        labels=[(side,v) for side in (0,1) for v in range(3)]
        hyperedges=[ends(y) for y in matchings(e)]
        min_cost=next(k for k in range(4) if any(all(set(c)&z for z in hyperedges)
                      for c in combinations(labels,k)))
        assert min_cost==max(0,exact-1)
    cube={(u,v) for u,v in product(range(4),repeat=2) if u!=v}
    _,a,_=audit('cube',cube)
    assert exact_lp(a)==F(1,2)
    _,a,_=audit('K(4,4)',set(product(range(4),repeat=2)))
    assert exact_lp(a)==F(1,2)
    transverse(audit('blowW',cluster(12,4,5,1,147))[0],4)
    transverse(audit('three twins',cluster(12,3,6,1,148))[0],3)
    transverse(audit('cluster',cluster(12,4,8,0.67,149))[0],4)
    for name,size,density in [('W-size',14,0.55),('density',11,0.7)]:
        transverse(audit('unbalanced '+name,cluster(9,3,size,density,204,left=27))[0],3)
    for s in (3,7):
        links,a,_=audit(f'book({s})',book(s))
        center=pair((0,0),(1,1))
        assert len(konig(links[center])[0])==s
        assert len(a[center])==comb(s,2)
        core={(i,v) for i in range(2) for v in (0,1)}
        charge={y:(core & set().union(*(ends(z) for z in a[y]))) for y in a}
        assert certify(a,charge)
    links,a,_=audit('cross [2,4)x[4,8)',book(9,3),(2,4))
    assert len(konig(links[center])[0])==9 and len(a[center])==36
    assert sum(map(len,a.values()))==2*len(a[center])
    assert all(len(konig(h)[0])<=2 for y,h in links.items() if y!=center)
    c={y:({(0,0)} if center in nbr else set()) for y,nbr in a.items()}
    assert certify(a,c) and exact_lp(a)==F(9,11)
    switched=reverse_switch_check(book(9,3),(2,4),c,3)
    print("asymmetric switches (B, pair count, R):",switched)
    for s in (8,10,15):
        links=data(book(s,3),(2,4))[0]
        star=auxiliary(links)
        assert len(star[center])==comb(s,2) and sum(map(len,star.values()))==2*comb(s,2)
        assert all(len(konig(h)[0])<=2 for y,h in links.items() if y!=center)
        assert sum(map(len,links.values()))>=s+s*(s-1)
    # A symmetric restriction with many switches leaving the source bucket.
    e=set(product(range(6),range(7)))
    all_links=data(e)[0]
    left={(0,0)}|{(i,1) for i in range(1,5)}
    right={(5,j) for j in range(2,7)}
    links={y: (set(right) if set(y)<=left else set()) for y in all_links}
    assert all(links[y]<=h for y,h in all_links.items())
    covers={y:set() for y in links}
    covers[pair((0,0),(1,1))]={(0,5)}
    assert certify(auxiliary(links),covers)
    result=reverse_switch_check(e,None,covers,3,links)
    assert all(v>0 for v in result)
    print("restricted complete host switches (B, pair count, R):",result)
    test_torus()
    print('100% PASS (finite assertions and exponent arithmetic)')

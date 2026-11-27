"""Compare the proposed separator formulas with reachability after every triple deletion."""

from itertools import combinations
from heapq import heapify, heapreplace, nlargest
from math import isqrt

from records import divisor_counts, primes_up_to


def tau(n):
    return sum(1 if d*d == n else 2 for d in range(1, isqrt(n)+1) if n % d == 0)


def first_unreachable(removed, ends, prefix):
    reach = prefix
    for vertex in range(1, len(ends)):
        if vertex in removed:
            continue
        if vertex > reach:
            return vertex
        reach = max(reach, ends[vertex])
    return None


def greedy(ends, prefix, path_count):
    starts = nlargest(path_count, range(1, prefix+1), key=ends.__getitem__)
    paths = [[m] for m in starts]
    frontier = [(ends[m], j) for j, m in enumerate(starts)]
    heapify(frontier)
    for m in range(prefix+1, len(ends)):
        smallest, j = frontier[0]
        if smallest < m:
            return paths, m
        if ends[m] > smallest:
            paths[j].append(m)
            heapreplace(frontier, (ends[m], j))
    return paths, None


def check_long_paths():
    target = 1_000_000
    limit = target + 5000
    counts = divisor_counts(1, limit, primes_up_to(isqrt(limit)))
    peak = 0
    ends = [0]
    for m, value in enumerate(counts, 1):
        if m+value > peak:
            peak = m+value
            ends.append(peak)
        else:
            ends.append(m+min(4, value))
    assert greedy(ends, 39, 4)[1] == 40
    paths, stopped = greedy(ends, 40, 4)
    assert stopped is None
    clipped = []
    for path in paths:
        stop = next(j for j,m in enumerate(path) if m >= target)
        clipped.append(path[:stop+1])
    used = set()
    for path in clipped:
        assert path[0] <= 40 and path[-1] >= target
        for u,v in zip(path, path[1:]):
            assert u < v <= ends[u] <= u+counts[u-1]
        assert used.isdisjoint(path)
        used.update(path)
    print('Verified four disjoint paths using long jumps only at strict records.')
    print('Start, first arrival at or above one million, number of edges:',
          [(p[0], p[-1], len(p)-1) for p in clipped])


def main():
    limit = 55
    prefix = 12
    values = [0] + [tau(n) for n in range(1, limit+1)]
    for cap in (4, 5, 8, float('inf')):
        ends = [m + min(value, cap) for m, value in enumerate(values)]
        excess = [None, None] + [max(ends[1:n])-n for n in range(2, limit+1)]
        predicted = {}
        for h in range(prefix+1, limit+1):
            n = h-3
            if excess[n] <= 2:
                predicted[n,n+1,n+2] = h
            u = h-4
            if u % 2 == 0 and values[u+1] == 2 and excess[u] <= 3:
                predicted[u,u+2,u+3] = h
        actual = {}
        for removed in combinations(range(1, limit+1), 3):
            h = first_unreachable(removed, ends, prefix)
            if h is not None:
                actual[removed] = h
        assert actual == predicted
        print('Jump cap', cap, '— direct reachability matches all', len(actual),
              'separating triples among', limit*(limit-1)*(limit-2)//6, 'tested.')
        if cap == float('inf'):
            print('Unrestricted cuts beyond prefix 12 through vertex 55:', sorted(actual.items()))
            assert first_unreachable((36, 38, 39), ends, 39) == 40
            print('Sources before 40 reaching 40:', [m for m in range(1,40) if ends[m] >= 40])
            print('G(35), G(36), G(37), E(36):', ends[35], ends[36], ends[37], excess[36])
            record_peak = 0
            sparse_ends = [0]
            for m in range(1, limit+1):
                if ends[m] > record_peak:
                    record_peak = ends[m]
                    sparse_ends.append(ends[m])
                else:
                    sparse_ends.append(m + min(4, values[m]))
            for removed in combinations(range(1, limit+1), 3):
                assert first_unreachable(removed, sparse_ends, prefix) == actual.get(removed)
            print('Keeping long jumps only at strict records preserves all of the unrestricted three-vertex cuts.')
    check_long_paths()


if __name__ == '__main__':
    main()

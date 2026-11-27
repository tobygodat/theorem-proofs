"""Reconcile the finite and unrestricted-height results with their independent exact checks."""
from pathlib import Path
import json
import re
from certify_route import check
from seeds import core

def load(name):return json.loads(Path(name).read_text())

def field(name,key):
    match=re.search(r'\b'+key+r' (\d+)',Path(name).read_text())
    if match is None:raise ValueError((name,key))
    return int(match[1])

def main():
    sources=[set(map(int,Path('high'+str(i)+'-seeds.txt').read_text().split())) for i in range(2)]
    assert set(map(core,sources[0])).isdisjoint(map(core,sources[1]))
    reached=0
    fourteen=set()
    for i in range(2):
        path=f'high{i}-connected.log'
        assert field(path,'seeds')==len(sources[i])
        reached+=field(path,'visited')
        for line in Path(f'high{i}-connected.tsv').read_text().splitlines():
            n,depth,score=map(int,line.split())
            if score==14:
                assert depth==0 and n in sources[i]
                fourteen.add(n)
    allshift={r['n']:r['whole_shift_result']['count_of_violations'] for r in load('recent-whole.json')}
    assert set(allshift)==fourteen
    extras=check(load('new-double-certificate.json'))
    assert extras[-1]['n']==45762873702104300742000 and extras[-1]['passing_necessary_shapes']==13
    assert load('new-double-result.json')['violations_k_and_tau'][0]==[7,16]
    cases=check(load('two-example-certificate.json'))
    left,right=cases
    q=left['cofactors'][3][1]
    r=right['cofactors'][120][1]
    assert left['cofactors'][3][2] and right['cofactors'][120][2]
    assert 15360*q+120==50*r+10==777861931347305421423191160
    assert right['n']==1572864*left['n']-4684680
    families={}
    for name,report,initial,last,point in [
        ('dyadic','lifted-search.json','sandwich.json','lifted-lift23.tsv','dyadic-points.log'),
        ('ternary','ternary-search.json','ternary-rays.json','ternary-lift13.tsv','ternary-points.log')]:
        finite=load(report);periodic=load(initial);lines=Path(last).read_text().splitlines()
        assert not finite['possible_all_shift_witnesses'] and field(point,'surviving_integers')==0
        values={int(t.split()[0]): list(map(int,t.split()[1:])) for t in lines}
        assert all(len(rs)==len(set(rs)) for rs in values.values())
        count=sum(map(len,values.values()))
        assert count*32==field(point,'explicit_exponents')
        families[name]={'seed_count':periodic['initial_seeds'],'finite_distinct':finite['distinct_constructed_integers'],
                        'entire_positive_rays_excluded':periodic['initial_seeds']-len(lines),
                        'rays_remaining':len(lines),'period_residues_remaining':count,
                        'targeted_extra_integers_excluded':count*32}
    assert reached==49722777 and len(sources[0]|sources[1])==163 and len(fourteen)==6
    return {'high_seeds':len(sources[0]|sources[1]),'single_prime_transfer_supergraph':reached,
            'exact_violations_at_only_fourteen_prime_roots':allshift,
            'unrestricted_intermediate_two_prime_graph':field('unrestricted.log','visited'),
            'translated_families':families,'two_leg_joint_maps':load('joint-admissibility.json')['joint_classification'],
            'universally_obstructed_destinations':load('map-obstructions.json')['unconditionally_impossible_maps'],
            'new_double_first_failure':[7,16],'new_double_total_failures':load('new-double-result.json')['count_of_violations']}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    print(json.dumps(main(),indent=2))

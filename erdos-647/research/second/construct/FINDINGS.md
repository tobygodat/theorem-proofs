# CRT construction search for Erdős–Selfridge 647

Every completed fourteen-prime certificate below contains a violation. The fewest is **29** at **27,150,452,403,986,778,867,000**.

A potential solution above the published range must pass thirteen fixed prime-cofactor conditions and one additional condition at shift 16, 56 or 120. Each candidate below passed all fourteen. The whole-integer checker bounds every shift and identifies all failures. The endpoint at zero passes by convention. [Structural argument](../../prime-branches/obstruction.md) · [Full checker](../../construction/whole.py) · [Erdős’s original discussion, p. 72](https://www.renyi.hu/~p_erdos/1979-23.pdf#page=2)

| Integer | Branch | Failing shifts | First failing shift and divisor count | Maximum of divisor count minus shift | Certificate |
|---:|---:|---:|---|---:|---|
| 27,150,452,403,986,778,867,000 | 56 | 29 | 13, 64 | 1098 | [Replay](runs/low0/fourteen-27150452403986778867000.json) |
| 1,108,202,723,049,422,339,539,200 | 16 | 32 | 15, 128 | 2256 | [Replay](runs/wide0/fourteen-1108202723049422339539200.json) |
| 2,803,386,887,463,004,815,772,800 | 16 | 33 | 13, 16 | 654 | [Replay](runs/deep0/fourteen-2803386887463004815772800.json) |
| 11,739,672,940,603,319,712,000 | 16 | 34 | 7, 16 | 456 | [Replay](runs/low0/fourteen-11739672940603319712000.json) |
| 36,752,970,224,814,090,287,040 | 16 | 34 | 7, 16 | 612 | [Replay](runs/low0/fourteen-36752970224814090287040.json) |
| 160,534,770,496,277,774,196,600 | 120 | 34 | 11, 32 | 984 | [Replay](runs/narrow0/fourteen-160534770496277774196600.json) |
| 10,848,220,802,037,540,001,080 | 56 | 35 | 11, 192 | 1224 | [Replay](runs/low0/fourteen-10848220802037540001080.json) |
| 32,787,285,076,034,277,188,400 | 16 | 35 | 7, 64 | 754 | [Replay](runs/low0/fourteen-32787285076034277188400.json) |
| 77,733,076,741,658,784,646,200 | 56 | 35 | 11, 16 | 328 | [Replay](runs/deep0/fourteen-77733076741658784646200.json) |
| 1,876,581,924,902,671,232,446,200 | 120 | 35 | 11, 32 | 1368 | [Replay](runs/wide0/fourteen-1876581924902671232446200.json) |
| 57,841,621,052,335,268,148,000 | 16 | 36 | 14, 64 | 424 | [Replay](runs/disjointLow/fourteen-57841621052335268148000.json) |
| 116,268,017,489,617,052,049,550,560 | 16 | 36 | 11, 32 | 2484 | [Replay](runs/extended0/fourteen-116268017489617052049550560.json) |
| 32,878,142,841,507,486,082,560 | 16 | 37 | 7, 24 | 400 | [Replay](runs/low0/fourteen-32878142841507486082560.json) |
| 33,131,498,057,465,298,210,720 | 16 | 37 | 7, 16 | 1120 | [Replay](runs/low0/fourteen-33131498057465298210720.json) |
| 6,818,831,633,896,949,397,931,200 | 16 | 37 | 7, 16 | 1928 | [Replay](runs/deep0/fourteen-6818831633896949397931200.json) |
| 14,239,283,879,668,637,790,000 | 16 | 38 | 11, 16 | 528 | [Replay](runs/low0/fourteen-14239283879668637790000.json) |
| 34,608,955,996,068,408,995,040 | 16 | 38 | 7, 16 | 1116 | [Replay](runs/low0/fourteen-34608955996068408995040.json) |
| 51,873,671,658,964,052,177,280 | 16 | 38 | 7, 32 | 3936 | [Replay](runs/low0/fourteen-51873671658964052177280.json) |
| 396,847,113,785,045,422,218,720 | 16 | 39 | 7, 16 | 934 | [Replay](runs/aligned0/fourteen-396847113785045422218720.json) |
| 594,789,596,582,406,292,267,200 | 16 | 39 | 7, 32 | 2146 | [Replay](runs/wide0/fourteen-594789596582406292267200.json) |
| 1,187,017,021,597,094,096,048,640 | 16 | 39 | 7, 16 | 1042 | [Replay](runs/disjointLow/fourteen-1187017021597094096048640.json) |
| 30,393,457,069,309,262,969,040 | 16 | 40 | 11, 16 | 1064 | [Replay](runs/low0/fourteen-30393457069309262969040.json) |
| 19,069,374,915,826,373,698,560 | 16 | 41 | 11, 32 | 2128 | [Replay](runs/low0/fourteen-19069374915826373698560.json) |
| 211,190,846,135,912,079,877,440 | 16 | 41 | 7, 32 | 408 | [Replay](runs/aligned0/fourteen-211190846135912079877440.json) |
| 589,175,569,715,560,308,280,800 | 16 | 42 | 11, 16 | 1872 | [Replay](runs/disjointLow/fourteen-589175569715560308280800.json) |
| 36,080,903,910,493,580,453,274,960 | 16 | 42 | 7, 16 | 1836 | [Replay](runs/supplement0/fourteen-36080903910493580453274960.json) |
| 345,278,763,722,139,052,085,280 | 16 | 45 | 11, 48 | 864 | [Replay](runs/aligned0/fourteen-345278763722139052085280.json) |
| 425,295,274,613,707,751,483,149,920 | 16 | 46 | 7, 32 | 816 | [Replay](runs/exactLocal0/fourteen-425295274613707751483149920.json) |
| 1,341,437,741,711,265,801,002,400 | 16 | 47 | 7, 64 | 755 | [Replay](runs/disjointLow/fourteen-1341437741711265801002400.json) |
| 9,883,063,573,758,425,608,117,560 | 56 | 47 | 11, 32 | 718 | [Replay](runs/fine0/fourteen-9883063573758425608117560.json) |
| 7,250,253,304,069,679,143,777,336,800 | 16 | 49 | 7, 64 | 1908 | [Replay](runs/larger41/fourteen-7250253304069679143777336800.json) |
| 3,919,559,118,206,386,863,007,800 | 56 | 50 | 11, 32 | 889 | [Replay](runs/deep0/fourteen-3919559118206386863007800.json) |
| 152,387,672,182,163,366,284,135,800 | 120 | 51 | 13, 32 | 920 | [Replay](runs/extended0/fourteen-152387672182163366284135800.json) |
| 5,640,244,677,431,224,654,591,717,920 | 16 | 58 | 7, 32 | 2613 | [Replay](runs/larger41/fourteen-5640244677431224654591717920.json) |

## Finite searches

Each multiplier count covers the completed batches in that row. Overlaps can occur between phases with different prime supports, nested arithmetic conditions or different numerical bounds. The sparse search leaves other integers unexamined.

| Phase | Completed batches | Multiplier indices | Twelve prime tests | Thirteen | Fourteen |
|---|---:|---:|---:|---:|---:|
| aligned0 | 364 | 12,528,224,306,794 | 0 | 0 | 3 |
| collision2 | 957 | 37,921,404,294,087 | 95 | 7 | 0 |
| completeLocal0 | 261 | 5,230,395,164,470 | 0 | 0 | 0 |
| core0 | 256 | 136,348,850,888 | 15 | 1 | 0 |
| core1 | 256 | 409,046,552,703 | 48 | 0 | 0 |
| deep0 | 436 | 16,672,763,929,740 | 0 | 0 | 4 |
| disjointLow | 407 | 15,197,620,265,700 | 0 | 0 | 4 |
| exactLocal0 | 1,467 | 29,398,427,993,425 | 0 | 0 | 1 |
| extended0 | 595 | 23,418,831,159,141 | 0 | 0 | 2 |
| fine0 | 324 | 11,827,856,875,738 | 0 | 0 | 1 |
| g0 | 249 | 7,459,839,240,421 | 419 | 26 | 0 |
| larger41 | 529 | 20,607,513,029,416 | 0 | 0 | 2 |
| larger43 | 778 | 30,867,693,935,628 | 0 | 0 | 0 |
| larger47 | 78 | 3,118,445,051,940 | 0 | 0 | 0 |
| low0 | 2,309 | 91,992,602,478,614 | 0 | 0 | 13 |
| mixed0 | 126 | 20,075,009,963,288 | 0 | 0 | 0 |
| mixed1 | 114 | 19,274,223,591,026 | 0 | 0 | 0 |
| mixedLower3 | 8 | 1,496,094,143,392 | 0 | 0 | 0 |
| mixedLower45 | 29 | 4,795,908,819,277 | 0 | 0 | 0 |
| mixedPilot | 1 | 90,450,732 | 0 | 0 | 0 |
| narrow0 | 170 | 5,808,777,037,856 | 590 | 44 | 3 |
| profile0 | 720 | 28,229,135,973,360 | 366 | 26 | 0 |
| smooth0 | 3,000 | 26,306,091,584,932 | 0 | 0 | 0 |
| supplement0 | 1,030 | 38,249,943,093,003 | 0 | 0 | 1 |
| variants0 | 480 | 18,406,375,735,140 | 926 | 59 | 0 |
| variants1 | 729 | 27,729,431,838,532 | 0 | 0 | 0 |
| wide0 | 238 | 8,936,602,972,700 | 604 | 43 | 3 |

Emission thresholds differ by phase. Selective runs can discard integers that pass fourteen prime tests. Every true witness must pass the proved collision test when configured with zero permitted violations. The additional residue preferences restrict the family under investigation.

## Matched checks

| Sample | Compared selections | Mean failures outside the fourteen |
|---|---|---:|
| 32 triples, common multiplier | Best 1% of six-prime scores, uniform admissible residues, all-zero residues | 35.47, 38.34, 29.81 |
| 36 pairs, fourteen forms free of primes 41 through 251 | Best shortlisted score among 2,294–2,584 candidates per block, uniform candidate from the same block | 34.67, 36.47 |
| 36 groups of 40, exactly twelve prime tests passed | Best estimate using factors through 4001, uniform candidate in the same group | 31.50, 38.50 |
| 24 pairs, fixed lower wheel | Selected residues at 41, 43 and 47, uniform admissible residues | 37.04, 39.13 |
| 48 pairs, fixed six-prime wheel | Selected small-prime power lifts, uniform admissible lifts | 37.63, 38.63 |
| 36 pairs, twelve prime tests passed | Few small-prime collisions, matched unrestricted integer | 40.42, 40.42 |
| 30 pairs, four medium primes | All four divide the integer, uniformly admissible nonzero residues | 36.13, 40.97 |
| 36 pairs, fixed small-prime profile | Exactly fourteen low divisor budgets in the full wheel, ordinary high-scoring class | 37.00, 39.06 |
| 36 triples, seven fixed medium primes | Three, five and seven aligned residues | 42.72, 41.42, 35.94 |
| 36 pairs, same zero-extra base class | Exactly fourteen low budgets after 41, 43 and 47, uniform admissible triple | 45.58, 47.36 |

The third comparison favored ranking in 34 groups, tied in one and favored uniform selection in one. Complete certificates cover both selections in each pair. [Six-prime control](control.jsonl) · [Larger-prime control](high-control.jsonl) · [Twelve-prime control](tail-control.jsonl) · [Twelve-prime certificates](evidence)

The first ranking estimates rough-cofactor survival through shift 1024. A second ranking scores selected residues from 41 through 251. Alternative wheels integrate the unselected primes and compare their joint effect on the fourteen prime forms and the later shifts. The small-prime collision criterion gives rigorous rejections independent of these probability models. [Ranking code](design.py) · [Alternative prime supports](variants.py) · [Collision lemma](COLLISIONS.md) · [Independent GPU checks](independent.py)

The full wheel has 2,411,377,920 admissible classes. Every solution above $10^{22}$ outside 1,728 listed classes must have a fifteenth distinct prime cofactor at a shift at most 360. The independent verifier replayed 9,298 disjoint prefix certificates across the entire wheel. [Proof and counts](LOCAL_CLASSES.md) · [Thirty-pair alignment control](smooth-control.log) · [Divisor-budget control](noextra-control.log) · [Small-prime lift control](adic-control.log) · [Collision control](collision-matched.log)

The conditional search probes additional shifts once a point passes the compulsory prime tests. None of the observed averages bounds the number of solutions in an untested family. The unbounded existence question remains open in this work unless the report identifies a verified witness. [Commands](reproduce.md) · [Problem statement](https://www.erdosproblems.com/647)

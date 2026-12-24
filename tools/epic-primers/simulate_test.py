#!/usr/bin/env python3
"""Makes SIMULATED genomes with a known answer, to test epic_primers.py. Nothing here is beetle data.

Three relatives (near, mid, far) are for design. "target" is held back and only used to check the primers.
A fifth of the genes get a second copy in at least one genome; the tool should reject all of them.
"""
import csv, os, random, sys
import numpy as np

out = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
os.makedirs(out, exist_ok=True)
rnd, npr = random.Random(seed), np.random.default_rng(seed)
B = 'TCAG'
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
SYN = {}
for c, x in CODON.items():
    SYN.setdefault(x, []).append(c)
AAS = [x for x in SYN if x != '*']
dna = lambda n: ''.join(npr.choice(list('ACGT'), n, p=[.32, .18, .18, .32]))
comp = str.maketrans('ACGT', 'TGCA')

GENES, CTG = 1500, 10
# chance per codon of a synonymous change, scale of amino-acid change, on the branch to each genome
BR = {'near': (.25, .03), 'mid': (.45, .06), 'far': (.55, .08), 'target': (.25, .03)}


def evolve(codons, rate, syn, aa):
    r = []
    for c, k in zip(codons, rate):
        if rnd.random() < 1 - np.exp(-aa * k):
            c = rnd.choice(SYN[rnd.choice(AAS)])
        elif rnd.random() < syn:
            c = rnd.choice(SYN[CODON[c]])
        r.append(c)
    return r


genes = []
for g in range(GENES):
    n = rnd.randint(200, 500)
    cod = ['ATG'] + [rnd.choice(SYN[rnd.choice(AAS)]) for _ in range(n - 1)]
    cuts = sorted(rnd.sample(range(60, 3 * n - 60), rnd.randint(2, 5)))
    genes.append(dict(id=f'gene{g:04d}', cod=cod, rate=npr.gamma(.35, 1 / .35, n), cuts=cuts,
                      introns=np.exp(npr.normal(np.log(350), .9, len(cuts))).clip(60, 4000)))
dup = {g['id']: rnd.choice(list(BR)[:3]) for g in rnd.sample(genes, GENES // 5)}


def build(g, cod, name):
    s = ''.join(cod) + 'TAA'; parts, last = [], 0
    for c, L in zip(g['cuts'], g['introns']):
        L = int(max(60, L * np.exp(npr.normal(0, .15))))
        parts += [s[last:c], 'GTAAGT' + dna(L - 9) + 'CAG']; last = c
    return ''.join(parts) + s[last:]


for name, (syn, aa) in BR.items():
    ctg = [[] for _ in range(CTG)]
    for k, g in enumerate(genes):
        cod = evolve(g['cod'], g['rate'], syn, aa)
        if name == 'near':
            g['prot'] = ''.join(CODON[c] for c in cod)
        copies = [cod] + ([evolve(cod, g['rate'], .5, .15)] if dup.get(g['id']) == name else [])
        for x, c in enumerate(copies):
            s = build(g, c, name)
            if rnd.random() < .5:
                s = s.translate(comp)[::-1]
            ctg[(k + 5 * x) % CTG].append(dna(rnd.randint(8000, 25000)) + s)
    with open(f'{out}/{name}.fa', 'w') as f:
        for i, c in enumerate(ctg):
            f.write(f'>{name}_{i}\n' + ''.join(c) + dna(5000) + '\n')
with open(f'{out}/proteins.faa', 'w') as f:
    for g in genes:
        f.write(f">{g['id']}\n{g['prot']}\n")
with open(f'{out}/truth.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['gene', 'second_copy_in'])
    w.writerows([g['id'], dup.get(g['id'], '')] for g in genes)
print(GENES, 'genes,', len(dup), 'with a second copy')

#!/usr/bin/env python3
"""EPIC primer designer: exon-primed, intron-crossing primers for multiplex PCR.

  design   pick single-copy loci from related genomes, design primers, sort them into pools
  check    in-silico PCR of a primer table against any genome (for example a new draft)
  repool   read a test run (sample,locus,reads), call each locus, rebuild the pools

Needs: numpy, primer3-py, and the miniprot aligner (https://github.com/lh3/miniprot).
See README.md. Thresholds marked "choice" are working defaults, not published standards.
"""
import argparse, csv, gzip, itertools, json, math, os, random, subprocess, sys
from collections import defaultdict
from functools import partial
from multiprocessing import Pool
import numpy as np
import primer3

# Oxford Nanopore first-round tails for the PCR Barcoding Expansion (EXP-PBC001/096)
TAIL_F, TAIL_R = 'TTTCTGTTGGTGCTGATATTGC', 'ACTTGCCTGTCGCTCTATCTTC'
IUPAC = {'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T', 'R': 'AG', 'Y': 'CT', 'S': 'CG', 'W': 'AT', 'K': 'GT',
         'M': 'AC', 'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT'}
TO_IUPAC = {''.join(sorted(v)): k for k, v in IUPAC.items()}
COMP = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')
SALT = dict(mv_conc=50, dv_conc=2.0, dntp_conc=0.8)      # choice: typical multiplex buffer
DNA_NM = 200
SEED = 11                                                # exact 3' bases needed for a priming site


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    op = gzip.open if str(path).endswith('.gz') else open
    name, buf = None, []
    with op(path, 'rt') as f:
        for line in f:
            if line[0] == '>':
                if name:
                    yield name, ''.join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name:
        yield name, ''.join(buf).upper()


def expand(seq, cap=None):
    """Plain sequences in a degenerate primer; an even sample of at most `cap`."""
    n = degeneracy(seq)
    sets = [IUPAC[c] for c in seq]
    if cap is None or n <= cap:
        return [''.join(x) for x in itertools.product(*sets)]
    out = []
    for k in range(cap):
        x = round(k * (n - 1) / max(1, cap - 1)); w = []
        for v in sets:
            x, y = divmod(x, len(v)); w.append(v[y])
        out.append(''.join(w))
    return sorted(set(out))


def degeneracy(seq):
    return math.prod(len(IUPAC[c]) for c in seq)


def tm(s):
    return primer3.calc_tm(s, dna_conc=DNA_NM, **SALT)


# ---------------------------------------------------------------- gene alignments

def run_miniprot(exe, genome, proteins, out, max_intron, threads):
    if os.path.exists(out) and os.path.getsize(out):
        log('  reusing', out)
        return
    cmd = [exe, '-t', str(threads), '-G', str(max_intron), '-N', '10', '-p', '0.2', '--outs=0.2', '--outc=0.3', genome, proteins]
    with open(out + '.tmp', 'w') as f:
        subprocess.run(cmd, stdout=f, stderr=subprocess.DEVNULL, check=True)
    os.replace(out + '.tmp', out)


def parse_paf(path):
    hits = defaultdict(list)
    for line in open(path):
        c = line.rstrip('\n').split('\t')
        if len(c) < 12 or c[5] == '*':
            continue
        tags = {t[:2]: t[5:] for t in c[12:]}
        hits[c[0]].append(dict(qlen=int(c[1]), qs=int(c[2]), qe=int(c[3]), strand=c[4], ctg=c[5], ts=int(c[7]),
                               te=int(c[8]), score=int(tags.get('ms', tags.get('AS', 0))), cg=tags.get('cg', '')))
    return hits


def single_copy(hits, min_cov, dup_ratio):
    """Best hit when the gene is near complete and has no strong second copy, else None."""
    hits = sorted(hits, key=lambda h: -h['score'])
    b = hits[0]
    if (b['qe'] - b['qs']) < min_cov * b['qlen'] or b['score'] <= 0:
        return None
    for h in hits[1:]:
        same = h['ctg'] == b['ctg'] and h['ts'] < b['te'] and b['ts'] < h['te']
        if not same and h['score'] >= dup_ratio * b['score']:
            return None
    return b


def codon_positions(hit):
    """Genome offset, in gene direction, of each coding base: array of 3 x protein length, -1 = unaligned."""
    pos = np.full(hit['qlen'] * 3, -1, np.int64)
    a, n, num = hit['qs'], 0, ''
    for ch in hit['cg']:
        if ch.isdigit():
            num += ch
            continue
        k, num = int(num), ''
        if ch == 'M':
            pos[a * 3:(a + k) * 3] = np.arange(n, n + 3 * k)
            a += k; n += 3 * k
        elif ch == 'I':
            a += k
        elif ch == 'D':
            n += 3 * k
        elif ch in 'FN':
            n += k
        elif ch == 'G':
            a += 1; n += k
        elif ch in 'UV':                                  # intron splitting a codon after base 1 or 2
            left = 1 if ch == 'U' else 2
            for i in range(3):
                pos[a * 3 + i] = n + i if i < left else n + k - 3 + i
            a += 1; n += k
    return pos


# ---------------------------------------------------------------- primers for one gene

_B = 'TCAG'
_AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: _AA[16 * i + 4 * j + k] for i, a in enumerate(_B) for j, b in enumerate(_B) for k, c in enumerate(_B)}


def wobble(ref):
    """For each coding base, the other bases that would leave the amino acid unchanged. An unseen species can
    carry any of them, even where the known genomes happen to agree."""
    out = []
    for i in range(0, len(ref) - 2, 3):
        c = ''.join(ref[i:i + 3])
        for k in range(3):
            out.append({b for b in 'ACGT' if b != c[k] and CODON.get(c[:k] + b + c[k + 1:]) == CODON.get(c, '?')})
    return out + [set()] * (len(ref) - len(out))


def place_weight(d):
    """How much a mismatch d bases from the 3' end matters (choice)."""
    return 2 if d < 2 else 1 if d < 5 else .7 if d < 11 else .15

def degenerate(cols, silent, max_deg, core):
    """Consensus primer from per-genome bases (rows = genomes, first = closest). None if unsuitable."""
    L = cols.shape[1]
    sets = [{b} for b in cols[0]]
    deg = 1
    for i in range(L - 1, -1, -1):                       # spend degeneracy at the 3' end first
        for b in cols[1:, i]:
            if b in sets[i]:
                continue
            new = deg // len(sets[i]) * (len(sets[i]) + 1)
            if new <= max_deg:
                sets[i].add(b); deg = new
            elif i >= L - core:
                return None
    if len(sets[-1]) > 1 or len(sets[-2]) > 1:            # last two bases fixed
        return None
    mism = [sum(b not in s for b, s in zip(row, sets)) for row in cols]
    for i in range(L - 3, max(-1, L - 12), -1):           # then cover silent changes not seen yet
        add = silent[i] - sets[i]
        if add and deg // len(sets[i]) * (len(sets[i]) + len(add)) <= max_deg:
            deg = deg // len(sets[i]) * (len(sets[i]) + len(add)); sets[i] |= add
    risk = sum(len(silent[i] - sets[i]) / 3 * place_weight(L - 1 - i) for i in range(L))
    return ''.join(TO_IUPAC[''.join(sorted(s))] for s in sets), mism, risk


def primer_ok(seq, a):
    if any(x * 5 in seq for x in 'ACGT'):
        return None
    ex = expand(seq, 8)
    t = [tm(s) for s in ex]
    m = sum(t) / len(t)
    if abs(m - a.tm) > a.tm_window or max(t) - min(t) > 8:
        return None
    if not 0.25 <= sum(s.count('G') + s.count('C') for s in ex) / len(ex) / len(seq) <= 0.7:
        return None
    if any(s[-5:].count('G') + s[-5:].count('C') > 4 for s in ex):
        return None
    return m


def candidates(M, a):
    """Usable primers, one per 3' end. M: genomes x coding bases (letters), P: offsets."""
    letters, P = M
    G, L = letters.shape
    run = np.zeros((G, L), int)                           # aligned bases in a row ending at i
    for i in range(L):
        ok = P[:, i] >= 0
        if i:
            step = ok & (P[:, i] - P[:, i - 1] == 1)
            run[:, i] = np.where(step, run[:, i - 1] + 1, ok.astype(int))
        else:
            run[:, i] = ok
    runs = run.min(axis=0)
    var = (letters != letters[0]).any(axis=0)
    cs = np.concatenate([[0], np.cumsum(var)])
    out = {'F': [], 'R': []}
    cmap = dict(zip('ACGTN', 'TGCAN'))
    cletters = np.vectorize(cmap.get)(letters)
    silent = wobble(letters[0]); csilent = [{cmap[b] for b in v} for v in silent]
    for side in 'FR':
        for e in range(L):                                # e = position of the 3' base
            for n in (20, 22, 24, 26, 19, 18, 28):
                s, t = (e - n + 1, e + 1) if side == 'F' else (e, e + n)
                if s < 0 or t > L or runs[t - 1] < n:
                    continue
                if cs[t] - cs[s] > 7:
                    continue
                cols = letters[:, s:t] if side == 'F' else cletters[:, s:t][:, ::-1]
                if (cols[:, -2:] != cols[0, -2:]).any() or 'N' in cols:
                    break                                 # 3' end varies: no length will help
                sil = silent[s:t] if side == 'F' else csilent[s:t][::-1]
                d = degenerate(cols, sil, a.max_degeneracy, a.core)
                if d is None or max(d[1]) > a.max_mismatch:
                    continue
                m = primer_ok(d[0], a)
                if m is None:
                    continue
                out[side].append(dict(seq=d[0], tm=m, mm=d[1], risk=d[2], s=s, t=t))
                break
    return out


def pairs_for_gene(M, a):
    letters, P = M
    c = candidates(M, a)
    if not c['F'] or not c['R']:
        return []
    F, R = c['F'], c['R']
    fs, ft, rs, rt = (np.array([x[k] for x in v]) for v, k in ((F, 's'), (F, 't'), (R, 's'), (R, 't')))
    sizes = P[:, rt - 1][:, None, :] - P[:, fs][:, :, None] + 1          # genomes x forward x reverse
    exon = rt[None, :] - fs[:, None]
    ok = ((rs[None, :] > ft[:, None]) & (sizes[0] >= a.min_size) & (sizes[0] <= a.max_size)
          & (sizes.min(0) >= a.min_size * .6) & (sizes.max(0) <= a.max_size * 1.6) & ((abs(sizes - exon).max(0) <= 60) if a.exon_only else (sizes[0] - exon >= a.min_intron)))
    cost = lambda v: np.array([.15 * math.log2(degeneracy(x['seq'])) + .4 * sum(x['mm']) + 1.5 * x['risk'] for x in v])
    frac = 1 - exon / np.maximum(sizes[0], 1)
    pen = (cost(F)[:, None] + cost(R)[None, :] + 2 * abs(sizes[0] - a.size) / a.size
           + 3 * sizes.std(0) / np.maximum(sizes.mean(0), 1)
           + .2 * abs(np.array([x['tm'] for x in F])[:, None] - np.array([x['tm'] for x in R])[None, :])
           + (0 if a.exon_only else 2 * np.maximum(0, .25 - frac) + 2 * np.maximum(0, frac - .8)))
    x, y = np.nonzero(ok)
    top = np.argsort(pen[x, y])[:3000]
    out = []
    for m, n in zip(x[top], y[top]):
        f, r = F[m], R[n]
        lt = letters[:, f['t']:r['s']]                    # exon bases between the primers
        both = (P[:, f['t']:r['s']] >= 0) & (P[0, f['t']:r['s']] >= 0)
        ident = [float((lt[g] == lt[0])[both[g]].mean()) if both[g].any() else 0. for g in range(1, len(lt))]
        out.append(dict(F=f['seq'], R=r['seq'], tmF=f['tm'], tmR=r['tm'], sizes=[int(v) for v in sizes[:, m, n]],
                        exon=int(exon[m, n]), identity=ident, penalty=float(pen[m, n]), risk=f['risk'] + r['risk'], at=(int(f['t']), int(r['s']))))
    out.sort(key=lambda p: p['penalty'])
    keep = []
    for p in out:                                         # alternatives must differ at a primer site
        if all(abs(p['at'][0] - q['at'][0]) + abs(p['at'][1] - q['at'][1]) >= 12 for q in keep):
            hp = max(-primer3.calc_hairpin(t + s, **SALT, dna_conc=DNA_NM).dg / 1000
                     for t, q in ((TAIL_F, p['F']), (TAIL_R, p['R'])) for s in expand(q, 2))
            if hp > 4:
                continue
            keep.append(p)
            if len(keep) == a.alternatives:
                break
    return keep


def _job(a, item):
    q, M = item
    return q, pairs_for_gene((np.array(M[0]), np.array(M[1])), a)


# ---------------------------------------------------------------- in-silico PCR

CODE = np.full(256, 4, np.uint8)
for _i, _b in enumerate('ACGT'):
    CODE[ord(_b)] = _i
MASK = {k: sum(1 << 'ACGT'.index(b) for b in v) for k, v in IUPAC.items()}


def kmer_id(s):
    n = 0
    for b in s:
        n = n * 4 + 'ACGT'.index(b)
    return n


def priming_sites(genome, primers, max_mm=3, chunk=20_000_000):
    """Sites where the last 11 bases match exactly and at most max_mm others differ.
    Returns {primer index: [(contig, 3' position, strand)]}; strand '+' = primer extends rightwards."""
    tab = {'+': defaultdict(list), '-': defaultdict(list)}
    for i, p in enumerate(primers):
        for s in expand(p[-SEED:]):
            tab['+'][kmer_id(s)].append(i)
            tab['-'][kmer_id(rc(s))].append(i)
    flag = {}
    for st in '+-':
        f = np.zeros(4 ** SEED, bool); f[list(tab[st])] = True; flag[st] = f
    fw = [np.array([MASK[c] for c in p], np.uint8) for p in primers]
    rv = [np.array([MASK[c] for c in rc(p)], np.uint8) for p in primers]
    sites = defaultdict(list)
    for ctg, seq in read_fasta(genome):
        code = CODE[np.frombuffer(seq.encode(), np.uint8)]
        n = len(code)
        for lo in range(0, max(1, n - SEED + 1), chunk):
            c = code[lo:lo + chunk + SEED - 1]
            if len(c) < SEED:
                continue
            m = len(c) - SEED + 1
            idx, bad = np.zeros(m, np.int32), np.zeros(m, bool)
            for j in range(SEED):
                w = c[j:j + m]
                idx = idx * 4 + (w & 3); bad |= w == 4
            for st in '+-':
                at = np.flatnonzero(flag[st][idx] & ~bad)
                by = defaultdict(list)
                for x, k in zip(at + lo, idx[at]):
                    for i in tab[st][int(k)]:
                        by[i].append(x)
                for i, xs in by.items():
                    pat = fw[i] if st == '+' else rv[i]
                    xs = np.array(xs); start = xs - (len(pat) - SEED) if st == '+' else xs
                    good = (start >= 0) & (start + len(pat) <= n)
                    start = start[good]
                    if not len(start):
                        continue
                    w = code[start[:, None] + np.arange(len(pat))]
                    hit = (w < 4) & ((pat >> np.minimum(w, 3)) & 1).astype(bool)
                    for x in start[(~hit).sum(1) <= max_mm]:
                        sites[i].append((ctg, int(x + len(pat) - 1) if st == '+' else int(x), st, len(pat)))
    return sites


def products(sites, longest):
    """All products up to `longest` bp between any two primers: (left primer, right primer, contig, start, size)."""
    by = defaultdict(list)
    for i, v in sites.items():
        for ctg, x, st, n in v:
            by[ctg].append((x, st, i, n))
    out = []
    for ctg, v in by.items():
        v.sort()
        for k, (x, st, i, n) in enumerate(v):
            if st != '+':
                continue
            for y, st2, j, n2 in v[k + 1:]:
                if y - x > longest:
                    break
                if st2 == '-' and y > x:
                    out.append((i, j, ctg, x - n + 1, y + n2 - 1 - (x - n + 1) + 1))
    return out


def _pcr(primers, longest, path):
    return products(priming_sites(path, primers), longest)


# ---------------------------------------------------------------- pools

def _dimer_row(seqs, i):
    kw = dict(SALT, dna_conc=DNA_NM, temp_c=60)
    row = np.zeros(len(seqs), np.float32)
    ends = [(x, rc(x[-4:])) for x in seqs[i]]
    for j, v in enumerate(seqs):                          # only pairs whose last 4 bases can anneal
        g = [primer3.calc_end_stability(x, y, **kw).dg for x, e in ends for y in v if e in y]
        if g:
            row[j] = min(0, min(g) / 1000)
    return row


def dimer_table(pairs, threads=1):
    """Pair x pair 3'-end dimer cost, tails included. 0 = harmless; grows with binding strength."""
    seqs = []
    for p in pairs:
        seqs.append([TAIL_F + s for s in expand(p['F'], 2)])
        seqs.append([TAIL_R + s for s in expand(p['R'], 2)])
    n = len(seqs)
    with Pool(threads) as pool:
        dg = np.array(pool.map(partial(_dimer_row, seqs), range(n), chunksize=8))
    cost = np.maximum(0, -dg - DIMER_FREE) ** 2           # choice: weak ends at 60 C cost nothing
    sym = cost + cost.T
    m = n // 2
    C = sym.reshape(m, 2, m, 2).sum(axis=(1, 3))
    self_ = np.array([cost[2 * k:2 * k + 2, 2 * k:2 * k + 2].sum() for k in range(m)])
    np.fill_diagonal(C, 0)
    return C, self_, dg


DIMER_FREE = 1.0


class Pools:
    """Simulated annealing over which locus, which primer pair and which tube."""

    def __init__(self, pairs, C, self_, cross, sizes, strength=None):
        self.p, self.C, self.self_, self.X = pairs, C, self_, cross
        self.tm = np.array([[p['tmF'], p['tmR']] for p in pairs])
        self.len = np.log([p['sizes'][0] for p in pairs])
        self.pen = np.array([p['penalty'] for p in pairs])
        self.sizes = sizes
        self.y = np.zeros(len(pairs)) if strength is None else strength
        self.alts = defaultdict(list)
        for i, p in enumerate(pairs):
            self.alts[p['locus']].append(i)

    def cost(self, idx):
        ix = np.array(idx)
        sub = np.ix_(ix, ix)
        t, l, y = self.tm[ix], self.len[ix], self.y[ix]
        return float(self.C[sub].sum() / 2 + 25 * self.X[sub].sum() / 2 + self.self_[ix].sum() + self.pen[ix].sum()
                     + .5 * max(0, t.max() - t.min() - 4) ** 2 + 20 * max(0, l.max() - l.min() - .25)
                     + .5 * len(ix) * y.var())

    def parts(self, idx):
        ix = np.array(idx); sub = np.ix_(ix, ix)
        return dict(dimer=round(float(self.C[sub].sum() / 2 + self.self_[ix].sum()), 2),
                    cross_products=int(self.X[sub].sum() / 2),
                    tm_range=round(float(np.ptp(self.tm[ix])), 1),
                    size_min=int(min(self.p[i]['sizes'][0] for i in idx)),
                    size_max=int(max(self.p[i]['sizes'][0] for i in idx)))

    def random_state(self, chosen, bench, rnd):
        order = chosen[:]; rnd.shuffle(order)
        st, k = [], 0
        for s in self.sizes:
            st.append([self.alts[l][0] for l in order[k:k + s]]); k += s
        return st, bench[:]

    def anneal(self, st, bench, steps, rnd, locked=frozenset(), fixed_pair=frozenset()):
        """locked: loci that stay in their tube. fixed_pair: loci whose primers are already bought."""
        st, bench = [x[:] for x in st], bench[:]
        cs = [self.cost(x) for x in st]
        best, bs, bb = sum(cs), [x[:] for x in st], bench[:]
        free = [(a, b) for a, x in enumerate(st) for b, i in enumerate(x) if self.p[i]['locus'] not in locked]
        if not free:
            return bs, bb, best
        T0, T1 = 5.0, .05
        for k in range(steps):
            T = T0 * (T1 / T0) ** (k / steps)
            a, b = rnd.choice(free); i = st[a][b]; loc = self.p[i]['locus']; u = rnd.random()
            if u < .5 and len(st) > 1:
                c, d = rnd.choice(free)
                if c == a:
                    continue
                na, nc = st[a][:], st[c][:]
                na[b], nc[d] = nc[d], na[b]
                x, y = self.cost(na), self.cost(nc)
                dlt = x + y - cs[a] - cs[c]
                if dlt < 0 or rnd.random() < math.exp(-dlt / T):
                    st[a], st[c], cs[a], cs[c] = na, nc, x, y
            elif loc in fixed_pair:
                continue
            else:
                if u < .8 or not bench:
                    j, q = rnd.choice(self.alts[loc]), None
                else:
                    q = rnd.randrange(len(bench)); j = rnd.choice(self.alts[bench[q]])
                    if self.p[j].get('band') != self.p[i].get('band'):
                        continue                          # keep the mix of conserved and variable loci
                na = st[a][:]; na[b] = j
                x = self.cost(na); dlt = x - cs[a]
                if dlt < 0 or rnd.random() < math.exp(-dlt / T):
                    st[a], cs[a] = na, x
                    if q is not None:
                        bench[q] = loc
            if sum(cs) < best - 1e-9:
                best, bs, bb = sum(cs), [x[:] for x in st], bench[:]
        return bs, bb, best


def pool_sizes(n, k):
    m = max(1, round(n / k))
    return [n // m + (i < n % m) for i in range(m)]


def write_pools(out, tag, P, st, conc=None):
    conc = conc or {}
    rows, plate = [], []
    n = 0
    for t, ids in enumerate(st):
        for i in sorted(ids, key=lambda i: P.p[i]['sizes'][0]):
            p = P.p[i]
            rows.append(dict(pool=chr(65 + t), locus=p['locus'], forward=p['F'], reverse=p['R'],
                             tm_f=round(p['tmF'], 1), tm_r=round(p['tmR'], 1),
                             degeneracy_f=degeneracy(p['F']), degeneracy_r=degeneracy(p['R']),
                             expected_size=p['sizes'][0], sizes_all_genomes=' '.join(map(str, p['sizes'])),
                             exon_bases=p['exon'], exon_identity=round(p['exon_identity'], 3), conservation=p['band'],
                             unseen_mismatch_risk=round(p['risk'], 2), relative_conc=round(conc.get(p['locus'], 1), 2)))
            col, row = n % 48 // 8 + 1, 'ABCDEFGH'[n % 8]     # forward in columns 1-6, its reverse in 7-12
            for side, c, tail in (('F', col, TAIL_F), ('R', col + 6, TAIL_R)):
                plate.append(dict(plate=n // 48 + 1, well=f'{row}{c}', name=f"{p['locus']}_{side}", pool=chr(65 + t),
                                  sequence_with_tail=tail + p[side]))
            n += 1
    for name, r in (('primers', rows), ('order_plate', plate)):
        with open(os.path.join(out, f'{name}_{tag}.csv'), 'w', newline='') as f:
            w = csv.DictWriter(f, r[0].keys()); w.writeheader(); w.writerows(r)
    summ = [dict(pool=chr(65 + t), loci=len(ids), **P.parts(ids)) for t, ids in enumerate(st)]
    with open(os.path.join(out, f'pool_summary_{tag}.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, summ[0].keys()); w.writeheader(); w.writerows(summ)
    return summ


# ---------------------------------------------------------------- commands

def cmd_design(a):
    os.makedirs(a.out, exist_ok=True)
    genomes = [g.split('=', 1) for g in a.genome]
    hits, gene_ok = {}, None
    for name, path in genomes:
        log('Aligning proteins to', name)
        paf = os.path.join(a.out, f'{name}.paf')
        run_miniprot(a.miniprot, path, a.proteins, paf, a.max_intron, a.threads)
        h = {q: single_copy(v, a.min_coverage, a.dup_ratio) for q, v in parse_paf(paf).items()}
        hits[name] = {q: b for q, b in h.items() if b}
        log(f'  {len(h)} proteins aligned, {len(hits[name])} single copy')
        gene_ok = set(hits[name]) if gene_ok is None else gene_ok & set(hits[name])
    log(f'Single copy in every genome: {len(gene_ok)}')
    if a.genes:
        listed = {line.split()[0] for line in open(a.genes) if line.strip() and line[0] != '#'}
        gene_ok &= listed
        log(f'Also on the gene list (for example BUSCO): {len(gene_ok)}')
    if a.exclude:
        gene_ok -= {row['locus'] for row in csv.DictReader(open(a.exclude))}
    ref = genomes[0][0]                                   # one protein per gene, longest first
    taken, genes = defaultdict(list), []
    for q in sorted(gene_ok, key=lambda q: (-hits[ref][q]['score'], q)):
        b = hits[ref][q]
        if all(b['te'] <= s or b['ts'] >= e for s, e in taken[b['ctg']]):
            taken[b['ctg']].append((b['ts'], b['te'])); genes.append(q)
    log(f'Distinct genes: {len(genes)}. Reading their sequences.')
    data = {q: ([], []) for q in genes}
    for name, path in genomes:
        want = defaultdict(list)
        for q in genes:
            want[hits[name][q]['ctg']].append(q)
        got = {}
        for ctg, seq in read_fasta(path):
            for q in want.get(ctg, ()):
                b = hits[name][q]; s = seq[b['ts']:b['te']]
                got[q] = rc(''.join(c if c in 'ACGT' else 'N' for c in s)) if b['strand'] == '-' else s
        for q in genes:
            pos, s = codon_positions(hits[name][q]), np.array(list(got[q]) + ['N'])
            data[q][0].append(np.where((pos >= 0) & (pos < len(s) - 1), s[np.minimum(pos, len(s) - 1)], 'N'))
            data[q][1].append(pos)
    log('Designing primers')
    pairs = []
    with Pool(a.threads) as pool:
        for k, (q, ps) in enumerate(pool.imap(partial(_job, a), data.items(), chunksize=4), 1):
            for p in ps:
                b = hits[ref][q]
                p.update(locus=q, ctg=b['ctg'], pos=b['ts']); pairs.append(p)
            if k % 500 == 0:
                log(f'  {k} of {len(data)} genes')
    log(f"{len({p['locus'] for p in pairs})} genes have usable primers ({len(pairs)} pairs)")
    if not pairs:
        sys.exit('No primers found; relax --max-degeneracy, --max-mismatch or the size range')
    # best loci first within thirds of exon conservation, spread along the genome, with a bench of spares
    best = {}
    for p in pairs:
        best.setdefault(p['locus'], p)
    ident = {l: float(np.mean(p['identity'])) for l, p in best.items()}
    cut = np.quantile(list(ident.values()), [1 / 3, 2 / 3])
    band = {l: ('variable', 'medium', 'conserved')[int(np.searchsorted(cut, v))] for l, v in ident.items()}
    for p in pairs:
        p.update(band=band[p['locus']], exon_identity=ident[p['locus']])
    queue = {b: sorted((l for l in best if band[l] == b), key=lambda l: best[l]['penalty'])
             for b in ('conserved', 'medium', 'variable')}
    chosen = []
    while len(chosen) < a.loci * 2 and any(queue.values()):
        for b in queue:
            while queue[b]:
                l = queue[b].pop(0); p = best[l]
                if all(p['ctg'] != best[m]['ctg'] or abs(p['pos'] - best[m]['pos']) >= a.min_spacing for m in chosen):
                    chosen.append(l)
                    break
    pairs = [p for p in pairs if p['locus'] in set(chosen)]
    log(f'In-silico PCR of {len(pairs)} pairs against {len(genomes)} genomes')
    primers = [s for p in pairs for s in (p['F'], p['R'])]
    bad, cross = set(), set()
    with Pool(min(a.threads, len(genomes))) as pool:
        found = pool.map(partial(_pcr, primers, a.longest_offtarget), [path for _, path in genomes], chunksize=1)
    for g in range(len(genomes)):
        for i, j, ctg, start, size in found[g]:
            x, y = i // 2, j // 2
            if x == y:
                if i != j and size == pairs[x]['sizes'][g]:
                    continue
                bad.add(x)
            elif pairs[x]['locus'] != pairs[y]['locus']:
                cross.add((min(x, y), max(x, y)))
    keep = [i for i in range(len(pairs)) if i not in bad]
    new = {o: n for n, o in enumerate(keep)}
    pairs = [pairs[i] for i in keep]
    cross = [(new[x], new[y]) for x, y in cross if x in new and y in new]
    log(f'  {len(bad)} pairs dropped for off-target products')
    chosen = [l for l in chosen if any(p['locus'] == l for p in pairs)]
    if len(chosen) < a.loci:
        log(f'WARNING: only {len(chosen)} loci passed; relax --max-degeneracy, --max-mismatch or the size range')
    log(f'Scoring primer dimers between {len(pairs) * 2} primers')
    C, self_, _ = dimer_table(pairs, a.threads)
    np.savez_compressed(os.path.join(a.out, 'design.npz'), C=C, self_=self_, cross=np.array(cross).reshape(-1, 2))
    json.dump(dict(pairs=pairs, order=chosen, genomes=[g[0] for g in genomes], loci=a.loci),
              open(os.path.join(a.out, 'design.json'), 'w'))
    build_pools(a, pairs, chosen, C, self_, cross)


def load(d):
    j = json.load(open(os.path.join(d, 'design.json'))); z = np.load(os.path.join(d, 'design.npz'))
    return j, z['C'], z['self_'], [tuple(x) for x in z['cross']]


def cross_matrix(n, cross):
    X = np.zeros((n, n))
    for x, y in cross:
        X[x, y] = X[y, x] = 1
    return X


def build_pools(a, pairs, chosen, C, self_, cross):
    main, bench = chosen[:a.loci], chosen[a.loci:]
    for k in a.pool_size:
        P = Pools(pairs, C, self_, cross_matrix(len(pairs), cross), pool_sizes(len(main), k))
        rnd = random.Random(a.seed)
        rand = [P.random_state(main, bench, rnd)[0] for _ in range(200)]
        base = np.median([sum(P.parts(x)['dimer'] for x in s) for s in rand])
        runs = [P.anneal(*P.random_state(main, bench, rnd), a.steps, rnd) for _ in range(a.restarts)]
        st, _, best = min(runs, key=lambda r: r[2])
        tag = f'{len(st)}x{k}'
        summ = write_pools(a.out, tag, P, st)
        print(f"\n{tag}: dimer score {sum(s['dimer'] for s in summ):.1f} (random pools: median {base:.1f})")
        for s in summ:
            print('  ', s)


def cmd_check(a):
    rows = list(csv.DictReader(open(a.primers)))
    primers = [s for r in rows for s in (r['forward'], r['reverse'])]
    res = products(priming_sites(a.genome, primers, a.max_mismatch), a.longest_offtarget)
    own, other = defaultdict(list), defaultdict(list)
    for i, j, ctg, start, size in res:
        x, y = i // 2, j // 2
        if x == y and i != j:
            own[x].append((size, ctg, start))
        elif rows[x]['pool'] == rows[y]['pool']:
            other[x].append(size)
            if y != x:
                other[y].append(size)
    w = csv.writer(open(a.out, 'w', newline=''))
    w.writerow(['locus', 'pool', 'call', 'expected_size', 'product_sizes', 'places', 'stray_products_in_pool'])
    n = defaultdict(int)
    for x, r in enumerate(rows):
        call = 'none' if not own[x] else 'single' if len(own[x]) == 1 else 'multiple'
        n[call] += 1
        w.writerow([r['locus'], r['pool'], call, r['expected_size'], ' '.join(str(s[0]) for s in own[x]),
                    ' '.join(f'{c}:{s}' for _, c, s in own[x]), len(other[x])])
    print(f"{n['single']} of {len(rows)} loci give one product, {n['none']} give none, {n['multiple']} give several; "
          f"{sum(1 for x in range(len(rows)) if other[x])} loci have stray products within their pool")


def cmd_repool(a):
    j, C, self_, cross = load(a.design)
    pairs = j['pairs']
    cur = list(csv.DictReader(open(a.primers)))
    reads = defaultdict(dict)
    for r in csv.DictReader(open(a.results)):
        reads[r['sample']][r['locus']] = reads[r['sample']].get(r['locus'], 0) + int(float(r['reads']))
    loci = [r['locus'] for r in cur]
    unknown = {l for s in reads.values() for l in s} - set(loci)
    if unknown:
        sys.exit(f'Loci in the results but not in the primer table: {sorted(unknown)[:5]}')
    good = [s for s in reads if sum(reads[s].values()) >= a.min_sample_reads]
    log(f'{len(good)} of {len(reads)} samples have at least {a.min_sample_reads} reads')
    if not good:
        sys.exit('No sample has enough reads to judge the loci.')
    call, strength, conc, table = {}, {}, {}, []
    for r in cur:
        l = r['locus']
        n = np.array([reads[s].get(l, 0) for s in good])
        share = np.array([reads[s].get(l, 0) / (sum(reads[s].values()) / len(loci)) for s in good])
        ok = float((n >= a.min_reads).mean()); med = float(np.median(share))
        call[l] = 'replace' if ok < a.replace_below else 'weak' if ok < a.keep_above or med < .2 else 'keep'
        strength[l] = math.log2(max(med, .02))
        conc[l] = float(np.clip(max(med, .02) ** -.5, .5, 2))   # choice: damped, at most two-fold
        table.append(dict(locus=l, old_pool=r['pool'], samples_ok=round(ok, 3), median_share=round(med, 3), call=call[l]))
    idx = {}
    for r in cur:
        idx[r['locus']] = next(i for i, p in enumerate(pairs)
                               if (p['locus'], p['F'], p['R']) == (r['locus'], r['forward'], r['reverse']))
    bench = [l for l in j['order'] if l not in call]
    tubes = sorted({r['pool'] for r in cur})
    st = [[] for _ in tubes]
    drop = [l for l in loci if call[l] == 'replace']
    repl = {}
    for l in drop:
        if bench:
            repl[l] = next(i for i, p in enumerate(pairs) if p['locus'] == bench[0]); bench.pop(0)
        else:                                             # no spare locus: try another primer pair
            alt = [i for i, p in enumerate(pairs) if p['locus'] == l and i != idx[l]]
            repl[l] = alt[0] if alt else None
    for r in cur:
        i = repl[r['locus']] if r['locus'] in repl else idx[r['locus']]
        if i is not None:
            st[tubes.index(r['pool'])].append(i)
    st = [x for x in st if x]
    y = np.array([strength[p['locus']] if call.get(p['locus']) in ('keep', 'weak') else 0 for p in pairs])
    P = Pools(pairs, C, self_, cross_matrix(len(pairs), cross), [len(x) for x in st], y)
    keep = {l for l in call if call[l] == 'keep'}
    bought = {l for l in call if call[l] != 'replace'}
    rnd = random.Random(a.seed)
    # keepers stay in the tube that worked; weak and new loci move around them
    st, _, _ = min((P.anneal(st, bench, a.steps, rnd, locked=keep, fixed_pair=bought) for _ in range(a.restarts)),
                   key=lambda r: r[2])
    os.makedirs(a.out, exist_ok=True)
    where = {pairs[i]['locus']: chr(65 + t) for t, x in enumerate(st) for i in x}
    for t in table:
        t['new_pool'] = where.get(t['locus'], '') if t['call'] != 'replace' else ''
        t['relative_conc'] = round(conc[t['locus']], 2) if t['call'] != 'replace' else ''
    with open(os.path.join(a.out, 'locus_calls.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, table[0].keys()); w.writeheader(); w.writerows(table)
    summ = write_pools(a.out, 'next', P, st, {l: conc[l] for l in bought})
    added = [pairs[i]['locus'] for x in st for i in x if pairs[i]['locus'] not in bought]
    print({c: list(call.values()).count(c) for c in ('keep', 'weak', 'replace')}, '| new loci to order:', len(added))
    for s in summ:
        print('  ', s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    d = sub.add_parser('design', formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    d.add_argument('--proteins', required=True, help='protein FASTA from one annotated leaf beetle')
    d.add_argument('--genome', action='append', required=True, metavar='NAME=FASTA',
                   help='repeat for each genome, closest relative first')
    d.add_argument('--genes', help='file of protein IDs to keep, one per line, for example BUSCO orthologs')
    d.add_argument('--exon-only', action='store_true', help='both primers in one long exon, no intron')
    d.add_argument('--exclude', help='primer table whose loci are already used')
    d.add_argument('--out', default='epic_out'); d.add_argument('--miniprot', default='miniprot')
    d.add_argument('--threads', type=int, default=os.cpu_count())
    d.add_argument('--loci', type=int, default=48)
    d.add_argument('--pool-size', type=int, nargs='+', default=[8, 12])
    d.add_argument('--size', type=int, default=1000, help='target product, bp')
    d.add_argument('--min-size', type=int, default=800); d.add_argument('--max-size', type=int, default=1200)
    d.add_argument('--min-intron', type=int, default=100); d.add_argument('--max-intron', type=int, default=50000)
    d.add_argument('--tm', type=float, default=60); d.add_argument('--tm-window', type=float, default=3)
    d.add_argument('--max-degeneracy', type=int, default=32)
    d.add_argument('--max-mismatch', type=int, default=2, help='left uncovered per genome, outside the 3\' core')
    d.add_argument('--core', type=int, default=8, help="3' bases that must cover every genome")
    d.add_argument('--alternatives', type=int, default=4, help='primer pairs kept per locus')
    d.add_argument('--min-coverage', type=float, default=.7)
    d.add_argument('--dup-ratio', type=float, default=.4, help='second hit this strong = not single copy')
    d.add_argument('--min-spacing', type=int, default=100000, help='bp between loci on one contig')
    d.set_defaults(f=cmd_design)
    c = sub.add_parser('check', formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    c.add_argument('--primers', required=True); c.add_argument('--genome', required=True)
    c.add_argument('--out', default='check.csv'); c.add_argument('--max-mismatch', type=int, default=3)
    c.set_defaults(f=cmd_check)
    r = sub.add_parser('repool', formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    r.add_argument('--design', required=True, help='output folder of the design step')
    r.add_argument('--primers', required=True, help='primer table used in the test run')
    r.add_argument('--results', required=True, help='CSV: sample,locus,reads')
    r.add_argument('--out', default='epic_round2')
    r.add_argument('--min-reads', type=int, default=30); r.add_argument('--min-sample-reads', type=int, default=1000)
    r.add_argument('--keep-above', type=float, default=.8); r.add_argument('--replace-below', type=float, default=.3)
    r.set_defaults(f=cmd_repool)
    for s in (d, c):
        s.add_argument('--longest-offtarget', type=int, default=4000)
    for s in (d, r):
        s.add_argument('--steps', type=int, default=40000); s.add_argument('--restarts', type=int, default=4)
        s.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    a.f(a)


if __name__ == '__main__':
    main()

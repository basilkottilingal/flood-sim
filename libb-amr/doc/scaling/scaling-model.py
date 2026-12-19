#!/usr/bin/env python3
# scaling-model.py: the tables of doc/scaling/scaling.tex from the outputs
# of tests/bench_scaling.sh (runs, mg).
#   python3 doc/scaling/scaling-model.py [output directory]
# STRONG, WEAK: the levels the runs used (default 11 and 8).
#
# For each phase (ghosts, adapt, ghosts2) and each set (strong, weak):
#   - the median run (by the phase's time) of the repeats, on p = 1 2 4 8;
#   - the control: the slowdown s_l(c) of c one-process copies of LEVEL=l
#     at once against one alone (median over the repeats of the copies'
#     mean time);
#   - the cost model, term by term (each term added to the one above):
#       ideal      T(1) / p                         (weak: T(1) N_p / (p N_1))
#       size       x sigma = gamma(share) / gamma(1), the time a leaf of the
#                  share's problem alone over the whole problem's on one
#                  process (strong only: the cache)
#       imbalance  x iota = p n_max / N             (the busiest's leaves)
#       machine    x s_l(p)                         (the control)
#       MPI        + the time in MPI of the busiest process
#       left       kappa: (T - all above) / the work term
#     the weak run predicted with kappa from the strong run at the same p;
#   - the parts of adapt_wavelet (), mean over the processes;
#   - the repartition alone: time, nodes and bytes moved;
#   - alpha-beta from the ping-pong (all pairs at once), and the time in
#     MPI of the busiest process split into transfer (its messages, each
#     at the ping-pong's time for the mean size) and waits.
# Standard library only.
import glob, math, os, re, statistics, sys

out = sys.argv[1] if len(sys.argv) > 1 else \
    os.path.join (os.environ.get ('TMPDIR', '/tmp'), 'bench-scaling')
STRONG = int (os.environ.get ('STRONG', 11))
WEAK = int (os.environ.get ('WEAK', 8))
P = (1, 2, 4, 8)
LOG2 = {1: 0, 2: 1, 4: 2, 8: 3}
OPS = ('ghosts', 'adapt', 'ghosts2')

def num (s):
    try:
        return float (s)
    except ValueError:
        return s

def parse (f):
    """every phase of an output: its fields, per_rank lists and parts"""
    ops = {}
    for line in open (f):
        kv = dict (w.split ('=', 1) for w in line.split () if '=' in w)
        if 'op' not in kv:
            continue
        op = ops.setdefault (kv['op'], {'f': {}, 'rank': {}, 'part': {}})
        if 'per_rank' in kv:
            vals = line.split ()[-1]
            op['rank'][kv['per_rank']] = [float (x) for x in vals.split (',')]
        elif 'part' in kv:
            op['part'][kv['part']] = {k: num (v) for k, v in kv.items ()}
        else:
            op['f'] = {k: num (v) for k, v in kv.items ()}
    return ops

def median_run (files, op):
    runs = [r for r in (parse (f) for f in files) if op in r]
    if not runs:
        return None
    runs.sort (key = lambda r: r[op]['f']['time'])
    return runs[len (runs) // 2][op]

def run (mode, p, op):
    return median_run (glob.glob (f'{out}/{mode}/np{p}-*.txt'), op)

def control (l, c, op):
    """median over the repeats of the copies' mean time; the leaves"""
    ts, leaves = [], None
    for r in range (1, 10):
        fs = glob.glob (f'{out}/control/L{l}-x{c}-r{r}-*.txt')
        if not fs:
            continue
        t = [parse (f)[op]['f'] for f in fs]
        if len (t) == c:
            ts.append (statistics.mean (x['time'] for x in t))
            leaves = t[0]['leaves']
    return (statistics.median (ts), leaves) if ts else (None, None)

def busiest (r, key):
    """key's value on the process with the most leaves"""
    lv = r['rank']['leaves']
    return r['rank'][key][lv.index (max (lv))]

def pct (a, b):
    return f'{100 * (a - b) / b:+.1f} %'

# -------- the runs --------
print ('== the runs (median of the repeats, seconds; leaves summed)')
for mode in ('strong', 'weak'):
    for op in OPS + ('repart',):
        line = []
        r1 = run (mode, 1, op)
        for p in P:
            r = run (mode, p, op)
            if r is None:
                continue
            t, n = r['f']['time'], r['f']['leaves']
            if op == 'repart':
                line.append (f'{p}: {t:.3f}')
            elif mode == 'strong':
                line.append (f'{p}: {t:.3f} (speedup {r1["f"]["time"] / t:.2f})')
            else:
                us = 1e6 * t / r['f']['calls'] / (n / p)
                line.append (f'{p}: {t:.3f} ({us:.2f} us a leaf a call, '
                             f'N {n:.0f})')
        print (f'{mode} {op}: ' + '; '.join (line))

# -------- the control --------
print ('\n== the control: one-process copies at once (seconds), s_l(c)')
S = {}
for op in OPS:
    for l in sorted ({int (os.path.basename (f).split ('-')[0][1:])
                      for f in glob.glob (f'{out}/control/L*-x*-r*-*.txt')}):
        t1, n1 = control (l, 1, op)
        if t1 is None:
            continue
        line = []
        for c in P:
            tc, _ = control (l, c, op)
            if tc is None:
                continue
            S[(op, l, c)] = tc / t1
            line.append (f'x{c} {tc:.3f} ({tc / t1:.3f})')
        g = 1e6 * t1 / n1
        S[(op, l, 'gamma')] = t1 / n1
        print (f'{op} L{l} ({n1:.0f} leaves, {g:.1f} us a leaf alone): '
               + ', '.join (line))

# -------- the model --------
kappa = {}
print ('\n== the cost model, strong (fitted) then weak (predicted)')
for op in OPS:
    for mode in ('strong', 'weak'):
        r1 = run (mode, 1, op)
        if r1 is None:
            continue
        T1, N1 = r1['f']['time'], r1['f']['leaves']
        print (f'{mode} {op}: T(1) {T1:.3f} s, {1e6 * T1 / N1:.1f} us a leaf '
               f'({r1["f"]["calls"]:.0f} calls)')
        for p in P[1:]:
            r = run (mode, p, op)
            if r is None:
                continue
            T, N, nmax = r['f']['time'], r['f']['leaves'], r['f']['leaves_max']
            if mode == 'strong':
                ideal = T1 / p
                l = STRONG - LOG2[p]
                g = S.get ((op, l, 'gamma'))
                sigma = g / (T1 / N1) if g else 1.
            else:
                ideal = T1 * (N / p) / N1
                l, sigma = WEAK, 1.
            size = ideal * sigma
            iota = p * nmax / N
            imb = size * iota
            s = S.get ((op, l, p), 1.)
            mach = imb * s
            mpi = busiest (r, 'mpi')
            tot = mach + mpi
            left = T - tot
            k = left / mach
            line = (f'  p={p}: ideal {ideal:.3f}, size (x{sigma:.3f}) '
                    f'{size:.3f}, imbalance (x{iota:.3f}) {imb:.3f}, '
                    f'machine (x{s:.3f}, L{l}) {mach:.3f}, +MPI {mpi:.3f} '
                    f'= {tot:.3f}; measured {T:.3f}; left {left:.3f}, '
                    f'kappa {k:.3f}')
            if 'exchange' in r['part']:
                e = r['part']['exchange']
                pack = busiest (r, 'exchange') - mpi
                line += f'; exchange outside MPI (busiest) {pack:.3f}'
            if mode == 'strong':
                kappa[(op, p)] = k
            elif (op, p) in kappa:
                pred = mach * (1 + kappa[(op, p)]) + mpi
                line += (f'\n    predicted with strong kappa '
                         f'{kappa[(op, p)]:.3f}: {pred:.3f} ({pct (pred, T)}; '
                         f'without kappa {pct (tot, T)})')
            print (line)
            print (f'    N {N:.0f}, n_max {nmax:.0f}, MPI mean '
                   f'{r["f"]["mpi_mean"]:.3f} max {r["f"]["mpi_max"]:.3f}, '
                   f'MB {r["f"]["bytes"] / 1e6:.1f}, messages '
                   f'{r["f"]["msgs"]:.0f}, collectives (max) '
                   f'{r["f"]["colls"]:.0f}'
                   + (f', peers mean {r["f"]["peers_mean"]:.2f} max '
                      f'{r["f"]["peers_max"]:.0f}' if 'peers_max' in r['f']
                      else ''))

# -------- adapt's parts --------
print ('\n== adapt_wavelet (), its parts (mean over the processes, s)')
names = ('levelghosts', 'refine', 'coarsen', 'redistribute', 'repartition')
for mode in ('strong', 'weak'):
    print (f'{mode}:')
    for p in P:
        r = run (mode, p, 'adapt')
        if r is None:
            continue
        pt = r['part']
        vals = {n: pt[n]['time_mean'] if n in pt else 0. for n in names}
        mp = {n: pt[n]['mpi_mean'] if n in pt else 0. for n in names}
        own = statistics.mean (r['rank']['own'])
        rest = own - sum (vals.values ())
        f = r['f']
        ex = pt['exchange']['time_mean'] if 'exchange' in pt else 0.
        print (f'  p={p}: ' + ', '.join (f'{n} {vals[n]:.3f} (MPI {mp[n]:.3f})'
                                         for n in names)
               + f', rest {rest:.3f}; total {f["time"]:.3f}; refined '
               f'{f["refined"]:.0f}, coarsened {f["coarsened"]:.0f}, '
               f'repartitions {f["repartitions"]:.0f}, nodes sent '
               f'{f["sent"]:.0f}, exchange {ex:.3f}')

# -------- the repartition alone --------
print ('\n== tree_mpi_repartition () alone (a call)')
for mode in ('strong', 'weak'):
    for p in P[1:]:
        r = run (mode, p, 'repart')
        a = run (mode, p, 'adapt')
        if r is None:
            continue
        f, c = r['f'], r['f']['calls']
        rd = (a['part']['redistribute']['time_mean'] /
              a['part']['redistribute']['calls']) if a else 0
        sent = f['sent'] / c
        print (f'  {mode} p={p}: {f["time"] / c:.4f} s, MPI mean '
               f'{f["mpi_mean"] / c:.4f}, nodes sent {sent:.0f} '
               f'(busiest {f["sent_max"] / c:.0f}, of {f["leaves"]:.0f} '
               f'leaves), MB {f["bytes"] / c / 1e6:.2f}, '
               f'{1e6 * f["time"] / c / max (sent, 1):.1f} us a node sent; '
               f'redistribute alone (adapt) {rd:.4f} s')

# -------- alpha-beta --------
def pingpong (p):
    """alpha (s) and beta (s a byte) on p processes, all pairs at once:
    the median over the repeats of the strong runs"""
    by = {}
    for f in glob.glob (f'{out}/strong/np{p}-*.txt'):
        for line in open (f):
            m = re.search (r'op=pingpong bytes=(\d+) time=([\d.e-]+)', line)
            if m:
                by.setdefault (int (m[1]), []).append (float (m[2]))
    if not by:
        return None
    t = {n: statistics.median (v) for n, v in by.items ()}
    n0, n1, n2 = min (t), 1 << 20, max (t)
    return t[n0], (t[n2] - t[n1]) / (n2 - n1), t

print ('\n== alpha-beta: all pairs (r, r ^ 1) at once, one-way')
AB = {}
for p in P[1:]:
    ab = pingpong (p)
    if ab is None:
        continue
    AB[p] = ab[:2]
    print (f'  p={p}: alpha {1e6 * ab[0]:.2f} us, beta {1e9 * ab[1]:.3f} '
           f'ns a byte ({1e-9 / ab[1]:.2f} GB/s); ' + ', '.join (
               f'{n} B {1e6 * x:.1f} us' for n, x in sorted (ab[2].items ())))

def t_msg (p, n):
    """one message of n bytes on p processes: the ping-pong's time,
    piecewise linear in log n between the sizes measured"""
    t = pingpong (p)[2]
    ns = sorted (t)
    if n <= ns[0]:
        return t[ns[0]]
    for a, b in zip (ns, ns[1:]):
        if n <= b:
            w = math.log (n / a) / math.log (b / a)
            return t[a] + w * (t[b] - t[a])
    return t[ns[-1]] * n / ns[-1]

print ('\n== the time in MPI of the busiest process: transfer (its '
       'messages, each at the ping-pong time of the mean size) and waits')
TR = {}
for op in OPS + ('repart',):
    for mode in ('strong', 'weak'):
        for p in P[1:]:
            r = run (mode, p, op)
            if r is None or p not in AB:
                continue
            m, b = busiest (r, 'msgs'), busiest (r, 'bytes')
            mpi = busiest (r, 'mpi')
            tr = m * t_msg (p, b / m) if m else 0.
            TR[(mode, op, p)] = tr
            print (f'  {mode} {op} p={p}: MPI {mpi:.4f} = transfer {tr:.4f} '
                   f'({m:.0f} msgs, {b / 1e6:.1f} MB, mean '
                   f'{b / max (m, 1) / 1e3:.1f} kB; line alpha-beta '
                   f'{AB[p][0] * m + AB[p][1] * b:.4f}) + waits {mpi - tr:.4f}')

# -------- the multigrid --------
mg = sorted (glob.glob (f'{out}/mg/l*-*.txt'))
if mg:
    print ('\n== multigrid, one process (median of the repeats)')
    by = {}
    for f in mg:
        l = int (os.path.basename (f).split ('-')[0][1:])
        o = parse (f).get ('mg')
        if o:
            by.setdefault (l, []).append (o['f'])
    for l, rs in sorted (by.items ()):
        rs.sort (key = lambda x: x['time'])
        x = rs[len (rs) // 2]
        print (f'  L{l}: {x["leaves"]:.0f} leaves, {x["cycles"]:.0f} cycles '
               f'{x["time"]:.3f} s, {x["us_per_cell_cycle"]:.4f} us a cell '
               f'a cycle; level ghosts {x["levelghosts"]:.3f} s '
               f'({100 * x["levelghosts"] / x["time"]:.0f} %), '
               f'{x["levelghosts_calls"] / x["cycles"]:.0f} calls a cycle; '
               f'residual {x["resb"]:.2e} -> {x["resa"]:.2e}')

# -------- the figures' coordinates --------
# For the speedup figure: each call's time on p (strong) and efficiency
# (weak, T(1) a leaf over T(p) a leaf a process); the ideal limited by the
# machine, T(1)/p x s_l(p). For the stacked areas: each call by part, the
# mean process (own time), the time in MPI apart.
def coords (pairs, fmt = '{:.4f}'):
    return ' '.join (f'({p},{fmt.format (v)})' for p, v in pairs)

def parts (r, op):
    """op's parts, mean process: [(name, seconds)], MPI apart"""
    own = statistics.mean (r['rank']['own'])
    mpi = statistics.mean (r['rank']['mpi'])
    pt = r['part']
    def out (n):     # a wrapped part's time outside MPI, mean process
        return (pt[n]['time_mean'] - pt[n]['mpi_mean']) if n in pt else 0.
    if op in ('ghosts', 'ghosts2'):
        ex = out ('exchange')
        return [('fill', own - mpi - ex), ('pack', ex), ('mpi', mpi)]
    if op == 'adapt':
        lg, rf, co = out ('levelghosts'), out ('refine'), out ('coarsen')
        rd, rp = out ('redistribute'), out ('repartition')
        rest = own - mpi - lg - rf - co - rd - rp
        return [('wavelets', rest), ('levelghosts', lg),
                ('refinecoarsen', rf + co), ('redistribute', rd),
                ('repartition', rp), ('mpi', mpi)]
    return [('local', own - mpi), ('mpi', mpi)]

print ('\n== figure data')
for mode in ('strong', 'weak'):
    for op in ('ghosts', 'adapt', 'repart'):
        rs = {p: run (mode, p, op) for p in P}
        rs = {p: r for p, r in rs.items () if r is not None}
        if not rs:
            continue
        print (f'{mode} {op} time: ' + coords ((p, r['f']['time'])
                                              for p, r in rs.items ()))
        if 1 in rs and op != 'repart':
            T1, N1 = rs[1]['f']['time'], rs[1]['f']['leaves']
            if mode == 'strong':
                print (f'{mode} {op} speedup: ' + coords (
                    (p, T1 / r['f']['time']) for p, r in rs.items ()))
                mach = [(p, T1 / p * S.get ((op, STRONG - LOG2[p], p), 1.))
                        for p in rs]
                print (f'{mode} {op} ideal x machine: ' + coords (mach))
            else:
                eff = [(p, (T1 / N1) / (r['f']['time'] / (r['f']['leaves']
                                                          / p)))
                       for p, r in rs.items ()]
                print (f'{mode} {op} efficiency: ' + coords (eff))
                print (f'{mode} {op} machine efficiency 1/s: ' + coords (
                    (p, 1 / S.get ((op, WEAK, p), 1.)) for p in rs))
        names = [n for n, _ in parts (next (iter (rs.values ())), op)]
        for k, n in enumerate (names):
            print (f'{mode} {op} part {n}: ' + coords (
                (p, parts (r, op)[k][1]) for p, r in rs.items ()))
        if op == 'adapt':
            for sub in ('levelghosts', 'refine', 'coarsen', 'redistribute',
                        'repartition'):
                print (f'{mode} adapt sub {sub} time: ' + coords (
                    (p, r['part'][sub]['time_mean'] if sub in r['part']
                     else 0.) for p, r in rs.items ()))
            print (f'{mode} adapt sub rest time: ' + coords (
                (p, statistics.mean (r['rank']['own']) - sum (
                    r['part'][s]['time_mean'] for s in ('levelghosts',
                    'refine', 'coarsen', 'redistribute', 'repartition')
                    if s in r['part'])) for p, r in rs.items ()))

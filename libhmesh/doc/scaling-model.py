#!/usr/bin/env python3
# scaling-model.py: the tables of doc/remesh.tex, sections 14.10 and
# 14.11, from the outputs of doc/scaling-runs.sh.
#   python3 doc/scaling-model.py [output directory of scaling-runs.sh]
# Prints, for each set (strong, weak; 0 without the volume, 1 with):
#   - the median time on p = 1 2 4 8, speedup or efficiency;
#   - the control: the machine's slowdown s(p), the median over the runs
#     of the copies' mean time, against one copy;
#   - the cost model of chapter 13 (eq. sc:eq:cost), term by term:
#     ideal gamma M / p, times the imbalance iota = p n_max / N, times
#     s(p) (from the weak control: a copy's mesh is about the strong
#     run's share a process on 4 and 8), plus the time in MPI (mean over
#     the processes); what is left is kappa s iota gamma M / p;
#   - the weak run predicted with kappa from the strong run at the same p.
# gamma is a set's one-process time over its operations (M, the sum of
# hm_remesh ()'s counts). The busiest process's operations: from the
# per-rank counts (counts->mine, "per_rank=made") when the outputs have
# them, else taken as n_max M / N (its edges at the start, times the
# operations an edge).
# Standard library only.
import glob, os, re, statistics, sys

out = sys.argv[1] if len(sys.argv) > 1 else \
    os.path.join (os.environ.get ('TMPDIR', '/tmp'), 'scaling')
P = (1, 2, 4, 8)

def run (mode, v, p):
    """the median run (by time) of a set: its fields"""
    op = 'remeshvol' if v else 'remesh'
    rows = []
    for f in glob.glob (f'{out}/{mode}{v}/np{p}-*.txt'):
        s = open (f).read ()
        m = re.search (rf'op={op} time=([\d.]+) mpi_mean=([\d.]+) '
                       rf'mpi_max=([\d.]+) made=(\d+) sums=(\d+) '
                       rf'bytes=(\d+) msgs=(\d+)', s)
        e = [int (x) for x in re.search (rf'op={op} per_rank=edges '
                                         rf'([\d,]+)', s)[1].split (',')]
        h = [int (x) for x in re.search (rf'op={op} per_rank=held '
                                         rf'([\d,]+)', s)[1].split (',')]
        ok = re.search (r'check=ok', s) is not None
        mm = re.search (rf'op={op} per_rank=made ([\d,]+)\n', s)
        mine = [int (x) for x in mm[1].split (',')] if mm else []
        total = int (re.search (rf'op={op} time=.* made=(\d+)', s)[1])
        wmax = max (mine) if mine and sum (mine) == total else None
        rows.append (dict (T = float (m[1]), mpi = float (m[2]),
                           M = int (m[4]), bytes = int (m[6]),
                           msgs = int (m[7]), N = sum (e), nmax = max (e),
                           copies = max (a - b for a, b in zip (h, e)),
                           wmax = wmax, ok = ok))
    if not rows:
        return None
    rows.sort (key = lambda r: r['T'])
    return rows[len (rows) // 2]

def control (mode, v):
    """s(p): the median over runs of the copies' mean time, over one's"""
    t = {}
    for p in P:
        runs = []
        for r in (1, 2, 3):
            ts = []
            for f in glob.glob (f'{out}/control/{mode}{v}-x{p}-r{r}-*.txt'):
                m = re.search (r'op=remesh\w* time=([\d.]+)', open (f).read ())
                if m:
                    ts.append (float (m[1]))
            if len (ts) == p:
                runs.append (statistics.mean (ts))
        if runs:
            t[p] = statistics.median (runs)
    return t

R = {(m, v): {p: run (m, v, p) for p in P}
     for m in ('strong', 'weak') for v in (0, 1)}
C = {(m, v): control (m, v) for m in ('strong', 'weak') for v in (0, 1)}

print ('== the runs (median of three, seconds)')
for (m, v), d in R.items ():
    t1 = d[1]['T']
    line = []
    for p in P:
        r = d[p]
        if m == 'strong':
            line.append (f'{p}: {r["T"]:.2f} (speedup {t1 / r["T"]:.2f})')
        else:
            us = 1e6 * r['T'] / (r['M'] / p)
            line.append (f'{p}: {r["T"]:.2f} ({us:.2f} us an op a process)')
    bad = [p for p in P if not d[p]['ok']]
    print (f'{m} vol={v}: ' + '; '.join (line) +
           (f'; check FAILED on {bad}' if bad else '; checks ok'))

print ('\n== the control: s(p)')
for (m, v), t in C.items ():
    print (f'{m} vol={v}: ' + ', '.join (f'x{p} {t[p]:.2f} '
                                         f'({t[p] / t[1]:.3f})'
                                         for p in P if p in t))

s = {v: {p: C[('weak', v)][p] / C[('weak', v)][1] for p in P}
     for v in (0, 1)}
kappa = {}
print ('\n== the cost model, strong (fitted) then weak (predicted)')
for m in ('strong', 'weak'):
    for v in (0, 1):
        d = R[(m, v)]
        g = d[1]['T'] / d[1]['M']
        print (f'{m} vol={v}: gamma {1e6 * g:.3f} us an operation')
        for p in P[1:]:
            r = d[p]
            ideal = g * r['M'] / p
            iota = p * (r['wmax'] / r['M'] if r['wmax'] is not None
                        else r['nmax'] / r['N'])
            imb = ideal * iota
            slow = imb * s[v][p]
            mpi = slow + r['mpi']
            line = (f'  p={p}: ideal {ideal:.2f}, +imbalance (x{iota:.3f}) '
                    f'{imb:.2f}, +machine {slow:.2f}, +MPI {mpi:.2f}, '
                    f'measured {r["T"]:.2f}')
            if m == 'strong':
                kappa[(v, p)] = (r['T'] - mpi) / slow
                line += (f'; left {r["T"] - mpi:.2f}, kappa '
                         f'{kappa[(v, p)]:.3f}')
            else:
                pred = slow * (1 + kappa[(v, p)]) + r['mpi']
                line += (f'; predicted {pred:.2f} '
                         f'({100 * (pred - r["T"]) / r["T"]:+.1f} %, '
                         f'without kappa '
                         f'{100 * (mpi - r["T"]) / r["T"]:+.1f} %)')
            print (line)
            print (f'    busiest copies {r["copies"]}, messages '
                   f'{r["msgs"]}, MB {r["bytes"] / 1e6:.0f}')

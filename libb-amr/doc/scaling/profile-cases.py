#!/usr/bin/env python3
# profile-cases.py: the cases of tests/bench_profile.sh (runs), side by
# side, for doc/scaling/scaling.tex (chapter "Where the time goes").
#   python3 doc/scaling/profile-cases.py DIR [--json FILE]
# For each case and phase (ghosts: GREPS ghost updates, and one untimed
# before them that the profile counts; adapt: STEPS adaptations), the uninstrumented time a call (median of the repeats, the
# mean of the copies), split by the profile (bench-prof) into parts: a
# part is (context, function), the context the call below the phase's
# first library call it is under (e.g. adapt_wavelet's
# ghosts_update_scalars or wavelet_into), the function the one the time
# is spent in (exclusive). The profile's shares are applied to the
# uninstrumented time (the profiler's distortion, 10-25 %, spread
# evenly). Then:
#   - each part's ms a call and share, in every case;
#   - the calls a ghost update makes, by function (bench-count, exact);
#   - the copies: each part's slowdown on 2, 4, 8 copies at once;
#   - the clock (MHz, the cores in use) and the memory's bandwidth
#     (bandwidth/: STREAM copy and triad, GB/s summed over the copies);
#   - the 8 processes (mpi8): parts by rank, mean and slowest.
# Standard library only.
import glob, json, os, re, statistics, sys
sys.path.insert (0, os.path.dirname (os.path.abspath (__file__)))
import importlib
prof = importlib.import_module ('profile')

out = sys.argv[1]
jout = sys.argv[sys.argv.index ('--json') + 1] if '--json' in sys.argv else None
CASES = ['base', 'x2', 'x4', 'x8', 'm32', 'm64', 'm32-x8', 'nscal1',
         'nscal2', 'uniform', 'uniform-x8', 'float', 'float-x8', 'L8', 'L9',
         'L11']
PH = {'ghosts': 'ghosts_phase', 'adapt': 'adapt_phase'}
ENTRY = {'ghosts': 'ghosts_update_list', 'adapt': 'adapt_wavelet'}

ncalls = {}

def plain (case, op):
    """the median over repeats of the copies' mean time a call, and the
    setup line's fields"""
    by = {}
    setup = None
    for f in glob.glob (f'{out}/{case}/plain-r*-*.txt'):
        r = re.search (r'plain-r(\d+)-', f)[1]
        s = open (f).read ()
        m = re.search (rf'op={op} level=\S+ time=([\d.]+) calls=(\d+)', s)
        if m:
            by.setdefault (r, []).append (float (m[1]) / int (m[2]))
            # the profile's phase: ghosts_phase () makes one update more,
            # untimed, before the timed ones
            ncalls[(case, op)] = int (m[2]) + (op == 'ghosts')
        if setup is None:
            m = re.search (r'op=setup (.*)', s)
            setup = dict (w.split ('=') for w in m[1].split ()) if m else {}
    if not by:
        return None, setup
    return statistics.median (statistics.mean (v) for v in by.values ()), setup

def binary_of (case):
    return f'{out}/bench-prof-f' if case.startswith ('float') else \
        f'{out}/bench-prof'

def parts (P, phase, entry):
    """{(context, function): excl s}, and the phase's inclusive total"""
    roots = prof.roots_of (P, phase)
    if not roots:
        return {}, 0.
    r = roots[0]
    total = P[r][1]
    acc = {}
    for p, (c, inc, exc) in P.items ():
        if p[:len (r)] != r or len (p) == len (r):
            continue
        q = p[len (r):]
        if entry in q:
            i = q.index (entry)
            ctx = q[i + 1] if len (q) > i + 1 else entry
        else:
            ctx = q[0]
        if ctx in ('ghosts_update_scalars',):   # the wrapper, then the real
            rest = q[q.index (ctx) + 1:]
            ctx = 'level ghosts'
            if 'ghosts_update_list' in rest:
                pass
        key = (ctx, p[-1])
        acc[key] = acc.get (key, 0.) + exc
    # the bench's own fields (adapt_phase): not timed in the plain runs
    f = sum (v for (a, b), v in acc.items () if a == 'fields')
    acc = {k: v for k, v in acc.items () if k[0] != 'fields'}
    return acc, total - f

def calls_of (P, phase, entry):
    roots = prof.roots_of (P, phase)
    if not roots:
        return {}
    Fn, _ = prof.flat (P, roots)
    return {k: v[0] for k, v in Fn.items ()}

R = {}
for case in CASES:
    files = sorted (glob.glob (f'{out}/{case}/prof-*.0'))
    if not files:
        continue
    P, over = prof.load (binary_of (case), files)
    R[case] = {}
    for op, phase in PH.items ():
        t, setup = plain (case, op)
        if t is None:
            continue
        acc, total = parts (P, phase, ENTRY[op])
        scale = t / total if total else 0.
        R[case][op] = {'t': t, 'setup': setup, 'prof_total': total,
                       'parts': {f'{a}|{b}': v * scale for (a, b), v in
                                 acc.items ()}}
    cf = glob.glob (f'{out}/{case}/count.0')
    if cf:
        Pc, _ = prof.load (f'{out}/bench-count', cf)
        R[case]['count'] = {op: calls_of (Pc, PH[op], ENTRY[op])
                            for op in PH}

def ms (x):
    return f'{1e3 * x:8.3f}'

for op in PH:
    base = R['base'][op]
    keys = sorted (base['parts'], key = lambda k: -base['parts'][k])
    keys = [k for k in keys if base['parts'][k] > 0.003 * base['t']]
    print (f'\n== {op}: ms a call, by part (context|function, exclusive)')
    cases = [c for c in CASES if op in R.get (c, {})]
    print (f'{"part":58s}' + ''.join (f'{c:>9s}' for c in cases))
    for k in keys + ['other']:
        row = []
        for c in cases:
            p = R[c][op]['parts']
            if k == 'other':
                v = sum (x for kk, x in p.items () if kk not in keys)
            else:
                v = p.get (k, 0.)
            row.append (ms (v) + ' ')
        print (f'{k[:58]:58s}' + ''.join (row))
    print (f'{"total (uninstrumented)":58s}' +
           ''.join (ms (R[c][op]['t']) + ' ' for c in cases))
    print (f'{"leaves":58s}' + ''.join (
        f'{float (R[c][op]["setup"].get ("leaves", 0)):9.0f}' for c in cases))
    print (f'{"ns a cell a call":58s}' + ''.join (
        f'{1e9 * R[c][op]["t"] / float (R[c][op]["setup"]["cells"]):9.2f}'
        for c in cases))
    print (f'{"profile distortion (prof / plain)":58s}' + ''.join (
        f'{R[c][op]["prof_total"] / (R[c][op]["t"] * ncalls[(c, op)]):9.2f}'
        for c in cases))

print ('\n== the calls of one ghost update / one adaptation (bench-count, '
       'exact), base case')
for op in PH:
    for c in ('base', 'm32', 'm64', 'uniform'):
        cnt = R.get (c, {}).get ('count', {}).get (op)
        if not cnt:
            continue
        n = ncalls[(c, op)]
        top = sorted (cnt.items (), key = lambda kv: -kv[1])[:14]
        leaves = float (R[c][op]['setup']['leaves'])
        print (f'{op} {c} ({leaves:.0f} leaves): ' + ', '.join (
            f'{k} {v / n:.0f} ({v / n / leaves:.1f}/leaf)' for k, v in top))

print ('\n== the copies at once: each part\'s time a call over one copy\'s')
for op in PH:
    base = R['base'][op]['parts']
    keys = sorted (base, key = lambda k: -base[k])[:8]
    print (op)
    for k in keys + ['total']:
        row = []
        for c in ('x2', 'x4', 'x8'):
            if c not in R:
                continue
            if k == 'total':
                row.append (f'{c} {R[c][op]["t"] / R["base"][op]["t"]:.2f}')
            else:
                row.append (f'{c} {R[c][op]["parts"].get (k, 0) / base[k]:.2f}')
        print (f'  {k[:56]:56s} ' + '  '.join (row))
    for a, b in (('m32', 'm32-x8'), ('float', 'float-x8'),
                 ('uniform', 'uniform-x8')):
        if a in R and b in R and op in R[a] and op in R[b]:
            print (f'  {b}: {R[b][op]["t"] / R[a][op]["t"]:.2f} '
                   f'({1e3 * R[a][op]["t"]:.2f} -> {1e3 * R[b][op]["t"]:.2f} ms)')

print ('\n== the clock (MHz, the cores in use; median of the samples)')
CLK = {}
for case in CASES:
    f = f'{out}/{case}/clock.txt'
    if not os.path.exists (f):
        continue
    c = {'x2': 2, 'x4': 4, 'x8': 8}.get (case, 8 if case.endswith ('x8') else 1)
    v = []
    for line in open (f):
        w = [int (x) for x in line.split ()]
        if len (w) >= c:
            v.append (statistics.mean (w[:c]) / 1e3)
    if v:
        CLK[case] = statistics.median (v)
print (', '.join (f'{k} {v:.0f}' for k, v in CLK.items ()))

print ('\n== the memory\'s bandwidth (STREAM, GB/s summed over the copies)')
BW = {}
for c in (1, 2, 4, 8):
    fs = glob.glob (f'{out}/bandwidth/x{c}-*.txt')
    if len (fs) == c:
        cp = sum (float (re.search (r'copy=([\d.]+)', open (f).read ())[1])
                  for f in fs)
        tr = sum (float (re.search (r'triad=([\d.]+)', open (f).read ())[1])
                  for f in fs)
        BW[c] = (cp, tr)
        print (f'x{c}: copy {cp:.1f}, triad {tr:.1f}')

M = {}
files = sorted (glob.glob (f'{out}/mpi8/prof.[0-9]*'))
if files:
    print ('\n== 8 processes (mpi8), ms a call by part: mean rank, slowest')
    per = [prof.load (f'{out}/bench-prof', [f])[0] for f in files]
    for op, phase in PH.items ():
        t, setup = plain ('mpi8', op)
        accs = [parts (P, phase, ENTRY[op]) for P in per]
        tots = [a[1] for a in accs]
        scale = t / max (tots)
        keys = {}
        for acc, _ in accs:
            for k, v in acc.items ():
                keys[k] = keys.get (k, 0) + v
        top = sorted (keys, key = lambda k: -keys[k])[:12]
        M[op] = {'t': t, 'parts': {f'{a}|{b}': [acc.get ((a, b), 0.) * scale
                                                 for acc, _ in accs]
                                   for a, b in top}}
        print (f'{op}: {1e3 * t:.2f} ms a call (slowest), profiles '
               + ' '.join (f'{x:.3f}' for x in tots) + ' s')
        for k in top:
            v = [acc.get (k, 0.) * scale for acc, _ in accs]
            print (f'  {"|".join (k)[:56]:56s} mean {ms (statistics.mean (v))}'
                   f' max {ms (max (v))}')

if jout:
    json.dump ({'cases': R, 'clock': CLK, 'bandwidth': BW, 'mpi8': M},
               open (jout, 'w'), indent = 1)

#!/usr/bin/env python3
# phases.py: each phase of tests/bench_scaling.c on its own, for the chapter
# "Every phase, scaled and profiled" of scaling.tex.
#   python3 doc/scaling/phases.py RUNS PROF [OUT]
# RUNS: a dir of tests/bench_scaling.sh runs (strong/, weak/, control/);
# PROF: a dir of tests/bench_profile.sh phases (bench-prof, phases/np$p/).
# OUT (default doc/scaling/phases): LaTeX pieces, one set a phase:
#   OP-strong.tex  the strong runs: time, speedup, efficiency, the busiest
#                  process's time in MPI, leaves (busiest / mean), bytes
#                  and messages a call, the speedup the machine allows
#   OP-weak.tex    the weak runs: leaves, time, efficiency a leaf and the
#                  machine's 1/s(p)
#   OP-parts.tex   the strong runs' time a call by part (the profile's
#                  shares of the mean process's own time), p = 1 2 4 8
#   OP-fig.tex     a figure: the parts stacked against p
# and speedup.tex, weak.tex (every phase's speedup and weak efficiency).
# The time of a run: the median of the repeats; T the slowest process's
# (report ()), "own" each process's. Prints a text summary too.
# Standard library only.
import glob, os, re, statistics, sys
sys.path.insert (0, os.path.dirname (os.path.abspath (__file__)))
import importlib
prof = importlib.import_module ('profile')

runs, pdir = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len (sys.argv) > 3 else os.path.join (
    os.path.dirname (os.path.abspath (__file__)), 'phases')
os.makedirs (out, exist_ok = True)

OPS = ['ghosts', 'adapt', 'repart', 'mg', 'output', 'restart']
NAME = {'ghosts': 'ghost update', 'adapt': 'adaptation',
        'repart': 'repartition', 'mg': 'multigrid', 'output': 'output',
        'restart': 'restart'}
PHASE = {'ghosts': 'ghosts_phase', 'adapt': 'adapt_phase',
         'repart': 'repart_phase', 'mg': 'mg_phase',
         'output': 'restart_phase', 'restart': 'restart_phase'}
NPES = [1, 2, 4, 8]

def num (s):
    try:
        return float (s)
    except ValueError:
        return s

def parse (f):
    """{op: {key: value}} of the totals' lines, per_rank values as lists"""
    R = {}
    for line in open (f):
        w = line.split ()
        if not w:
            continue
        d = dict (x.split ('=', 1) for x in w if '=' in x)
        op = d.get ('op')
        if op is None:
            continue
        r = R.setdefault (op, {})
        if 'per_rank' in d:
            r['rank_' + d['per_rank']] = [float (v) for v in
                                          w[-1].split (',')]
        elif 'part' in d:
            r['part_' + d['part']] = {k: num (v) for k, v in d.items ()}
        elif 'npe' in d:
            r.update ({k: num (v) for k, v in d.items ()})
    return R

def median_run (files, op):
    """the run of median time of op among the files' (repeats)"""
    rs = [parse (f) for f in files]
    rs = [r for r in rs if op in r and 'time' in r[op]]
    if not rs:
        return None
    rs.sort (key = lambda r: r[op]['time'])
    return rs[len (rs) // 2]

def run (mode, p, op):
    r = median_run (glob.glob (f'{runs}/{mode}/np{p}-*.txt'), op)
    return r[op] if r else None

def setup (mode, p):
    r = median_run (glob.glob (f'{runs}/{mode}/np{p}-*.txt'), 'setup')
    return r['setup'] if r else None

def control (l, c, op):
    """c copies of LEVEL l at once: the median over repeats of the copies'
    mean time"""
    by = {}
    for f in glob.glob (f'{runs}/control/L{l}-x{c}-r*-*.txt'):
        rr = re.search (r'-r(\d+)-', f)[1]
        R = parse (f)
        if op in R and 'time' in R[op]:
            by.setdefault (rr, []).append (R[op]['time'])
    if not by:
        return None
    return statistics.median (statistics.mean (v) for v in by.values ())

def tex_num (x, d = 3):
    if x is None:
        return '--'
    return f'{x:,.{d}f}'.replace (',', '\\,')

def tex_int (x):
    return '--' if x is None else f'{x:,.0f}'.replace (',', '\\,')

def tex_bytes (x):
    if x is None:
        return '--'
    for u, s in ((1e9, 'G'), (1e6, 'M'), (1e3, 'k')):
        if x >= u:
            return f'{x / u:.2f}\\,{s}B'
    return f'{x:.0f}\\,B'

# -------- the profile: parts of a phase --------

def group (op, q, leaf):
    """the part of a path q (below the phase's root) ending in leaf; None:
    not the phase's (the bench's own fields, the other half of
    restart_phase)"""
    if op in ('output', 'restart'):
        if (op == 'output') != ('tree_output' in q):
            return None
    if op == 'adapt' and 'fields' in q:
        return None
    if leaf.startswith ('MPI_'):
        return 'MPI calls'
    if leaf in ('pack', 'unpack', 'bytes_push', 'bytes_pop'):
        return 'pack, unpack'
    if op == 'ghosts':
        if 'restrict' in leaf:
            return 'restriction'
        if 'prolong' in leaf:
            return 'prolongation'
        if leaf == 'block_walls' or '_boundary_' in leaf:
            return 'walls'
        if leaf.startswith ('block_ghosts'):
            return 'copies'
        return 'other'
    if op == 'adapt':
        for f, g in (('ghosts_update_list', 'ghosts of every node'),
                     ('wavelet_into', 'wavelets'),
                     ('tree_mpi_refine', 'refine'), ('tree_refine', 'refine'),
                     ('tree_mpi_coarsen', 'coarsen'),
                     ('tree_coarsen', 'coarsen'),
                     ('tree_mpi_redistribute', 'skeleton, plan'),
                     ('tree_mpi_repartition', 'repartition')):
            if f in q:
                return g
        return 'other'
    if op == 'repart':
        if 'distribute_again' in q:
            return 'skeleton, plan'
        return 'move the nodes'
    if op == 'mg':
        if q[-1] in ('mg_poisson', 'mg_helmholtz') or 'families_below' in q \
           or any (f.endswith ('_new_named') for f in q):
            return 'set-up (alpha, lambda)'
        for f, g in (('ghosts_update_level', 'level ghosts'),
                     ('tree_prolong_level', 'prolongation'),
                     ('tree_restrict', 'restriction'),
                     ('sweep', 'smoothing'),
                     ('ghosts_update_dirty_located', 'leaf ghosts'),
                     ('ghosts_update_list', 'leaf ghosts'),
                     ('residual', 'residual')):
            if f in q:
                return g
        if q[-1] == 'cycle':
            return 'corrections'
        return 'other'
    if op == 'output':
        if leaf in ('write_at',) or leaf.startswith ('out_'):
            return 'write (MPI-IO)'
        return 'gather the cells'
    if op == 'restart':
        if 'tree_mpi_build' in q or 'rebuild' in q:
            if 'tree_destroy' in q:
                return 'the old tree freed'
            if 'prolong' in leaf:
                return 'build: prolongation'
            if 'tree_mpi_refine' in q or 'tree_refine' in q:
                return 'build: refine'
            if 'tree_mpi_redistribute' in q:
                return 'build: skeleton, plan'
            if 'tree_mpi_repartition' in q or 'tree_mpi_partition' in q:
                return 'build: final cut'
            return 'build: other'
        if leaf in ('read_at',) or leaf.startswith ('in_'):
            return 'read (MPI-IO)'
        return 'checks, fill the cells'
    return 'other'

def parts (P, op):
    """{part: excl s} of the mean process, and the total"""
    roots = prof.roots_of (P, PHASE[op])
    if not roots:
        return {}, 0.
    r = roots[0]
    acc = {}
    for p, (c, inc, exc) in P.items ():
        if p[:len (r)] != r:
            continue
        q = p[len (r):]
        # the phase's own code (set-ups before the mark, the bench's loops):
        # not the library's
        if not q:
            continue
        g = group (op, q, p[-1])
        if g is None:
            continue
        acc[g] = acc.get (g, 0.) + exc
    return acc, sum (acc.values ())

PROF = {}
for p in NPES:
    files = sorted (glob.glob (f'{pdir}/phases/np{p}/prof.*'))
    files = [f for f in files if re.search (r'prof\.\d+$', f)]
    if files:
        PROF[p], _ = prof.load (f'{pdir}/bench-prof', files)

# -------- per phase --------

COLORS = ['blue!70!black', 'red!75!black', 'orange!85!black', 'teal',
          'violet', 'olive', 'brown', 'cyan!60!black', 'gray', 'magenta!70!black']
PATTERN = ['fill=blue!30', 'fill=red!30', 'fill=orange!40', 'fill=teal!35',
           'fill=violet!30', 'fill=olive!35', 'fill=brown!35',
           'fill=cyan!30', 'fill=gray!30', 'fill=magenta!25']
summary = {}

for op in OPS:
    S = {p: run ('strong', p, op) for p in NPES}
    W = {p: run ('weak', p, op) for p in NPES}
    if not S.get (1) and not S.get (2):
        continue
    calls = lambda r: r['calls'] if r and r.get ('calls') else 1
    T = {p: S[p]['time'] / calls (S[p]) for p in NPES if S[p]}
    base = 1 if 1 in T else 2
    lines = []
    allow = {}
    lc = {2: (10, 2), 4: (9, 4), 8: (8, 8)}
    c11 = control (11, 1, op)
    for p in NPES:
        if p not in T:
            continue
        r = S[p]
        sp = base * T[base] / T[p]   # repart: from 2 processes, 2 T(2)/T(p)
        eff = sp / p
        mpi = r['mpi_max'] / calls (r)
        lmax, lmean = r.get ('leaves_max'), r.get ('leaves', 0) / p
        imb = lmax / lmean if lmax and lmean else None
        a = None
        if p == 1:
            a = 1.
        elif c11 and p in lc and control (*lc[p], op):
            a = c11 / control (*lc[p], op)
        allow[p] = a
        lines.append (f'  {p} & {tex_num (1e3 * T[p], 1)} & {tex_num (sp, 2)} & '
                      f'{tex_num (a, 2)} & {tex_num (eff, 2)} & '
                      f'{tex_num (1e3 * mpi, 1)} & {tex_num (imb, 3)} & '
                      f'{tex_bytes (r["bytes"] / calls (r))} & '
                      f'{tex_int (r["msgs"] / calls (r))} \\\\')
    with open (f'{out}/{op}-strong.tex', 'w') as f:
        f.write ('% phases.py: the strong runs\n'
                 '\\begin{tabular}{@{}r r r r r r r r r@{}}\n  \\toprule\n'
                 '  $p$ & $T$ a call (ms) & speedup & machine & efficiency & '
                 'MPI, busiest (ms) & leaves max/mean & bytes & messages \\\\\n'
                 '  \\midrule\n' + '\n'.join (lines) +
                 '\n  \\bottomrule\n\\end{tabular}\n')
    # weak
    wl = []
    TW = {}
    for p in NPES:
        r = W[p]
        st = setup ('weak', p)
        if not r or not st:
            continue
        TW[p] = (r['time'] / calls (r), r.get ('leaves', st['leaves']))
    c8 = control (8, 1, op)
    weff = {}
    for p, (t, n) in TW.items ():
        b = TW.get (1) or TW.get (2)
        bp = 1 if 1 in TW else 2
        e = (b[0] / (b[1] / bp)) / (t / (n / p))
        m = c8 / control (8, p, op) if c8 and control (8, p, op) else None
        weff[p] = (e, m)
        wl.append (f'  {p} & {int (setup ("weak", p)["level"])} & '
                   f'{tex_int (n)} & {tex_num (1e3 * t, 1)} & {tex_num (e, 2)} & '
                   f'{tex_num (m, 2)} \\\\')
    with open (f'{out}/{op}-weak.tex', 'w') as f:
        f.write ('% phases.py: the weak runs\n'
                 '\\begin{tabular}{@{}r r r r r r@{}}\n  \\toprule\n'
                 '  $p$ & \\fn{LEVEL} & leaves & $T$ a call (ms) & efficiency, '
                 'a leaf & machine, $1/s(p)$ \\\\\n  \\midrule\n' +
                 '\n'.join (wl) + '\n  \\bottomrule\n\\end{tabular}\n')
    # parts, from the profiles: shares of the mean process's own time
    PT = {}
    for p in NPES:
        if p not in PROF or p not in T:
            continue
        acc, tot = parts (PROF[p], op)
        own = statistics.mean (S[p]['rank_own']) / calls (S[p]) \
            if 'rank_own' in S[p] else T[p]
        if tot:
            PT[p] = {g: v / tot * own for g, v in acc.items ()}
    keys = []
    for p in sorted (PT):
        for g, v in sorted (PT[p].items (), key = lambda kv: -kv[1]):
            if g not in keys:
                keys.append (g)
    keys = sorted (keys, key = lambda g: -max (PT[p].get (g, 0)
                                               for p in PT))
    # parts under 0.5 % of the phase at every p: into other
    small = [g for g in keys if all (PT[p].get (g, 0) < 0.005 * sum (
        PT[p].values ()) for p in PT)]
    for p in PT:
        for g in small:
            if g != 'other':
                PT[p]['other'] = PT[p].get ('other', 0) + PT[p].pop (g, 0)
    keys = [g for g in keys if g not in small or g == 'other']
    if 'other' in keys or small:
        keys = [g for g in keys if g != 'other'] + ['other']
    ps = sorted (PT)
    with open (f'{out}/{op}-parts.tex', 'w') as f:
        f.write ('% phases.py: ms a call by part (profile shares of the mean '
                 'process)\n\\begin{tabular}{@{}l ' + 'r ' * len (ps) +
                 '@{}}\n  \\toprule\n  part' +
                 ''.join (f' & $p={p}$' for p in ps) + ' \\\\\n  \\midrule\n')
        for g in keys:
            f.write (f'  {g}' + ''.join (
                f' & {tex_num (1e3 * PT[p].get (g, 0), 2)}' for p in ps) +
                ' \\\\\n')
        f.write ('  \\midrule\n  total, mean process' + ''.join (
            f' & {tex_num (1e3 * sum (PT[p].values ()), 2)}' for p in ps) +
            ' \\\\\n  $T$, slowest' + ''.join (
            f' & {tex_num (1e3 * T[p], 2)}' for p in ps) +
            ' \\\\\n  \\bottomrule\n\\end{tabular}\n')
    # the figure: parts stacked
    with open (f'{out}/{op}-fig.tex', 'w') as f:
        f.write ('% phases.py: the parts stacked, ms a call\n'
                 '\\begin{tikzpicture}\n\\begin{axis}[xmode=log, log basis x=2, '
                 'stack plots=y, area style, phasearea, '
                 'ylabel={ms a call, mean process}]\n')
        for i, g in enumerate (keys):
            co = ' '.join (f'({p},{1e3 * PT[p].get (g, 0):.4f})' for p in ps)
            st = 'fill=white, draw=black!50' if g == 'other' else \
                f'{PATTERN[i % len (PATTERN)]}, draw={COLORS[i % len (COLORS)]}'
            f.write (f'  \\addplot[{st}] coordinates {{{co}}} '
                     '\\closedcycle;\n'
                     f'  \\addlegendentry{{{g}}}\n')
        f.write ('\\end{axis}\n\\end{tikzpicture}\n')
    summary[op] = {'T': T, 'allow': allow, 'weff': weff, 'parts': PT,
                   'S': S, 'base': base}
    # text
    print (f'== {op}')
    for p in NPES:
        if p in T:
            r = S[p]
            print (f'  strong p={p}: T={T[p]:.4f} speedup '
                   f'{(T[base] * (2 if base == 2 else 1)) / T[p]:.2f} '
                   f'allow {allow.get (p)} mpi_max {r["mpi_max"] / calls (r):.4f}'
                   f' leaves_max {r.get ("leaves_max")} bytes '
                   f'{r["bytes"] / calls (r):.0f} msgs {r["msgs"] / calls (r):.0f}'
                   + ''.join (f' | {k[5:]}={v["time_max"] / calls (r):.4f}'
                              for k, v in r.items () if k.startswith ('part_')))
    for p, (e, m) in weff.items ():
        print (f'  weak p={p}: T={TW[p][0]:.4f} leaves {TW[p][1]:.0f} eff '
               f'{e:.2f} machine {m}')
    for p in ps:
        print (f'  parts p={p}: ' + ', '.join (
            f'{g} {1e3 * PT[p].get (g, 0):.2f}' for g in keys) + ' ms')

# every phase's speedup and weak efficiency
MARK = ['*', 'square*', 'triangle*', 'diamond*', 'pentagon*', 'o']
with open (f'{out}/speedup.tex', 'w') as f:
    f.write ('% phases.py: every phase, strong\n\\begin{tikzpicture}\n'
             '\\begin{axis}[xmode=log, log basis x=2, phasespeed, '
             'ylabel={speedup $T(1)/T(p)$}, ymode=log, log basis y=2, '
             'ymin=0.4, ymax=9, ytick={0.5,1,2,4,8}, '
             'yticklabels={0.5,1,2,4,8}]\n')
    for i, (op, s) in enumerate (summary.items ()):
        if s['base'] != 1:
            continue
        co = ' '.join (f'({p},{s["T"][1] / s["T"][p]:.3f})'
                       for p in NPES if p in s['T'])
        f.write (f'  \\addplot[{COLORS[i]}, thick, mark={MARK[i]}] '
                 f'coordinates {{{co}}};\n  \\addlegendentry{{{NAME[op]}}}\n')
    f.write ('  \\addplot[black!60, dotted, line width=1.1pt, domain=1:8, '
             'samples=2] {x};\n  \\addlegendentry{ideal, $p$}\n'
             '\\end{axis}\n\\end{tikzpicture}\n')
with open (f'{out}/weak.tex', 'w') as f:
    f.write ('% phases.py: every phase, weak\n\\begin{tikzpicture}\n'
             '\\begin{axis}[xmode=log, log basis x=2, phasespeed, '
             'ylabel={efficiency, a leaf}, ymin=0, ymax=1.1]\n')
    for i, (op, s) in enumerate (summary.items ()):
        if 1 not in s['weff']:
            continue
        co = ' '.join (f'({p},{e:.3f})' for p, (e, m) in
                       sorted (s['weff'].items ()))
        f.write (f'  \\addplot[{COLORS[i]}, thick, mark={MARK[i]}] '
                 f'coordinates {{{co}}};\n  \\addlegendentry{{{NAME[op]}}}\n')
    m = summary.get ('ghosts', {}).get ('weff', {})
    if all (m.get (p, (0, None))[1] for p in NPES):
        co = ' '.join (f'({p},{m[p][1]:.3f})' for p in NPES)
        f.write (f'  \\addplot[black!60, dashdotted, thick] coordinates '
                 f'{{{co}}};\n  \\addlegendentry{{machine, ghosts}}\n')
    f.write ('\\end{axis}\n\\end{tikzpicture}\n')
print (f'written: {out}/')

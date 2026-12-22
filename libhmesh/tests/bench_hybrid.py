#!/usr/bin/env python3
# The tables of tests/bench_hybrid.sh (H6 of doc/remesh.tex):
#   python3 tests/bench_hybrid.py <output directory>
# Medians over the repeats. The remeshing step: each call's seconds a
# step, the step, its speed-up against serial 1x1 (and before 1x1), and
# whether every run made the same operations. The advection: ns a point
# a step by phase, and the step in ms, against the threads.
import os, re, sys, glob, statistics as st

out = sys.argv[1]
OPS = ['advect', 'ref', 'split', 'collapse', 'flip', 'smooth', 'project']

def kv (line):
  return dict (re.findall (r'(\w+)=(\S+)', line))

runs = {}           # (build, layout) -> [ {op: per_step}, ... ]
counts = {}         # (build, layout, repeat) -> (splits, collapses, flips, check)
threads = {}
for f in sorted (glob.glob (os.path.join (out, '*-*x*-*.txt'))):
  m = re.match (r'(before|serial|omp)-(\d+x\d+)-(\d+)\.txt$', os.path.basename (f))
  if not m:
    continue
  b, lay, r = m.group (1), m.group (2), m.group (3)
  row = {}
  for l in open (f):
    d = kv (l)
    if 'steady' in l and 'op' in d:          # mpi_mean: over all steps
      row[d['op']] = (float (d['per_step']),
                      float (d['mpi_mean']) / int (d['steps']))
    elif l.startswith ('steady lminf'):
      counts[(b, lay, r)] = (d['splits'], d['collapses'], d['flips'], d['check'])
    elif 'setup' in d:
      threads[(b, lay)] = d.get ('threads', '?')
  if row:
    runs.setdefault ((b, lay), []).append (row)

def key (bl):
  b, lay = bl
  p, t = map (int, lay.split ('x'))
  return (['before', 'serial', 'omp'].index (b), p * t, -p)

def step (row):
  return sum (row[o][0] for o in OPS if o in row)

if runs:
  med = {k: {o: st.median (r[o][0] for r in v if o in r) for o in OPS}
         for k, v in runs.items ()}
  tot = {k: st.median (step (r) for r in v) for k, v in runs.items ()}
  spread = {k: (max (step (r) for r in v) / min (step (r) for r in v) - 1)
            for k, v in runs.items ()}
  ref = tot.get (('serial', '1x1'))
  ref0 = tot.get (('before', '1x1'))
  print ('The remeshing step (s a step, median of %d)' %
         max (len (v) for v in runs.values ()))
  print ('%-7s %-5s %3s' % ('build', 'PxT', 'thr') +
         ''.join (' %9s' % o for o in OPS) +
         ' %9s %7s %7s %6s' % ('step', 'S', 'S_bef', 'spread'))
  for k in sorted (runs, key = key):
    s = tot[k]
    print ('%-7s %-5s %3s' % (k[0], k[1], threads.get (k, '?')) +
           ''.join (' %9.3f' % med[k][o] for o in OPS) +
           ' %9.3f %7s %7s %5.1f%%' % (
             s, '%.2f' % (ref / s) if ref else '-',
             '%.2f' % (ref0 / s) if ref0 else '-', 100 * spread[k]))
  same = set (counts.values ())
  print ('operations: %s' % ('the same in every run: splits, collapses, '
         'flips, check = %s' % (next (iter (same)),) if len (same) == 1 else
         'DIFFER: %s' % sorted (set ((k[0], k[1], v) for k, v in counts.items ()))))
  # MPI's share on the hybrid layouts
  print ('\ns in MPI a step (the processes\' mean), by call, and its '
         'share of the step')
  for k in sorted (runs, key = key):
    v = runs[k]
    mp = [st.median (r[o][1] for r in v if o in r) for o in OPS]
    print ('%-7s %-5s' % k + ''.join (' %9.4f' % x for x in mp) +
           ' %9.4f %5.1f%%' % (sum (mp), 100 * sum (mp) / tot[k]))

adv = {}            # (dim, build, threads) -> [ (phases..., ms) ]
for f in glob.glob (os.path.join (out, 'advect-*-*-*.txt')):
  m = re.match (r'advect-(serial|omp)(\d)-(\d+)-(\d+)\.txt$', os.path.basename (f))
  if not m:
    continue
  for l in open (f):
    if '|' in l and 'points' in l:
      parts = l.split ('|')
      ph = [float (x) for x in parts[1].split ()]
      ms = float (parts[2].split ()[0])
      adv.setdefault ((m.group (2), m.group (1), int (m.group (3))), []).append (ph + [ms])
if adv:
  names = ['cache', 'ghosts', 'leaves', 'displace', 'candid', 'move', 'cut',
           'write', 'edges']
  print ('\nThe advection alone, ns a point a step (median), and the step')
  for d in sorted (set (k[0] for k in adv)):
    print ('%sD  %-6s %3s' % (d, 'build', 'T') +
           ''.join (' %8s' % n for n in names) + ' %9s %6s' % ('ms', 'S'))
    base = None
    for k in sorted ((k for k in adv if k[0] == d), key = lambda k: (k[1] != 'serial', k[2])):
      v = adv[k]
      cols = [st.median (x[i] for x in v) for i in range (len (names) + 1)]
      if k[1] == 'serial':
        base = cols[-1]
      print ('    %-6s %3d' % (k[1], k[2]) + ''.join (' %8.1f' % c for c in cols[:-1]) +
             ' %9.2f %6s' % (cols[-1], '%.2f' % (base / cols[-1]) if base else '-'))

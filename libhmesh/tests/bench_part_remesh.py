"""Tables of a weak-scaling run of bench_part_remesh (bench_part_remesh.sh):
python3 tests/bench_part_remesh.py <output directory>. The median of the
repeats; E = T(1) / T(npe) on the time, and on the time per operation made
a process (the work a process is not exactly the same on every npe).
A strong-scaling run (STRONG=k): python3 tests/bench_part_remesh.py
<output directory> strong, the speedup S = T(1) / T(npe) and the
efficiency S / npe; the operations made must be the same on every npe.
The quality of a steady run (STEADY=n): python3 tests/bench_part_remesh.py
quality <its output> <table>, the Q lines as a table for pgfplots, with
dvol the volume's change from the first."""
import sys, os, re, glob, statistics as st

if len(sys.argv) > 1 and sys.argv[1] == 'quality':
  rows = [dict(re.findall(r'(\w+)=(\S+)', l)) for l in open(sys.argv[2])
          if l.startswith('Q ')]
  cols = ['step', 'tri', 'minang', 'maxang', 'meanminang', 'small30',
          'qmean', 'qmin', 'poor05', 'lmean', 'lsd', 'lmin', 'lmax', 'val6',
          'valdev']
  v0 = float(rows[0]['vol'])
  with open(sys.argv[3], 'w') as f:
    f.write(' '.join(cols + ['dvol']) + '\n')
    for r in rows:
      f.write(' '.join([r[c] for c in cols] +
                       ['%.4e' % ((float(r['vol']) - v0) / v0)]) + '\n')
  sys.exit(0)

d = sys.argv[1]
def parse(f):
  rows = {}
  for line in open(f):
    kv = dict(re.findall(r'(\w+)=(\S+)', line))
    if 'op' in kv and 'time' in kv:   # not the per_rank, by_tag lines
      rows[kv['op']] = kv
    elif 'setup' in kv:
      rows['_setup'] = kv
  return rows

runs = {}
for f in glob.glob(os.path.join(d, 'np*-*.txt')):
  np_ = int(re.search(r'np(\d+)-', f).group(1))
  runs.setdefault(np_, []).append(parse(f))
ctrl = {}
for f in glob.glob(os.path.join(d, 'control*-*.txt')):
  np_ = int(re.search(r'control(\d+)-', f).group(1))
  r = parse(f)
  for op, kv in r.items():
    if op != '_setup':
      ctrl.setdefault(np_, {}).setdefault(op, []).append(float(kv['time']))
nps = sorted(runs)
ops = ['advect', 'split', 'collapse', 'flip', 'smooth', 'project']
if any('refresh' in r for rs in runs.values() for r in rs):
  ops.insert(4, 'refresh')            # -DBENCH_DEFERRED: the one refresh

def med(np_, op, key):
  return st.median(float(r[op][key]) for r in runs[np_] if op in r)

print('setup:')
for n in nps:
  s = runs[n][0]['_setup']
  print('  npe %d: L %s, triangles %s (%.0f a process), setup %s s' % (
    n, s['L'], s['tops'], int(s['tops']) / n, s['setup']))
print()
for op in ops:
  print('== %s' % op)
  print('%4s %9s %8s %8s %6s %10s %8s %6s %7s %9s %8s %6s %6s' % (
    'npe', 'time s', 'E', 'mpi', 'mpi%', 'made', 'us/op', 'E/op', 'rounds',
    'MB sent', 'imbal', 'ctrl s', 'spread'))
  t1 = med(nps[0], op, 'time')
  u1 = None
  for n in nps:
    t = med(n, op, 'time')
    m = med(n, op, 'mpi_mean')
    made = med(n, op, 'made')
    per = made / n if made > 0 else 0
    us = t / per * 1e6 if per else float('nan')
    if u1 is None:
      u1 = us
    times = sorted(float(r[op]['time']) for r in runs[n] if op in r)
    spread = (times[-1] - times[0]) / st.median(times) if len(times) > 1 else 0
    c = ctrl.get(n, {}).get(op)
    cs = '%6.2f' % st.median(c) if c else '     -'
    print('%4d %9.3f %8.2f %8.3f %5.0f%% %10.0f %8.2f %6.2f %7.0f %9.1f %8.3f %s %5.0f%%' % (
      n, t, t1 / t, m, 100 * m / t, made, us, u1 / us if us == us else 0,
      med(n, op, 'sums'), med(n, op, 'bytes') / 1e6, med(n, op, 'imbalance'),
      cs, 100 * spread))
  print()

if len(sys.argv) > 2 and sys.argv[2] == 'strong':
  print('strong scaling: S = T(1)/T(npe), E = S/npe')
  print('%-9s %4s %9s %7s %6s %6s %10s %8s %9s %7s' % (
    'op', 'npe', 'time s', 'S', 'E', 'mpi%', 'made', 'sums', 'MB sent',
    'imbal'))
  for op in ops:
    t1 = med(nps[0], op, 'time')
    made0 = med(nps[0], op, 'made')
    for n in nps:
      t = med(n, op, 'time')
      made = med(n, op, 'made')
      flag = '' if made == made0 else '  made differs!'
      print('%-9s %4d %9.3f %7.2f %6.2f %5.0f%% %10.0f %8.0f %9.1f %7.3f%s' % (
        op if n == nps[0] else '', n, t, t1 / t, t1 / t / n,
        100 * med(n, op, 'mpi_mean') / t, made, med(n, op, 'sums'),
        med(n, op, 'bytes') / 1e6, med(n, op, 'imbalance'), flag))
  tot = {n: sum(med(n, op, 'time') for op in ops) for n in nps}
  for n in nps:
    print('total     %4d %9.3f %7.2f %6.2f' % (n, tot[n], tot[nps[0]] / tot[n],
                                             tot[nps[0]] / tot[n] / n))

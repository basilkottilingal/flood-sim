#!/usr/bin/env python3
# profile.py: the function profile of a benchmark run with tests/prof/prof.c
#   python3 doc/scaling/profile.py BINARY PROF.0 [PROF.1 ...] [options]
# Names the addresses (nm on BINARY, linked -no-pie); a node is a function
# reached by one path from main (a calling context); with several files
# (processes), the mean process, paths matched by name.
# Options:
#   --phase NAME   only below main -> NAME (e.g. ghosts_phase); default:
#                  every *_phase function under main
#   --top N        functions in the flat table (30)
#   --depth N      depth of the tree printed (6)
#   --min F        tree nodes below F of the total hidden (0.005)
#   --tsv FILE     the flat table, tab separated: name calls incl excl
#   --tree-tsv FILE  the tree: depth path calls incl excl
# Prints the flat profile (by exclusive time: calls, ns a call, exclusive
# and inclusive seconds, % of the total) and the tree (inclusive).
# Standard library only.
import bisect, collections, subprocess, sys

_syms = {}

def names (binary):
    """name (address) for BINARY's text symbols (nm), cached"""
    if binary not in _syms:
        syms = []
        out = subprocess.run (['nm', '--defined-only', binary],
                              capture_output = True, text = True).stdout
        for line in out.split ('\n'):
            w = line.split ()
            if len (w) == 3 and w[1] in 'tTwW':
                syms.append ((int (w[0], 16), w[2]))
        syms.sort ()
        _syms[binary] = (syms, [a for a, _ in syms])
    syms, addrs = _syms[binary]
    def name (a):
        i = bisect.bisect_right (addrs, a) - 1
        n = syms[i][1] if i >= 0 else hex (a)
        return n.replace ('__wrap_', '').replace ('__real_', '')
    return name

def load (binary, files):
    """the calling-context tree, the mean of the files (processes):
    {path: [calls, incl s, excl s]}, and the profiler's cost (cycles)"""
    name = names (binary)
    P = collections.defaultdict (lambda: [0., 0., 0.])
    over = []
    for f in files:
        hz, nodes = None, {}
        for line in open (f):
            w = line.split ()
            if w[0] == 'hz':
                hz = float (w[1])
            elif w[0] == 'overhead':
                over.append (float (w[1]))
            elif w[0] == 'n':
                nodes[int (w[1])] = (int (w[2]), name (int (w[3], 16)),
                                     int (w[4]), int (w[5]), int (w[6]))
        path = {}
        def path_of (k):
            if k not in path:
                par, nm = nodes[k][0], nodes[k][1]
                path[k] = (path_of (par) if par >= 0 else ()) + (nm,)
            return path[k]
        for k, (par, nm, c, inc, exc) in nodes.items ():
            v = P[path_of (k)]
            v[0] += c / len (files); v[1] += inc / hz / len (files)
            v[2] += exc / hz / len (files)
    return P, (sum (over) / len (over) if over else 0.)

def roots_of (P, phase = None):
    if phase:
        r = [p for p in P if len (p) >= 2 and p[-1] == phase and 'main' in p]
        return [min (r, key = len)] if r else []
    return [p for p in P if len (p) >= 2 and p[-2] == 'main'
            and p[-1].endswith ('_phase')]

def flat (P, roots):
    """by function within the roots' subtrees: {name: [calls, incl, excl]},
    and the roots' total inclusive time"""
    Fn = collections.defaultdict (lambda: [0., 0., 0.])
    for p, (c, inc, exc) in P.items ():
        if not any (p[:len (r)] == r for r in roots):
            continue
        v = Fn[p[-1]]
        v[0] += c; v[2] += exc
        if p[-1] not in p[:-1]:
            v[1] += inc
    return Fn, sum (P[r][1] for r in roots)

def main ():
    args = sys.argv[1:]
    opt = {'--top': '30', '--phase': None, '--tsv': None, '--depth': '6',
           '--min': '0.005', '--tree-tsv': None}
    pos = []
    while args:
        a = args.pop (0)
        if a in opt:
            opt[a] = args.pop (0)
        else:
            pos.append (a)
    binary, files = pos[0], pos[1:]

    P, ov = load (binary, files)
    over = [ov]
    def below (p, root):
        return p[:len (root)] == root

    if opt['--phase']:
        roots = [p for p in P if len (p) >= 2 and p[-1] == opt['--phase']
                 and 'main' in p]
        roots = [min (roots, key = len)] if roots else []
    else:
        roots = [p for p in P if len (p) >= 2 and p[-2] == 'main'
                 and p[-1].endswith ('_phase')]
    total = sum (P[r][1] for r in roots)

    # the flat profile: by function, within the roots' subtrees
    Fn = collections.defaultdict (lambda: [0., 0., 0.])
    for p, (c, inc, exc) in P.items ():
        if not any (below (p, r) for r in roots):
            continue
        v = Fn[p[-1]]
        v[0] += c; v[2] += exc
        if p[-1] not in p[:-1]:       # outermost: inclusive counted once
            v[1] += inc
    print (f'# {len (files)} process(es); profiler cost '
           f'{sum (over) / max (len (over), 1):.0f} cycles a call, taken off; '
           f'total {total:.4f} s (mean process): '
           + ', '.join (f'{r[-1]} {P[r][1]:.4f}' for r in roots))
    print (f'{"function":44s} {"calls":>12s} {"ns/call":>9s} {"excl s":>9s} '
           f'{"incl s":>9s} {"excl %":>7s}')
    for k, (c, inc, exc) in sorted (Fn.items (), key = lambda kv: -kv[1][2])[
            :int (opt['--top'])]:
        print (f'{k[:44]:44s} {c:12.0f} {1e9 * exc / max (c, 1):9.1f} '
               f'{exc:9.4f} {inc:9.4f} {100 * exc / max (total, 1e-30):7.1f}')

    print ('\n# the tree, by inclusive time (mean process): incl s (% of total; '
           'calls; exclusive s)')
    kids = collections.defaultdict (list)
    for p in P:
        if len (p) > 1:
            kids[p[:-1]].append (p)
    rows = []
    def tree (p, depth):
        c, inc, exc = P[p]
        if inc < float (opt['--min']) * total:
            return
        pad = '  ' * (len (p) - len (roots[0]) if roots else 0)
        print (f'{pad}{p[-1]} {inc:.4f} ({100 * inc / total:.1f} %; {c:.0f}; '
               f'{exc:.4f})')
        rows.append ((len (p), '/'.join (p), c, inc, exc))
        if depth > 0:
            for q in sorted (kids[p], key = lambda q: -P[q][1]):
                tree (q, depth - 1)
    for r in roots:
        tree (r, int (opt['--depth']))

    if opt['--tsv']:
        with open (opt['--tsv'], 'w') as fp:
            for k, (c, inc, exc) in sorted (Fn.items (), key = lambda kv: -kv[1][2]):
                fp.write (f'{k}\t{c:.0f}\t{inc:.6f}\t{exc:.6f}\n')
    if opt['--tree-tsv']:
        with open (opt['--tree-tsv'], 'w') as fp:
            for d, p, c, inc, exc in rows:
                fp.write (f'{d}\t{p}\t{c:.0f}\t{inc:.6f}\t{exc:.6f}\n')


if __name__ == '__main__':
    main ()

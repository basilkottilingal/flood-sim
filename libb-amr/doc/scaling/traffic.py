#!/usr/bin/env python3
# traffic.py: the memory traffic of a ghost update, line by line (64 B),
# for a 2D block of m^2 cells, g = 2 ghost layers, compact layout (rows of
# m + 2g values, a block of (m + 2g)^2), R bytes a value, blocks starting
# on a line (64 B). A line written costs 2 (read for ownership, written
# back), a line read 1. Caches ignored: the field (hundreds of MB) is far
# beyond L3, and a block's neighbours are rarely still cached.
#   fill (m, R)      one block's ghosts from 8 same-level neighbours
#   restrict (m, R)  one parent from its 4 children (all their cells)
#   band (m, R)      one side band (g cells deep) of a parent, from the
#                    children under it: what a leaf beside it reads
#   corner (m, R)    one g x g corner of a parent, from its one child
#   fused (m, R)     a side band read straight from the children, as a
#                    leaf's ghosts would be made with no restriction
# python3 traffic.py prints them for m = 16, 32, 64, double and float;
# python3 traffic.py DIR (tests/bench_profile.sh runs, after
# profile-cases.py DIR --json DIR/r.json) prints, for the cases with a
# count, the bytes of a ghost update (the exact calls of bench-count
# times the lines above), the floor on one core (bytes over its STREAM
# bandwidth) and the time predicted on 8 copies at once (8 times the
# bytes over the 8 cores' bandwidth), against the measured ones.
import sys
L = 64
g = 2

def lines (m, R, cells):
    """the distinct lines a set of (x, y) cells of a block occupies"""
    n = m + 2 * g
    return len ({((y + g) * n + (x + g)) * R // L for x, y in cells})

def rect (x0, x1, y0, y1):
    return [(x, y) for y in range (y0, y1) for x in range (x0, x1)]

def fill (m, R):
    own = set ()
    read = 0
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dx == dy == 0:
                continue
            lo = lambda d: -g if d < 0 else (0 if d == 0 else m)
            hi = lambda d: 0 if d < 0 else (m if d == 0 else m + g)
            dst = rect (lo (dx), hi (dx), lo (dy), hi (dy))
            src = [(x - dx * m, y - dy * m) for x, y in dst]
            own |= set (dst)
            read += lines (m, R, src)
    return 2 * lines (m, R, own) + read

def restrict (m, R):
    child = lines (m, R, rect (0, m, 0, m))
    return 4 * child + 2 * lines (m, R, rect (0, m, 0, m))

def band (m, R):
    # the parent's band x in [0, g) (a leaf to its left reads it): the
    # children's cells x in [0, 2g), every row of the two children on that
    # side; the parent's band written
    child = lines (m, R, rect (0, 2 * g, 0, m))
    return 2 * child + 2 * lines (m, R, rect (0, g, 0, m))

def corner (m, R):
    child = lines (m, R, rect (0, 2 * g, 0, 2 * g))
    return child + 2 * lines (m, R, rect (0, g, 0, g))

def fused (m, R):
    return 2 * lines (m, R, rect (0, 2 * g, 0, m))

def cases (out):
    import json, os, re
    sys.path.insert (0, os.path.dirname (os.path.abspath (__file__)))
    import importlib
    prof = importlib.import_module ('profile')
    J = json.load (open (out + '/r.json'))
    C = J['cases']
    BW1, BW8 = J['bandwidth']['1'][0], J['bandwidth']['8'][0]
    print (f'STREAM copy: one core {BW1:.1f} GB/s, 8 cores {BW8:.1f} GB/s '
           'together')
    print (f'{"case":9s} {"fills":>7s} {"restr":>6s} {"MB fill":>8s} '
           f'{"MB restr":>8s} {"floor 1":>8s} {"meas 1":>7s} '
           f'{"pred 8":>7s} {"meas 8":>7s}  fill pred/meas  restr pred/meas')
    for case, cc, m, R, x8 in (('base', 'base', 16, 8, 'x8'),
                               ('m32', 'm32', 32, 8, 'm32-x8'),
                               ('m64', 'm64', 64, 8, None),
                               ('float', 'base', 16, 4, 'float-x8'),
                               ('uniform', 'uniform', 16, 8, 'uniform-x8')):
        P, _ = prof.load (out + '/bench-count', [out + f'/{cc}/count.0'])
        F, _ = prof.flat (P, prof.roots_of (P, 'ghosts_phase'))
        # the phase's updates: the timed ones and one before them
        txt = open (out + f'/{cc}/plain-r1-0.txt').read ()
        n = int (re.search (r'op=ghosts level=\S+ time=\S+ calls=(\d+)',
                            txt)[1]) + 1
        nf = F['block_ghosts_cells'][0] / n
        nr = F.get ('__cwrap_restriction_restriction_mean', [0])[0] / n
        bf = nf * 64 * fill (m, R) / 1e6
        br = nr * 64 * restrict (m, R) / 1e6
        t1 = 1e3 * C[case]['ghosts']['t']
        line = (f'{case:9s} {nf:7.0f} {nr:6.0f} {bf:8.0f} {br:8.0f} '
                f'{(bf + br) / BW1:8.1f} {t1:7.1f}')
        if x8:
            q = C[x8]['ghosts']
            fm = 1e3 * sum (v for k, v in q['parts'].items ()
                            if k.startswith ('block_ghosts_first'))
            rm = 1e3 * sum (v for k, v in q['parts'].items ()
                            if 'restriction' in k)
            pf, pr = 8 * bf / BW8, 8 * br / BW8
            line += (f' {pf + pr:7.1f} {1e3 * q["t"]:7.1f}  {pf:6.1f}/'
                     f'{fm:6.1f}  {pr:6.1f}/{rm:6.1f}')
        print (line)

if __name__ == '__main__' and len (sys.argv) > 1:
    cases (sys.argv[1])
elif __name__ == '__main__':
    for R in (8, 4):
        for m in (16, 32, 64):
            blk = (m + 2 * g) ** 2 * R
            print (f'R={R} m={m}: block {blk} B; fill {64 * fill (m, R)} B '
                   f'({64 * fill (m, R) / blk:.2f} blocks), restrict '
                   f'{64 * restrict (m, R)} B, band {64 * band (m, R)} B, '
                   f'corner {64 * corner (m, R)} B, fused {64 * fused (m, R)} B')

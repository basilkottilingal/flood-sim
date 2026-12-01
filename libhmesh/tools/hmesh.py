"""
A .hmesh file (libhmesh's hm_output (), hmesh-output.h) read in Python,
with the standard library alone (no numpy):

    import hmesh
    g = hmesh.read ('step-120.hmesh')
    g['dimension'], g['m'], g['N'], g['box']     # box: (origin, size)
    g['x']                # D arrays of N_0 doubles: x, y, z of the points
    g['simplices'][k]     # level k >= 1: [(v0, ..., vk), ...] in their
                          # orientation, points by index
    g['fields']['h']      # {'level', 'ncomp', 'esize', 'real', 'data'}:
                          # data a list of ncomp arrays (HmReal fields),
                          # or of bytes (the others)

As a script:  python3 hmesh.py FILE [--verify]
prints the header and each field's range; --verify also checks the file's
size, the box, the order (points by Morton key in the box, then by
position; each level strictly by its simplices' sorted point
indices), that each simplex's points are in range and distinct, every
facet in the level below, the points in the box, and exits 1 if not.
"""

import array
import struct
import sys

HEAD = 104


def pad8 (n):
    return (n + 7) // 8 * 8


def read (path):
    with open (path, 'rb') as fp:
        b = fp.read ()
    if b[:8] != b'HMESHMAN':
        raise ValueError ('%s: not a .hmesh file' % path)
    version, order, dim, m, n, box = struct.unpack_from ('<6I', b, 8)
    if order != 0x01020304:
        raise ValueError ('%s: byte order %#x' % (path, order))
    if version != 1:
        raise ValueError ('%s: version %d' % (path, version))
    N = struct.unpack_from ('<4Q', b, 32)
    origin = struct.unpack_from ('<3d', b, 64)
    (size,) = struct.unpack_from ('<d', b, 88)
    codec, _ = struct.unpack_from ('<2I', b, 96)
    if codec != 0:
        raise ValueError ('%s: codec %d' % (path, codec))
    at, desc = HEAD, []
    for _ in range (n):
        level, ncomp, esize, real, l = struct.unpack_from ('<5I', b, at)
        name = b[at + 20:at + 20 + l].decode ('utf-8')
        desc.append ((name, level, ncomp, esize, real))
        at += 20 + l
    at = pad8 (at)

    def doubles (start, count, code = 'd'):
        a = array.array (code)
        a.frombytes (b[start:start + a.itemsize * count])
        if sys.byteorder != 'little':
            a.byteswap ()
        return a

    x = []
    for d in range (dim):
        x.append (doubles (at, N[0]))
        at += pad8 (8 * N[0])
    simplices = {}
    for k in range (1, m + 1):
        v = doubles (at, (k + 1) * N[k], 'I')
        simplices[k] = [tuple (v[(k + 1) * s:(k + 1) * (s + 1)])
                        for s in range (N[k])]
        at += pad8 (4 * (k + 1) * N[k])
    fields = {}
    for name, level, ncomp, esize, real in desc:
        data = []
        for c in range (ncomp):
            if real:
                data.append (doubles (at, N[level],
                                      'd' if esize == 8 else 'f'))
            else:
                data.append (b[at:at + esize * N[level]])
            at += pad8 (esize * N[level])
        fields[name] = {'level': level, 'ncomp': ncomp, 'esize': esize,
                        'real': real, 'data': data}
    return {'dimension': dim, 'm': m, 'N': N[:m + 1],
            'box': (origin[:dim], size) if box else None, 'x': x,
            'simplices': simplices, 'fields': fields, 'names':
            [f[0] for f in desc], 'bytes': len (b), 'expected_bytes': at}


def morton (x, o, h, dim):
    """A point's key: hmesh-morton.h, 52, 32, 21 bits an axis."""
    b = {1: 52, 2: 32, 3: 21}[dim]
    s = float (1 << b)
    k = 0
    for d in range (dim):
        u = (x[d] - o[d]) / h * s
        q = 0 if not u > 0. else (1 << b) - 1 if u >= s else int (u)
        for bit in range (b):
            k |= (q >> bit & 1) << (dim * bit + d)
    return k


def verify (g):
    """The problems found, [] if none."""
    bad = []
    dim, xs = g['dimension'], g['x']
    pts = [tuple (xs[d][p] for d in range (dim)) for p in range (g['N'][0])]
    if not g['box']:
        return bad + ['no box (the format requires one)']
    o, h = g['box']
    keys = [(morton (p, o, h, dim), p) for p in pts]
    if any (b < a for a, b in zip (keys, keys[1:])):
        bad.append ('the points not in order')
    if g['bytes'] != g['expected_bytes']:
        bad.append ('%d bytes, %d expected' % (g['bytes'], g['expected_bytes']))
    N0 = g['N'][0]
    below = None
    for k in range (1, g['m'] + 1):
        keys = set ()
        order = [tuple (sorted (v)) for v in g['simplices'][k]]
        if any (b <= a for a, b in zip (order, order[1:])):
            bad.append ('level %d not in order' % k)
        for s, v in enumerate (g['simplices'][k]):
            if any (p >= N0 for p in v):
                bad.append ('level %d simplex %d: a point out of range' % (k, s))
            key = tuple (sorted (v))
            if len (set (v)) != len (v):
                bad.append ('level %d simplex %d: a point twice' % (k, s))
            if key in keys:
                bad.append ('level %d simplex %d: twice' % (k, s))
            keys.add (key)
            if k >= 2:
                for i in range (k + 1):
                    if tuple (sorted (v[:i] + v[i + 1:])) not in below:
                        bad.append ('level %d simplex %d: facet %d missing'
                                    % (k, s, i))
        below = keys
    if g['box']:
        o, h = g['box']
        for d in range (g['dimension']):
            if any (not (o[d] <= c <= o[d] + h) for c in g['x'][d]):
                bad.append ('a point outside the box along %d' % d)
    return bad


def main (argv):
    if len (argv) < 2:
        print (__doc__)
        return 2
    g = read (argv[1])
    print ('%s: a %d-manifold in %dD, simplices %s, %s' %
           (argv[1], g['m'], g['dimension'], list (g['N']),
            'box %r, size %r' % (list (g['box'][0]), g['box'][1])
            if g['box'] else 'no box'))
    for name in g['names']:
        f = g['fields'][name]
        line = '  %-12s level %d, %d x %d bytes%s' % (
            name, f['level'], f['ncomp'], f['esize'],
            ', real' if f['real'] else '')
        if f['real']:
            v = [x for a in f['data'] for x in a if x == x]
            line += ': min %-12.6g max %-12.6g' % (min (v, default = 0),
                                                   max (v, default = 0))
        print (line)
    if '--verify' in argv:
        bad = verify (g)
        for b in bad[:20]:
            print ('  FAIL', b)
        if bad:
            return 1
        print ('  verified')
    return 0


if __name__ == '__main__':
    sys.exit (main (sys.argv))

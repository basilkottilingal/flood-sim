"""
The records of the remeshing's rounds (trace.c), read, put together and
checked:

    import trace
    T = trace.Trace ('DIR/trace')       # the files trace.0, trace.1, ...
    len (T), T.info [i]                 # a record's stage, round, counts
    g = T.mesh (i)                      # the whole mesh of record i

A mesh's points are sorted by global id; its triangles, candidates and
winners hold indices to them.
"""

import glob
import os

import numpy as np

HEAD = np.dtype ([('magic', 'S4'), ('stage', 'S12'), ('round', '<i4'),
                  ('after', '<i4'), ('k', '<i4'), ('np', '<i4'),
                  ('nt', '<i4'), ('ncand', '<i4'), ('nwin', '<i4'),
                  ('held', '<i4')])
POINT = np.dtype ([('gid', '<u8'), ('x', '<f8', 3)])


class Trace:
    def __init__ (self, path):
        n = len (glob.glob (glob.escape (path) + '.[0-9]*'))
        if not n:
            raise ValueError ('%s.0: no trace' % path)
        self.npe, self.files, self.at, self.info = n, [], [], []
        heads = []
        for r in range (n):
            b = np.memmap ('%s.%d' % (path, r), np.uint8, 'r')
            at, h, places = 0, [], []
            while at < len (b):
                a = np.frombuffer (b, HEAD, 1, at)[0]
                if a['magic'] != b'HMTR':
                    raise ValueError ('%s.%d: bad record at %d'
                                      % (path, r, at))
                places.append (at)
                h.append (a)
                at += (HEAD.itemsize + 33 * int (a['np']) +
                       24 * int (a['nt']) + 8 * (int (a['k']) + 1) *
                       (int (a['ncand']) + int (a['nwin'])))
            if at != len (b):
                raise ValueError ('%s.%d: cut short' % (path, r))
            self.files.append (b)
            self.at.append (places)
            heads.append (h)
        if len (set (len (h) for h in heads)) != 1:
            raise ValueError ('the processes made different rounds')
        for hs in zip (*heads):
            key = set ((h['stage'], h['round'], h['after'], h['k'])
                       for h in hs)
            if len (key) != 1:
                raise ValueError ('the processes made different rounds')
            self.info.append ({
                'stage': hs[0]['stage'].decode (),
                'round': int (hs[0]['round']),
                'after': int (hs[0]['after']), 'k': int (hs[0]['k']),
                'points': sum (int (h['np']) for h in hs),
                'owned': [int (h['nt']) for h in hs],
                'held': [int (h['held']) for h in hs],
                'cand': sum (int (h['ncand']) for h in hs),
                'win': sum (int (h['nwin']) for h in hs)})

    def __len__ (self):
        return len (self.info)

    def mesh (self, i):
        pts, col, own, tri, town, cand, win = [], [], [], [], [], [], []
        for r in range (self.npe):
            b, at = self.files[r], self.at[r][i]
            h = np.frombuffer (b, HEAD, 1, at)[0]
            at += HEAD.itemsize
            n, nt, m = int (h['np']), int (h['nt']), int (h['k']) + 1

            def take (dtype, count):
                nonlocal at
                a = np.frombuffer (b, dtype, count, at)
                at += a.nbytes
                return a
            pts.append (take (POINT, n))
            col.append (take (np.uint8, n))
            own.append (np.full (n, r, np.int32))
            tri.append (take ('<u8', 3 * nt).reshape (-1, 3))
            town.append (np.full (nt, r, np.int32))
            cand.append (take ('<u8', m * int (h['ncand'])).reshape (-1, m))
            win.append (take ('<u8', m * int (h['nwin'])).reshape (-1, m))
        pts, own = np.concatenate (pts), np.concatenate (own)
        order = np.argsort (pts['gid'], kind = 'stable')
        gid = pts['gid'][order]
        if (gid[1:] == gid[:-1]).any ():
            raise ValueError ('record %d: a point owned twice' % i)

        def local (g):
            j = np.searchsorted (gid, g).clip (0, len (gid) - 1)
            if (gid[j] != g).any ():
                raise ValueError ('record %d: a point owned by none' % i)
            return j
        return {'gid': gid, 'x': pts['x'][order], 'owner': own[order],
                'colour': np.concatenate (col)[order],
                'tri': local (np.concatenate (tri)),
                'towner': np.concatenate (town),
                'cand': local (np.concatenate (cand)),
                'win': local (np.concatenate (win))}


def made (T, i, g):
    """Which winners of record i (edges, before the changes) were made: the
    operation takes the edge away; a refused one leaves it."""
    h = T.mesh (i + 1)
    n = len (h['gid'])
    e = g['gid'][g['win']]
    j = np.searchsorted (h['gid'], e).clip (0, n - 1)
    there = (h['gid'][j] == e).all (axis = 1)
    t = h['tri']
    a = np.concatenate ([t[:, 0], t[:, 1], t[:, 2]])
    b = np.concatenate ([t[:, 1], t[:, 2], t[:, 0]])
    k = np.minimum (a, b) * n + np.maximum (a, b)
    return ~(there & np.isin (j.min (axis = 1) * n + j.max (axis = 1), k))


def closed (g):
    """What is wrong with the mesh as a closed oriented sphere, or None."""
    t, n = g['tri'], len (g['gid'])
    a = np.concatenate ([t[:, 0], t[:, 1], t[:, 2]])
    b = np.concatenate ([t[:, 1], t[:, 2], t[:, 0]])
    e = np.sort (a * n + b)
    if (e[1:] == e[:-1]).any ():
        return 'an edge twice in one direction'
    if (e != np.sort (b * n + a)).any ():
        return 'an open edge'
    if n - len (e) // 2 + len (t) != 2:
        return 'Euler characteristic %d' % (n - len (e) // 2 + len (t))
    if (g['towner'] != g['owner'][t].min (axis = 1)).any ():
        return 'an owner not by the min rule'
    return None


def where (g, s):
    """The simplices s by their points' positions, in a canonical order:
    global ids differ with the number of processes, positions don't."""
    x = g['x'][s]                                   # n, k + 1, 3
    if x.shape[1] == 2:
        a, b = x[:, 0], x[:, 1]
        swap = (a[:, 0] > b[:, 0]) | ((a[:, 0] == b[:, 0]) & (
            (a[:, 1] > b[:, 1]) | ((a[:, 1] == b[:, 1]) &
                                   (a[:, 2] > b[:, 2]))))
        x = np.where (swap[:, None, None], x[:, ::-1], x)
    x = x.reshape (len (x), 3 * x.shape[1])
    return x[np.lexsort (x.T)]


def check (job):
    """Record i of a trace: closed, and as the other trace has it; and
    the number of its winners made."""
    path, i, other = job
    T = check.open.setdefault (path, None) or Trace (path)
    check.open[path] = T
    g = T.mesh (i)
    bad = closed (g)
    # inside a stage of moves the owners wait for its end
    if bad == 'an owner not by the min rule':
        bad = '%s: %s' % (T.info[i]['stage'], bad)
    if not bad and other:
        S = check.open.get (other) or Trace (other)
        check.open[other] = S
        h = S.mesh (i)
        for name in ('cand', 'win', 'tri'):
            a, b = g[name], h[name]
            if name == 'tri':
                a, b = np.arange (len (g['x']))[:, None], \
                    np.arange (len (h['x']))[:, None]
            if len (a) != len (b) or \
               (where (g, a) != where (h, b)).any ():
                bad = 'the %s differ' % {'cand': 'candidates', 'win':
                                         'winners', 'tri': 'points'}[name]
                break
    n = 0
    if T.info[i]['k'] == 1 and len (g['win']):
        n = int (made (T, i, g).sum ())
    return i, bad, n


check.open = {}

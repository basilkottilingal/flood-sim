#!/usr/bin/env python3
# fig-part3d.py: writes fig-part3d.tex, a surface mesh in 3D cut between
# three ranks, its triangles owned (a) by the min rule, (b) by the leaf of
# the centroid. The leaves are 4 x 4 x 4 in the unit cube, ordered along
# the Morton curve (x the lowest bit), cut into three runs as the tree is,
# with a third of the points each.
# Not to scale: in the code a leaf is 16 cells wide and edges are shorter
# than a cell.
import math

L = 8                                   # leaves an axis
BITS = 3
COL = ["c0", "c1", "c2"]

def morton (i, j, k):
  key = 0
  for b in range (BITS):
    key |= ((i >> b) & 1) << (3 * b) | ((j >> b) & 1) << (3 * b + 1) \
         | ((k >> b) & 1) << (3 * b + 2)
  return key

def key_of (x):
  i, j, k = (min (L - 1, int (c * L)) for c in x)
  return morton (i, j, k)

CUTS = None                             # rank r: keys [CUTS[r], CUTS[r+1])

def rank_of (x):
  key = key_of (x)
  for r in range (3):
    if CUTS[r] <= key < CUTS[r + 1]:
      return r

# the surface: a height field over a grid, slightly sheared
N = 12
def surf (u, v):
  x = 0.04 + 0.92 * u + 0.03 * math.sin (5 * v)
  y = 0.04 + 0.92 * v
  z = 0.5 + 0.22 * math.sin (2.6 * x + 0.4) * math.cos (2.2 * y - 0.3) \
      + 0.12 * (y - 0.5)
  return (x, y, z)

P = [surf (a / (N - 1), b / (N - 1)) for b in range (N) for a in range (N)]
T = []
for b in range (N - 1):
  for a in range (N - 1):
    p, q, r, s = b * N + a, b * N + a + 1, (b + 1) * N + a, (b + 1) * N + a + 1
    if (a + b) % 2:
      T += [(p, q, s), (p, s, r)]
    else:
      T += [(p, q, r), (q, s, r)]

keys = sorted (key_of (x) for x in P)
CUTS = [0, keys[len (P) // 3], keys[2 * len (P) // 3], L ** 3]
own_pt = [rank_of (x) for x in P]
own_min = [min (own_pt[v] for v in t) for t in T]
cen = [tuple (sum (P[v][d] for v in t) / 3 for d in range (3)) for t in T]
own_cen = [rank_of (c) for c in cen]

AZ, EL = math.radians (25), math.radians (55)

def xy (p):                             # orthographic, seen from above
  x, y, z = p
  d = - x * math.sin (AZ) + y * math.cos (AZ)
  return (x * math.cos (AZ) + y * math.sin (AZ),
          z * math.cos (EL) + d * math.sin (EL))

def depth (p):                          # larger: farther from the eye
  x, y, z = p
  d = - x * math.sin (AZ) + y * math.cos (AZ)
  return d * math.cos (EL) - z * math.sin (EL)

def pt (p):
  a, b = xy (p)
  return "(%.3f,%.3f)" % (a, b)

order = sorted (range (len (T)), key = lambda t: - depth (cen[t]))

def panel (own, mark):
  s = []
  # the cube, behind the surface
  C = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
  E = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
  for a, b in E:
    s.append (r"\draw[black!25] %s -- %s;" % (pt (C[a]), pt (C[b])))
  for t in order:
    a, b, c = (P[v] for v in T[t])
    s.append (r"\filldraw[fill=%s!35, draw=white, line width=0.08pt] %s -- %s -- %s -- cycle;"
              % (COL[own[t]], pt (a), pt (b), pt (c)))
    m = mark (t)
    if m == 2:
      s.append (r"\node[cross out, draw=black, inner sep=0.25pt, line width=0.12pt] at %s {};"
                % pt (cen[t]))
    elif m == 1:
      s.append (r"\fill[black] %s circle (0.14pt);" % pt (cen[t]))
  for i, x in enumerate (P):
    s.append (r"\fill[%s] %s circle (0.16pt);" % (COL[own_pt[i]], pt (x)))
  return "\n".join (s)

def counts (own):
  return ", ".join (str (sum (1 for o in own if o == r)) for r in range (3))

differ = [t for t in range (len (T)) if own_min[t] != own_cen[t]]
nopoint = [t for t in range (len (T)) if own_cen[t] not in [own_pt[v] for v in T[t]]]
straddle = [t for t in range (len (T)) if len ({own_pt[v] for v in T[t]}) > 1]

with open ("fig-part3d.tex", "w") as f:
  f.write ("%% written by fig-part3d.py, do not edit\n")
  f.write (r"\newcommand{\partmincounts}{%s}" % counts (own_min) + "\n")
  f.write (r"\newcommand{\partcencounts}{%s}" % counts (own_cen) + "\n")
  f.write (r"\newcommand{\partminzero}{%d}" % own_min.count (0) + "\n")
  f.write (r"\newcommand{\partcenzero}{%d}" % own_cen.count (0) + "\n")
  f.write (r"\newcommand{\partntri}{%d}" % len (T) + "\n")
  f.write (r"\newcommand{\partnstraddle}{%d}" % len (straddle) + "\n")
  f.write (r"\newcommand{\partndiffer}{%d}" % len (differ) + "\n")
  f.write (r"\newcommand{\partnnopoint}{%d}" % len (nopoint) + "\n")
  f.write (r"\newcommand{\partminpanel}{%" + "\n" + panel (own_min, lambda t: 0) + "}\n")
  f.write (r"\newcommand{\partcenpanel}{%" + "\n"
           + panel (own_cen, lambda t: 2 if t in nopoint else 1 if t in differ else 0) + "}\n")

#!/usr/bin/env python3
# fig-held3d.py: writes fig-held3d.tex, the held set of one rank on the
# surface of fig-part3d.py (the same mesh, leaves and cut between three
# ranks): its triangles owned by the min rule, those reached by their
# grown box only, and the edges and points held only as faces of those
# (the closure). Read by remesh.tex (chapter "The refresh").
# Not to scale: a point's cell is taken as its leaf (1/8 of the cube), so
# the grown box reaches half a leaf; in the code a leaf is 16 cells wide.
import math

src = open ("fig-part3d.py").read ()
exec (src[:src.index ("AZ, EL")])      # P, T, L, rank_of, own_pt, own_min

R = 1                                   # the rank drawn
H = 1.0 / L                             # a point's cell, here its leaf

LEAVES = [(i, j, k) for i in range (L) for j in range (L) for k in range (L)]
LEAF_RANK = {c: rank_of (tuple ((x + 0.5) / L for x in c)) for c in LEAVES}

def beta (pts):
  """the ranks whose leaves the grown box of the points meets"""
  lo = [min (P[v][d] for v in pts) - H / 2 for d in range (3)]
  hi = [max (P[v][d] for v in pts) + H / 2 for d in range (3)]
  return {LEAF_RANK[c] for c in LEAVES
          if all (hi[d] >= c[d] / L and lo[d] <= (c[d] + 1) / L
                  for d in range (3))}

def edges_of (t):
  a, b, c = t
  return [tuple (sorted (e)) for e in ((a, b), (b, c), (c, a))]

def reached (pts):                      # in A_R: owned, or reached by box
  return min (own_pt[v] for v in pts) == R or R in beta (pts)

owned_t = {t for t in range (len (T)) if own_min[t] == R}
box_t = {t for t in range (len (T)) if t not in owned_t and R in beta (T[t])}
held_t = owned_t | box_t
held_e = {e for t in held_t for e in edges_of (T[t])}
held_v = {v for t in held_t for v in T[t]}
clos_e = {e for e in held_e if not reached (e)}
clos_v = {v for v in held_v if not reached ((v,))}

AZ, EL = math.radians (25), math.radians (55)

def xy (p):                             # as fig-part3d.py
  x, y, z = p
  d = - x * math.sin (AZ) + y * math.cos (AZ)
  return (x * math.cos (AZ) + y * math.sin (AZ),
          z * math.cos (EL) + d * math.sin (EL))

def depth (p):
  x, y, z = p
  d = - x * math.sin (AZ) + y * math.cos (AZ)
  return d * math.cos (EL) - z * math.sin (EL)

def pt (p):
  a, b = xy (p)
  return "(%.3f,%.3f)" % (a, b)

cen = [tuple (sum (P[v][d] for v in t) / 3 for d in range (3)) for t in T]
order = sorted (range (len (T)), key = lambda t: - depth (cen[t]))

s = []
C = [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)]
for a, b in [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),
             (2,6),(3,7)]:
  s.append (r"\draw[black!25] %s -- %s;" % (pt (C[a]), pt (C[b])))
for t in order:
  a, b, c = (P[v] for v in T[t])
  fill = "heldown" if t in owned_t else "heldbox" if t in box_t else "heldnot"
  s.append (r"\filldraw[fill=%s, draw=white, line width=0.15pt] "
            r"%s -- %s -- %s -- cycle;" % (fill, pt (a), pt (b), pt (c)))
for e in sorted (clos_e):
  s.append (r"\draw[heldclos, line width=0.7pt] %s -- %s;"
            % (pt (P[e[0]]), pt (P[e[1]])))
for v, x in enumerate (P):
  if v in clos_v:
    s.append (r"\fill[heldclos] %s circle (0.55pt);" % pt (x))
  else:
    s.append (r"\fill[%s] %s circle (0.3pt);" % (COL[own_pt[v]], pt (x)))

with open ("fig-held3d.tex", "w") as f:
  f.write ("%% written by fig-held3d.py, do not edit\n")
  f.write (r"\newcommand{\heldrank}{%d}" % R + "\n")
  f.write (r"\newcommand{\heldnown}{%d}" % len (owned_t) + "\n")
  f.write (r"\newcommand{\heldnbox}{%d}" % len (box_t) + "\n")
  f.write (r"\newcommand{\heldnnot}{%d}" % (len (T) - len (held_t)) + "\n")
  f.write (r"\newcommand{\heldnclose}{%d}" % len (clos_e) + "\n")
  f.write (r"\newcommand{\heldnclosv}{%d}" % len (clos_v) + "\n")
  f.write (r"\newcommand{\heldntri}{%d}" % len (T) + "\n")
  f.write (r"\newcommand{\heldpanel}{%" + "\n" + "\n".join (s) + "}\n")

# fig-smooth.py: the coordinates of figures 16.1-16.3 of remesh.tex
# (smoothing: a star, a circle, the adjustment), written as star.tikz,
# circle.tikz, adjust.tikz; the chapter holds their output inline.
# Prints the checks: xbar - x = 2/3 (m - x), the inward step, g . step.
import math
f = lambda p: '(%.3f,%.3f)' % p
# ---- 1. a flat star: x, link points, centroids, xbar, m, target
x = (0.85, 0.55)
L = [(2.3, 0.6), (1.2, 1.9), (-0.7, 1.4), (-2.1, 0.2), (-1.3, -1.5), (0.9, -1.3)]
n = len(L); A = []; C = []; M = []
for i in range(n):
  a, b = L[i], L[(i + 1) % n]
  ar = 0.5 * abs((a[0]-x[0])*(b[1]-x[1]) - (a[1]-x[1])*(b[0]-x[0]))
  A.append(ar); C.append(((x[0]+a[0]+b[0])/3, (x[1]+a[1]+b[1])/3)); M.append(((a[0]+b[0])/2, (a[1]+b[1])/2))
S = sum(A)
xb = (sum(A[i]*C[i][0] for i in range(n))/S, sum(A[i]*C[i][1] for i in range(n))/S)
m = (sum(A[i]*M[i][0] for i in range(n))/S, sum(A[i]*M[i][1] for i in range(n))/S)
lam = 0.5; y = (x[0]+lam*(xb[0]-x[0]), x[1]+lam*(xb[1]-x[1]))
o = []
o.append(r'\begin{tikzpicture}[scale=1.7, every node/.style={font=\small}]')
for i in range(n):
  a, b = L[i], L[(i+1)%n]
  o.append(r'  \fill[blue!%d] %s -- %s -- %s -- cycle;' % (6 + int(14*A[i]/max(A)), f(x), f(a), f(b)))
for i in range(n):
  o.append(r'  \draw[gray] %s -- %s;' % (f(x), f(L[i])))
o.append(r'  \draw[black, thick] ' + ' -- '.join(f(p) for p in L) + ' -- cycle;')
for i in range(n):
  o.append(r'  \fill[gray!70!black] %s circle (0.9pt);' % f(C[i]))
  o.append(r'  \draw[green!50!black] %s circle (1.3pt);' % f(M[i]))
for p in L: o.append(r'  \fill %s circle (1.4pt);' % f(p))
o.append(r'  \draw[dashed, orange!80!black, thick] %s -- %s;' % (f(x), f(m)))
o.append(r'  \draw[-{Stealth}, red!80!black, very thick] %s -- %s;' % (f(x), f(y)))
o.append(r'  \fill %s circle (1.8pt) node[right=2pt] {$\mathbf{x}_v$};' % f(x))
o.append(r'  \fill[red!80!black] %s circle (1.6pt) node[above=2pt] {$\mathbf{y}_v$};' % f(y))
o.append(r'  \fill[orange!80!black] %s circle (1.6pt) node[below right=-1pt] {$\bar{\mathbf{x}}_v$};' % f(xb))
o.append(r'  \fill[green!50!black] %s circle (1.6pt) node[left=1pt] {$\mathbf{m}_v$};' % f(m))
o.append(r'  \node[above right] at %s {$\mathbf{a}_t$};' % f(L[0]))
o.append(r'  \node[above] at %s {$\mathbf{b}_t$};' % f(L[1]))
o.append(r'  \node[gray!70!black, font=\scriptsize, below] at %s {$\mathbf{c}_t$};' % f(C[0]))
o.append(r'\end{tikzpicture}')
open('star.tikz', 'w').write('\n'.join(o) + '\n')
print('xbar-x = 2/3 (m-x)?', [(xb[k]-x[k]) / (m[k]-x[k]) for k in range(2)])
# ---- 2. circle: plain vs tangential
R = 2.0; th = 2*math.pi/7; lam = 0.5
P = [(R*math.cos(math.pi/2 + k*th), R*math.sin(math.pi/2 + k*th)) for k in (1, 0, -1)]
mid = ((P[0][0]+P[2][0])/2, (P[0][1]+P[2][1])/2)
yp = (P[1][0] + lam*(mid[0]-P[1][0]), P[1][1] + lam*(mid[1]-P[1][1]))
phi = math.pi/2 - 0.55*th
xu = (R*math.cos(phi), R*math.sin(phi))
t = (P[2][0]-P[0][0], P[2][1]-P[0][1]); tl = math.hypot(*t); t = (t[0]/tl, t[1]/tl)
d = (mid[0]-xu[0], mid[1]-xu[1]); sdt = d[0]*t[0] + d[1]*t[1]
yt = (xu[0] + lam*sdt*t[0], xu[1] + lam*sdt*t[1])
o = [r'\begin{tikzpicture}[scale=1.3, every node/.style={font=\small}]']
for sh, X, Y, lab in ((0, P[1], yp, '(a) plain: inward'), (4.6, xu, yt, '(b) tangential: along the chord')):
  o.append(r'  \begin{scope}[shift={(%.2f,0)}]' % sh)
  o.append(r'  \draw[gray!60] (0,0) ++(%.1f:%.2f) arc (%.1f:%.1f:%.2f);' % (math.degrees(math.pi/2 - 1.08*th), R, math.degrees(math.pi/2 - 1.08*th), math.degrees(math.pi/2 + 1.08*th), R))
  o.append(r'  \draw[thick] %s -- %s -- %s;' % (f(P[0]), f(X), f(P[2])))
  o.append(r'  \draw[dotted] %s -- %s;' % (f(P[0]), f(P[2])))
  for p in (P[0], P[2]): o.append(r'  \fill %s circle (1.3pt);' % f(p))
  o.append(r'  \fill[orange!80!black] %s circle (1.3pt);' % f(mid))
  o.append(r'  \fill %s circle (1.6pt);' % f(X))
  o.append(r'  \draw[-{Stealth}, red!80!black, very thick] %s -- %s;' % (f(X), f(Y)))
  o.append(r'  \node at (0,%.2f) {%s};' % (P[0][1] - 0.35, lab))
  o.append(r'  \end{scope}')
o.append(r'\end{tikzpicture}')
open('circle.tikz', 'w').write('\n'.join(o) + '\n')
print('plain inward', R - math.hypot(*yp), lam*R*(1-math.cos(th)), 'tangential off', math.hypot(*yt) - R, 'step', lam*abs(sdt))
# ---- 3. the adjustment on a curve: u, x, w; w moved first to w'
u = (-1.6, -0.2); xx = (-0.75, 0.45); w = (1.7, -0.1); w2 = (1.5, 0.75)
def tgt(u, w, x):
  mid = ((u[0]+w[0])/2, (u[1]+w[1])/2); t = (w[0]-u[0], w[1]-u[1]); tl2 = t[0]**2 + t[1]**2
  s = ((mid[0]-x[0])*t[0] + (mid[1]-x[1])*t[1]) / tl2
  return (x[0] + 0.5*s*t[0]*2, x[1] + 0.5*s*t[1]*2)  # lambda 1 for visibility
y = tgt(u, w, xx)
dl = (y[0]-xx[0], y[1]-xx[1])
g = (-(w2[1]-u[1]), (w2[0]-u[0]))       # J (w' - u) up to sign: normal of the new chord
gg = g[0]**2 + g[1]**2; sdot = (dl[0]*g[0] + dl[1]*g[1]) / gg
ya = (xx[0] + dl[0] - sdot*g[0], xx[1] + dl[1] - sdot*g[1])
o = [r'\begin{tikzpicture}[scale=1.7, every node/.style={font=\small}]']
#o.append(r'  \fill[blue!8] %s -- %s -- %s -- %s -- cycle;' % (f(u), f(xx), f(w2), f((0.0, -1.0))))
o.append(r'  \draw[thick] %s -- %s -- %s;' % (f(u), f(xx), f(w)))
o.append(r'  \draw[thick, blue!70!black] %s -- %s;' % (f(xx), f(w2)))
o.append(r'  \draw[dotted] %s -- %s;' % (f(u), f(w)))
o.append(r'  \draw[dotted, blue!70!black] %s -- %s;' % (f(u), f(w2)))
o.append(r'  \draw[-{Stealth}, gray] %s -- %s;' % (f(w), f(w2)))
o.append(r'  \draw[-{Stealth}, red!80!black, thick, dashed] %s -- %s node[below right=-2pt] {$\mathbf{y}_v$};' % (f(xx), f(y)))
o.append(r'  \draw[-{Stealth}, red!80!black, very thick] %s -- %s node[above=1pt] {$\mathbf{y}_v^{\prime}$};' % (f(xx), f(ya)))
o.append(r'  \draw[gray, thin] %s -- %s;' % (f(y), f(ya)))
gl = math.sqrt(gg); gn = (g[0]/gl*0.6, g[1]/gl*0.6)
o.append(r'  \draw[-{Stealth}, green!50!black, thick] %s -- ++%s node[above left=-2pt] {$\mathbf{g}_v$ now};' % (f(xx), f(gn)))
o.append(r'  \fill %s circle (1.4pt) node[below left] {$\mathbf{u}$};' % f(u))
o.append(r'  \fill %s circle (1.6pt) node[below=2pt] {$\mathbf{x}_v$};' % f(xx))
o.append(r'  \fill[gray] %s circle (1.4pt) node[below right] {$\mathbf{w}$ (before)};' % f(w))
o.append(r'  \fill[blue!70!black] %s circle (1.4pt) node[right] {$\mathbf{w}^{\prime}$ (moved first)};' % f(w2))
pass
o.append(r'\end{tikzpicture}')
open('adjust.tikz', 'w').write('\n'.join(o) + '\n')
print('adjusted step . g', ((ya[0]-xx[0])*g[0] + (ya[1]-xx[1])*g[1]))

#!/usr/bin/env python3
# callgraph.py: the calls between libhmesh's public functions, as a dot
# graph (callgraph.dot, then fig-callgraph.pdf by the Makefile).
#
# A function is public if a header declares it (not static). An edge
# a -> b: a's body calls b, directly or through static functions of the
# library (followed transitively, stopping at public functions). The
# accessors called almost everywhere (hm_vertex, hm_count, ...) are left
# out: they would join every node. Nodes are grouped by source file.
import re, glob, os, sys

here = os.path.dirname (os.path.abspath (__file__))
src = os.path.join (here, '..')

def strip (text):
  text = re.sub (r'/\*.*?\*/', lambda m: '\n' * m.group ().count ('\n'),
                 text, flags = re.S)
  text = re.sub (r'//[^\n]*', '', text)
  text = re.sub (r'"(\\.|[^"\\\n])*"', '""', text)
  text = re.sub (r"'(\\.|[^'\\\n])*'", "''", text)
  # preprocessor lines (macro bodies are not function bodies)
  text = re.sub (r'^[ \t]*#(?:[^\n]*\\\n)*[^\n]*', '', text, flags = re.M)
  return text

KEYWORDS = {'if', 'for', 'while', 'switch', 'return', 'sizeof', 'do',
            'else', 'case', 'defined'}

def functions (path):
  """name -> (static, body) for every function defined in path"""
  t = strip (open (path).read ())
  out = {}
  depth = 0
  i = 0
  n = len (t)
  head = 0                       # start of the text since the last ; or }
  while i < n:
    c = t[i]
    if c == '{' and depth == 0:
      sig = t[head:i]
      m = re.search (r'\b([A-Za-z_]\w*)\s*\(([^()]|\([^()]*\))*\)\s*$', sig)
      j, d = i + 1, 1
      while j < n and d:
        d += {'{': 1, '}': -1}.get (t[j], 0)
        j += 1
      if m and m.group (1) not in KEYWORDS and '=' not in sig.split (m.group (1))[0]:
        out[m.group (1)] = ('static' in sig[:m.start (1)], t[i:j])
      i = j
      head = j
      continue
    if c in ';}' and depth == 0:
      head = i + 1
    i += 1
  return out

def calls (body):
  return set (m.group (1) for m in
              re.finditer (r'\b([A-Za-z_]\w*)\s*\(', body)) - KEYWORDS

# public names: declared in the headers, not static
public = set ()
for h in glob.glob (os.path.join (src, '*.h')):
  t = strip (open (h).read ())
  for m in re.finditer (r'^[ \t]*(?!static)[A-Za-z_][\w \t\*]*?\b'
                        r'((?:hm|manifold)_\w+)\s*\([^;{]*\)\s*;', t, re.M):
    public.add (m.group (1))

defs, where = {}, {}
for f in sorted (glob.glob (os.path.join (src, '*.c'))) + \
         sorted (glob.glob (os.path.join (src, '*.h'))):
  for name, (st, body) in functions (f).items ():
    if name in public and st:
      continue
    key = name if name in public else (os.path.basename (f), name)
    defs[key] = calls (body)
    if name in public:
      where[name] = os.path.basename (f)

statics = {k[1]: k for k in defs if isinstance (k, tuple)}
def resolve (caller_file, name):
  if name in public and name in where:
    return name
  k = (caller_file, name)
  if k in defs:
    return k
  # a static inline of a header, shared by the files that include it
  for kk in defs:
    if isinstance (kk, tuple) and kk[1] == name and kk[0].endswith ('.h'):
      return kk
  return None

def reach (name):
  """public functions reached from name, through statics"""
  seen, out = set (), set ()
  stack = [(where[name], c) for c in defs[name]]
  while stack:
    f, c = stack.pop ()
    r = resolve (f, c)
    if r is None or r in seen:
      continue
    seen.add (r)
    if isinstance (r, str):
      if r != name:
        out.add (r)
    else:
      stack += [(r[0], cc) for cc in defs[r]]
  return out

graph = {p: reach (p) for p in where}

if __name__ == '__main__' and len (sys.argv) > 1 and sys.argv[1] == 'stats':
  indeg = {}
  for a, bs in graph.items ():
    for b in bs:
      indeg[b] = indeg.get (b, 0) + 1
  for p in sorted (where, key = lambda p: -indeg.get (p, 0)):
    print ('%3d %3d %-28s %s' % (indeg.get (p, 0), len (graph[p]), p,
                                 where[p]))
  print (len (public), 'declared,', len (where), 'defined')
  print ('declared, not found:', sorted (public - set (where)))
  sys.exit (0)

# a -> b dropped if b is reached from another of a's callees: the graph
# keeps what depends on what (the transitive reduction)
def reached_otherwise (a, b):
  stack, seen = [c for c in graph[a] if c != b], set ()
  while stack:
    c = stack.pop ()
    if c == b:
      return True
    if c in seen or c == a:
      continue
    seen.add (c)
    stack += list (graph[c])
  return False

COLOUR = {'hmesh.c': '#dbe9f6', 'hmesh-clip.c': '#fde2cf',
          'hmesh-implicit.c': '#e6dcf1', 'hmesh-morton.c': '#fff3bf',
          'hmesh-tree.c': '#d8f0d4', 'hmesh-vof.c': '#f9d6dc',
          'hmesh-mpi.c': '#d4f0f0', 'hmesh-remesh.c': '#efe6d2',
          'hmesh-output.c': '#e4e4e4', 'hmesh-quality.c': '#f3e1f0',
          'hmesh-cubes.c': '#e9f0c9', 'hmesh-march.c': '#dfe3f7'}

def dot (out):
  """left to right, callers first; a node's fill is its file (clusters
  by file made the page half as large again)"""
  w = out.write
  w ('digraph hmesh {\n  rankdir=LR; ranksep=0.8; nodesep=0.02;'
     ' newrank=true;\n'
     '  node [shape=box, style="rounded,filled", fontname="Helvetica",'
     ' fontsize=9, height=0.13, margin="0.03,0.01", penwidth=0.4];\n'
     '  edge [arrowsize=0.35, penwidth=0.35, color="#00000088"];\n')
  for p in sorted (where):
    w ('  "%s" [fillcolor="%s"];\n' % (p, COLOUR[where[p]]))
  for a in sorted (graph):
    for b in sorted (graph[a]):
      if not reached_otherwise (a, b):
        w ('  "%s" -> "%s";\n' % (a, b))
  w ('}\n')

def legend (out):
  """the colours and counts, for the text (fig-callgraph-legend.tex):
  \\cglegend the key, \\cgnodes, \\cgedges, \\cgall"""
  files = [f for f in sorted (COLOUR) if f in where.values ()]
  for f in files:
    out.write ('\\definecolor{cg-%s}{HTML}{%s}\n' % (f[:-2], COLOUR[f][1:]))
  out.write ('\\newcommand{\\cglegend}{%\n')
  for f in files:
    out.write ('  \\cgkey{cg-%s}{%s}%%\n' % (f[:-2], f))
  out.write ('}\n')
  n = len (where)
  e = sum (1 for a in graph for b in graph[a] if not reached_otherwise (a, b))
  out.write ('\\newcommand{\\cgnodes}{%d}\\newcommand{\\cgedges}{%d}'
             '\\newcommand{\\cgall}{%d}\n'
             % (n, e, sum (len (v) for v in graph.values ())))

if __name__ == '__main__':
  with open (os.path.join (here, 'callgraph.dot'), 'w') as out:
    dot (out)
  with open (os.path.join (here, 'fig-callgraph-legend.tex'), 'w') as out:
    legend (out)

#!/usr/bin/env python3
# profile-groups.py: profile-cases.py's parts grouped for the chapter
# "Where the time goes" (scaling.tex), ms a call.
#   python3 doc/scaling/profile-cases.py DIR --json DIR/r.json
#   python3 doc/scaling/profile-groups.py DIR/r.json
# ghosts: copies (block_ghosts_cells: the rows from same-level
#   neighbours), prolongation (at level jumps), walls (the domain's
#   boundary conditions), restriction (every parent), other.
# adapt: level ghosts (ghosts_update_scalars (1), all its parts),
#   wavelets (wavelet_into and its prolongation), refine, coarsen, other.
import json, sys
J = json.load (open (sys.argv[1]))
C = J['cases']

def g_ghosts (parts):
    G = {'copies': 0., 'prolongation': 0., 'walls': 0., 'restriction': 0.,
         'other': 0.}
    for k, v in parts.items ():
        ctx, f = k.split ('|')
        if 'restriction' in f:
            G['restriction'] += v
        elif 'prolong' in f:
            G['prolongation'] += v
        elif f in ('block_walls',) or 'bc_' in f:
            G['walls'] += v
        elif f in ('block_ghosts_cells', 'block_ghosts_first'):
            G['copies'] += v
        else:
            G['other'] += v
    return G

def g_adapt (parts):
    G = {'level ghosts': 0., 'wavelets': 0., 'refine': 0., 'coarsen': 0.,
         'other': 0.}
    for k, v in parts.items ():
        ctx, f = k.split ('|')
        if ctx == 'level ghosts':
            G['level ghosts'] += v
        elif ctx == 'wavelet_into':
            G['wavelets'] += v
        elif ctx.startswith ('tree_refine') or ctx == 'divide_leaf':
            G['refine'] += v
        elif ctx.startswith ('tree_coarsen'):
            G['coarsen'] += v
        else:
            G['other'] += v
    return G

for op, grp in (('ghosts', g_ghosts), ('adapt', g_adapt)):
    cases = [c for c in C if op in C[c]]
    keys = list (grp (C['base'][op]['parts']))
    print (f'== {op}, ms a call')
    print (f'{"case":12s}' + ''.join (f'{k:>14s}' for k in keys)
           + f'{"total":>10s}{"cells":>10s}{"ns/cell":>9s}')
    for c in cases:
        G = grp (C[c][op]['parts'])
        t = C[c][op]['t']
        cells = float (C[c][op]['setup']['cells'])
        print (f'{c:12s}' + ''.join (f'{1e3 * G[k]:14.2f}' for k in keys)
               + f'{1e3 * t:10.2f}{cells / 1e6:9.2f}M{1e9 * t / cells:9.2f}')

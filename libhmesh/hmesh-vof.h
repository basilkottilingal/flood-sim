#ifndef _HMESH_VOF_H_
#define _HMESH_VOF_H_

  /*
  .. Volume fractions from the manifold: Front2VOF (F2V), Pan et al. 2026
  .. ---------------------------------------------------------------------
  ..
  .. J. Pan, D.-A. Koffi Bi, A. B. Kottilingal, S. Costanzo, J. Lu, Y. Ling,
  .. R. Scardovelli, G. Tryggvason, S. Zaleski, Exact computation of the
  .. color function for triangular element interfaces, Int. J. Numer. Meth.
  .. Fluids 98, 1181-1194, 2026, doi:10.1002/fld.70086.
  ..
  .. Only for a manifold that bounds a region: m = D - 1, a curve in 2D or a
  .. surface in 3D (hm_vof () refuses anything else). Its simplices are
  .. oriented with their normals out of the phase (the reference phase,
  .. whose fraction is computed):
  ..
  ..   2D  an edge (v0, v1): normal (t_y, -t_x), t = v1 - v0: a curve going
  ..       counterclockwise about the phase
  ..   3D  a triangle (v0, v1, v2): normal (v1 - v0) x (v2 - v0): its points
  ..       counterclockwise seen from outside the phase
  ..
  .. (for the other phase, 1 - c). The manifold must close the phase, inside
  .. the domain or on its boundary: a closed curve or surface, or one cut to
  .. the domain by hm_clip () (the phase may then lie along the domain's
  .. boundary, as water does along the bottom).
  ..
  .. One cell: the divergence theorem
  .. --------------------------------
  ..
  .. For the region R of the phase in the box [lo, lo + h]^D, with F = (x -
  .. lo_x) e_x, div F = 1:
  ..
  ..   |R| = sum over the pieces P of the manifold in the box of
  ..         A_x(P) (c_x(P) - lo_x)  +  h |R on the face x = lo_x + h|
  ..
  .. A(P) the area vector of the piece (its area times its normal), c(P) its
  .. centroid; the face x = lo_x contributes nothing (x - lo_x = 0), nor the
  .. faces along y and z (n_x = 0). The area on the face is the same
  .. identity one dimension down: the traces of the pieces on the face,
  .. their normals in the face (the pieces' normals projected), and the
  .. length on one edge of the face; the length on an edge, from the points
  .. where the traces cross it, with their signs. (The paper: equations
  .. (7) and (10), Algorithm 3.)
  ..
  .. The pieces: each element clipped to the box (Sutherland-Hodgman, axis by
  .. axis, the paper's Algorithm 2), in the box's unit coordinates. A point
  .. within HM_VOF_EPS (1e-12) of a face of the box is moved onto it, and
  .. flagged with the faces it is on (Algorithm 1): the tests "on a face",
  .. "an edge on a face", "a point on an edge" are then on bits, exact. A
  .. piece lying on a face of the box (every point on it) is left out, as
  .. are traces on an edge of the face and points at a corner: each would be
  .. counted twice.
  ..
  .. What the pieces cannot tell. A face, or an edge, that no piece reaches
  .. is wholly in the phase or wholly out. On an edge the points tell it
  .. exactly: the corner at its end is in the phase if the last crossing
  .. before it leaves the phase behind (its sign). Above, when the face (or
  .. the edge) below gave nothing, the sum of the pieces' normals along the
  .. axis tells it: the phase's share of the near face less that of the far
  .. one, negative only if the far one is full (1 is added, the paper's
  .. F_v); where the normals cancel (a drop, a bubble), a negative volume
  .. (doc/hmesh.tex, "The face no element reaches"). A box with no
  .. piece of positive measure strictly inside is "unknown": its fraction is
  .. 0 or 1, and the pieces cannot tell which.
  ..
  ..   hm_vof_box (M, lo, h, elem, n, &known)   the fraction of the box
  ..                                            [lo, lo + h]^D, from the
  ..                                            elements elem [0 ... n - 1]
  ..                                            (ids of level m), all that
  ..                                            may touch it; known 0 for a
  ..                                            box no piece is inside
  ..   hm_vof_face (M, lo, h, elem, n, a, s,    the fraction of its face
  ..                &known)                     along axis a, side s (0 the
  ..                                            lower, 1 the upper)
  ..   hm_vof_inside (M, x, elem, n)            the paper's Algorithm 4: 1
  ..                                            if x is in the phase, by the
  ..                                            side of the element closest
  ..                                            to x it is on; -1 for no
  ..                                            element. Right when the
  ..                                            closest point of the whole
  ..                                            manifold is among them.
  ..
  .. On the tree: hm_vof (M, c)
  .. --------------------------
  ..
  .. c, a scalar of libb-amr, gets the fraction of every leaf cell.
  ..
  ..   - each element is binned to the leaves its bounding box meets (the box
  ..     halved until each part's corners are in one leaf), then within a
  ..     leaf to the cells its bounding box meets
  ..   - each cell with elements: hm_vof_box ()
  ..   - the cells left unknown (no piece inside: wholly in or out) take
  ..     the state of a face they share with a cell that is cut: the exact
  ..     fraction of that face (hm_vof_face (), on the part of it the unknown
  ..     cell has, at a level jump), which no element crosses, so 0 or 1; or,
  ..     if no element reaches that face, the sums over the pieces in the
  ..     cut cell, exact too (hm_vof_inside () last, if they are 0). Then
  ..     from cell to cell, through faces no element touches, across leaves
  ..     and levels (a breadth-first walk). This replaces the paper's
  ..     Algorithm 4 on the grid: it needs no search for the closest element.
  ..   - a region of cells no cut cell borders (no manifold in the domain)
  ..     is left at 0; the count of such cells is returned.
  ..
  .. Returns that count, or -1 if m is not D - 1. The elements outside the
  .. domain are left out.
  ..
  .. From a function: hm_vof_function (M, f, c)
  .. -----------------------------------------
  ..
  .. The same c for a mesh made from f (hmesh-march.h; f <= 0 in the phase),
  .. remeshed or not, before a flow moves it. M may be partitioned: each
  .. process fills the cells of its own leaves and sends nothing
  .. (doc/hmesh.tex, "c from f").
  ..
  ..   - each cell cut: hm_vof_box ()
  ..   - the others: 1 if f <= 0 at their centre, else 0. Nothing spreads
  ..     from cell to cell, and a domain with no interface gets its phase
  ..
  .. Returns the cells of this process not cut where the mesh just beyond a
  .. face has the other phase than f: f's is kept. 0 on a mesh as marched;
  .. more, where the remeshing damaged it (a film thinner than half a cell).
  .. 0 is no proof that the mesh is right. -1 if m is not D - 1, or c is
  .. HM_NO_VOF. f is called on OpenMP threads, once a cell not cut: no static
  .. state in it. hm_vof_mark () and hm_vof_update () keep c from there on.
  */

  /*
  .. Advecting the manifold and its volume fractions: manifold_advect ()
  .. --------------------------------------------------------------------
  ..
  .. manifold_advect (M, uf, c, dt, uf_prev, dt_prev): the points moved by
  .. the face velocity uf, and c (from hm_vof (), or a previous call: the
  .. same mesh's fractions) brought up to date. Returns -1 if refused
  .. (nothing changed), -2 if it cannot run (m not D - 1, dt not positive,
  .. the mesh not in the tree's domain), else the number of edges now longer
  .. than their cells (to remesh before the next step: hm_long_edges ()).
  ..
  .. The velocity at a point: each component from its faces, linear along
  .. its axis between the two faces about the point, and along the others
  .. between the two cell centres about it (multilinear; exact for a linear
  .. field), read in the block of the point's leaf (ghosts updated first).
  .. The leaf of every point comes from the point cache (hmesh-tree.h): the
  .. radix-sorted points walked with the leaves in Morton order, no search;
  .. the block from the leaf's node, the cell by its index (block_at ()): no
  .. lookup in the tree's level index.
  ..
  ..   first order (dt_prev <= 0, uf_prev not read)   x += dt u (x)
  ..   second order: the midpoint rule, the velocity extrapolated to
  ..   t + dt / 2 from uf (at t) and uf_prev (at t - dt_prev),
  ..       u' = (1 + dt / (2 dt_prev)) u - dt / (2 dt_prev) u_prev
  ..       x' = x + dt / 2 u' (x),   x += dt u' (x')
  ..
  .. (Adams-Bashforth from the two fields would read u_prev where the point
  .. is now, not where it was: for a steady flow that is u, and first order.)
  .. The midpoint's velocity is read in the point's own leaf, in its ghost
  .. cells when x' is outside it (a quarter of a cell at most: the CFL
  .. limit): local under MPI, where a finer neighbour of another process is
  .. not held (libb-amr sends its parent), and the same on any number of
  .. processes.
  ..
  .. A point on a face of the box moves along it (its normal component 0); a
  .. point that would leave the box stops on it.
  ..
  .. CFL: refused if a point would move HM_ADVECT_CFL (0.5) of the cell it
  .. leaves or of the one it enters, or further. Then the interface never
  .. crosses a cell in one step, and c changes only near it:
  ..
  ..   - the cells the interface cuts after the move: exact (hm_vof_box ())
  ..   - the cells it cut before and not now: the state of a face shared
  ..     with a cut cell, which no element crosses (0 or 1), from the
  ..     elements that meet it or come within a quarter of a cell; where
  ..     none tells, the phase the cell's centre had (the interface cannot
  ..     have passed the centre and left the cell)
  ..   - every other cell: not read, not written
  ..
  .. So the cost is the interface's, not the grid's. c is written in place,
  .. and its ghosts marked stale (ghosts_mark_dirty ()). The tree must not
  .. have changed under c since it was last right (adapt with a prolongation
  .. that keeps the cells away from the interface 0 or 1).
  ..
  .. With c = HM_NO_VOF no fraction is computed, and nothing is binned to
  .. the cells: for a simulation that needs none, or to update c once, after
  .. the mesh is remeshed as well:
  ..
  .. Once a step: mark, change, update
  .. ---------------------------------
  ..
  ..   K = hm_vof_mark (M);           c is right for the mesh as it is
  ..   manifold_advect (M, uf, HM_NO_VOF, dt, uf_prev, dt_prev);
  ..   hm_remesh (M, ...);            any change of points and simplices
  ..   hm_vof_update (M, K, c);       c is right for the mesh as it is now
  ..
  ..   hm_vof_mark (M)           the cells the interface may cut, with the
  ..                             phase of the centre of each one cut; NULL
  ..                             if m is not D - 1. c is not read
  ..   hm_vof_update (M, K, c)   c as in the list above, K freed. Returns 0,
  ..                             or -1 with c not touched: the tree changed
  ..                             since the mark (then hm_vof ()), K is NULL
  ..                             or another mesh's, c is HM_NO_VOF
  ..   hm_vof_mark_free (K)      a mark not used
  ..
  .. What the two ask: the interface, at the update, nearer than half a cell
  .. to every place it passed since the mark (doc/hmesh.tex, "One update a
  .. step"). HM_ADVECT_CFL keeps the move alone below it; nothing checks the
  .. remeshing: a time step of 0.4 of a cell leaves it 0.1. A move refused
  .. leaves the mark good. Both are local on a partitioned mesh, in the
  .. cells of the process's own leaves, the mesh refreshed (as
  .. hm_part_advect () and hm_remesh () leave it).
  */

  #include "hmesh.h"
  #include "hmesh-implicit.h"

  #define HM_VOF_EPS 1e-12
  #define HM_NO_VOF  (-1)              /* in the place of c: no scalar's id */
  #ifndef HM_ADVECT_CFL
    #define HM_ADVECT_CFL 0.5
  #endif

  double hm_vof_box (const Hmesh * M, const double * lo, double h,
                     const uint32_t * elem, uint32_t n, int * known);
  double hm_vof_face (const Hmesh * M, const double * lo, double h,
                      const uint32_t * elem, uint32_t n, int a, int s,
                      int * known);
  int    hm_vof_inside (const Hmesh * M, const double * x,
                        const uint32_t * elem, uint32_t n);
  long   hm_vof (Hmesh * M, scalar c);
  long   hm_vof_function (Hmesh * M, HmFunction f, scalar c);
  typedef struct HmVofMark HmVofMark;
  HmVofMark * hm_vof_mark (Hmesh * M);
  int    hm_vof_update (Hmesh * M, HmVofMark * K, scalar c);
  void   hm_vof_mark_free (HmVofMark * K);
  int    manifold_advect (Hmesh * M, face_vector uf, scalar c, double dt,
                          face_vector uf_prev, double dt_prev);

  /*
  .. manifold_advect () in three steps, for a partitioned mesh
  .. (hmesh-mpi.h), which moves its own points only and exchanges the
  .. others' before c is brought up to date (hm_vof_mark () before the move,
  .. hm_vof_update () after the exchange):
  ..
  ..   hm_advect_begin (M, uf, dt, uf_prev, dt_prev, which)
  ..       the displacement of each point v with which[v] (all if which is
  ..       NULL; the others stay) and the CFL check; nothing moved yet
  ..   hm_advect_status (A)   0, or -1 refused, -2 cannot run
  ..   hm_advect_move (A)     the chosen points moved (hm_touch ())
  ..   hm_advect_end (A)      manifold_advect ()'s result; frees A
  ..   hm_advect_free (A)     frees A
  ..
  .. manifold_advect () is the three in a row, the mark and the update about
  .. the move.
  */
  typedef struct HmAdvect HmAdvect;
  HmAdvect * hm_advect_begin (Hmesh * M, face_vector uf, double dt,
                              face_vector uf_prev, double dt_prev,
                              const char * which);
  int        hm_advect_status (const HmAdvect * A);
  void       hm_advect_move (HmAdvect * A);
  int        hm_advect_end (HmAdvect * A);
  void       hm_advect_free (HmAdvect * A);

  /*
  .. The time of each phase of a step, for measurements only: with
  .. -DHM_ADVECT_TIMES (library and program alike) hm_advect_times[p] adds
  .. up the seconds spent in phase p over every step since the program set
  .. it to zero. Without the flag there is no array and no clock read.
  ..
  ..   HM_PHASE_CACHE       the point cache made again (hm_tree_cache ())
  ..   HM_PHASE_GHOSTS      the ghosts of uf and uf_prev
  ..   HM_PHASE_LEAVES      the leaves' corners and sizes (the grid)
  ..   HM_PHASE_DISPLACE    each point's displacement and CFL check
  ..   HM_PHASE_CANDIDATES  the mark: the cells the interface may cut before
  ..                        the move, the cut ones' centres
  ..   HM_PHASE_MOVE        the points moved
  ..   HM_PHASE_CUT         the elements binned again, the cut cells' exact
  ..                        fractions
  ..   HM_PHASE_WRITE       the cut cells written, the vacated ones decided
  ..   HM_PHASE_EDGES       the long edges counted, the step's memory freed
  */
  #ifdef HM_ADVECT_TIMES
    enum { HM_PHASE_CACHE, HM_PHASE_GHOSTS, HM_PHASE_LEAVES,
           HM_PHASE_DISPLACE, HM_PHASE_CANDIDATES, HM_PHASE_MOVE,
           HM_PHASE_CUT, HM_PHASE_WRITE, HM_PHASE_EDGES, HM_PHASES };
    extern double hm_advect_times[HM_PHASES];
  #endif

#endif

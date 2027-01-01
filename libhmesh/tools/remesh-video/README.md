# The remeshing video

A sphere in LeVeque's deformation flow on a partitioned mesh, remeshed by
`hm_remesh ()` every five steps: **every round of every stage is at least
one frame**, the points in their owner's colour, the triangles in a paler
one.

```sh
CHECK=1 sh tools/remesh-video/run.sh DIR      # DIR/remesh.webm
STILLS="105 715" sh tools/remesh-video/run.sh DIR   # frames as .png
```

The traces take about 2 GB in DIR with `CHECK=1`, 1 GB without. Needs
numpy, PIL and GStreamer's `vp9enc` and `webmmux`.

| file | what |
|---|---|
| `trace.c` | the case; `hm_remesh_trace ()` writes what each process owns, its candidates and winners, a file a process, no MPI call |
| `trace.py` | the files put together and checked |
| `raster.c` | triangles, their edges and points into an image |
| `remesh_video.py` | the frames, the panel, the encoding |

The library calls `hm_remesh_trace ()` only when built with
`-DHM_REMESH_TRACE` (`hmesh-remesh-impl.h`); otherwise the calls are
nothing.

## What is drawn

| | |
|---|---|
| yellow edges | the round's candidates (and winners refused by the operation's last test) |
| black, red edges | winners made: their triangles' points of one owner, of several |
| white triangles | made by the round, fading in |
| hollow points | without a colour yet (the colouring stage) |
| black, red rings | the points a round colours or moves: away from the cut, at it |

A split, collapse or flip round is two pictures (the choice, the change); a
smoothing or projection round is its points gliding. The last round of a
stage finds no candidate and is shown too. Rounds of the first remeshing
are slow, later ones 1 or 2 frames a picture.

## What is checked

| check | how |
|---|---|
| tracing changes nothing | the counts and a hash of the final mesh, traced and not |
| any number of processes | the same on 1 and NP; every round's candidates, winners and points by position (`CHECK=1`) |
| every record is the whole mesh | each point and triangle owned once, closed, oriented, Euler characteristic 2, owners by the min rule |
| the rounds shown are all of them | the winners whose edge went add up to `HmRemeshCounts` |

**Steps between remeshings:** with `STEPS=10` (L 0.66 or 0.72 cells, a
sphere of radius 0.3) `hm_remesh ()` aborts ("a simplex the tests allowed
was refused"), traced or not; not looked into. With 5 no edge outgrows its
cell.

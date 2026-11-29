# Appendix A: Smith action and binary scalar observable

These files reproduce the scalar figure for cumulative orders `4 <= |G| <= n`,
with beta = 0, 1/2, 1, 2. The scope is connected Eulerian graph isomorphism
classes, their star-preserving sigma_0 connections, and S_G(alpha)=0.
Each connection has weight exp(-beta S(G)). The lift average is part of the
binary observable, before taking powers. The graph weight is therefore
2^dstar exp(-beta S(G)), without an extra number-of-lifts factor.

Run from the main package folder, with Python 3.12 or later:

```
python3 tools/physics/binary_scalar.py
python3 tools/physics/lift-averaged-observable.py
python3 tools/physics/cumulative_moments.py
python3 tools/physics/figure-data.py
```

The supplied exact Smith catalogues make these commands short calculations.
They do not need the large nine-vertex solution archive. The first command
also checks the binary scalar formula against direct curvature contractions
on all small Eulerian graphs through six vertices and exhaustively averages
return-block lifts in the smallest cases. The second command checks each
connection's lift-averaged scalar independently by its active triangle vertices.

`paper-scalar-figure.json` gives the four plotted columns. Its `n` is the
cumulative cutoff. `mean_S_per_vertex` and `sd_S_per_vertex` concern S(G)/|G|,
not S(G)/n. `mean_Scal` and `sd_Scal` concern the lift-averaged binary scalar.
Graph records retain exact rational values as strings. Finite-beta weights
are evaluated in floating point, with logarithmic rescaling before summation.

`binary-scalar-moments-through9.json` retains the alternative moments where
lifts remain in the ensemble. `lift-averaged-observable-through9.json` stores
both conventions and their variance difference. `cumulative-moments-through9.json`
also retains the old convention, so use `paper-scalar-figure.json` for the paper.

To recompute a Smith catalogue from graphs rather than use the supplied data:

```
python3 tools/physics/catalogue.py --n 6
```

Repeat for each desired order 3 through 9. This requires nauty/geng. Order 9
is much slower than the moment calculations. `compute.py` evaluates the exact
integer 1-Lipschitz dual and independently checks every edge by integer
minimum-cost transport and edge reversal. `eulerianN-exact.json` records the
resulting per-edge curvatures and action. The separate 26-vertex example
records the negative action of the projective-plane incidence graph.

No Lorentzian plots or regulator-removal results are claimed by these files.

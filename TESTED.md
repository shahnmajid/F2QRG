# Finite-field checks — 19 December 2026

Run from finite-fields with Python 3.14 and z3-solver 5.1.0.

- All 33 tests in python -m unittest discover -v passed. The additional
  test_unit8_reductions.py checked K(4,4) and K(2,2,2,2) against the
  catalogue over all eight field orders from 3 through 25 in Table 3.
- The catalogue reader recomputed the totals from 620 unit, 29,221
  symmetric and 32,375 directed records. These are separate collections
  with overlapping cases. Counts restore the common real scalings.
- The 36 unit rows, 12 edge-symmetric rows and 8 directed rows agree with
  Tables 3, 4 and 6. Graph isomorphism matching of the 46 drawings in
  Table 5 checked the supporting graphs, metric counts and four averages
  for each field. See finite-fields/data/graph-key.csv.
- The six-vertex directed scan over the field of order five includes
  26,533 supporting metrics before the four common scales. G and G_star
  are both 28. Totals are M = 106132, M_star = 93844, B = 159604,
  B_star = 94044, Q = 11869412 and Q_star = 637596.
- The guide's serial C6 example, three-field unit scan at order five and
  symmetric scan at order four completed. The six-cycle catalogue example
  reconstructs an inner connection and verifies its tensor equations.

The large scans are represented by their completed results. The checks
above use the recorded families and smaller independent runs.

# Release checks — 25 November 2026

Tested on Apple Silicon macOS with Python 3.14 and the supplied nauty 2.8.9
binaries. Python sources also parse with the Python 3.12 grammar.

- All three Eulerian counting modes agree with the retained results through
  order 9. Combined mode agrees with the separate d and d* results through
  order 11, including the histograms.
- Completed restart is idempotent. A time-limited order-10 run resumes to the
  known totals. Switching modes rejects an incompatible checkpoint without
  changing its output.
- The linear and independent SAT solvers agree on all 30 connected graphs
  through order 5, including all 32 solution assignments, curvature and star
  flags.
- JSONL restart tests pass through order 6: 142 graphs and 63 QLCs. They cover
  unfinished-tail preservation, exact assignment/curvature recovery, index
  rebuilding, writer locking, interior-corruption rejection and uncommitted
  crash recovery.
- Recomputed six-vertex subquivers match the retained maps exactly: Eulerian,
  26 nodes and 556 maps; co-Eulerian, 11 nodes and 1,978 maps. Both HTML/SVG
  views and the paper figures were generated successfully.
- Sample reports and the order-6 cyclic catalogue reproduce successfully.
  Cayley graph counts through order 13 match the retained JSON exactly.
- Combining the original order-11 full and star runs gives 5,283,235 QLCs
  and 2,703,573 star-preserving QLCs.
- The complete order-9 solution archive passes streaming structural checks:
  273,192 graph blocks, 19,323 QLCs and 5,341 star-preserving QLCs. These
  checks do not re-solve the tensor equations for the whole archive. Details
  and hashes are in data/archive9-manifest.json.
- The revised manuscript and Python_doc.tex compile. The exported guide includes the final order-13 results and Appendix A reproduction commands.

Run `python3 tests/verify.py` to repeat the packaged integration checks.
Use `--extended` for all three modes through order 11. The extended command
itself was not run for this release; combined mode through 11 was checked
separately. Restart checks are in `qlc-test-jsonl-store.py`.

The source-build helper for other platforms has not been tested here.
The completed order-13 full/flat and star results supplied by the author are
included. Their histogram sums, weighted counts, intersection counts and
triangle-free counts agree. All 18 full-run graph6 examples were checked for
order, connectedness, even degrees and d(G), including a separate explicit
directed-triangle component computation. The billion-graph run was not
repeated locally. The discarded partial order-10 solution archive is absent.

- Exact joint d,d*,s enumeration at n=12 completed locally on 29 November.
  All 86,539,128 Eulerian graphs were counted. Every d* frequency, the parent
  and intersection counts, and both star totals match the earlier run. Joint
  marginals and dimension bounds were checked, as were weighted histogram sums.

- Appendix A scripts tested from the upload folder on 29 November. Exact
  graph-level moments and cumulative results reproduce the research outputs.
  All 96 scalar-figure coordinates match the packaged export. The eight
  order-six Smith graphs were recomputed with primal/dual agreement. Both
  copies of the compressed order-nine archive match the published checksum.

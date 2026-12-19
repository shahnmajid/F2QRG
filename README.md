# Quantum Riemannian geometries on graphs in characteristic $p$

Python programs and data accompanying Shahn Majid's paper. They enumerate
QLCs, count their moduli and flatness, produce readable catalogues, and
construct maps between star-preserving QRGs. Graph counts are up to graph
isomorphism. Connection counts are assignments on one graph representative,
**before quotienting by graph automorphisms**.

## Section 8 and Tables 3–6

[Finite-field programs and catalogues](finite-fields/README.md) cover unit,
edge-symmetric and directed metrics. [Summary counts](finite-fields/data/counts.csv)
and [counts by graph](finite-fields/data/by-graph.csv) can be read directly.
To recompute them from the metric, braiding and alpha data, run

```sh
python3 finite-fields/read_catalogue.py
python3 finite-fields/read_catalogue.py --metrics symmetric --by-graph
```

The reader uses only the standard library. The finite-field solvers require
z3-solver. The [guide](Python_doc.pdf) covers the binary programs on pages
1–13 and the finite-field extension on pages 14–15.

## Binary programs and data

- `qlc-enumerator.py`: complete solution JSONL, including curvature. The default
  linear method uses the classification; `--method sat` is an independent solver.
- `qlc-report.py`: CSV statistics and LaTeX catalogues, selected by order or degree
  sequence, with alpha parameters and cyclic Cayley formulas.
- `qlc-graph-counts.py`: all connected graph counts without individual solutions.
- `eulerian-counts.py --mode star|full|all`: connected Eulerian counts. `star`
  computes d*, `full` computes d and flatness, and `all` shares one graph pass.
- `combine-eulerian-counts.py`: combine a completed full-mode (or old follow-up)
  run with the already completed star counts at odd order.
- `qlc-qrg-quiver.py` and `qlc-present-quiver.py`: exact maps and interactive
  HTML/SVG, with `--type both|eulerian|co-eulerian`.
- `qlc-cayley-counts.py`: graph-isomorphism counts across all groups through 13.
- `qlc-cyclic-catalogue.py`: compact alpha kernels in cyclic coordinates.
- `Python_doc.tex` and `Python_doc.pdf`: command lines, formats, crash recovery,
  parameter bases, quiver identifiers and examples.
- `data/`: completed statistical results and archive validation/checksums.
- `tools/physics/`: exact Smith catalogues, binary scalar averages, and the
  cumulative scalar-figure data for Appendix A. See its README for reproduction.
- `examples/`: the complete six-vertex solution archive, CSV/LaTeX/PDF reports,
  and separate Eulerian and co-Eulerian interactive quivers.

## Requirements

Use **Python 3.12 or later** on 64-bit macOS or Linux. The default binary algorithms
use only its standard library. The supplied `geng`, `labelg` and nauty library
are for Apple Silicon Macs. Other platforms can build the supplied nauty 2.8.9
source with a C compiler and make:

```sh
python3 tools/build-nauty.py
```

The build helper is supplied for other platforms; the release tests were run
on Apple Silicon. For the optional SAT checks only:

```sh
python3 -m pip install -r requirements-sat.txt
```

Run the following commands from this folder. Output paths are relative to the
current directory. Do not change code or nauty builds during an active run.

## Quick start

The small archive is already supplied, so reporting and quiver browsing do
not require a new enumeration:

```sh
python3 qlc-report.py --raw examples/qlc_raw6.jsonl     --csv counts6.csv --tex solutions6.tex --max-n 6     --qlc-only --parametrize-alpha --cyclic-cayley
python3 qlc-present-quiver.py --type eulerian --output eulerian.html
python3 qlc-present-quiver.py --type co-eulerian --output co-eulerian.html
```

Open either HTML file in a browser. It is self-contained, with no web services.
To recompute the maps from the solution archive:

```sh
python3 qlc-qrg-quiver.py --type eulerian --out eulerian.json
python3 qlc-qrg-quiver.py --type co-eulerian --out co-eulerian.json
```

The type selects the **braiding**: sigma_0 or sigma_1. Graphs supporting both
appear in both views with their respective QRGs. Stable node identifiers match
the supplementary documentation. The six-vertex atlas has 37 nodes and 2,534
vertex maps, including identities. The separate parts have 26/11 nodes and
556/1,978 maps respectively.

## Reproduce counts

```sh
python3 qlc-graph-counts.py --min-n 2 --max-n 9     --workers 4 --output graph-counts9.json
python3 eulerian-counts.py --mode all --min-n 3 --max-n 11     --workers 8 --parts 128 --output eulerian-check11.json
```

The second command is a useful validation run. A new n=13 calculation is much
longer (several days on the author's laptop):

```sh
python3 eulerian-counts.py --mode all --min-n 13 --max-n 13     --workers 8 --parts 4096 --output eulerian13.json
```

To count only d and flatness after a star run, select `--mode full`. It does not
recompute d*. To combine completed results:

```sh
python3 combine-eulerian-counts.py data/qlc-eulerian-full13-user-result.json     --star-result data/qlc-eulerian-counts13-user-result.json     --output paper-counts13.json
```

At **odd** order, the Eulerian search includes every graph admitting QLCs.
At **even** order it omits odd-degree co-Eulerian graphs. Accordingly its
`all_graphs_totals` is null at even orders. Use the full graph counter there.

Repeat the same command to resume. Retain the `.checkpoint.sqlite` file and
keep `--mode`, `--parts`, code and nauty versions unchanged. Workers and time
limits may change. Only `complete: true` rows are exhaustive. The new combined
program deliberately does not open the older laptop-run checkpoints; finish
those runs with their original files.

## Solution archive and catalogues

The nine-vertex raw archive contains 273,192 completed graph blocks and
19,323 QLCs, of which 5,341 are star-preserving. It is distributed separately
as [qlc_raw9.jsonl.gz](https://github.com/shahnmajid/F2QRG/releases/tag/v1.0) under release assets, with exact sizes and SHA-256 hashes
in `data/archive9-manifest.json`. After downloading it into this folder:

```sh
python3 -m gzip -d qlc_raw9.jsonl.gz
python3 qlc-report.py --raw qlc_raw9.jsonl --no-tex     --csv counts9.csv --qlc-only
python3 qlc-report.py --raw qlc_raw9.jsonl --no-csv     --tex octahedron.tex --restrict '(4,4,4,4,4,4)'     --parametrize-alpha --cyclic-cayley
```

To regenerate rather than download:

```sh
python3 qlc-enumerator.py --min-n 2 --max-n 9 --method linear     --graph-source geng --geng nauty/geng --raw qlc_raw9.jsonl --quiet-graphs
```

Omit `--fresh` when resuming. Normal restart repairs an interrupted final graph,
saving its old tail, and resumes at that graph. `qlc-clean-jsonl.py --raw FILE`
performs that cleanup without restarting enumeration. Interior corruption is
reported instead of silently discarding completed results. Details and all
record fields are in `Python_doc.pdf`.

The full eight-vertex example catalogue has 3,833 pages. Smaller restricted
reports are normally easier to use. The incomplete n=10 solution run is not
included and is not used for any published count.

## Cayley catalogues

```sh
python3 qlc-cayley-counts.py --max-n 13 --output cayley13.json
python3 qlc-cyclic-catalogue.py --max-n 6 --output cyclic6.json
```

## Checks

```sh
python3 tests/verify.py
python3 tests/verify.py --extended
python3 qlc-test-jsonl-store.py
```

See `TESTED.md` for the checks performed on this release. The completed n=13 full/flat and star runs are retained in `data/`.
Their combined summary, `data/paper-counts13.json`, records 34,870,883,156
QLCs, 27,274,476,608 star-preserving QLCs and one flat QLC. The results
were supplied by the author from the other laptop and checked locally
against their histograms and each other.

## Licence and citation

Project code is MIT licensed. See `LICENSE` and `THIRD_PARTY_NOTICES.txt`.
Nauty retains its Apache 2.0 licence and copyright notices. Please cite the
accompanying paper when using the code or data. `CITATION.cff` provides the
software citation. See [PUBLISHING.md](PUBLISHING.md) for the packaging instructions.

### Joint moduli counts

`data/eulerian-joint12.json` records the exact joint distribution of d, d*
and s=d-d* on all 86,539,128 connected Eulerian graphs at order 12. Its
star histogram agrees with the earlier independent run. The mean of s is
0.13585485862533767. To reproduce it (about 40 minutes on the tested laptop):

```sh
python3 tools/count-eulerian-joint.py --n 12 --parts 4096 --workers 8
```

This specialised counter omits curvature calculations. It writes resumable
partition files and its summary beside the script. It covers Eulerian graphs
only, not odd-degree co-Eulerian graphs at even order.

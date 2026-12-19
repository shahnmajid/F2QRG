# Finite-field QLCs — Section 8

The [summary](data/counts.csv) gives the counts for each order, field and metric
class. The [graph counts](data/by-graph.csv) give the same information on
individual supporting graphs. Use the [graph key](data/graph-key.csv) to look
up a drawing in Table 5 by its order and graph index. The names use LaTeX.

## Read the published data

Use Python 3.12 or later. Run these commands from the finite-fields directory.
Reading the data needs only the standard library.

```sh
python3 read_catalogue.py
python3 read_catalogue.py --metrics symmetric --by-graph
python3 read_catalogue.py --metrics directed --field 5 --n 6
python3 read_catalogue.py --metrics directed --field 5 --n 6 --graph-id 18 --records > cycle.jsonl
```

The last command extracts the 7,168 normalised supporting metrics on the
six-cycle over the field of order five. Each represents four common scales.

| Table | Catalogue in data/ | Orders | Field orders |
|---|---|---|---|
| 3 | unit.jsonl.gz | 5–8 | 2, 3, 4, 5, 7, 9, 11, 13, 25 |
| 4, 5 | symmetric.jsonl.gz | 2–8 | 3, 5, 9 |
| 6 | directed.jsonl.gz | 5–6 | 3, 5, 9 |
| 6 | directed.jsonl.gz | 7 | 3, 9 |

Each compressed file gives the complete **positive cases** in its stated
range. An omitted graph or metric within that range has no QLC. The directed
class includes symmetric metrics. The three catalogues overlap. The unit
metric has scale one. For variable metrics the first arrow has weight one,
and every nonzero element of the prime field gives a common scaling.
The counts in both CSV files already include those scales.

G counts supporting graphs, M supporting metrics, B metric–braiding pairs
and Q connections. The suffix _star restricts each count to objects
supporting or defining a star-preserving connection. All metrics in the
catalogue are real. Graphs are counted up to isomorphism. On each
representative the metric and connection assignments retain their labels.
For Table 5 divide B, B_star, Q and Q_star by M separately for each graph.
An absent field entry gives M = 0 and undefined averages.

## Decode a record

Each line is one JSON object. The pair (n, graph_id) identifies the graph
in the zero-based order of graphs(n). The edge list is included. The graph
lists for orders 6–8 are bundled, and smaller orders are generated directly.
Vertices are numbered from zero. Sort the directed edges and composable
two-paths lexicographically. The metric array uses the directed edges.
Each entry in families defines a braiding and two spaces of coefficients.

- lambda gives one scalar L for each two-path xyz. Its image under the
  braiding is the negative of xyz plus L times the sum of paths xuz.
- alpha_basis spans all compatible alpha over the field of order q. Use the
  subsequence of directed edges belonging to triangles. The coordinate on
  xy multiplies the sum of paths xuy. All other edges map to zero.
- star_alpha_basis uses the same coordinates with linear combinations over
  the prime field. An empty basis gives just zero. A null value means the
  braiding fails the star condition and contributes no star-preserving QLC.
- QLCs and star_QLCs count one metric per family, before restoring scales.
  invertible_sigma and sigma_star_preserving give the separate braiding tests.

For q = p² the integer a + pb means a + bw, with 0 ≤ a,b < p.
Use w² = w + 1 for q = 4 and w² = 2 for q = 9 or 25.
Conjugation is Frobenius over extensions and the identity over prime fields.

## Run the solvers

On macOS or Linux, install Z3 in an isolated Python environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python qlc_finite_fields.py --field 5 --graph C6 --metrics unit --curvature --output results/cycle.jsonl
python qlc_unit_scan.py --n 5 --fields 3 5 9 --workers 2 --output results/unit5.sqlite
python qlc_ff_scan.py --n 4 --field 3 --metrics symmetric --square-reduction --workers 2 --output results/sym4.sqlite
```

For example, reconstruct the inner connection for the first extracted
metric in the six-cycle example. Run this after creating cycle.jsonl above.

```python
import json
from qlc_finite_fields import Calculus, Field
with open("cycle.jsonl") as fp:
    r = json.loads(next(fp))
c = Calculus(r["n"], r["edges"], Field(r["field"]))
f = r["families"][0]
a = [0] * len(c.alpha_edges)
c.validate(dict(zip(c.arrows, r["metric"])), f["lambda"], a)
nabla = c.connection(f["lambda"], a)
print(nabla[c.arrows[0]])
```

Use a basis vector or a linear combination in place of a for a non-inner
choice when available. The catalogue retains the parameters needed to
compute curvature via c.curvature(nabla). It omits per-connection curvature
lists and the work logs for rejected candidates.

### Commands and recovery

Use --help for the full options of each script. The serial solver accepts
--graph C6, K6 or P6, for example, or --min-n and --max-n for all graphs.
Use --metrics unit, symmetric or directed. Keep --metric-reality real and
the default involution to reproduce the paper. With --star-only just the
star-compatible braidings are enumerated. Use --curvature with --max-alpha
to bound explicit enumeration. A null flat count is uncomputed.

The unit scanner accepts several fields at once. The variable-metric scanner
accepts one field and order. Use --square-reduction for orders above six. In
the symmetric case it equates opposite weights on every four-cycle. In the
directed case it solves the linear four-cycle equations and discards candidates
with a zero weight. For example, the large directed run used

```sh
python qlc_ff_scan.py --field 5 --n 6 --metrics directed --square-reduction --batch-size 64 --workers 8 --timeout 0 --output results/f5-n6-directed.sqlite
```

This run takes several days and gigabytes of working space. It tested
413,436,928 normalised candidates, of which 366,799,570 had nonzero weights.
The compressed catalogue already contains the 26,533 supporting cases.

Repeat the original command to resume. Keep the field, graph order,
metric class, reductions, batch size and output path fixed. Use a fresh
path for a different study. A positive timeout is in seconds per metric,
and --timeout 0 is unlimited. The comparison driver defaults to 300 seconds.
Check complete in the summary even after a normal exit. Each database has
one writer. An inactive lock file may remain on disk.

The serial solver writes JSON Lines, CSV and a run summary. The unit scanner
stores one row per field and graph in results and exports completed fields.
The variable-metric SQLite database stores the setup in metadata, the coordinate
orders in graphs, and coverage in chunks. The cases table retains supporting
and unfinished metrics. Check complete before using families. An example query is

```sql
SELECT graph_id, metric_id, description FROM cases
WHERE json_extract(description, '$.complete') = 1
  AND json_extract(description, '$.counts.QLCs') > 0;
```

run_comparisons.py groups unit6, unit7, unit8, symmetric6 and the
f25-unit5, f25-unit6 and f25-unit7 comparisons. Use compare_unit_fields.py
on two complete unit JSONL exports and qlc_ff_summary.py on serial outputs.

### Sources and independent checks

For the binary unit case the catalogue uses the two graph criteria in
Section 3 and solves the alpha equations. For other fields it uses the
completed scans, with unit cases also recoverable from the symmetric data.
The small symmetric cases over the fields of orders 3 and 9 are drawn from
the real directed scans through order five. The variable scans retain
positive cases after the square reductions described above.

complete_unit_classification.py implements the complete-graph classification.
complete_unit8_cases.py solves the two multipartite cases K(4,4) and
K(2,2,2,2) directly. classify_directed_complete.py treats nonconstant source
metrics on complete graphs in odd characteristic. sigma_prime_coordinates.py
provides a second solver over prime coordinates. For example,

```sh
python complete_unit8_cases.py --field 25
python classify_directed_complete.py --field 9 --weights 1 1 1 2 2 2 --output mixed.json
python -m unittest discover -v
python test_unit8_reductions.py
```

The tests use data/test-cases.json.gz for small independent enumerations.
The compressed metric catalogues are portable exports. To resume a new
computation retain the SQLite database created by that scan.

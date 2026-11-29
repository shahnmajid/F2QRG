#!/usr/bin/env python3
"""
Generate CSV and LaTeX reports from qlc_raw.jsonl.

This is a standalone reporting program. It does not import Z3, invoke
nauty/geng, or enumerate QLCs.

Expected JSONL format
---------------------

The file begins with one meta record and then contains graph records:

    {"type": "graph_start", ...}
    {"type": "solution", ...}       # zero or more
    {"type": "graph_complete", ...}

For every graph_start record:

* variable_names lists the Boolean variables in the same order as the
  values array in every solution record.
* the first lambda_variables entries are the L_xyz variables defining
  sigma.
* the remaining alpha_variables entries are the A_xy variables defining
  alpha.
* two_paths lists the ordered two-step paths corresponding to the lambda
  variables.
* directed_edges lists all directed edges.

For every solution record:

* values is the complete zero-one variable assignment.
* curvature contains the reduced curvature on every directed edge.
* terms [x,y,z,w] mean

      omega_xy wedge omega_yz tensor_A omega_zw.

The program expects the completed, non-truncated version-3 format shown
in the supplied qlc_raw.jsonl. It deliberately does not contain backward
compatibility code for older formats.

Examples
--------

Generate both reports:

    python3 qlc-report.py --raw qlc_raw.jsonl

Only degree pattern (2,2,2,2):

    python3 qlc-report.py \
        --raw qlc_raw.jsonl \
        --restrict "(2,2,2,2)"

Include only graphs admitting at least one QLC in the CSV:

    python3 qlc-report.py \
        --raw qlc_raw.jsonl \
        --qlc-only

Generate only CSV:

    python3 qlc-report.py \
        --raw qlc_raw.jsonl \
        --no-tex

Generate only LaTeX:

    python3 qlc-report.py \
        --raw qlc_raw.jsonl \
        --no-csv

Use parameterized alpha families when possible:

    python3 qlc-report.py \
        --raw qlc_raw.jsonl \
        --parametrize-alpha

Add cyclic-Cayley formulas:

    python3 qlc-report.py \
        --raw qlc_raw.jsonl \
        --cyclic-cayley
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import re
import sys

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import (
    Dict,
    Iterable,
    Iterator,
    List,
    Optional,
    Sequence,
    Set,
    TextIO,
    Tuple,
)


Vertex = int
Edge = Tuple[Vertex, Vertex]
Path2 = Tuple[Vertex, Vertex, Vertex]
Path3 = Tuple[Vertex, Vertex, Vertex, Vertex]


# ======================================================================
# Basic graph and JSONL structures
# ======================================================================

@dataclass(frozen=True)
class Graph:
    n: int
    edges: Tuple[Edge, ...]

    def __post_init__(self) -> None:
        normalized = tuple(
            sorted(
                (min(x, y), max(x, y))
                for x, y in self.edges
            )
        )
        object.__setattr__(self, "edges", normalized)

    @property
    def edge_set(self) -> Set[Edge]:
        return set(self.edges)

    def adjacent(self, x: int, y: int) -> bool:
        if x == y:
            return False
        return (min(x, y), max(x, y)) in self.edge_set

    def neighbors(self, x: int) -> Tuple[int, ...]:
        return tuple(
            y
            for y in range(self.n)
            if self.adjacent(x, y)
        )

    def directed_edges(self) -> Tuple[Edge, ...]:
        return tuple(
            (x, y)
            for x in range(self.n)
            for y in range(self.n)
            if self.adjacent(x, y)
        )

    def common_neighbors(
        self,
        x: int,
        z: int,
    ) -> Tuple[int, ...]:
        return tuple(
            y
            for y in range(self.n)
            if self.adjacent(x, y)
            and self.adjacent(y, z)
        )


@dataclass
class GraphBundle:
    start: Dict
    solutions: List[Dict]
    complete: Dict


def iter_graph_bundles(filename: str) -> Iterator[GraphBundle]:
    """
    Read the JSONL sequentially.

    The current enumerator writes each completed graph as a contiguous
    graph_start / solutions / graph_complete block. Reading sequentially
    avoids loading a potentially 1 GB JSONL file into memory.
    """
    current_start: Optional[Dict] = None
    current_solutions: List[Dict] = []

    with open(filename, "r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue

            try:
                record = json.loads(line)
            except json.JSONDecodeError as error:
                raise RuntimeError(
                    f"Malformed JSON on line {line_number} "
                    f"of {filename!r}."
                ) from error

            record_type = record.get("type")

            if record_type == "meta":
                continue

            if record_type == "graph_start":
                if current_start is not None:
                    raise RuntimeError(
                        "A new graph_start record was encountered "
                        "before graph_complete for graph6 "
                        f"{current_start.get('graph6')!r}. "
                        "The standalone streaming reporter requires "
                        "completed graph blocks."
                    )

                current_start = record
                current_solutions = []
                continue

            if record_type == "solution":
                if current_start is None:
                    raise RuntimeError(
                        f"Solution on line {line_number} has no "
                        "preceding graph_start record."
                    )

                if record.get("graph6") != current_start.get("graph6"):
                    raise RuntimeError(
                        f"Solution graph6 mismatch on line "
                        f"{line_number}."
                    )

                current_solutions.append(record)
                continue

            if record_type == "graph_complete":
                if current_start is None:
                    raise RuntimeError(
                        f"graph_complete on line {line_number} has "
                        "no preceding graph_start record."
                    )

                if record.get("graph6") != current_start.get("graph6"):
                    raise RuntimeError(
                        f"graph_complete graph6 mismatch on line "
                        f"{line_number}."
                    )

                if bool(record.get("truncated", False)):
                    raise RuntimeError(
                        "The raw file contains a truncated completed "
                        f"record for graph6 {record['graph6']!r}."
                    )

                expected = int(record["N_total"])
                observed = len(current_solutions)

                if expected != observed:
                    raise RuntimeError(
                        "Solution-count mismatch for graph6 "
                        f"{record['graph6']!r}: graph_complete says "
                        f"{expected}, but the block contains "
                        f"{observed} solution records."
                    )

                yield GraphBundle(
                    start=current_start,
                    solutions=current_solutions,
                    complete=record,
                )

                current_start = None
                current_solutions = []
                continue

            raise RuntimeError(
                f"Unsupported record type {record_type!r} on "
                f"line {line_number}."
            )

    if current_start is not None:
        raise RuntimeError(
            "The JSONL file ends before graph_complete for graph6 "
            f"{current_start.get('graph6')!r}."
        )


# ======================================================================
# Filters and command-line degree patterns
# ======================================================================

def parse_degree_pattern(text: str) -> Tuple[int, ...]:
    numbers = re.findall(r"\d+", text)

    if not numbers:
        raise argparse.ArgumentTypeError(
            "A degree pattern must contain at least one integer."
        )

    result = tuple(int(number) for number in numbers)

    if any(number < 0 for number in result):
        raise argparse.ArgumentTypeError(
            "Degrees must be nonnegative."
        )

    return tuple(sorted(result))


def bundle_selected(
    bundle: GraphBundle,
    min_n: int,
    max_n: int,
    restriction: Optional[Tuple[int, ...]],
) -> bool:
    n = int(bundle.complete["n"])

    if not (min_n <= n <= max_n):
        return False

    degree_sequence = tuple(
        sorted(int(x) for x in bundle.complete["degree_sequence"])
    )

    if restriction is not None and degree_sequence != restriction:
        return False

    return True


# ======================================================================
# Reconstruction of sigma, alpha, connection and curvature
# ======================================================================

class ReportSystem:
    """
    Reconstruct the maps directly from graph_start and solution records.

    This reproduces the numerical definitions used by qlc-enumerator.py
    without constructing metric equations or importing Z3.
    """

    def __init__(self, start: Dict):
        self.start = start
        self.graph = Graph(
            int(start["n"]),
            tuple(
                tuple(int(v) for v in edge)
                for edge in start["edges"]
            ),
        )

        self.directed_edges: Tuple[Edge, ...] = tuple(
            tuple(int(v) for v in edge)
            for edge in start["directed_edges"]
        )

        self.two_paths: Tuple[Path2, ...] = tuple(
            tuple(int(v) for v in path)
            for path in start["two_paths"]
        )

        self.variable_names: Tuple[str, ...] = tuple(
            start["variable_names"]
        )

        self.lambda_count = int(start["lambda_variables"])
        self.alpha_count = int(start["alpha_variables"])
        self.total_count = int(start["total_variables"])

        if len(self.variable_names) != self.total_count:
            raise RuntimeError(
                "variable_names length differs from total_variables "
                f"for graph6 {start['graph6']!r}."
            )

        if len(self.two_paths) != self.lambda_count:
            raise RuntimeError(
                "two_paths length differs from lambda_variables "
                f"for graph6 {start['graph6']!r}."
            )

        self.path_blocks: Dict[
            Tuple[int, int],
            Tuple[Path2, ...],
        ] = {}

        temporary: Dict[
            Tuple[int, int],
            List[Path2],
        ] = defaultdict(list)

        for path in self.two_paths:
            temporary[(path[0], path[2])].append(path)

        self.path_blocks = {
            key: tuple(paths)
            for key, paths in temporary.items()
        }

        self.lambda_index = {
            path: index
            for index, path in enumerate(self.two_paths)
        }

        self.alpha_edges = tuple(
            edge
            for edge in self.directed_edges
            if edge in self.path_blocks
        )

        if len(self.alpha_edges) != self.alpha_count:
            raise RuntimeError(
                "Reconstructed alpha-variable count differs from "
                "alpha_variables for graph6 "
                f"{start['graph6']!r}."
            )

        self.alpha_index = {
            edge: self.lambda_count + index
            for index, edge in enumerate(self.alpha_edges)
        }

    @staticmethod
    def toggle(
        target: Set[Tuple[int, ...]],
        term: Tuple[int, ...],
    ) -> None:
        if term in target:
            target.remove(term)
        else:
            target.add(term)

    def values(self, solution: Dict) -> Tuple[bool, ...]:
        raw = solution["values"]

        if len(raw) != self.total_count:
            raise RuntimeError(
                "Wrong number of solution values for graph6 "
                f"{self.start['graph6']!r}, solution "
                f"{solution.get('solution_number')}."
            )

        return tuple(bool(value) for value in raw)

    def lambda_key(
        self,
        solution: Dict,
    ) -> Tuple[int, ...]:
        values = solution["values"]
        return tuple(
            int(values[index])
            for index in range(self.lambda_count)
        )

    def alpha_vector(self, solution: Dict) -> int:
        values = solution["values"]
        result = 0

        for index in range(self.alpha_count):
            if values[self.lambda_count + index]:
                result |= 1 << index

        return result

    def sigma_numeric(
        self,
        path: Path2,
        values: Sequence[bool],
    ) -> Set[Path2]:
        result: Set[Path2] = {path}

        if values[self.lambda_index[path]]:
            block = self.path_blocks[(path[0], path[2])]

            for other in block:
                self.toggle(result, other)

        return result

    def alpha_numeric(
        self,
        edge: Edge,
        values: Sequence[bool],
    ) -> Set[Path2]:
        index = self.alpha_index.get(edge)

        if index is None or not values[index]:
            return set()

        return set(self.path_blocks[edge])

    def connection_numeric(
        self,
        edge: Edge,
        values: Sequence[bool],
    ) -> Set[Path2]:
        x, y = edge
        result: Set[Path2] = set()

        for u in self.graph.neighbors(x):
            self.toggle(result, (u, x, y))

        for z in self.graph.neighbors(y):
            for path in self.sigma_numeric(
                (x, y, z),
                values,
            ):
                self.toggle(result, path)

        for path in self.alpha_numeric(edge, values):
            self.toggle(result, path)

        return result

    def curvature_numeric(
        self,
        solution: Dict,
        edge: Edge,
    ) -> Set[Path3]:
        for record in solution["curvature"]:
            stored_edge = tuple(
                int(v) for v in record["edge"]
            )

            if stored_edge == edge:
                return {
                    tuple(int(v) for v in path)
                    for path in record["terms"]
                }

        raise RuntimeError(
            "Missing curvature entry for edge "
            f"{edge}, graph6 {self.start['graph6']!r}."
        )


# ======================================================================
# Graph statistics
# ======================================================================

def graph_solution_statistics(
    system: ReportSystem,
    solutions: Sequence[Dict],
) -> Dict[str, int]:
    sigma_data: Dict[
        Tuple[int, ...],
        Dict[str, bool],
    ] = {}

    star_connections = 0
    flat_connections = 0

    for solution in solutions:
        sigma_key = system.lambda_key(solution)
        invertible = bool(solution["invertible_sigma"])
        sigma_star = bool(solution["sigma_star_preserving"])
        alpha_zero = bool(solution["alpha_zero"])

        if sigma_key not in sigma_data:
            sigma_data[sigma_key] = {
                "invertible": invertible,
                "star": sigma_star,
                "inner": alpha_zero,
            }
        else:
            data = sigma_data[sigma_key]

            if data["invertible"] != invertible:
                raise RuntimeError(
                    "Invertibility differs among solutions having "
                    "the same sigma."
                )

            if data["star"] != sigma_star:
                raise RuntimeError(
                    "Star status differs among solutions having "
                    "the same sigma."
                )

            data["inner"] = data["inner"] or alpha_zero

        star_connections += int(
            bool(solution["connection_star_preserving"])
        )
        flat_connections += int(bool(solution["flat"]))

    return {
        "N_distinct_sigma": len(sigma_data),
        "N_invertible_sigma": sum(
            int(data["invertible"])
            for data in sigma_data.values()
        ),
        "N_star_preserving_sigma": sum(
            int(data["star"])
            for data in sigma_data.values()
        ),
        "N_inner_QLCs": sum(
            int(data["inner"])
            for data in sigma_data.values()
        ),
        "N_connections": len(solutions),
        "N_star_preserving_connections": star_connections,
        "N_flat_connections": flat_connections,
    }


# ======================================================================
# CSV generation
# ======================================================================

CSV_FIELDS = [
    "n",
    "name",
    "graph6",
    "edges",
    "degree_sequence",

    "N_distinct_sigma",
    "N_connections",
    "N_star_preserving_connections",
    "N_flat_connections",

    "N_invertible_sigma",
    "N_star_preserving_sigma",
    "N_inner_QLCs",

    "N_invertible",
    "N_singular",
    "N_sigma_zero",

    "lambda_variables",
    "alpha_variables",
    "total_variables",
    "metric_equations",
    "linear_equations",
    "quadratic_equations",
    "maximum_degree",

    "elapsed_seconds",
    "truncated",
]


CSV_NUMERIC_FIELDS = [
    "N_distinct_sigma",
    "N_connections",
    "N_star_preserving_connections",
    "N_flat_connections",
    "N_invertible_sigma",
    "N_star_preserving_sigma",
    "N_inner_QLCs",
    "N_invertible",
    "N_singular",
    "N_sigma_zero",
    "lambda_variables",
    "alpha_variables",
    "total_variables",
    "metric_equations",
    "linear_equations",
    "quadratic_equations",
    "maximum_degree",
    "elapsed_seconds",
]


def empty_totals() -> Dict[str, float]:
    return {
        field: 0.0
        for field in CSV_NUMERIC_FIELDS
    }


def add_to_totals(
    totals: Dict[str, float],
    row: Dict,
) -> None:
    for field in CSV_NUMERIC_FIELDS:
        totals[field] += float(row[field])


def total_row(
    label: str,
    totals: Dict[str, float],
) -> Dict:
    row = {
        field: ""
        for field in CSV_FIELDS
    }

    row["n"] = label

    for field in CSV_NUMERIC_FIELDS:
        value = totals[field]

        if field == "elapsed_seconds":
            row[field] = f"{value:.6f}"
        else:
            row[field] = int(round(value))

    return row


def csv_row_for_bundle(
    bundle: GraphBundle,
) -> Dict:
    system = ReportSystem(bundle.start)
    stats = graph_solution_statistics(
        system,
        bundle.solutions,
    )
    complete = bundle.complete

    row = {
        "n": int(complete["n"]),
        "name": complete["name"],
        "graph6": complete["graph6"],
        "edges": repr(
            [
                tuple(int(v) for v in edge)
                for edge in complete["edges"]
            ]
        ),
        "degree_sequence": repr(
            tuple(
                int(v)
                for v in complete["degree_sequence"]
            )
        ),

        "N_invertible": int(complete["N_invertible"]),
        "N_singular": int(complete["N_singular"]),
        "N_sigma_zero": int(
            complete.get("N_sigma_zero", 0)
        ),

        "lambda_variables": int(
            complete["lambda_variables"]
        ),
        "alpha_variables": int(
            complete["alpha_variables"]
        ),
        "total_variables": int(
            complete["total_variables"]
        ),
        "metric_equations": int(
            complete["metric_equations"]
        ),
        "linear_equations": int(
            complete["linear_equations"]
        ),
        "quadratic_equations": int(
            complete["quadratic_equations"]
        ),
        "maximum_degree": int(
            complete["maximum_degree"]
        ),

        "elapsed_seconds": float(
            complete["elapsed_seconds"]
        ),
        "truncated": bool(complete["truncated"]),
    }

    row.update(stats)
    return row


def write_csv_report(
    raw_filename: str,
    csv_filename: str,
    min_n: int,
    max_n: int,
    restriction: Optional[Tuple[int, ...]],
    qlc_only: bool,
) -> Tuple[int, int]:
    subtotals: Dict[int, Dict[str, float]] = defaultdict(
        empty_totals
    )
    grand_total = empty_totals()

    graph_rows = 0
    all_selected_graphs = 0

    with open(
        csv_filename,
        "w",
        newline="",
        encoding="utf-8",
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=CSV_FIELDS,
        )
        writer.writeheader()

        for bundle in iter_graph_bundles(raw_filename):
            if not bundle_selected(
                bundle,
                min_n,
                max_n,
                restriction,
            ):
                continue

            all_selected_graphs += 1

            if qlc_only and not bundle.solutions:
                continue

            row = csv_row_for_bundle(bundle)
            output_row = dict(row)
            output_row["elapsed_seconds"] = (
                f"{row['elapsed_seconds']:.6f}"
            )

            writer.writerow(output_row)
            graph_rows += 1

            n = int(row["n"])
            add_to_totals(subtotals[n], row)
            add_to_totals(grand_total, row)

        for n in sorted(subtotals):
            writer.writerow(
                total_row(
                    f"Subtotal n={n}",
                    subtotals[n],
                )
            )

        if subtotals:
            writer.writerow(
                total_row("Grand total", grand_total)
            )

    return graph_rows, all_selected_graphs


# ======================================================================
# LaTeX formatting
# ======================================================================

def latex_escape_text(text: str) -> str:
    replacements = {
        "\\": r"\textbackslash{}",
        "{": r"\{",
        "}": r"\}",
        "$": r"\$",
        "&": r"\&",
        "#": r"\#",
        "%": r"\%",
        "_": r"\_",
        "^": r"\textasciicircum{}",
        "~": r"\textasciitilde{}",
    }

    return "".join(
        replacements.get(character, character)
        for character in text
    )


def latex_edge(edge: Edge) -> str:
    x, y = edge
    return rf"\omega_{{{x},{y}}}"


def latex_tensor_path(path: Path2) -> str:
    x, y, z = path
    return (
        rf"\omega_{{{x},{y}}}"
        rf"\otimes_A\omega_{{{y},{z}}}"
    )


def latex_curvature_path(path: Path3) -> str:
    x, y, z, w = path
    return (
        rf"\omega_{{{x},{y}}}"
        rf"\wedge\omega_{{{y},{z}}}"
        rf"\otimes_A\omega_{{{z},{w}}}"
    )


def approximate_width(text: str) -> int:
    simplified = re.sub(r"\\[A-Za-z]+", "X", text)
    simplified = simplified.replace("{", "")
    simplified = simplified.replace("}", "")
    return len(simplified)


def split_terms(
    terms: Sequence[str],
    max_width: int,
) -> List[str]:
    if not terms:
        return ["0"]

    lines: List[str] = []
    current = ""

    for term in terms:
        candidate = (
            term
            if not current
            else current + r" {}+ " + term
        )

        if (
            current
            and approximate_width(candidate) > max_width
        ):
            lines.append(current)
            current = term
        else:
            current = candidate

    if current:
        lines.append(current)

    return lines


def write_equations(
    handle: TextIO,
    equations: Sequence[Tuple[str, Sequence[str]]],
    max_width: int = 88,
    max_physical_lines: int = 18,
) -> None:
    """
    Write equations using aligned displays and continuation lines.

    Long right-hand sides are split between summands. Displays are also
    periodically closed and reopened so a very large family of equations
    can break across pages.
    """
    physical_lines: List[str] = []

    for lhs, terms in equations:
        rhs_lines = split_terms(list(terms), max_width)

        physical_lines.append(
            lhs + "&=" + rhs_lines[0]
        )

        for continuation in rhs_lines[1:]:
            physical_lines.append(
                r"{}&\quad {}+ " + continuation
            )

    for start in range(
        0,
        len(physical_lines),
        max_physical_lines,
    ):
        chunk = physical_lines[
            start:start + max_physical_lines
        ]

        handle.write("\\begin{align*}\n")

        for index, line in enumerate(chunk):
            if index + 1 < len(chunk):
                handle.write(line + r" \\" + "\n")
            else:
                handle.write(line + "\n")

        handle.write("\\end{align*}\n")


def write_tikz_graph(
    handle: TextIO,
    graph: Graph,
) -> None:
    radius = 2.15

    handle.write(
        "\\begin{center}\n"
        "\\begin{tikzpicture}[\n"
        "  vertex/.style={circle,draw,fill=white,"
        "minimum size=7mm,inner sep=1pt},\n"
        "  edge/.style={line width=0.7pt}\n"
        "]\n"
    )

    for vertex in range(graph.n):
        angle = 90.0 - 360.0 * vertex / graph.n
        x = radius * math.cos(math.radians(angle))
        y = radius * math.sin(math.radians(angle))

        handle.write(
            rf"\node[vertex] (v{vertex}) "
            rf"at ({x:.4f},{y:.4f}) "
            rf"{{$\,{vertex}\,$}};"
            "\n"
        )

    for x, y in graph.edges:
        handle.write(
            rf"\draw[edge] (v{x}) -- (v{y});"
            "\n"
        )

    handle.write(
        "\\end{tikzpicture}\n"
        "\\end{center}\n"
    )


# ======================================================================
# F_2 vector spaces and Boolean parameterization
# ======================================================================

@dataclass
class AlphaParameterization:
    basis: Tuple[int, ...]
    solution_by_coordinate: Dict[int, Dict]


def alpha_parameterization(
    system: ReportSystem,
    solutions: Sequence[Dict],
) -> Optional[AlphaParameterization]:
    vector_to_solution: Dict[int, Dict] = {}

    for solution in solutions:
        vector = system.alpha_vector(solution)

        if vector in vector_to_solution:
            return None

        vector_to_solution[vector] = solution

    if 0 not in vector_to_solution:
        return None

    observed = set(vector_to_solution)
    basis: List[int] = []
    span: Dict[int, int] = {0: 0}

    for vector in sorted(observed):
        if vector in span:
            continue

        bit = 1 << len(basis)
        additions = {
            old_vector ^ vector: coordinate | bit
            for old_vector, coordinate in list(span.items())
        }

        basis.append(vector)
        span.update(additions)

    if set(span) != observed:
        return None

    solution_by_coordinate = {
        coordinate: vector_to_solution[vector]
        for vector, coordinate in span.items()
    }

    return AlphaParameterization(
        basis=tuple(basis),
        solution_by_coordinate=solution_by_coordinate,
    )


def boolean_anf(
    truth_values: Sequence[int],
    dimension: int,
) -> Tuple[int, ...]:
    coefficients = [
        int(value) & 1
        for value in truth_values
    ]

    expected = 1 << dimension

    if len(coefficients) != expected:
        raise ValueError(
            "Boolean truth table has the wrong length."
        )

    for bit in range(dimension):
        for mask in range(expected):
            if mask & (1 << bit):
                coefficients[mask] ^= coefficients[
                    mask ^ (1 << bit)
                ]

    return tuple(
        mask
        for mask, coefficient in enumerate(coefficients)
        if coefficient
    )



def latex_boolean_polynomial(
    monomials: Sequence[int],
    dimension: int,
) -> str:
    if not monomials:
        return "0"

    terms: List[str] = []

    for mask in monomials:
        if mask == 0:
            terms.append("1")
            continue

        factors = []

        for index in range(dimension):
            if not (mask & (1 << index)):
                continue

            if dimension == 1:
                factors.append("t")
            else:
                factors.append(
                    rf"t_{{{index + 1}}}"
                )

        terms.append("".join(factors))

    return " + ".join(terms)


def latex_boolean_coefficient(
    monomials: Sequence[int],
    dimension: int,
) -> str:
    """
    Format a Boolean polynomial when it occurs as a coefficient.

    A single monomial needs no parentheses:

        t,  t_1t_2.

    A sum does need parentheses:

        (t_1+t_2).
    """
    polynomial = latex_boolean_polynomial(
        monomials,
        dimension,
    )

    if len(monomials) > 1:
        return rf"\left({polynomial}\right)"

    return polynomial


def parameterized_terms(
    parameterization: AlphaParameterization,
    output_function,
    basis_formatter,
) -> List[str]:
    """
    Given output_function(solution) -> set of basis elements, produce
    the Boolean-ANF parameterized expansion.
    """
    dimension = len(parameterization.basis)
    count = 1 << dimension

    outputs = [
        output_function(
            parameterization.solution_by_coordinate[coordinate]
        )
        for coordinate in range(count)
    ]

    basis_elements: Set[Tuple[int, ...]] = set()

    for output in outputs:
        basis_elements.update(output)

    result: List[str] = []

    for basis_element in sorted(basis_elements):
        truth = [
            int(basis_element in output)
            for output in outputs
        ]

        monomials = boolean_anf(truth, dimension)

        if not monomials:
            continue

        coefficient = latex_boolean_coefficient(
            monomials,
            dimension,
        )

        term = basis_formatter(basis_element)

        if coefficient == "1":
            result.append(term)
        else:
            result.append(
                coefficient + r"\," + term
            )

    return result or ["0"]


def latex_parameter_tuples(
    coordinates: Sequence[int],
    dimension: int,
) -> str:
    if dimension < 1:
        raise ValueError(
            "Parameter values require positive dimension."
        )

    if not coordinates:
        return r"\varnothing"

    if dimension == 1:
        values = [
            str(coordinate & 1)
            for coordinate in coordinates
        ]

        return (
            r"\left\{"
            + ",".join(values)
            + r"\right\}"
        )

    tuples = []

    for coordinate in coordinates:
        entries = [
            str((coordinate >> index) & 1)
            for index in range(dimension)
        ]

        tuples.append(
            "(" + ",".join(entries) + ")"
        )

    return (
        r"\left\{"
        + ",".join(tuples)
        + r"\right\}"
    )

# ======================================================================
# Optional cyclic-Cayley reporting
#
# This section is intentionally self-contained. The ordinary JSONL
# reader, CSV generator and standard LaTeX generator do not depend on
# cyclic-Cayley recognition.
# ======================================================================

@dataclass(frozen=True)
class CyclicCayleyDescription:
    connection_set: Tuple[int, ...]
    vertex_to_cyclic: Tuple[int, ...]
    cyclic_to_vertex: Tuple[int, ...]


def canonical_cyclic_cayley_description(
    graph: Graph,
) -> Optional[CyclicCayleyDescription]:
    """
    Find the canonical cyclic-Cayley description.

    Translation permits us to normalize stored vertex 0 to cyclic
    coordinate 0. Among all valid descriptions, choose the
    lexicographically smallest pair

        (connection_set, vertex_to_cyclic).
    """
    n = graph.n

    if len(set(len(graph.neighbors(x)) for x in range(n))) != 1:
        return None

    best: Optional[
        Tuple[Tuple[int, ...], Tuple[int, ...]]
    ] = None

    for remaining in itertools.permutations(range(1, n)):
        phi = (0,) + tuple(remaining)

        connection_set = tuple(
            sorted(
                phi[y] % n
                for y in graph.neighbors(0)
            )
        )

        connection_lookup = set(connection_set)

        if any(
            (-increment) % n not in connection_lookup
            for increment in connection_set
        ):
            continue

        valid = True

        for x in range(n):
            for y in range(x + 1, n):
                difference = (phi[y] - phi[x]) % n
                expected_edge = difference in connection_lookup

                if graph.adjacent(x, y) != expected_edge:
                    valid = False
                    break

            if not valid:
                break

        if not valid:
            continue

        candidate = (connection_set, phi)

        if best is None or candidate < best:
            best = candidate

    if best is None:
        return None

    connection_set, phi = best
    inverse = [0] * graph.n

    for vertex, coordinate in enumerate(phi):
        inverse[coordinate] = vertex

    return CyclicCayleyDescription(
        connection_set=connection_set,
        vertex_to_cyclic=phi,
        cyclic_to_vertex=tuple(inverse),
    )


def cyclic_tensor_basis(term: Tuple[int, int]) -> str:
    i, j = term
    return rf"e_{{{i}}}\otimes_A e_{{{j}}}"


def cyclic_curvature_basis(
    term: Tuple[int, int, int],
) -> str:
    i, j, k = term
    return (
        rf"e_{{{i}}}\wedge e_{{{j}}}"
        rf"\otimes_A e_{{{k}}}"
    )


def characteristic_function(
    support_mask: int,
    n: int,
) -> str:
    full_mask = (1 << n) - 1

    if support_mask == full_mask:
        return "1"

    support = [
        str(x)
        for x in range(n)
        if support_mask & (1 << x)
    ]

    if not support:
        return "0"

    return (
        r"\chi_{\left\{"
        + ",".join(support)
        + r"\right\}}"
    )



def cyclic_expand_tensor_map(
    system: ReportSystem,
    description: CyclicCayleyDescription,
    input_increments: Tuple[int, ...],
    map_function,
) -> Dict[Tuple[int, int], int]:
    """
    Expand a map applied to a cyclicly invariant one- or two-tensor.

    The coefficient support must be indexed by the starting coordinate
    of each OUTPUT tensor term.

    For left-linear maps this output coordinate agrees with the input
    coordinate. A connection, however, is not left A-linear: it obeys
    the Leibniz rule, and terms in nabla(omega_{x,x+i}) may start at a
    vertex different from x. Consequently it is incorrect to require
    the first output coordinate to equal the input coordinate.

    Summands are toggled because all coefficients lie in F_2.
    """
    n = system.graph.n
    phi = description.vertex_to_cyclic
    inverse = description.cyclic_to_vertex
    result: Dict[Tuple[int, int], int] = defaultdict(int)

    if len(input_increments) == 1:
        i = input_increments[0]

        for x in range(n):
            u = inverse[x]
            v = inverse[(x + i) % n]

            for a, b, c in map_function((u, v)):
                output_coordinate = phi[a]
                first_increment = (
                    phi[b] - phi[a]
                ) % n
                second_increment = (
                    phi[c] - phi[b]
                ) % n

                key = (
                    first_increment,
                    second_increment,
                )

                result[key] ^= (
                    1 << output_coordinate
                )

    elif len(input_increments) == 2:
        i, j = input_increments

        for x in range(n):
            a = inverse[x]
            b = inverse[(x + i) % n]
            c = inverse[(x + i + j) % n]

            for p, q, r in map_function((a, b, c)):
                output_coordinate = phi[p]
                first_increment = (
                    phi[q] - phi[p]
                ) % n
                second_increment = (
                    phi[r] - phi[q]
                ) % n

                key = (
                    first_increment,
                    second_increment,
                )

                result[key] ^= (
                    1 << output_coordinate
                )

    else:
        raise ValueError(
            "Expected one or two input increments."
        )

    return {
        key: support
        for key, support in result.items()
        if support
    }

def cyclic_expand_curvature(
    system: ReportSystem,
    description: CyclicCayleyDescription,
    solution: Dict,
    increment: int,
) -> Dict[Tuple[int, int, int], int]:
    n = system.graph.n
    phi = description.vertex_to_cyclic
    inverse = description.cyclic_to_vertex
    result: Dict[Tuple[int, int, int], int] = defaultdict(int)

    for x in range(n):
        u = inverse[x]
        v = inverse[(x + increment) % n]

        for a, b, c, d in system.curvature_numeric(
            solution,
            (u, v),
        ):
            first = phi[a]

            if first != x:
                raise RuntimeError(
                    "Curvature is not left-linear in cyclic "
                    "coordinates."
                )

            key = (
                (phi[b] - phi[a]) % n,
                (phi[c] - phi[b]) % n,
                (phi[d] - phi[c]) % n,
            )

            result[key] ^= 1 << x

    return {
        key: support
        for key, support in result.items()
        if support
    }


def cyclic_terms(
    expansion: Dict[Tuple[int, ...], int],
    n: int,
    basis_formatter,
) -> List[str]:
    result = []

    for basis_element in sorted(expansion):
        coefficient = characteristic_function(
            expansion[basis_element],
            n,
        )
        basis = basis_formatter(basis_element)

        if coefficient == "1":
            result.append(basis)
        else:
            result.append(coefficient + r"\," + basis)

    return result or ["0"]



def parameterized_cyclic_terms(
    parameterization: AlphaParameterization,
    n: int,
    expansion_function,
    basis_formatter,
) -> List[str]:
    dimension = len(parameterization.basis)
    count = 1 << dimension

    expansions = [
        expansion_function(
            parameterization.solution_by_coordinate[
                coordinate
            ]
        )
        for coordinate in range(count)
    ]

    basis_elements: Set[Tuple[int, ...]] = set()

    for expansion in expansions:
        basis_elements.update(expansion)

    result: List[str] = []

    for basis_element in sorted(basis_elements):
        polynomial_to_support: Dict[
            Tuple[int, ...],
            int,
        ] = defaultdict(int)

        for x in range(n):
            truth = [
                int(
                    expansion.get(basis_element, 0)
                    & (1 << x)
                    != 0
                )
                for expansion in expansions
            ]

            monomials = boolean_anf(
                truth,
                dimension,
            )

            if monomials:
                polynomial_to_support[monomials] |= (
                    1 << x
                )

        for monomials, support in sorted(
            polynomial_to_support.items()
        ):
            polynomial = latex_boolean_polynomial(
                monomials,
                dimension,
            )
            displayed_polynomial = (
                latex_boolean_coefficient(
                    monomials,
                    dimension,
                )
            )
            characteristic = characteristic_function(
                support,
                n,
            )
            basis = basis_formatter(basis_element)

            coefficient_parts = []

            if polynomial != "1":
                coefficient_parts.append(
                    displayed_polynomial
                )

            if characteristic != "1":
                coefficient_parts.append(
                    characteristic
                )

            coefficient = r"\,".join(
                coefficient_parts
            )

            if coefficient:
                result.append(
                    coefficient + r"\," + basis
                )
            else:
                result.append(basis)

    return result or ["0"]

# ======================================================================
# LaTeX graph and solution writing
# ======================================================================

def write_cyclic_description(
    handle: TextIO,
    description: CyclicCayleyDescription,
) -> None:
    connection_set = ",".join(
        str(i)
        for i in description.connection_set
    )

    relabelling = ",\\;".join(
        rf"{vertex}\mapsto {coordinate}"
        for vertex, coordinate in enumerate(
            description.vertex_to_cyclic
        )
    )

    handle.write(
        "\\subsection*{Canonical cyclic-Cayley description}\n"
        "This graph is presented as a Cayley graph of "
        f"$C_{{{len(description.vertex_to_cyclic)}}}$ with\n"
        "\\[\n"
        rf"C=\left\{{{connection_set}\right\}}."
        "\n\\]\n"
        "The canonical relabelling from stored vertices to "
        "cyclic coordinates is\n"
        "\\[\n"
        rf"{relabelling}."
        "\n\\]\n"
        "We use\n"
        "\\[\n"
        r"e_i=\sum_{x\in C_n}\omega_{x,x+i}."
        "\n\\]\n"
        "Functional coefficients are written as characteristic "
        "functions $\\chi_S$ and occur on the left.\n"
    )


def sigma_groups_for_bundle(
    system: ReportSystem,
    solutions: Sequence[Dict],
) -> List[Tuple[Tuple[int, ...], List[Dict]]]:
    groups: Dict[
        Tuple[int, ...],
        List[Dict],
    ] = defaultdict(list)

    for solution in solutions:
        groups[system.lambda_key(solution)].append(solution)

    return sorted(groups.items(), key=lambda item: item[0])


def write_sigma_values(
    handle: TextIO,
    system: ReportSystem,
    solution: Dict,
    line_width: int,
) -> None:
    values = system.values(solution)
    equations = []

    for path in sorted(system.two_paths):
        terms = [
            latex_tensor_path(output)
            for output in sorted(
                system.sigma_numeric(path, values)
            )
        ]

        equations.append(
            (
                rf"\sigma\left("
                rf"{latex_tensor_path(path)}"
                rf"\right)",
                terms or ["0"],
            )
        )

    write_equations(
        handle,
        equations,
        max_width=line_width,
    )


def write_individual_alpha_solution(
    handle: TextIO,
    system: ReportSystem,
    solution: Dict,
    alpha_number: int,
    line_width: int,
    cyclic_description: Optional[
        CyclicCayleyDescription
    ],
) -> None:
    values = system.values(solution)
    alpha_zero = bool(solution["alpha_zero"])
    flat = bool(solution["flat"])
    star = bool(solution["connection_star_preserving"])

    if alpha_zero:
        handle.write(
            rf"\paragraph{{Alpha solution {alpha_number}: "
            rf"inner QLC, $\alpha=0$.}}"
            "\n"
        )
    else:
        handle.write(
            rf"\paragraph{{Alpha solution {alpha_number}.}}"
            "\n"
        )

        handle.write(
            "\\textit{Values of $\\alpha$ on every basis "
            "one-form.}\n"
        )

        equations = []

        for edge in sorted(system.directed_edges):
            terms = [
                latex_tensor_path(path)
                for path in sorted(
                    system.alpha_numeric(edge, values)
                )
            ]

            equations.append(
                (
                    rf"\alpha\left("
                    rf"{latex_edge(edge)}"
                    rf"\right)",
                    terms or ["0"],
                )
            )

        write_equations(
            handle,
            equations,
            max_width=line_width,
        )

    handle.write(
        "\\textit{Values of the connection on every basis "
        "one-form.}\n"
    )

    connection_equations = []

    for edge in sorted(system.directed_edges):
        terms = [
            latex_tensor_path(path)
            for path in sorted(
                system.connection_numeric(edge, values)
            )
        ]

        connection_equations.append(
            (
                rf"\nabla\left("
                rf"{latex_edge(edge)}"
                rf"\right)",
                terms or ["0"],
            )
        )

    write_equations(
        handle,
        connection_equations,
        max_width=line_width,
    )

    if not flat:
        handle.write(
            "\\textit{Values of the curvature on every basis "
            "one-form.}\n"
        )

        curvature_equations = []

        for edge in sorted(system.directed_edges):
            terms = [
                latex_curvature_path(path)
                for path in sorted(
                    system.curvature_numeric(
                        solution,
                        edge,
                    )
                )
            ]

            curvature_equations.append(
                (
                    rf"R_\nabla\left("
                    rf"{latex_edge(edge)}"
                    rf"\right)",
                    terms or ["0"],
                )
            )

        write_equations(
            handle,
            curvature_equations,
            max_width=line_width,
        )

    if cyclic_description is not None:
        increments = cyclic_description.connection_set
        n = system.graph.n

        handle.write(
            "\\subparagraph{Cyclic-Cayley form.}\n"
        )

        if not alpha_zero:
            equations = []

            for i in increments:
                expansion = cyclic_expand_tensor_map(
                    system,
                    cyclic_description,
                    (i,),
                    lambda edge: system.alpha_numeric(
                        edge,
                        values,
                    ),
                )

                equations.append(
                    (
                        rf"\alpha(e_{{{i}}})",
                        cyclic_terms(
                            expansion,
                            n,
                            cyclic_tensor_basis,
                        ),
                    )
                )

            write_equations(
                handle,
                equations,
                max_width=line_width,
            )

        equations = []

        for i in increments:
            expansion = cyclic_expand_tensor_map(
                system,
                cyclic_description,
                (i,),
                lambda edge: system.connection_numeric(
                    edge,
                    values,
                ),
            )

            equations.append(
                (
                    rf"\nabla(e_{{{i}}})",
                    cyclic_terms(
                        expansion,
                        n,
                        cyclic_tensor_basis,
                    ),
                )
            )

        write_equations(
            handle,
            equations,
            max_width=line_width,
        )

        if not flat:
            equations = []

            for i in increments:
                expansion = cyclic_expand_curvature(
                    system,
                    cyclic_description,
                    solution,
                    i,
                )

                equations.append(
                    (
                        rf"R_\nabla(e_{{{i}}})",
                        cyclic_terms(
                            expansion,
                            n,
                            cyclic_curvature_basis,
                        ),
                    )
                )

            write_equations(
                handle,
                equations,
                max_width=line_width,
            )

    if star:
        handle.write(
            "\\noindent "
            "\\textbf{This QLC is $*$-preserving over "
            "$\\mathbb F_2$.}\n\n"
        )
    else:
        handle.write(
            "\\noindent "
            "\\textbf{This QLC is not $*$-preserving over "
            "$\\mathbb F_2$.}\n\n"
        )

    if flat:
        handle.write(
            "\\noindent "
            "\\textbf{This QLC is flat.}\n\n"
        )
    else:
        handle.write(
            "\\noindent "
            "\\textbf{This QLC is not flat.}\n\n"
        )

    handle.write("\\medskip\n")


def write_parameterized_alpha_family(
    handle: TextIO,
    system: ReportSystem,
    parameterization: AlphaParameterization,
    line_width: int,
    cyclic_description: Optional[
        CyclicCayleyDescription
    ],
) -> None:
    dimension = len(parameterization.basis)

    if dimension == 0:
        raise RuntimeError(
            "A zero-dimensional alpha family must be written as "
            "an individual solution, not parameterized."
        )

    if dimension == 1:
        parameter_text = r"t\in\mathbb F_2"
        parameter_introduction = (
            "The compatible maps form a one-dimensional vector "
            "space. We use the parameter\n"
        )
        zero_description = (
            "with $t=0$ corresponding to $\\alpha=0$.\n"
        )
    else:
        parameter_text = (
            rf"(t_1,\ldots,t_{{{dimension}}})"
            rf"\in\mathbb F_2^{{{dimension}}}"
        )
        parameter_introduction = (
            "The compatible maps form a vector space. We use "
            "parameters\n"
        )
        zero_description = (
            "with the all-zero parameter value corresponding to "
            "$\\alpha=0$.\n"
        )

    handle.write(
        "\\paragraph{Parameterized compatible family.}\n"
        + parameter_introduction
        + "\\[\n"
        + parameter_text
        + ",\n"
        + "\\]\n"
        + zero_description
    )

    if dimension > 0:
        alpha_equations = []

        for edge in sorted(system.directed_edges):
            terms = parameterized_terms(
                parameterization,
                lambda solution, edge=edge: (
                    system.alpha_numeric(
                        edge,
                        system.values(solution),
                    )
                ),
                latex_tensor_path,
            )

            alpha_equations.append(
                (
                    rf"\alpha_t\left("
                    rf"{latex_edge(edge)}"
                    rf"\right)",
                    terms,
                )
            )

        handle.write(
            "\\textit{Parameterized values of $\\alpha$.}\n"
        )

        write_equations(
            handle,
            alpha_equations,
            max_width=line_width,
        )

    handle.write(
        "\\textit{Parameterized values of the connection.}\n"
    )

    connection_equations = []

    for edge in sorted(system.directed_edges):
        terms = parameterized_terms(
            parameterization,
            lambda solution, edge=edge: (
                system.connection_numeric(
                    edge,
                    system.values(solution),
                )
            ),
            latex_tensor_path,
        )

        connection_equations.append(
            (
                rf"\nabla_t\left("
                rf"{latex_edge(edge)}"
                rf"\right)",
                terms,
            )
        )

    write_equations(
        handle,
        connection_equations,
        max_width=line_width,
    )

    handle.write(
        "\\textit{Parameterized curvature.}\n"
    )

    curvature_equations = []

    for edge in sorted(system.directed_edges):
        terms = parameterized_terms(
            parameterization,
            lambda solution, edge=edge: (
                system.curvature_numeric(
                    solution,
                    edge,
                )
            ),
            latex_curvature_path,
        )

        curvature_equations.append(
            (
                rf"R_{{\nabla_t}}\left("
                rf"{latex_edge(edge)}"
                rf"\right)",
                terms,
            )
        )

    write_equations(
        handle,
        curvature_equations,
        max_width=line_width,
    )

    count = 1 << dimension

    star_coordinates = [
        coordinate
        for coordinate in range(count)
        if bool(
            parameterization.solution_by_coordinate[
                coordinate
            ]["connection_star_preserving"]
        )
    ]

    flat_coordinates = [
        coordinate
        for coordinate in range(count)
        if bool(
            parameterization.solution_by_coordinate[
                coordinate
            ]["flat"]
        )
    ]

    handle.write(
        "The $*$-preserving parameter values are\n"
        "\\[\n"
        f"{latex_parameter_tuples(star_coordinates, dimension)}.\n"
        "\\]\n"
        "The flat parameter values are\n"
        "\\[\n"
        f"{latex_parameter_tuples(flat_coordinates, dimension)}.\n"
        "\\]\n"
    )

    if cyclic_description is not None:
        increments = cyclic_description.connection_set
        n = system.graph.n

        handle.write(
            "\\subparagraph{Parameterized cyclic-Cayley form.}\n"
        )

        if dimension > 0:
            equations = []

            for i in increments:
                terms = parameterized_cyclic_terms(
                    parameterization,
                    n,
                    lambda solution, i=i: (
                        cyclic_expand_tensor_map(
                            system,
                            cyclic_description,
                            (i,),
                            lambda edge: (
                                system.alpha_numeric(
                                    edge,
                                    system.values(solution),
                                )
                            ),
                        )
                    ),
                    cyclic_tensor_basis,
                )

                equations.append(
                    (
                        rf"\alpha_t(e_{{{i}}})",
                        terms,
                    )
                )

            write_equations(
                handle,
                equations,
                max_width=line_width,
            )

        equations = []

        for i in increments:
            terms = parameterized_cyclic_terms(
                parameterization,
                n,
                lambda solution, i=i: (
                    cyclic_expand_tensor_map(
                        system,
                        cyclic_description,
                        (i,),
                        lambda edge: (
                            system.connection_numeric(
                                edge,
                                system.values(solution),
                            )
                        ),
                    )
                ),
                cyclic_tensor_basis,
            )

            equations.append(
                (
                    rf"\nabla_t(e_{{{i}}})",
                    terms,
                )
            )

        write_equations(
            handle,
            equations,
            max_width=line_width,
        )

        equations = []

        for i in increments:
            terms = parameterized_cyclic_terms(
                parameterization,
                n,
                lambda solution, i=i: (
                    cyclic_expand_curvature(
                        system,
                        cyclic_description,
                        solution,
                        i,
                    )
                ),
                cyclic_curvature_basis,
            )

            equations.append(
                (
                    rf"R_{{\nabla_t}}(e_{{{i}}})",
                    terms,
                )
            )

        write_equations(
            handle,
            equations,
            max_width=line_width,
        )


def write_sigma_group(
    handle: TextIO,
    system: ReportSystem,
    sigma_number: int,
    solutions: Sequence[Dict],
    parametrize_alpha: bool,
    line_width: int,
    cyclic_description: Optional[
        CyclicCayleyDescription
    ],
) -> None:
    representative = solutions[0]
    values = system.values(representative)

    invertible = bool(representative["invertible_sigma"])
    sigma_zero = bool(representative["sigma_zero"])
    sigma_star = bool(
        representative["sigma_star_preserving"]
    )

    handle.write(
        rf"\subsection{{Distinct $\sigma$ {sigma_number}}}"
        "\n"
    )

    if sigma_zero:
        handle.write(
            "\\noindent "
            "\\textbf{This is the zero map $\\sigma=0$, "
            "hence it is singular.}\n\n"
        )
    elif invertible:
        handle.write(
            "\\noindent "
            "\\textbf{$\\sigma$ is invertible.}\n\n"
        )
    else:
        handle.write(
            "\\noindent "
            "\\textbf{$\\sigma$ is singular.}\n\n"
        )

    if sigma_star:
        handle.write(
            "\\noindent "
            "\\textbf{$\\sigma$ is $*$-preserving over "
            "$\\mathbb F_2$.}\n\n"
        )
    else:
        handle.write(
            "\\noindent "
            "\\textbf{$\\sigma$ is not $*$-preserving over "
            "$\\mathbb F_2$.}\n\n"
        )

    handle.write(
        "\\subsubsection*{Values of $\\sigma$}\n"
    )

    write_sigma_values(
        handle,
        system,
        representative,
        line_width,
    )

    if cyclic_description is not None:
        equations = []
        increments = cyclic_description.connection_set
        n = system.graph.n

        for i in increments:
            for j in increments:
                expansion = cyclic_expand_tensor_map(
                    system,
                    cyclic_description,
                    (i, j),
                    lambda path: system.sigma_numeric(
                        path,
                        values,
                    ),
                )

                equations.append(
                    (
                        rf"\sigma\left("
                        rf"e_{{{i}}}\otimes_A e_{{{j}}}"
                        rf"\right)",
                        cyclic_terms(
                            expansion,
                            n,
                            cyclic_tensor_basis,
                        ),
                    )
                )

        handle.write(
            "\\subsubsection*{Cyclic-Cayley values of "
            "$\\sigma$}\n"
        )

        write_equations(
            handle,
            equations,
            max_width=line_width,
        )

    ordered_solutions = sorted(
        solutions,
        key=lambda solution: (
            not bool(solution["alpha_zero"]),
            system.alpha_vector(solution),
            int(solution["solution_number"]),
        ),
    )

    handle.write(
        rf"\subsubsection*{{Compatible maps $\alpha$: "
        rf"{len(ordered_solutions)}}}"
        "\n"
    )

    parameterization = None

    # A single compatible alpha has affine dimension zero. In that
    # case there is nothing to parameterize, so retain the ordinary
    # individual-solution presentation.
    parameterization_attempted = (
        parametrize_alpha
        and len(ordered_solutions) > 1
    )

    if parameterization_attempted:
        candidate = alpha_parameterization(
            system,
            ordered_solutions,
        )

        if (
            candidate is not None
            and len(candidate.basis) > 0
        ):
            parameterization = candidate

    if parameterization is not None:
        write_parameterized_alpha_family(
            handle,
            system,
            parameterization,
            line_width,
            cyclic_description,
        )
    else:
        if parameterization_attempted:
            handle.write(
                "\\emph{The compatible $\\alpha$ values did not "
                "pass the positive-dimensional vector-space "
                "verification, so they are listed "
                "individually.}\n"
            )

        for alpha_number, solution in enumerate(
            ordered_solutions,
            start=1,
        ):
            write_individual_alpha_solution(
                handle,
                system,
                solution,
                alpha_number,
                line_width,
                cyclic_description,
            )

    handle.write("\\clearpage\n")


# ======================================================================
# Full LaTeX report
# ======================================================================

def count_latex_graphs(
    raw_filename: str,
    min_n: int,
    max_n: int,
    restriction: Optional[Tuple[int, ...]],
) -> Tuple[int, int]:
    graph_count = 0
    qlc_count = 0

    for bundle in iter_graph_bundles(raw_filename):
        if not bundle_selected(
            bundle,
            min_n,
            max_n,
            restriction,
        ):
            continue

        if not bundle.solutions:
            continue

        graph_count += 1
        qlc_count += len(bundle.solutions)

    return graph_count, qlc_count


def write_latex_preamble(
    handle: TextIO,
    min_n: int,
    max_n: int,
    restriction: Optional[Tuple[int, ...]],
    graph_count: int,
    qlc_count: int,
    parametrize_alpha: bool,
    cyclic_cayley: bool,
) -> None:
    handle.write(
r"""\documentclass[11pt]{article}

\usepackage[a4paper,margin=22mm]{geometry}
\usepackage{amsmath}
\usepackage{amssymb}
\usepackage{mathtools}
\usepackage{tikz}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage{xcolor}
\usepackage{hyperref}

\allowdisplaybreaks
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}

\title{Quantum Levi--Civita Connections over $\mathbb F_2$}
\author{}
\date{}

\begin{document}

\maketitle
\tableofcontents
\clearpage

\section*{Conventions}
\addcontentsline{toc}{section}{Conventions}

For a directed edge $x\to y$, the corresponding basis one-form is
denoted by $\omega_{x,y}$. A basis element associated to a two-step
path $x\to y\to z$ is written
\[
\omega_{x,y}\otimes_A\omega_{y,z}.
\]

The degree-two calculus is $\Omega_{\min}$. For every $x,z$, including
$x=z$, it imposes
\[
S_{x,z}
=
\sum_{y:x\to y\to z}
\omega_{x,y}\wedge\omega_{y,z}
=0.
\]

Curvature is
\[
R_\nabla
=
(d\otimes_A\mathrm{id}-\mathrm{id}\wedge\nabla)\nabla.
\]
Over $\mathbb F_2$, subtraction and addition agree. The displayed
curvature is reduced in
$\Omega_{\min}^2\otimes_A\Omega^1$.

The involution on two-tensors is
\[
\dagger\left(
\omega_{x,y}\otimes_A\omega_{y,z}
\right)
=
\omega_{z,y}\otimes_A\omega_{y,x}.
\]

A map $\sigma$ is called $*$-preserving when
\[
(\dagger\sigma)^2=\mathrm{id}.
\]

A QLC $(\sigma,\alpha)$ is called $*$-preserving when this holds and
\[
\sigma\dagger\alpha(\omega_{x,y})
=
\alpha(\omega_{y,x})
\]
for every directed edge.

A QLC is flat exactly when its curvature is zero. An inner QLC is a
QLC of the form $(\sigma,0)$.

"""
    )

    handle.write(
        "\\noindent "
        f"Vertex range: ${min_n}\\leq n\\leq {max_n}$.\n\n"
    )

    if restriction is not None:
        degree_text = ",".join(
            str(value)
            for value in restriction
        )

        handle.write(
            "\\noindent "
            "Degree-sequence restriction: "
            rf"$({degree_text})$."
            "\n\n"
        )

    handle.write(
        "\\noindent "
        f"Graphs with at least one QLC: {graph_count}.\n\n"
    )

    handle.write(
        "\\noindent "
        f"Total QLCs represented: {qlc_count}.\n\n"
    )

    if parametrize_alpha:
        handle.write(
            "\\noindent "
            "Compatible $\\alpha$ values are parameterized over "
            "$\\mathbb F_2$ whenever they pass an explicit "
            "vector-space verification.\n\n"
        )

    if cyclic_cayley:
        handle.write(
            "\\noindent "
            "For cyclic Cayley graphs, additional formulas are "
            "given in the canonical cyclic basis.\n\n"
        )

    handle.write("\\clearpage\n")


def write_latex_report(
    raw_filename: str,
    tex_filename: str,
    min_n: int,
    max_n: int,
    restriction: Optional[Tuple[int, ...]],
    parametrize_alpha: bool,
    cyclic_cayley: bool,
    line_width: int,
) -> Tuple[int, int]:
    graph_count, qlc_count = count_latex_graphs(
        raw_filename,
        min_n,
        max_n,
        restriction,
    )

    with open(
        tex_filename,
        "w",
        encoding="utf-8",
    ) as handle:
        write_latex_preamble(
            handle,
            min_n,
            max_n,
            restriction,
            graph_count,
            qlc_count,
            parametrize_alpha,
            cyclic_cayley,
        )

        graph_index = 0

        for bundle in iter_graph_bundles(raw_filename):
            if not bundle_selected(
                bundle,
                min_n,
                max_n,
                restriction,
            ):
                continue

            if not bundle.solutions:
                continue

            graph_index += 1
            system = ReportSystem(bundle.start)
            graph = system.graph
            stats = graph_solution_statistics(
                system,
                bundle.solutions,
            )

            cyclic_description = None

            if cyclic_cayley:
                cyclic_description = (
                    canonical_cyclic_cayley_description(
                        graph
                    )
                )

            handle.write(
                rf"\section{{Graph {graph_index}: "
                rf"{latex_escape_text(bundle.complete['name'])}}}"
                "\n"
            )

            degree_text = ",".join(
                str(value)
                for value in bundle.complete[
                    "degree_sequence"
                ]
            )

            handle.write(
                "\\begin{center}\n"
                "\\begin{tabular}{ll}\n"
                rf"Vertices: & ${graph.n}$ \\"
                "\n"
                rf"Edges: & ${len(graph.edges)}$ \\"
                "\n"
                rf"Degree sequence: & $({degree_text})$ \\"
                "\n"
                rf"graph6: & "
                rf"\texttt{{"
                rf"{latex_escape_text(bundle.complete['graph6'])}"
                rf"}} \\"
                "\n"
                rf"Distinct $\sigma$: & "
                rf"${stats['N_distinct_sigma']}$ \\"
                "\n"
                rf"Invertible $\sigma$: & "
                rf"${stats['N_invertible_sigma']}$ \\"
                "\n"
                rf"$*$-preserving $\sigma$: & "
                rf"${stats['N_star_preserving_sigma']}$ \\"
                "\n"
                rf"Inner QLCs: & "
                rf"${stats['N_inner_QLCs']}$ \\"
                "\n"
                rf"All QLCs: & "
                rf"${stats['N_connections']}$ \\"
                "\n"
                rf"$*$-preserving QLCs: & "
                rf"${stats['N_star_preserving_connections']}$ \\"
                "\n"
                rf"Flat QLCs: & "
                rf"${stats['N_flat_connections']}$"
                "\n"
                "\\end{tabular}\n"
                "\\end{center}\n"
            )

            write_tikz_graph(handle, graph)

            edge_text = ",\\quad ".join(
                rf"\{{{x},{y}\}}"
                for x, y in graph.edges
            )

            handle.write(
                "\\[\n"
                rf"E=\left\{{{edge_text}\right\}}."
                "\n"
                "\\]\n"
            )

            if cyclic_cayley:
                if cyclic_description is None:
                    handle.write(
                        "\\noindent "
                        "This graph has no cyclic-Cayley "
                        "description.\n\n"
                    )
                else:
                    write_cyclic_description(
                        handle,
                        cyclic_description,
                    )

            handle.write("\\clearpage\n")

            sigma_groups = sigma_groups_for_bundle(
                system,
                bundle.solutions,
            )

            for sigma_number, (
                _,
                compatible_solutions,
            ) in enumerate(
                sigma_groups,
                start=1,
            ):
                write_sigma_group(
                    handle,
                    system,
                    sigma_number,
                    compatible_solutions,
                    parametrize_alpha,
                    line_width,
                    cyclic_description,
                )

        if graph_count == 0:
            handle.write(
                "\\section*{No QLCs}\n"
                "No completed graph satisfying the selected "
                "filters admits a QLC.\n"
            )

        handle.write("\\end{document}\n")

    return graph_count, qlc_count


# ======================================================================
# Main
# ======================================================================

def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Generate standalone CSV and LaTeX reports from the "
            "version-3 qlc_raw.jsonl format."
        )
    )

    parser.add_argument(
        "--raw",
        default="qlc_raw.jsonl",
        help="Input JSONL file; default qlc_raw.jsonl.",
    )

    parser.add_argument(
        "--csv",
        default="qlc_counts.csv",
        help="Output CSV file; default qlc_counts.csv.",
    )

    parser.add_argument(
        "--tex",
        default="solutions.tex",
        help="Output LaTeX file; default solutions.tex.",
    )

    parser.add_argument(
        "--min-n",
        type=int,
        default=2,
        help="Minimum vertex count; default 2.",
    )

    parser.add_argument(
        "--max-n",
        type=int,
        default=10**9,
        help=(
            "Maximum vertex count; default includes every n "
            "present in the JSONL."
        ),
    )

    parser.add_argument(
        "--restrict",
        type=parse_degree_pattern,
        default=None,
        metavar="DEGREES",
        help=(
            "Restrict to an exact sorted degree sequence, for "
            "example --restrict '(2,2,2,2)'."
        ),
    )

    parser.add_argument(
        "--qlc-only",
        action="store_true",
        help=(
            "Include only graphs admitting at least one QLC in "
            "the CSV. LaTeX already includes only such graphs."
        ),
    )

    parser.add_argument(
        "--no-csv",
        action="store_true",
        help="Do not generate the CSV report.",
    )

    parser.add_argument(
        "--no-tex",
        action="store_true",
        help="Do not generate the LaTeX report.",
    )

    parser.add_argument(
        "--parametrize-alpha",
        action="store_true",
        help=(
            "For each fixed sigma, verify whether the compatible "
            "alpha values form an F_2 vector space and, when they "
            "do, give alpha, connection and curvature in Boolean "
            "parameterized form."
        ),
    )

    parser.add_argument(
        "--cyclic-cayley",
        action="store_true",
        help=(
            "Recognize cyclic Cayley graphs, choose the canonical "
            "description, and add formulas in the e_i basis with "
            "characteristic-function coefficients."
        ),
    )

    parser.add_argument(
        "--line-width",
        type=int,
        default=88,
        metavar="N",
        help=(
            "Approximate maximum mathematical line width used "
            "before splitting at a summand; default 88."
        ),
    )

    args = parser.parse_args()

    if args.no_csv and args.no_tex:
        parser.error(
            "--no-csv and --no-tex cannot both be supplied."
        )

    if args.min_n < 0:
        parser.error("--min-n must be nonnegative.")

    if args.max_n < args.min_n:
        parser.error(
            "--max-n must be at least --min-n."
        )

    if args.line_width < 30:
        parser.error(
            "--line-width must be at least 30."
        )

    raw_path = Path(args.raw)

    if not raw_path.is_file():
        parser.error(
            f"Input JSONL file {args.raw!r} does not exist."
        )

    print(f"Reading report data from {args.raw}")

    if args.restrict is not None:
        print(
            "Degree-sequence restriction: "
            f"{args.restrict}"
        )

    if not args.no_csv:
        csv_rows, selected_graphs = write_csv_report(
            args.raw,
            args.csv,
            args.min_n,
            args.max_n,
            args.restrict,
            args.qlc_only,
        )

        print(
            f"Wrote {args.csv}: {csv_rows:,} graph rows "
            f"from {selected_graphs:,} selected completed graphs."
        )

    if not args.no_tex:
        latex_graphs, latex_qlcs = write_latex_report(
            args.raw,
            args.tex,
            args.min_n,
            args.max_n,
            args.restrict,
            args.parametrize_alpha,
            args.cyclic_cayley,
            args.line_width,
        )

        print(
            f"Wrote {args.tex}: {latex_graphs:,} graphs and "
            f"{latex_qlcs:,} QLCs represented."
        )

    print("Report generation completed.")


if __name__ == "__main__":
    main()
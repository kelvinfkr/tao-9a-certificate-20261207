"""Exact 0-to-1 and 1-to-2 extensions of the pinned C7 factors."""

import argparse
from factor_dependencies import essential, preserves, side_books
import json
from pathlib import Path

from public_inputs import DEF_ART, build_factors, check_pins, classes, geometry, neighborhood


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def optimize_factor(vertices, allowed, neighbors, parts):
    available = allowed & ~neighborhood(vertices, neighbors)
    if available:
        added = next(bits(available))
        return vertices + [added], dict(removed=[], added=[added], free=bin(available).count("1"))
    prefix = [0]
    for vertex in vertices:
        prefix.append(prefix[-1] | neighbors[vertex])
    suffix = [0] * (len(vertices) + 1)
    for i in range(len(vertices) - 1, -1, -1):
        suffix[i] = suffix[i + 1] | neighbors[vertices[i]]
    tested = 0
    for i, vertex in enumerate(vertices):
        domain = allowed & ~(prefix[i] | suffix[i+1]) & ~(1 << vertex)
        klass = next(mask for mask in parts if (mask >> vertex) & 1)
        for candidate in bits(domain & klass):
            tested += 1
            choices = domain & ~neighbors[candidate]
            if choices:
                second = next(bits(choices))
                return vertices[:i] + vertices[i+1:] + [candidate, second], {
                    "removed":[vertex], "added":[candidate, second], "pairs_tested":tested}
    return vertices, {"pairs_tested":tested, "added":[]}


def main(args):
    check_pins(args.public)
    cert, factors, separation, _, _ = build_factors(args.public)
    n = 7 ** 5
    neighbors = geometry()
    parts = classes(neighborhood(factors[1], neighbors),
                    neighborhood(factors[2] + factors[3], neighbors))
    mask = (1 << n) - 1
    results = {}
    books = list(side_books(args.public, cert))
    # Fixed seed factors also define the geometry and the outer DAG weights.
    dependencies = essential(books, separation) if args.relax else separation
    for i in range(8, len(factors)):
        forbidden = neighborhood(
            (vertex for j, connected in enumerate(dependencies[i]) if connected for vertex in factors[j]),
            neighbors)
        new, receipt = optimize_factor(factors[i], mask & ~forbidden, neighbors, parts)
        if new != factors[i]:
            if len(new) != len(factors[i]) + 1 or len(set(new)) != len(new):
                raise ArithmeticError("invalid vertex set")
            # Earlier accepted replacements update both sides of each required separation.
            used = 0
            for vertex in new:
                if (used >> vertex) & 1 or (forbidden >> vertex) & 1:
                    raise ArithmeticError("interference after replacement")
                used |= neighbors[vertex]
            new_separation = [row[:] for row in separation]
            for j, external in enumerate(factors):
                if i != j:
                    relation = not any((used >> vertex) & 1 for vertex in external)
                    new_separation[i][j] = new_separation[j][i] = relation
            if preserves(books, new_separation):
                factors[i] = new
                cert["factors"][i - 8] = new
                separation = new_separation
                if args.relax:
                    dependencies = essential(books, separation)
            else:
                receipt["discarded"] = True
        results[i] = receipt
        print(json.dumps({"factor":i, **receipt}), flush=True)
    args.output.write_text(json.dumps(cert, separators=(",", ":")) + "\n")
    args.changes.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("changes", type=Path)
    parser.add_argument("--public", type=Path, default=DEF_ART)
    parser.add_argument("--relax", action="store_true")
    main(parser.parse_args())

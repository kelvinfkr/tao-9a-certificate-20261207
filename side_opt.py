"""Greedy exact Pareto ascent on the pinned C7 side books."""

import argparse
import json
import math
from pathlib import Path

from outer_mass import OuterMass
from public_inputs import DEF_ART, L, build_factors, check_pins, load_json


def contributions(row, weights):
    j, u, v, d = (math.prod(weights[a][i] for a in row) for i in range(4))
    if (v - d) % 2:
        raise ArithmeticError("invalid side parity")
    q = j - u + (v - d) // 2
    return q, j - q


def optimize(rows, separation, weights, rounds, value_weights):
    count, width, alphabet = len(rows), len(rows[0]), len(weights)
    all_rows = (1 << count) - 1
    conflicts = [[b for b in range(alphabet) if not separation[a][b]]
                 for a in range(alphabet)]
    symbol_rows = [[0] * alphabet for _ in range(width)]
    for i, row in enumerate(rows):
        bit = 1 << i
        for j, a in enumerate(row):
            symbol_rows[j][a] |= bit
    compatible = [[sum(bits[b] for b in choices) for choices in conflicts] for bits in symbol_rows]
    changes = []
    for _ in range(rounds):
        previous = len(changes)
        for i, row in enumerate(rows):
            bit = 1 << i
            prefix = [all_rows ^ bit]
            for j, a in enumerate(row):
                prefix.append(prefix[-1] & compatible[j][a])
            suffix = [all_rows] * (width + 1)
            for j in range(width - 1, -1, -1):
                suffix[j] = suffix[j + 1] & compatible[j][row[j]]
            if prefix[-1]:
                raise ArithmeticError(f"current book has conflict at row {i}")
            q0, r0 = contributions(row, weights)
            best = None
            for j, old in enumerate(row):
                other_rows = prefix[j] & suffix[j + 1]
                reduced = row[:j] + row[j + 1:]
                products = [math.prod(weights[a][k] for a in reduced) for k in range(4)]
                for a, ar in enumerate(weights):
                    if a == old or other_rows & compatible[j][a]:
                        continue
                    s, u, v, d = (p * w for p, w in zip(products, ar))
                    q = s - u + (v - d) // 2
                    r = s - q
                    if value_weights is None:
                        if q < q0 or r < r0 or (q, r) == (q0, r0):
                            continue
                        score = q + r - q0 - r0
                    else:
                        score = value_weights[0] * (q-q0) + value_weights[1] * (r-r0)
                        if score <= 0:
                            continue
                    if best is None or score > best[0]:
                        best = (score, j, a, q, r)
            if best is None:
                continue
            _, j, a, q, r = best
            old = row[j]
            row[j] = a
            for b in range(alphabet):
                if separation[b][a] != separation[b][old]:
                    compatible[j][b] ^= bit
            changes.append([i, j, old, a, q - q0, r - r0])
        if previous == len(changes):
            break
    totals = [contributions(row, weights) for row in rows]
    q = sum(x[0] for x in totals)
    r = sum(x[1] for x in totals)
    return changes, [str(q + r), str(q)]


def main(args):
    check_pins(args.public)
    cert, _, separation, weights, _ = build_factors(args.public)
    codes = load_json(args.public / "upstream/data/side_codes.json.gz")
    all_changes = {}
    config = {k: (int(q), int(j) - int(q)) for k, (j, q) in cert["sideCounts"].items()}
    outer = OuterMass(args.public)
    mass = outer.mass(config)
    assert mass == int(cert["M"]), "public reconstruction mismatch"
    for k in range(3, 10):
        key = str(k)
        base_rows = [[L.index(symbol) for symbol in line] for line in codes[key]]
        rows = [row[:] for row in base_rows]
        for i, j, a in cert["edits"][key]:
            rows[i][j] = a
        value_weights = outer.sensitivity(config, key) if args.weighted else None
        changes, counts = optimize(rows, separation, weights, args.rounds, value_weights)
        old_j, old_q = map(int, cert["sideCounts"][key])
        j, q = map(int, counts)
        proposed_config = dict(config, **{key: (q, j - q)})
        new_mass = outer.mass(proposed_config)
        if new_mass < mass or (changes and new_mass == mass):
            print(f"k={k} discarded {len(changes)} edits, no exact mass improvement", flush=True)
            continue
        config, mass = proposed_config, new_mass
        cert["sideCounts"][key] = counts
        cert["edits"][key] = [[i, j, x] for i, row in enumerate(rows)
                             for j, x in enumerate(row) if x != base_rows[i][j]]
        all_changes[key] = changes
        print(f"k={k} rows={len(rows)} edits={len(changes)} dQ={q-old_q} "
              f"d(J-Q)={j-q-(old_j-old_q)}", flush=True)
    old_mass = int(cert["M"])
    cert["M"] = str(mass)
    if mass > old_mass:
        scaled = mass * 10 ** 21000
        lo, hi = 3 * 10**30, 4 * 10**30
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid**700 <= scaled:
                lo = mid
            else:
                hi = mid
        if not lo**700 < scaled < hi**700:
            raise ArithmeticError("expected a strict 700th-root enclosure")
        digits = str(lo)
        cert["root"] = digits[0] + "." + digits[1:]
    print(f"mass delta={mass-old_mass} root={cert['root']}", flush=True)
    args.output.write_text(json.dumps(cert, separators=(",", ":")) + "\n")
    args.changes.write_text(json.dumps(all_changes) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("changes", type=Path)
    parser.add_argument("--public", type=Path, default=DEF_ART)
    parser.add_argument("--rounds", type=int, default=2)
    parser.add_argument("--weighted", action="store_true")
    main(parser.parse_args())

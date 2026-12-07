"""Search exact side-book edits that change two coordinates of one row."""

import argparse
from itertools import combinations
import json
from math import prod
from pathlib import Path

from factor_dependencies import column_masks, side_books
from local_extend import root_floor
from outer_mass import OuterMass
from public_inputs import DEF_ART, build_factors, check_pins
from side_opt import contributions


def scan(rows, separation, weights, value_weights, single):
    width = len(rows[0])
    full = (1 << len(rows)) - 1
    n = len(weights)
    compatible = [
        [sum(mask for b, mask in enumerate(column) if not separation[a][b]) for a in range(n)]
        for column in column_masks(rows, n)
    ]
    q_weight, r_weight = value_weights
    updates = []
    feasible = 0
    best_in_book = None

    def apply(i, j, h, a, b):
        bit = 1 << i
        row = rows[i]
        for column, new in [(j, a), (h, b)]:
            old = row[column]
            row[column] = new
            for factor in range(n):
                if separation[factor][new] != separation[factor][old]:
                    compatible[column][factor] ^= bit
            updates.append([i, column, new])

    for i, row in enumerate(rows):
        q0, r0 = contributions(row, weights)
        baseline = q_weight * q0 + r_weight * r0
        bit = 1 << i
        best = None
        for j, h in combinations(range(width), 2):
            mask = full ^ bit
            fixed = [t for t in range(width) if t not in (j, h)]
            for t in fixed:
                mask &= compatible[t][row[t]]
            sizes = [prod(weights[row[t]][key] for t in fixed) for key in range(4)]
            for a, a_values in enumerate(weights):
                if a == row[j]:
                    continue
                bad = mask & compatible[j][a]
                left = [x * y for x, y in zip(sizes, a_values)]
                for b, b_values in enumerate(weights):
                    if b == row[h] or bad & compatible[h][b]:
                        continue
                    feasible += 1
                    p, u, v, d = (x * y for x, y in zip(left, b_values))
                    q = p - u + (v - d) // 2
                    r = p - q
                    score = q_weight * q + r_weight * r - baseline
                    if score > 0 and (best is None or score > best[0]):
                        best = score, j, h, a, b
        if best is None:
            continue
        score, j, h, a, b = best
        if single:
            if best_in_book is None or score > best_in_book[0]:
                best_in_book = score, i, j, h, a, b
        else:
            apply(i, j, h, a, b)
    if best_in_book is not None:
        _, i, j, h, a, b = best_in_book
        apply(i, j, h, a, b)
    return feasible, updates


def counts(rows, weights):
    products = [contributions(row, weights) for row in rows]
    return sum(q for q, _ in products), sum(r for _, r in products)


def main(art, output, minimum_width, maximum_width, initial, single):
    check_pins(art)
    certificate, _, sep, weights, _ = build_factors(art)
    if initial is not None:
        seed = json.loads(initial.read_bytes())
        if seed["factors"] != certificate["factors"]:
            raise ValueError("initial certificate must use the original factors")
        certificate = seed
    outer = OuterMass(art)
    config = {k: (int(q), int(j) - int(q)) for k, (j, q) in certificate["sideCounts"].items()}
    baseline = mass = outer.mass(config)
    if baseline != int(certificate["M"]):
        raise ValueError("public baseline did not reconstruct")
    for k, rows in enumerate(side_books(art, certificate), 3):
        if not minimum_width <= k <= maximum_width:
            continue
        key = str(k)
        if counts(rows, weights) != config[key]:
            raise ValueError("published side counts did not reconstruct")
        baseline_edits = {tuple(edit[:2]): edit[2] for edit in certificate["edits"][key]}
        feasible, updates = scan(rows, sep, weights, outer.sensitivity(config, key), single)
        q, r = counts(rows, weights)
        trial_config = dict(config, **{key: (q, r)})
        trial_mass = outer.mass(trial_config)
        accepted = bool(updates) and trial_mass > mass
        print(f"width={k} rows={len(rows)} feasible_pairs={feasible} "
              f"edits={len(updates)} accepted={accepted}", flush=True)
        if not accepted:
            continue
        config, mass = trial_config, trial_mass
        baseline_edits.update({(i, j): a for i, j, a in updates})
        certificate["sideCounts"][key] = [str(q + r), str(q)]
        certificate["edits"][key] = [[i, j, a] for (i, j), a in sorted(baseline_edits.items())]
    if mass <= baseline:
        raise SystemExit("no strict outer mass improvement")
    certificate["M"], certificate["root"] = str(mass), root_floor(mass)
    output.write_text(json.dumps(certificate, separators=(",", ":")) + "\n")
    print(f"root={certificate['root']} mass_gain={mass-baseline}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--public", type=Path, default=DEF_ART)
    parser.add_argument("--initial", type=Path)
    parser.add_argument("--single", action="store_true")
    parser.add_argument("--min-width", type=int, default=3)
    parser.add_argument("--max-width", type=int, default=9)
    args = parser.parse_args()
    main(args.public, args.output, args.min_width, args.max_width, args.initial, args.single)

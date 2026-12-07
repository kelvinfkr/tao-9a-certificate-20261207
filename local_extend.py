"""Tailor a new C7 factor to a single position in a pinned side book."""

import argparse
from functools import lru_cache
import json
from pathlib import Path

from factor_dependencies import column_masks, side_books
from factor_opt import bits, optimize_factor
from outer_mass import OuterMass
from side_opt import contributions
from public_inputs import DEF_ART, build_factors, check_pins, classes, geometry, neighborhood, weight_of


def swap_two(factor, allowed, neighbors, parts):
    if len(factor) > 30:
        return factor, {}
    class_by_vertex = [next(part for part in parts if part & (1 << p)) for p in factor]
    suffix = [0] * (len(factor) + 1)
    for i in range(len(factor) - 1, -1, -1):
        suffix[i] = suffix[i + 1] | neighbors[factor[i]]
    prefix = 0
    for i, first in enumerate(factor):
        middle = prefix
        for j in range(i + 1, len(factor)):
            second = factor[j]
            remaining = allowed & ~(middle | suffix[j + 1])
            middle |= neighbors[second]
            if not remaining & class_by_vertex[i] or not remaining & class_by_vertex[j]:
                continue
            for a in bits(remaining & class_by_vertex[i]):
                others = remaining & ~neighbors[a]
                for b in bits(others & class_by_vertex[j]):
                    choices = others & ~neighbors[b]
                    if choices:
                        c = next(bits(choices))
                        new = [p for p in factor if p not in (first, second)] + [a, b, c]
                        return new, {"removed": [first, second], "added": [a, b, c]}
        prefix |= neighbors[first]
    return factor, {}


def root_floor(mass):
    scaled = mass * 10 ** 21000
    lo, hi = 3 * 10**30, 4 * 10**30
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**700 <= scaled:
            lo = mid
        else:
            hi = mid
    if not lo**700 < scaled < hi**700:
        raise ArithmeticError("strict 700th-root enclosure failed")
    digits = str(lo)
    return digits[0] + "." + digits[1:]


def main(args):
    check_pins(args.public)
    cert, factors, separation, weights, _ = build_factors(args.public)
    config = {k: (int(q), int(j) - int(q)) for k, (j, q) in cert["sideCounts"].items()}
    outer = OuterMass(args.public)
    mass = outer.mass(config)
    assert mass == int(cert["M"])
    neighbors = geometry()
    near = [neighborhood(factor, neighbors) for factor in factors]
    parts = classes(near[1], neighborhood(factors[2]+factors[3], neighbors))
    vertices = (1 << len(neighbors)) - 1
    n = len(factors)

    @lru_cache(maxsize=None)
    def extension(old, required):
        forbidden = 0
        for index in required:
            forbidden |= near[index]
        allowed = vertices & ~forbidden
        original = factors[old]
        new, receipt = optimize_factor(original, allowed, neighbors, parts)
        if args.two and new == original:
            return swap_two(original, allowed, neighbors, parts)
        return new, receipt

    best = None
    stats = {}
    for k, rows in enumerate(side_books(args.public, cert), 3):
        weights_of_mass = outer.sensitivity(config, str(k))
        if not any(weights_of_mass):
            continue
        universe = (1 << len(rows)) - 1
        columns = column_masks(rows, n)
        good = [[sum(bits[b] for b in range(n) if separation[a][b]) for a in range(n)]
                for bits in columns]
        proposed = 0
        for i, row in enumerate(rows):
            prefix = [universe ^ (1 << i)]
            for j, a in enumerate(row):
                prefix.append(prefix[-1] & ~good[j][a])
            suffix = universe
            for j in range(k - 1, -1, -1):
                old = row[j]
                other = prefix[j] & suffix
                suffix &= ~good[j][old]
                required = tuple(b for b, bit in enumerate(columns[j]) if bit & other)
                if any(not separation[old][b] for b in required):
                    raise ArithmeticError("public side row conflict")
                new, receipt = extension(old, required)
                if new == factors[old]:
                    continue
                proposed += 1
                q0, r0 = contributions(row, weights)
                q, r = contributions(row[:j] + [n] + row[j+1:], weights + [weight_of(new, parts)])
                if q < q0 or r < r0:
                    raise ArithmeticError("point class domination failed")
                score = (q - q0) * weights_of_mass[0] + (r - r0) * weights_of_mass[1]
                if score > 0 and (best is None or score > best[0]):
                    best = score, k, i, j, old, new, q-q0, r-r0, receipt
        stats[k] = proposed
        print(f"k={k} rows={len(rows)} positions={len(rows)*k} refinements={proposed} "
              f"cached_pairs={extension.cache_info().currsize}", flush=True)
    if best is None:
        print("No strict outer mass improvement.", flush=True)
        return
    _, k, i, j, old, new, dq, dr, receipt = best
    key = str(k)
    original_q, original_r = config[key]
    config[key] = original_q + dq, original_r + dr
    improved = outer.mass(config)
    if improved <= mass:
        raise ArithmeticError("mass did not increase")
    cert["factors"].append(new)
    cert["edits"][key] = [entry for entry in cert["edits"][key] if entry[:2] != [i, j]]
    cert["edits"][key].append([i, j, n])
    q, r = config[key]
    cert["sideCounts"][key] = [str(q + r), str(q)]
    cert["M"], cert["root"] = str(improved), root_floor(improved)
    args.output.write_text(json.dumps(cert, separators=(",", ":")) + "\n")
    result = dict(k=k, row=i, col=j, old=old, new=n, dq=dq, dr=dr, edit=receipt,
                  mass_delta=str(improved-mass), root=cert["root"], proposals=stats)
    args.receipt.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--public", type=Path, default=DEF_ART)
    parser.add_argument("--two", action="store_true")
    main(parser.parse_args())

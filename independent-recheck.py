"""Offline exact audit of the pinned Tao 9a 700-coordinate witnesses."""
import gzip
import hashlib
import json
import subprocess
import sys
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

PUBLIC_HEAD = "c46e51b3626e2715a30a9e473239b3e1e921883b"
CANDIDATE = Path(__file__).resolve().with_name("candidate.json")
CANDIDATE_SHA256 = "eaefb2bc29eaefaecb40877e1297457b8a734de0044e6d92bed2af91aa777bec"
BASE_LABELS = "BNADOHV"
FACTOR_LABELS = BASE_LABELS + "Z"
PORT_RELATION = {frozenset(pair) for pair in "BO BH BV NA ND NO NH NV AD AH DV".split()}
FLIP = str.maketrans("ADHV", "DAVH")


def pinned(path, repo, head):
    actual = (repo / path).read_bytes()
    expected = subprocess.check_output(["git", "-C", str(repo), "show", f"{head}:{path}"])
    assert actual == expected, path
    print(hashlib.sha256(actual).hexdigest(), path)
    return actual


def load_json(raw):
    def unique_object(items):
        result = dict(items)
        assert len(items) == len(result), items
        return result

    return json.loads(raw, object_pairs_hook=unique_object)


def vertex(value):
    assert type(value) is int and 0 <= value < 7**5, value
    return tuple(value // (7**i) % 7 for i in range(5))


@lru_cache(None)
def ball(word):
    return set(product(*[[(x - 1) % 7, x, (x + 1) % 7] for x in word]))


def neighborhood(points):
    return set().union(*(ball(point) for point in points))


def points(values):
    result = {vertex(value) for value in values}
    assert len(result) == len(values), "duplicate physical point"
    return result


def base_factors(seed):
    main, auxiliary = points(seed["I0"]), points(seed["X"])
    for code in (main, auxiliary):
        assert all(len(ball(x) & code) == 1 for x in code)
    private = [(vertex(x), vertex(y)) for x, y in seed["private_pairs"]]
    o = {x for x, _ in private}
    h, v = points(seed["PH"]), points(seed["PV"])
    assert len(private) == len(o) == len(h) == len(v) == 8
    assert not h & v and h | v == {x for pair in private for x in pair}
    for x, y in private:
        assert (x in h) != (y in h)
        assert ball(y) & main == {x}
    d, a = auxiliary & neighborhood(h), auxiliary & neighborhood(v)
    assert not d & a
    n = auxiliary - a - d
    z = (n - points([4092, 15643])) | points([6494, 15685])
    return [main - o, n, a, d, o, h, v, z]


def covers_rows(rows, compatible, label):
    # For each position and symbol, mark rows that it separates at that position.
    by_position = []
    for column in zip(*rows):
        masks = defaultdict(int)
        for index, symbol in enumerate(column):
            masks[symbol] |= 1 << index
        by_position.append({
            symbol: sum(mask for other, mask in masks.items() if compatible(symbol, other))
            for symbol in masks
        })
    all_rows = (1 << len(rows)) - 1
    for index, row in enumerate(rows):
        separated = 0
        for symbol, masks in zip(row, by_position):
            separated |= masks[symbol]
        missing = (all_rows ^ (1 << index)) & ~separated
        assert not missing, (label, index, (missing & -missing).bit_length() - 1)
    return comb(len(rows), 2)


def ten_dimensional_book(base, exchange_text, near, separates):
    def transform(x):
        a, b, c, d, e = x
        return ((2 - b) % 7, d, a, (2 - c) % 7, e)

    labels = dict(zip(FACTOR_LABELS, range(len(base))))
    rectangle_ids = [tuple(labels[c] for c in row) for row in "BB HD VA DV AH ON NO".split()]
    covers_rows(rectangle_ids, separates, "initial 10D book")
    transformed = [set(map(transform, factor)) for factor in base]
    words = set().union(*(set(product(transformed[a], transformed[b])) for a, b in rectangle_ids))
    assert len(words) == sum(len(base[a]) * len(base[b]) for a, b in rectangle_ids)
    removed, inserted = set(), set()
    for line in exchange_text.decode().splitlines():
        if line.startswith("#") or not line:
            continue
        sign, a, b = line.split()
        assert sign in ("-", "+")
        target = removed if sign == "-" else inserted
        pair = (vertex(int(a)), vertex(int(b)))
        assert pair not in target
        target.add(pair)
    assert len(removed) == len(inserted) == 272 and removed <= words
    words.difference_update(removed)
    fibers = defaultdict(set)
    for x, y in words:
        fibers[x].add(y)
    for x, y in inserted:
        for other_x in ball(x):
            assert not ball(y) & fibers.get(other_x, set()), (x, y)
        fibers[x].add(y)
    words.update(inserted)
    j = len(words)
    odd = near[2] | near[3]
    q = sum((x not in near[1] or y not in near[1]) and (x not in odd or y not in odd)
            for x, y in words)
    return j, q


def mask_histograms(factors, near):
    even, odd = near[1], near[2] | near[3]
    histograms = []
    for factor in factors:
        hist = [0, 0, 0, 0]
        for a, b, c, d, e in factor:
            image = a, (2 - c) % 7, e, b, (2 - d) % 7
            hist[int(image in even) + 2 * int(image in odd)] += 1
        histograms.append(hist)
    return histograms


def row_counts(row, histograms):
    # A mask stores every achievable parity. Multiplication uses XOR of parities.
    counts = [0, 1, 0, 0]
    for symbol in row:
        missing, even, odd, both = counts
        z, e, o, b = histograms[symbol]
        counts = [
            missing * (z + e + o + b) + (even + odd + both) * z,
            even * e + odd * o,
            even * o + odd * e,
            (even + odd) * b + both * (e + o + b),
        ]
    return sum(counts), counts[0] + counts[2]


def decode_books(source, cert, count):
    result = {}
    assert set(source) == set(cert["edits"]) == set(map(str, range(3, 10)))
    for key, book in source.items():
        width = int(key)
        assert all(len(row) == width for row in book), key
        decoded = [[FACTOR_LABELS.index(letter) for letter in row] for row in book]
        seen = set()
        for row, col, factor in cert["edits"][key]:
            assert all(type(item) is int for item in (row, col, factor))
            assert 0 <= row < len(book) and 0 <= col < width and 0 <= factor < count
            assert (row, col) not in seen, (width, row, col)
            seen.add((row, col))
            decoded[row][col] = factor
        result[width] = decoded
    return result


def evaluate_books(name, books, histograms, separates, book2, cert):
    counts = {2: book2}
    pairs = 0
    for width, rows in books.items():
        pairs += covers_rows(rows, separates, (name, width))
        totals = [row_counts(row, histograms) for row in rows]
        counts[width] = tuple(map(sum, zip(*totals)))
    assert {str(k): [str(j), str(q)] for k, (j, q) in counts.items()} == cert["sideCounts"], counts
    assert all(0 <= q <= j for j, q in counts.values())
    print(name, "side pairs", pairs, "J/Q", counts)
    return counts


def port_separates(a, b):
    return frozenset((a, b)) in PORT_RELATION


def rule_check(rules):
    for rule, width in (("S2a", 2), ("S3b", 3), ("K4a", 4)):
        groups = {"terminal": rules[rule]} if rule == "K4a" else rules[rule]
        for label, words in groups.items():
            assert all(len(word) == width and set(word) <= set(BASE_LABELS) for word in words)
            covers_rows(words, port_separates, (rule, label))
        if rule != "K4a":
            assert set(groups) == set(BASE_LABELS)
            for a, b in PORT_RELATION:
                for x, y in product(groups[a], groups[b]):
                    assert any(port_separates(c, d) for c, d in zip(x, y)), (rule, a, b, x, y)


def outer_data(data, rules, base_sizes, counts):
    # Expressions retain complete ordered operands. Frame equality allows only
    # the auxiliary choice to vary, per the LVfa construction.
    expressions, width, ordinary, frame, weight = [], {}, {}, {}, {}

    def add(expr):
        if expr in weight:
            return
        op, *params = expr
        if op == "b":
            width[expr], ordinary[expr], frame[expr] = 5, True, expr
            weight[expr] = dict(zip(BASE_LABELS, base_sizes))
            return
        left = params[0]
        if op == "f":
            width[expr], ordinary[expr] = width[left], ordinary[left]
            frame[expr] = ("f", frame[left])
            weight[expr] = {key: weight[left][key.translate(FLIP)] for key in BASE_LABELS}
            return
        right = params[1]
        width[expr] = width[left] + width[right]
        ordinary[expr] = op == "p" and ordinary[left] and ordinary[right]
        frame[expr] = ("p", left, right)
        wl, wr = weight[left], weight[right]
        result = {
            label: sum(wl[x] * wr[y] for x, y in words)
            for label, words in rules["S2a"].items()
        }
        if op == "h":
            source, hm, vm = params[2:]
            assert frame[source] == frame[left] and width[source] == width[left]
            ws = weight[source]
            assert width[left] % 5 == 0
            side_parts = []
            for mode in (hm, vm):
                if mode == "own":
                    side_parts.append((wl["N"], wl["A"] + wl["D"]))
                else:
                    assert mode == "flat" and ordinary[left]
                    j, q = counts[width[left] // 5]
                    side_parts.append((j - q, q))
            (h_near, h_far), (v_near, v_far) = side_parts
            result.update(
                N=ws["N"] * wr["N"] + h_far * wr["D"] + v_far * wr["A"],
                A=ws["A"] * wr["N"] + h_near * wr["D"],
                D=ws["D"] * wr["N"] + v_near * wr["A"],
            )
        assert all(value >= 0 for value in result.values())
        weight[expr] = result

    for instruction in data["nodes"]:
        op, *args = instruction
        index_count = {"b": 0, "p": 2, "h": 3, "f": 1}[op]
        assert len(args) == index_count + (2 if op == "h" else 0)
        for index in args[:index_count]:
            assert type(index) is int and 0 <= index < len(expressions)
        children = [expressions[index] for index in args[:index_count]]
        if op == "f" and children[0][0] == "f":
            expr = children[0][1]
        else:
            expr = (op, *children, *args[index_count:])
        add(expr)
        expressions.append(expr)

    realizations = []
    for refs in data["representations"]:
        assert all(type(i) is int and 0 <= i < len(expressions) for i in refs)
        operands = tuple(expressions[i] for i in refs)
        if len(operands) == 1:
            expr, = operands
        else:
            assert tuple(width[operand] for operand in operands) == (40, 80, 55)
            expr = ("S3b", *operands)
            width[expr] = sum(width[operand] for operand in operands)
            weight[expr] = {
                label: sum(prod(weight[operand][char] for operand, char in zip(operands, row))
                           for row in rows)
                for label, rows in rules["S3b"].items()
            }
        realizations.append(expr)

    tokens = []
    token_weights = []
    for realization, label in data["tokens"]:
        assert type(realization) is int and 0 <= realization < len(realizations)
        expr = realizations[realization]
        tokens.append((expr, label))
        token_weights.append(weight[expr][label])
    assert all(value > 0 for value in token_weights)

    @lru_cache(None)
    def separate(x, a, y, b):
        if not port_separates(a, b):
            return False
        if x == y:
            return True
        if x not in frame or y not in frame or frame[x] != frame[y]:
            return False
        if a in "BOHV" or b in "BOHV":
            return True
        if x[0] == y[0] == "f":
            return separate(x[1], a.translate(FLIP), y[1], b.translate(FLIP))
        # The common product frame fixes both operands, including their orientation.
        # Shared right fibres must use opposite pieces of the same left side code.
        assert x[0] in "ph" and y[0] in "ph" and x[1:3] == y[1:3]
        xs, xh, xv = x[3:] if x[0] == "h" else (x[1], "own", "own")
        ys, yh, yv = y[3:] if y[0] == "h" else (y[1], "own", "own")
        a_and_b = frozenset((a, b))
        if a_and_b == {"N", "A"} and xh != yh:
            return False
        if a_and_b == {"N", "D"} and xv != yv:
            return False
        return separate(xs, a, ys, b)

    matrix = [[separate(*first, *second) for second in tokens] for first in tokens]
    assert all(matrix[i][j] == matrix[j][i] for i in range(len(tokens)) for j in range(len(tokens)))
    rectangles = []
    assert all(len(parent) == 8 for parent in data["parents"])
    assert all(len(tail) == 3 for tail in data["tail_triples"])
    for *prefix, template in data["parents"]:
        assert type(template) is int and 0 <= template < len(data["templates"])
        for tail in data["templates"][template]:
            assert type(tail) is int and 0 <= tail < len(data["tail_triples"])
            row = prefix + data["tail_triples"][tail]
            assert all(type(token) is int and 0 <= token < len(tokens) for token in row)
            assert tuple(width[tokens[token][0]] for token in row) == (40, 80, 55, 40, 80, 55, 175, 40, 80, 55)
            rectangles.append(row)
    mass = sum(prod(token_weights[token] for token in row) for row in rectangles)
    return mass, rectangles, matrix


def root_interval(mass, digits):
    scale = 10**digits
    total = mass * scale**700
    lo, hi = 3 * scale, 4 * scale
    assert lo**700 < total < hi**700
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid**700 < total:
            lo = mid
        else:
            hi = mid
    assert lo**700 < total < hi**700
    return lo, hi


def decimal(value, digits):
    integer, fraction = divmod(value, 10**digits)
    return f"{integer}.{fraction:0{digits}d}"


def run(public):
    raw = CANDIDATE.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == CANDIDATE_SHA256
    local = load_json(raw)
    published = load_json(pinned(Path(public.name) / "candidate_cert.json", public.parent, PUBLIC_HEAD))
    data = {}
    names = ["bpz_seed.json", "rules.json", "side_codes.json.gz", "rectangles.json.gz",
             "claim.json", "exchanges.txt"]
    for name in names:
        raw = pinned(Path(public.name) / "upstream" / "data" / name, public.parent, PUBLIC_HEAD)
        if name.endswith(".gz"):
            raw = gzip.decompress(raw)
        data[name] = raw if name.endswith(".txt") else load_json(raw)

    schema = {"format", "dimension", "upstreamCommit", "baseline", "M", "root", "sideCounts", "factors", "edits"}
    for cert in (published, local):
        assert set(cert) == schema
        assert cert["format"] == "c7-lvfa-refinement-700-v1" and cert["dimension"] == 700
        assert cert["upstreamCommit"] == "49bbfc1cb79f2ab570b1b6644fefd1facd610851"
    for key in schema - {"M", "root", "sideCounts", "edits"}:
        assert local[key] == published[key], key

    base = base_factors(data["bpz_seed.json"])
    factors = base + [points(values) for values in local["factors"]]
    assert len(factors) == 25
    near = list(map(neighborhood, factors))
    for i, factor in enumerate(factors):
        assert factor and all(len(ball(x) & factor) == 1 for x in factor), i
    print("factor pairs", sum(comb(len(factor), 2) for factor in factors))

    cross = [[not (nb & factor) for factor in factors] for nb in near]
    assert all(cross[i][j] == cross[j][i] for i in range(len(factors)) for j in range(len(factors)))
    for i, j in combinations(range(len(BASE_LABELS)), 2):
        a, b = BASE_LABELS[i], BASE_LABELS[j]
        assert not port_separates(a, b) or cross[i][j], (a, b)
    separates = lambda a, b: cross[a][b]
    book2 = ten_dimensional_book(base, data["exchanges.txt"], near, separates)
    histograms = mask_histograms(factors, near)
    source = data["side_codes.json.gz"]
    public_books = decode_books(source, published, len(factors))
    local_books = decode_books(source, local, len(factors))
    for k, rows in local_books.items():
        per_row = [sum(a != b for a, b in zip(old, new))
                   for old, new in zip(public_books[k], rows)]
        print("width", k, "rows", len(rows), "changed rows", sum(n > 0 for n in per_row),
              "changed cells", sum(per_row), "row pairs", comb(len(rows), 2))

    public_counts = evaluate_books("PR573", public_books, histograms, separates, book2, published)
    local_counts = evaluate_books("candidate", local_books, histograms, separates, book2, local)
    rules = data["rules.json"]
    rule_check(rules)
    base_sizes = list(map(len, base[:len(BASE_LABELS)]))
    public_mass, public_rects, public_cross = outer_data(data["rectangles.json.gz"], rules, base_sizes, public_counts)
    local_mass, local_rects, local_cross = outer_data(data["rectangles.json.gz"], rules, base_sizes, local_counts)
    assert len(local_rects) == 22001 and local_rects == public_rects and local_cross == public_cross
    outer_pairs = covers_rows(local_rects, lambda a, b: local_cross[a][b], "700D rectangles")
    print("outer rectangles", len(local_rects), "full outer pairs", outer_pairs)

    main_mass = int(published["baseline"])
    assert local_mass > public_mass > main_mass > int(data["claim.json"]["M"])
    for name, mass, cert in (("main", main_mass, {"root": "3.258840743626256307481363428131"}),
                             ("PR573", public_mass, published), ("candidate", local_mass, local)):
        if "M" in cert:
            assert str(mass) == cert["M"]
        interval30 = root_interval(mass, 30)
        assert decimal(interval30[0], 30) == cert["root"]
        interval45 = root_interval(mass, 45)
        print(name, "M", mass)
        print(name, "open rate intervals", tuple(decimal(x, 30) for x in interval30),
              tuple(decimal(x, 45) for x in interval45))
    print("candidate - PR573", local_mass - public_mass)
    print("candidate - main", local_mass - main_mass)
    a, b = root_interval(local_mass, 45), root_interval(public_mass, 45)
    print("candidate - PR573 open rate gap",
          decimal(a[0] - b[1], 45), decimal(a[1] - b[0], 45))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O to keep the mathematical checks enabled")
    run(Path(sys.argv[1]).resolve())

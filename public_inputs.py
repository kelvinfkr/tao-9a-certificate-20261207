"""Read the pinned public C7 witness and reconstruct the finite geometry."""

from functools import lru_cache
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path


DEF_ART = Path("repo/19-shannon-capacity-c7")
PINS = {
    "candidate_cert.json": "3aa1f36224fde842e3fcc11080e424b014ba68ab3d62e0e1eefe14c721a5b854",
    "upstream/data/bpz_seed.json": "fc10630c2b33803fbac4987fb3d195cfa0c7af308e1cc46a66a0f39e74fdc5e8",
    "upstream/data/rules.json": "074adea9b28907e5a14cb40a1f7f34509e6c0a99d103ad915cd8c6044e479e80",
    "upstream/data/rectangles.json.gz": "3ce42a57757da666b9ed07b705b023d28907be6bf02f97636f247e7f3092055c",
    "upstream/data/side_codes.json.gz": "f2ea7024449d3ead04400230b39c5fbca54c667844a1a52c4d360a3e3e392db1",
}
L = "BNADOHVZ"
ALPHA = "BNADOHV"
FLIP = dict(zip("ADHV", "DAVH"))
POWERS = tuple(7 ** i for i in range(5))
N = 7 ** 5


def load_json(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def check_pins(art):
    for name, expected in PINS.items():
        if hashlib.sha256((art / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"bad public input SHA-256 for {name}")


def encode(coords):
    return sum(digit * power for digit, power in zip(coords, POWERS))


@lru_cache(maxsize=1)
def geometry():
    result = [0] * N
    for digits in product(range(7), repeat=5):
        shifts = [((x - 1) % 7, x, (x + 1) % 7) for x in digits]
        result[encode(digits)] = sum(1 << encode(p) for p in product(*shifts))
    return result


def neighborhood(vertices, neighbors):
    mask = 0
    for index in vertices:
        mask |= neighbors[index]
    return mask


def classes(near_n, near_odd):
    parts = [0] * 4
    for a, b, c, d, e in product(range(7), repeat=5):
        index = encode((a,b,c,d,e))
        t = encode((a,(2 - c) % 7,e,b,(2 - d) % 7))
        klass = ((near_n >> t) & 1) + 2 * ((near_odd >> t) & 1)
        parts[klass] |= 1 << index
    return parts


def weight_of(factor, parts):
    z, e, o, t = [sum((part >> p) & 1 for p in factor) for part in parts]
    return z+e+o+t, e+o+t, e+o, e-o


def build_factors(art):
    cert = load_json(art / "candidate_cert.json")
    seeds = load_json(art / "upstream/data/bpz_seed.json")
    neighbors = geometry()
    near_h = neighborhood(seeds["PH"], neighbors)
    near_v = neighborhood(seeds["PV"], neighbors)
    pmask = lambda pts: sum(1 << x for x in pts)
    removed = {p[0] for p in seeds["private_pairs"]}
    b = [p for p in seeds["I0"] if p not in removed]
    n = [p for p in seeds["X"] if not (1 << p) & (near_h | near_v)]
    a = [p for p in seeds["X"] if (1 << p) & near_v]
    d = [p for p in seeds["X"] if (1 << p) & near_h]
    z = [p for p in n if p not in (4092, 15643)] + [6494, 15685]
    all_factors = [b, n, a, d, sorted(removed), seeds["PH"], seeds["PV"], z] + cert["factors"]
    for points in all_factors:
        seen = 0
        for p in points:
            if not 0 <= p < N or (seen >> p) & 1:
                raise ValueError("nonindependent finite factor")
            seen |= neighbors[p]
    near = [neighborhood(f, neighbors) for f in all_factors]
    point_masks = [pmask(f) for f in all_factors]
    sep = [[not bool(u & v) for v in point_masks] for u in near]
    types = classes(near[1], neighborhood(a + d, neighbors))
    weights = [weight_of(f, types) for f in all_factors]
    points = sum(len(f) * (len(f) - 1) // 2 for f in all_factors)
    return cert, all_factors, sep, weights, points

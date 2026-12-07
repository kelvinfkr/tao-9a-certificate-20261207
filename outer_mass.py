"""Exact outer mass of the pinned C7 decomposition for a given side-book count."""

import math

from public_inputs import ALPHA, FLIP, load_json


class OuterMass:
    def __init__(self, art):
        self.rect = load_json(art / "upstream/data/rectangles.json.gz")
        self.rules = load_json(art / "upstream/data/rules.json")

    def mass(self, counts):
        rect = self.rect
        nodes = []

        def weight(rule, items):
            return {label: sum(math.prod(node[letter] for node, letter in zip(items, word))
                               for word in self.rules[rule][label]) for label in ALPHA}

        for entry in rect["nodes"]:
            kind = entry[0]
            if kind == "b":
                nodes.append((5, dict(zip(ALPHA, [359, 322, 19, 26, 8, 8, 8]))))
                continue
            if kind == "f":
                width, values = nodes[entry[1]]
                nodes.append((width, {label: values[FLIP.get(label, label)] for label in ALPHA}))
                continue
            a_width, a = nodes[entry[1]]
            b_width, b = nodes[entry[2]]
            values = weight("S2a", [a, b])
            if kind == "h":
                _, x = nodes[entry[3]]
                own = (a["A"] + a["D"], a["N"])
                flat = counts[str(a_width // 5)] if "flat" in entry[4:] else None
                (qh, rh), (qv, rv) = [own if style == "own" else flat for style in entry[4:]]
                values["N"] = x["N"] * b["N"] + qh * b["D"] + qv * b["A"]
                values["A"] = x["A"] * b["N"] + rh * b["D"]
                values["D"] = x["D"] * b["N"] + rv * b["A"]
            nodes.append((a_width + b_width, values))
        reps = [nodes[rep[0]][1] if len(rep) == 1 else
                weight("S3b", [nodes[i][1] for i in rep]) for rep in rect["representations"]]
        ports = [reps[i][label] for i, label in rect["tokens"]]
        if min(ports) <= 0:
            raise ArithmeticError("a used token became empty")
        tail_weights = [math.prod(ports[a] for a in t) for t in rect["tail_triples"]]
        templates = [sum(tail_weights[t] for t in ts) for ts in rect["templates"]]
        return sum(math.prod(ports[a] for a in parent[:7]) * templates[parent[7]]
                   for parent in rect["parents"])

    def sensitivity(self, config, k):
        mass = self.mass(config)
        q, r = config[k]
        return (self.mass(dict(config, **{k: (q + 1, r)})) - mass,
                self.mass(dict(config, **{k: (q, r + 1)})) - mass)

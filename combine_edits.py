"""Compare exact outer masses for compatible edits in disjoint side books."""

import argparse
from itertools import product
import json
from pathlib import Path

from local_extend import root_floor
from outer_mass import OuterMass
from public_inputs import DEF_ART, check_pins


def config_of(cert):
    return {k: (int(q), int(j)-int(q)) for k, (j, q) in cert["sideCounts"].items()}


def main(public, output, receipt, fragments):
    check_pins(public)
    base = json.loads((public/"candidate_cert.json").read_bytes())
    baseline = config_of(base)
    outer = OuterMass(public)
    original_mass = outer.mass(baseline)
    assert original_mass == int(base["M"])
    options = {}
    for fname in fragments:
        c = json.loads(fname.read_bytes())
        if c["factors"] != base["factors"] or outer.mass(config_of(c)) != int(c["M"]):
            raise ValueError(f"invalid alternative {fname}")
        for k, counts in c["sideCounts"].items():
            if counts == base["sideCounts"][k]:
                continue
            options.setdefault(k, []).append(c)
    best_mass = original_mass
    best = {}
    for choices in product(*([None] + candidates for candidates in options.values())):
        selected = {k: c for k, c in zip(options, choices) if c is not None}
        conf = dict(baseline)
        conf.update({k: config_of(c)[k] for k, c in selected.items()})
        mass = outer.mass(conf)
        if mass > best_mass:
            best_mass, best = mass, selected
    if not best:
        raise ArithmeticError("no strict exact mass improvement")
    selected = {}
    for k, candidate in best.items():
        before = {tuple(e[:2]):e[2] for e in base["edits"][k]}
        after = {tuple(e[:2]):e[2] for e in candidate["edits"][k]}
        edits = [[*pos,before.get(pos),after.get(pos)] for pos in sorted(before.keys()|after.keys())
                 if before.get(pos)!=after.get(pos)]
        selected[k] = {"edits":edits,"from":base["sideCounts"][k],"to":candidate["sideCounts"][k]}
        base["edits"][k] = candidate["edits"][k]
        base["sideCounts"][k] = candidate["sideCounts"][k]
    public_root = base["root"]
    base["M"],base["root"] = str(best_mass),root_floor(best_mass)
    output.write_text(json.dumps(base,separators=(",",":"))+"\n")
    result = dict(selected=selected, baseline_root=public_root, root=base["root"],
                  mass_gain=str(best_mass-original_mass))
    receipt.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O to preserve exact consistency checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("receipt",type=Path)
    parser.add_argument("fragments",type=Path,nargs="+")
    parser.add_argument("--public",type=Path,default=DEF_ART)
    args=parser.parse_args()
    main(args.public,args.output,args.receipt,args.fragments)

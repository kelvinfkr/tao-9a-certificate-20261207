# Exact two-coordinate refinement of the 700-coordinate C7 witness

Kairui Feng (SII; Tongji University)

Starting from [LaVerdi’s open #573](https://github.com/teorth/optimizationproblems/pull/573), a simultaneous two-coordinate edit can preserve side-book separation even when either edit alone cannot. The integer mass reconstruction accepted changes to 182 entries of 90 rows in widths 7, 8 and 9. All 25 physical factors and 22,001 outer rectangles are inherited from the pinned input, as are the product rules.

The exact mass comparison yields a strict lower bound $3.258840745097657012703689199287$ for $\Theta(C_7)$, more than $5.57403536080367\times10^{-12}$ above the exact 700th root of the prior witness. The public Python replay verifies 110,168,669 side pairs, 430,242 factor pairs, and 379,320 outer checks. Its four negative controls all reject.

```sh
# PUBLIC is the pinned 19-shannon-capacity-c7 input directory.
for k in 7 8 9; do
    python3 two_col.py "single-$k.json" --public "$PUBLIC" --single --min-width "$k" --max-width "$k"
done
python3 two_col.py greedy.json --public "$PUBLIC"
python3 combine_edits.py seed.json seed-selection.json single-7.json single-8.json single-9.json greedy.json --public "$PUBLIC"
python3 two_col.py replay-candidate.json --public "$PUBLIC" --initial seed.json --min-width 7
cmp replay-candidate.json candidate.json
python3 "$PUBLIC/verify.py" --cert "$PWD/candidate.json"
```

The prior witness and all public input bytes are credited in the [pinned LaVerdi input](https://github.com/alexanderlvdi/baku-verified-results/tree/c46e51b3626e2715a30a9e473239b3e1e921883b/19-shannon-capacity-c7) and [public_inputs.py](public_inputs.py). This search and its write-up used OpenAI Codex.

The [independent replay](independent-recheck.py) reconstructs the exact factors, side counts, and the outer rectangles. It checks all 242,011,000 outer-rectangle pairs. From this repository run `python3 independent-recheck.py "$PUBLIC"` with the pinned public Git checkout.

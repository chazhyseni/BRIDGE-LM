"""Train the combiners that ship with the package on all development species and write them as plain arrays.
usage: export_combiners.py OUT NAME=TARGET:VARIANT [...]   e.g. tss-genes=tss:ft2+geo
The training tiles carry scores of detectors that did not see the tile's species (held-out folds); a scan
feeds the combiner the scores of the shipped detectors, which is how the sealed species were scored."""

import sys
from pathlib import Path

import leval as L
import lstack

from bridge.combine import Combiner, Trees

DETECTORS = {f"ft {f}": [f"{f}-generator-ft", f] for f in lstack.FEATURES}
out = Path(sys.argv[1])
for item in sys.argv[2:]:
    name, spec = item.split("=")
    target, variant = spec.split(":")
    _, names, _ = lstack.table(L.SPECIES[0], variant)
    columns = names[: len(names) // 2]
    species = [s for s in L.SPECIES if target in L.Lattice(s).y]
    meta = {
        "name": name,
        "target": {"tss": "tss", "open": "open_chromatin", "enh": "enhancer"}[target],
        "variant": variant,
        "tile_bp": 500,
        "species": species,
        "detectors": {c: d for c, d in DETECTORS.items() if c in columns},
        "model": "HistGradientBoostingClassifier, three seeds averaged",
    }
    Combiner(columns, [Trees.from_sklearn(lstack.fit(target, variant, None, seed)) for seed in range(3)], meta).save(
        out / name
    )
    print(name, target, variant, len(columns), "columns,", len(species), "species", flush=True)

"""Convert published sparse modulus-four states to the search's dense ray format."""
from argparse import ArgumentParser
import json
from pathlib import Path

from verify import sparse_supports


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("target",type=Path)
    args = p.parse_args()
    source = json.loads(args.source.read_text())
    residues,supports = sparse_supports(source["states"],4)
    native = {
        "provenance": "Exact conversion of " + args.source.name,
        "eta": source["eta"],
        "nu": str(source["m"]),
        "modulus": 4,
        "residues": residues,
        "weights": source["weights"],
        "integer_amplitudes": [[support.get(n,0) for n in range(r,max(support)+1,4)]
                               for r,support in zip(residues,supports)],
        "output_cutoff": source["cutoff_M"],
    }
    args.target.write_text(json.dumps(native,indent=2)+"\n")


if __name__=="__main__":
    main()

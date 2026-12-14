"""Check cfh.mapping.maxentscan against the original MaxEntScan Perl scripts.

uv run python scripts/maxentscan_parity.py --perl-dir <MaxEntScan maxent/ dir> --out <dir>

``--perl-dir`` is the ``maxent/`` directory of the maxentpy source tree (the
Burge lab's ``score5.pl``, ``score3.pl``, ``me2x5`` and ``splicemodels/``).
Scores 2,000 seeded random donors and acceptors plus the upstream example
files, and writes ``maxentscan_parity.tsv`` and ``maxentscan_parity.json``.
Perl prints two decimals, so agreement means equal after rounding to 0.01.
"""

from __future__ import annotations

import argparse
import json
import random
import subprocess
from pathlib import Path

from cfh.mapping.maxentscan import score3, score5

SEED = 20261203
COUNT = 2000


def perl_scores(perl_dir: Path, script: str, sequences: list[str], scratch: Path) -> list[str]:
    scratch.write_text("".join(f"{s}\n" for s in sequences))
    output = subprocess.run(
        ["perl", script, str(scratch.resolve())],
        cwd=perl_dir,
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    return [line.split("\t")[1] for line in output.splitlines()]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--perl-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rng = random.Random(SEED)

    def random_site(length: int, consensus_at: int, consensus: str) -> str:
        bases = [rng.choice("ACGT") for _ in range(length)]
        # Half the sites carry the canonical dinucleotide, half are random.
        if rng.random() < 0.5:
            bases[consensus_at : consensus_at + 2] = consensus
        return "".join(bases)

    donors = [random_site(9, 3, "GT") for _ in range(COUNT)]
    donors += [line for line in (args.perl_dir / "test5").read_text().split() if line]
    acceptors = [random_site(23, 18, "AG") for _ in range(COUNT)]
    acceptors += [line for line in (args.perl_dir / "test3").read_text().split() if line]
    scratch = args.out / ".parity_input.txt"
    rows = []
    for kind, script, sequences, scorer in (
        ("donor", "score5.pl", donors, score5),
        ("acceptor", "score3.pl", acceptors, score3),
    ):
        perl = perl_scores(args.perl_dir, script, sequences, scratch)
        for sequence, expected in zip(sequences, perl):
            value = scorer(sequence)
            observed = "NA" if value is None else f"{value:.2f}"
            rows.append((kind, sequence, expected, observed, expected == observed))
    scratch.unlink()
    with (args.out / "maxentscan_parity.tsv").open("w") as handle:
        handle.write("kind\tsequence\tperl\tpython\tagree\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")
    summary = {
        "seed": SEED,
        "random_sites_per_kind": COUNT,
        "sites_compared": len(rows),
        "agree": sum(r[4] for r in rows),
        "disagree": sum(not r[4] for r in rows),
        "by_kind": {
            kind: {
                "compared": sum(r[0] == kind for r in rows),
                "agree": sum(r[0] == kind and r[4] for r in rows),
            }
            for kind in ("donor", "acceptor")
        },
    }
    (args.out / "maxentscan_parity.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()

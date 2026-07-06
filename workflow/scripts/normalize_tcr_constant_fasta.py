#!/usr/bin/env python3
"""Normalize and concatenate IMGT TCR constant FASTA files.

- Ensures records are properly separated even when input files miss trailing newlines.
- Simplifies headers from IMGT metadata to: <GENE*ALLELE>_<EXON>
- Uppercases and strips whitespace from sequence lines.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable


def parse_fasta(path: Path):
    header = None
    seq_parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
    if header is not None:
        yield header, "".join(seq_parts)


def simplify_header(imgt_header: str) -> str:
    parts = imgt_header.split("|")
    gene = parts[1] if len(parts) > 1 and parts[1] else parts[0]
    exon = parts[4] if len(parts) > 4 and parts[4] else "SEG"
    return f"{gene}_{exon}"


def write_normalized(inputs: Iterable[Path], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as out:
        for in_path in inputs:
            for header, seq in parse_fasta(in_path):
                out.write(f">{simplify_header(header)}\n")
                out.write(f"{seq.upper()}\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    parser.add_argument("inputs", nargs="+")
    args = parser.parse_args()

    input_paths = [Path(p) for p in args.inputs]
    output_path = Path(args.output)
    write_normalized(input_paths, output_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

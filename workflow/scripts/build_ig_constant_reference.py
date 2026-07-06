#!/usr/bin/env python3
"""Build an IG constant FASTA for IgBlast.

Keeps heavy-chain constants from custom OGRDB IGHC and adds
light-chain constants (IGK/IGL) from baseline IMGT.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--custom-ighc", required=True)
    parser.add_argument("--imgt-igc", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def canonical_id(record_id: str) -> str:
    return record_id.split("_", 1)[0]


def main() -> None:
    args = parse_args()
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    records: dict[str, SeqRecord] = {}

    for rec in SeqIO.parse(args.custom_ighc, "fasta"):
        if not rec.id.startswith("IGH"):
            continue
        rid = canonical_id(rec.id)
        if rid not in records:
            records[rid] = SeqRecord(rec.seq, id=rid, description="")

    for rec in SeqIO.parse(args.imgt_igc, "fasta"):
        if not rec.id.startswith(("IGK", "IGL")):
            continue
        rid = canonical_id(rec.id)
        if rid not in records:
            records[rid] = SeqRecord(rec.seq, id=rid, description="")

    with out_path.open("w", encoding="utf-8") as handle:
        SeqIO.write([records[k] for k in sorted(records)], handle, "fasta")


if __name__ == "__main__":
    main()

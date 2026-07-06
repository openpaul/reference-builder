#!/usr/bin/env python3
"""Lift IMGT gapped coordinates onto ungapped query sequences.

Given:
- an input FASTA of ungapped query V-gene sequences (e.g. Karolinska)
- a gapped template FASTA in IMGT space

For each query record, this script aligns query to a matched template (Biopython
PairwiseAligner global alignment) and projects the query residues onto the template's
existing gapped coordinates.
"""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import List, Sequence, Tuple

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


@dataclass
class AlignmentConfig:
    match: float = 2.0
    mismatch: float = -3.0
    gap_open: float = -20.0
    gap_extend: float = -0.5


def make_aligner(cfg: AlignmentConfig) -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = cfg.match
    aligner.mismatch_score = cfg.mismatch
    aligner.open_gap_score = cfg.gap_open
    aligner.extend_gap_score = cfg.gap_extend
    aligner.target_end_gap_score = 0.0
    aligner.query_end_gap_score = 0.0
    return aligner


def alignment_to_strings(aln, target: str, query: str) -> Tuple[str, str]:
    """Expand PairwiseAligner coordinates into aligned strings with '-'."""
    t_parts: List[str] = []
    q_parts: List[str] = []
    coords = aln.coordinates

    for i in range(coords.shape[1] - 1):
        t0, t1 = int(coords[0, i]), int(coords[0, i + 1])
        q0, q1 = int(coords[1, i]), int(coords[1, i + 1])
        dt = t1 - t0
        dq = q1 - q0

        if dt > 0 and dq > 0:
            t_parts.append(target[t0:t1])
            q_parts.append(query[q0:q1])
        elif dt > 0:
            t_parts.append(target[t0:t1])
            q_parts.append("-" * dt)
        elif dq > 0:
            t_parts.append("-" * dq)
            q_parts.append(query[q0:q1])

    return "".join(t_parts), "".join(q_parts)


def ungap(seq: str) -> str:
    return seq.replace("-", "")


def choose_template(
    query: SeqRecord,
    templates: Sequence[SeqRecord],
    cfg: AlignmentConfig,
) -> SeqRecord:
    """Pick the best template for a query using alignment score only."""
    candidates = list(templates)

    qseq = str(query.seq).upper()
    aligner = make_aligner(cfg)
    best = None
    best_score = float("-inf")
    for t in candidates:
        tseq = ungap(str(t.seq).upper())
        score = aligner.score(tseq, qseq)
        if score > best_score:
            best_score = score
            best = t

    if best is None:
        raise RuntimeError(f"No usable template alignment for query: {query.id}")
    return best


def project_query_to_template_gaps(
    query_ungapped: str,
    template_gapped: str,
    cfg: AlignmentConfig,
) -> Tuple[str, int, int]:
    """Project query residues onto template-gapped coordinate space.

    Returns:
    - projected sequence in template-gapped space
    - number of query insertions relative to template (not emitted)
    - number of template residues missing in query (emitted as .)
    """
    template_ungapped = ungap(template_gapped)
    aligner = make_aligner(cfg)
    alignments = aligner.align(template_ungapped, query_ungapped)
    if len(alignments) == 0:
        raise RuntimeError("Alignment failed")

    a_t, a_q = alignment_to_strings(alignments[0], template_ungapped, query_ungapped)

    mapped_residues: List[str] = []
    query_insertions = 0
    template_missing = 0

    for t_char, q_char in zip(a_t, a_q):
        if t_char == "-":
            if q_char != "-":
                query_insertions += 1
            continue
        if q_char == "-":
            mapped_residues.append(".")
            template_missing += 1
        else:
            mapped_residues.append(q_char)

    expected = len(template_ungapped)
    if len(mapped_residues) != expected:
        raise RuntimeError(
            f"Projection length mismatch: got {len(mapped_residues)}, expected {expected}"
        )

    out_chars: List[str] = []
    i = 0
    for ch in template_gapped:
        if ch == "-":
            out_chars.append("-")
        else:
            out_chars.append(mapped_residues[i])
            i += 1

    return "".join(out_chars), query_insertions, template_missing


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Ungapped input FASTA")
    parser.add_argument("--gapped", required=True, help="Gapped template FASTA")
    parser.add_argument("--output", required=True, help="Output FASTA path")
    parser.add_argument("--match", type=float, default=2.0)
    parser.add_argument("--mismatch", type=float, default=-3.0)
    parser.add_argument("--gap-open", type=float, default=-20.0)
    parser.add_argument("--gap-extend", type=float, default=-0.5)
    args = parser.parse_args()

    cfg = AlignmentConfig(
        match=args.match,
        mismatch=args.mismatch,
        gap_open=args.gap_open,
        gap_extend=args.gap_extend,
    )

    input_records = list(SeqIO.parse(args.input, "fasta"))
    template_records = list(SeqIO.parse(args.gapped, "fasta"))

    if not input_records:
        raise RuntimeError(f"No input sequences found in: {args.input}")
    if not template_records:
        raise RuntimeError(f"No template sequences found in: {args.gapped}")

    projected_records: List[SeqRecord] = []
    total_insertions = 0
    total_missing = 0

    for q in input_records:
        template = choose_template(q, template_records, cfg)
        projected, ins, miss = project_query_to_template_gaps(
            query_ungapped=ungap(str(q.seq).upper()),
            template_gapped=str(template.seq).upper(),
            cfg=cfg,
        )
        total_insertions += ins
        total_missing += miss

        out = SeqRecord(
            seq=Seq(projected),
            id=q.id,
            description=q.description,
        )
        projected_records.append(out)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as handle:
        SeqIO.write(projected_records, handle, "fasta")

    print(
        (
            f"Wrote {len(projected_records)} gapped records to {args.output}. "
            f"Suppressed {total_insertions} query-insertion bases to preserve IMGT coordinates; "
            f"filled {total_missing} template positions with ."
        ),
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

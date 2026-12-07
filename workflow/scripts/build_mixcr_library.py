#!/usr/bin/env python3
"""Build a MiXCR (repseqio-format) V/D/J/C library from the assembled reference.

Inputs are the same FASTA files used for the IgBlast reference, so MiXCR sees
exactly the same alleles:

- V genes: IMGT-gapped FASTA. Anchor points are derived from fixed IMGT
  positions and projected onto the ungapped sequence.
- D genes: whole sequence (DBegin..DEnd).
- J genes: FR4Begin (= CDR3End) is placed after the conserved W/F codon of the
  [WF]G.G motif, found in whichever reading frame contains it.
- C genes: whole sequence treated as exon 1 (CBegin..CExon1End = CEnd).

MiXCR CDR3 includes the conserved Cys (V) and Trp/Phe (J), so CDR3Begin is the
start of the Cys104 codon and FR4Begin is the end of the W/F118 codon.

Outputs a JSON library with embedded sequences, plus a companion FASTA holding
the same ungapped sequences that the gene baseSequence URIs point to.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

# 0-based start positions in IMGT-gapped nucleotide coordinates.
# CDR3Begin is the Cys104 codon (nt 310-312, 1-based), not IMGT CDR3 (313).
IMGT_V_ANCHORS = {
    "FR1Begin": 0,
    "CDR1Begin": 78,
    "FR2Begin": 114,
    "CDR2Begin": 165,
    "FR3Begin": 195,
    "CDR3Begin": 309,
}
GAP_CHARS = ".-"
CHAINS = ("IGH", "IGK", "IGL", "TRA", "TRB", "TRG", "TRD")
J_MOTIFS = (re.compile(r"[WF]G.G"), re.compile(r"[WF]G"))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v-gapped", nargs="+", required=True)
    parser.add_argument("--d", nargs="+", required=True)
    parser.add_argument("--j", nargs="+", required=True)
    parser.add_argument("--c", nargs="+", required=True)
    parser.add_argument("--output-json", required=True)
    parser.add_argument("--output-fasta", required=True)
    parser.add_argument("--taxon-id", type=int, default=9606)
    parser.add_argument(
        "--species-names", nargs="+", default=["hs", "hsa", "HomoSapiens", "human"]
    )
    return parser.parse_args()


def warn(msg: str) -> None:
    print(f"WARNING: {msg}", file=sys.stderr)


def gene_name(record_id: str, gene_type: str) -> str:
    name = record_id.split("|")[1] if "|" in record_id else record_id
    if gene_type == "C":
        # Constant FASTAs may carry exon suffixes (e.g. TRBC1*01_EX1).
        name = name.split("_", 1)[0]
    return name


def chains_for(name: str) -> list[str]:
    chain = name[:3]
    if chain not in CHAINS:
        raise ValueError(f"Cannot infer chain from gene name {name!r}")
    chains = [chain]
    # TRAV/DV genes (e.g. TRAV14/DV4, TRAV29DV5) rearrange in both loci.
    if chain == "TRA" and "DV" in name[4:]:
        chains.append("TRD")
    return chains


def gapped_to_ungapped(gapped: str, pos: int) -> int | None:
    """Number of residues before gapped position `pos` (None if beyond end)."""
    if pos > len(gapped):
        return None
    return sum(1 for ch in gapped[:pos] if ch not in GAP_CHARS)


def v_anchors(name: str, gapped: str) -> tuple[str, dict[str, int]]:
    seq = "".join(ch for ch in gapped if ch not in GAP_CHARS).upper()
    anchors: dict[str, int] = {}
    for point, gpos in IMGT_V_ANCHORS.items():
        upos = gapped_to_ungapped(gapped, gpos)
        if upos is None or upos >= len(seq):
            warn(f"{name}: gapped sequence too short for {point}, omitted")
            continue
        anchors[point] = upos
    anchors["VEnd"] = len(seq)

    cdr3 = anchors.get("CDR3Begin")
    if cdr3 is not None:
        codon = seq[cdr3 : cdr3 + 3]
        if codon not in ("TGT", "TGC"):
            warn(f"{name}: codon at CDR3Begin is {codon!r}, not Cys")
    return seq, anchors


def j_anchors(name: str, seq: str) -> dict[str, int]:
    anchors = {"JBegin": 0, "FR4End": len(seq)}
    for motif in J_MOTIFS:
        hits = []
        for frame in range(3):
            sub = seq[frame:]
            sub = sub[: len(sub) - len(sub) % 3]
            aa = str(Seq(sub).translate())
            for m in motif.finditer(aa):
                hits.append(frame + 3 * m.start())
        if hits:
            # J genes are short; the conserved motif is the first hit.
            wf_start = min(hits)
            anchors["FR4Begin"] = wf_start + 3
            codon_aa = str(Seq(seq[wf_start : wf_start + 3]).translate())
            assert codon_aa in ("W", "F"), (name, codon_aa)
            return anchors
    warn(f"{name}: no W/F-G motif found, FR4Begin omitted")
    return anchors


def main() -> int:
    args = parse_args()

    genes: list[dict] = []
    sequences: dict[str, str] = {}
    seen: set[str] = set()
    counts: Counter[tuple[str, str]] = Counter()
    missing: dict[str, list[str]] = defaultdict(list)

    def add(name: str, gene_type: str, seq: str, anchors: dict[str, int]) -> None:
        if name in seen:
            warn(f"duplicate gene name {name}, keeping first")
            return
        if not seq:
            warn(f"{name}: empty sequence, skipped")
            return
        seen.add(name)
        sequences[name] = seq
        chains = chains_for(name)
        for chain in chains:
            counts[(chain, gene_type)] += 1
        required = {"V": "CDR3Begin", "J": "FR4Begin"}.get(gene_type)
        if required and required not in anchors:
            missing[required].append(name)
        genes.append(
            {
                "baseSequence": f"file://{Path(args.output_fasta).name}#{name}",
                "name": name,
                "geneType": gene_type,
                "isFunctional": True,
                "chains": chains,
                "anchorPoints": anchors,
            }
        )

    for path in args.v_gapped:
        for rec in SeqIO.parse(path, "fasta"):
            name = gene_name(rec.id, "V")
            seq, anchors = v_anchors(name, str(rec.seq))
            add(name, "V", seq, anchors)

    for path in args.d:
        for rec in SeqIO.parse(path, "fasta"):
            seq = str(rec.seq).upper()
            add(gene_name(rec.id, "D"), "D", seq, {"DBegin": 0, "DEnd": len(seq)})

    for path in args.j:
        for rec in SeqIO.parse(path, "fasta"):
            name = gene_name(rec.id, "J")
            seq = str(rec.seq).upper()
            add(name, "J", seq, j_anchors(name, seq))

    for path in args.c:
        for rec in SeqIO.parse(path, "fasta"):
            seq = str(rec.seq).upper()
            add(
                gene_name(rec.id, "C"),
                "C",
                seq,
                {"CBegin": 0, "CExon1End": len(seq), "CEnd": len(seq)},
            )

    library = [
        {
            "taxonId": args.taxon_id,
            "speciesNames": args.species_names,
            "genes": genes,
            "sequenceFragments": [
                {
                    "uri": gene["baseSequence"],
                    "range": {"from": 0, "to": len(sequences[gene["name"]])},
                    "sequence": sequences[gene["name"]],
                }
                for gene in genes
            ],
        }
    ]

    out_json = Path(args.output_json)
    out_fasta = Path(args.output_fasta)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    with out_json.open("w", encoding="utf-8") as handle:
        json.dump(library, handle, indent=1)
    with out_fasta.open("w", encoding="utf-8") as handle:
        for name, seq in sequences.items():
            handle.write(f">{name}\n{seq}\n")

    print("chain\tgeneType\tcount", file=sys.stderr)
    for (chain, gtype), n in sorted(counts.items()):
        print(f"{chain}\t{gtype}\t{n}", file=sys.stderr)
    for point, names in missing.items():
        warn(f"{len(names)} genes lack {point}: {', '.join(names)}")

    failed = [
        f"{chain}{gtype}"
        for chain in CHAINS
        for gtype in ("V", "J")
        if counts[(chain, gtype)] == 0
    ]
    if failed:
        print(f"ERROR: no genes for {', '.join(failed)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

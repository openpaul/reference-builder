#!/usr/bin/env python3
"""Build a master allele inventory and condensed overview tables.

Outputs:
- Master table: reference, locus, gene, allele, functional
- Gene-level overview
- Locus-level overview including deltas versus IMGT
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Iterable

import polars as pl
from Bio import SeqIO


LOCUS_ORDER = ["IGH", "IGL", "IGK", "TRA", "TRB", "TRG", "TRD"]
SEGMENT_ORDER = ["C", "V", "D", "J"]


def with_locus_sort_key(df: pl.DataFrame) -> pl.DataFrame:
    return df.with_columns(
        pl.col("locus")
        .replace_strict(LOCUS_ORDER, list(range(len(LOCUS_ORDER))), default=999)
        .alias("_locus_rank")
    )


def with_segment_sort_key(df: pl.DataFrame) -> pl.DataFrame:
    return df.with_columns(
        pl.col("segment")
        .replace_strict(SEGMENT_ORDER, list(range(len(SEGMENT_ORDER))), default=999)
        .alias("_segment_rank")
    )


def with_sort_keys(df: pl.DataFrame) -> pl.DataFrame:
    return with_segment_sort_key(with_locus_sort_key(df))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-master", required=True, help="Output CSV for master table"
    )
    parser.add_argument(
        "--out-gene-overview", required=True, help="Output CSV for gene-level overview"
    )
    parser.add_argument(
        "--out-locus-overview",
        required=True,
        help="Output CSV for locus-level overview",
    )
    parser.add_argument(
        "--out-segment-overview",
        required=True,
        help="Output CSV for locus+segment overview in long format",
    )
    parser.add_argument(
        "--out-segment-allele-comparison",
        required=True,
        help="Output CSV comparing allele counts across references by locus+segment",
    )
    parser.add_argument(
        "--out-segment-gene-comparison",
        required=True,
        help="Output CSV comparing gene counts across references by locus+segment",
    )
    parser.add_argument(
        "--imgt-fasta",
        nargs="+",
        required=True,
        help="Original IMGT FASTA files (typically from base dandelion sandbox)",
    )
    parser.add_argument(
        "--ogrdb-complete-fasta",
        nargs="+",
        required=True,
        help="OGRDB/AIRR complete FASTA files (non-gapped)",
    )
    parser.add_argument(
        "--ogrdb-complete-json",
        nargs="+",
        required=True,
        help="OGRDB/AIRR complete JSON files carrying functional status",
    )
    parser.add_argument(
        "--ogrdb-functional-fasta",
        nargs="+",
        required=True,
        help="OGRDB/AIRR functional subset FASTA files (non-gapped)",
    )
    parser.add_argument(
        "--karolinska-fasta",
        nargs="+",
        required=True,
        help="Karolinska TCR FASTA files (non-gapped)",
    )
    return parser.parse_args()


def functional_from_imgt_token(token: str | None) -> bool | None:
    if token is None:
        return None
    normalized = token.strip().upper().strip("()[]")
    if normalized == "F":
        return True
    if normalized in {"P", "ORF"}:
        return False
    return None


def parse_header(header: str) -> tuple[str | None, bool | None]:
    """Return (allele_label, functional) from a FASTA header-like string."""
    text = header[1:] if header.startswith(">") else header
    text = text.strip()

    if "|" in text:
        parts = text.split("|")
        allele = parts[1].strip() if len(parts) > 1 and parts[1].strip() else None
        functional = functional_from_imgt_token(parts[3] if len(parts) > 3 else None)
        return allele, functional

    allele = text.split()[0] if text else None
    return allele, None


def gene_from_allele(allele: str | None) -> str | None:
    if not allele:
        return None
    core = allele.split("_", 1)[0]
    gene = core.split("*", 1)[0]
    return gene or None


def locus_from_gene(gene: str | None) -> str | None:
    if not gene:
        return None
    if gene.startswith(("IGH", "IGK", "IGL")):
        return gene[:3]
    if gene.startswith(("TRA", "TRB", "TRD", "TRG")):
        return gene[:3]
    return None


def segment_from_gene(gene: str | None) -> str | None:
    if not gene:
        return None

    if gene.startswith(("IGHV", "IGKV", "IGLV", "TRAV", "TRBV", "TRDV", "TRGV")):
        return "V"
    # IGHD can be either a heavy-chain D segment (e.g. IGHD1-1, IGHD3/OR...) or
    # the IGHD constant isotype gene (e.g. IGHD*02). Distinguish by name pattern.
    if gene.startswith("IGHD"):
        suffix = gene[4:]
        if "-" in suffix or "/" in suffix:
            return "D"
        return "C"
    if gene.startswith(("TRBD", "TRDD")):
        return "D"
    if gene.startswith(("IGHJ", "IGKJ", "IGLJ", "TRAJ", "TRBJ", "TRDJ", "TRGJ")):
        return "J"
    if gene.startswith(("IGHC", "IGKC", "IGLC", "TRAC", "TRBC", "TRDC", "TRGC")):
        return "C"
    return None


def segment_from_path(fasta_path: Path, gene: str | None) -> str | None:
    segment = segment_from_gene(gene)
    if segment is not None:
        return segment

    name = fasta_path.name.upper()
    if "_C" in name or "IGHC" in name or "TR_C" in name:
        return "C"
    if "_V" in name:
        return "V"
    if "_D" in name:
        return "D"
    if "_J" in name:
        return "J"
    return None


def load_ogrdb_functional_map(json_paths: Iterable[Path]) -> dict[str, bool | None]:
    mapping: dict[str, bool | None] = {}

    for json_path in json_paths:
        with json_path.open("r", encoding="utf-8") as handle:
            payload = json.load(handle)

        for germline_set in payload.get("GermlineSet", []):
            for allele in germline_set.get("allele_descriptions", []):
                label = allele.get("label")
                if not label:
                    continue
                functional = allele.get("functional")
                mapping[label] = bool(functional) if functional is not None else None

    return mapping


def rows_from_fasta(
    reference: str,
    fasta_paths: Iterable[Path],
    *,
    functional_map: dict[str, bool | None] | None = None,
    default_functional: bool | None = None,
    parse_imgt_status: bool = False,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []

    for fasta_path in fasta_paths:
        for record in SeqIO.parse(str(fasta_path), "fasta"):
            allele, parsed_functional = parse_header(record.description)
            if not allele:
                allele = record.id

            gene = gene_from_allele(allele)
            locus = locus_from_gene(gene)
            segment = segment_from_path(fasta_path, gene)

            if functional_map is not None:
                functional = functional_map.get(allele)
            elif parse_imgt_status:
                functional = parsed_functional
            else:
                functional = default_functional

            rows.append(
                {
                    "reference": reference,
                    "locus": locus,
                    "segment": segment,
                    "gene": gene,
                    "allele": allele,
                    "functional": functional,
                }
            )

    return rows


def build_master_table(args: argparse.Namespace) -> pl.DataFrame:
    imgt_paths = [Path(p) for p in args.imgt_fasta]
    ogrdb_complete_paths = [Path(p) for p in args.ogrdb_complete_fasta]
    ogrdb_json_paths = [Path(p) for p in args.ogrdb_complete_json]
    ogrdb_functional_paths = [Path(p) for p in args.ogrdb_functional_fasta]
    karolinska_paths = [Path(p) for p in args.karolinska_fasta]

    ogrdb_functional_map = load_ogrdb_functional_map(ogrdb_json_paths)

    rows: list[dict[str, object]] = []
    rows.extend(
        rows_from_fasta(
            "imgt_original",
            imgt_paths,
            parse_imgt_status=True,
        )
    )
    rows.extend(
        rows_from_fasta(
            "ogrdb_complete",
            ogrdb_complete_paths,
            functional_map=ogrdb_functional_map,
        )
    )
    rows.extend(
        rows_from_fasta(
            "ogrdb_functional",
            ogrdb_functional_paths,
            default_functional=True,
        )
    )
    rows.extend(
        rows_from_fasta(
            "karolinska",
            karolinska_paths,
            default_functional=None,
        )
    )

    master = pl.DataFrame(rows)
    master = (
        with_sort_keys(
            master.filter(
                pl.col("gene").is_not_null(),
                pl.col("allele").is_not_null(),
                pl.col("locus").is_not_null(),
                pl.col("segment").is_not_null(),
            )
        )
        .sort(["reference", "_locus_rank", "_segment_rank", "gene", "allele"])
        .drop(["_locus_rank", "_segment_rank"])
    )

    return master


def build_gene_overview(master: pl.DataFrame) -> pl.DataFrame:
    return (
        with_sort_keys(
            master.group_by(["reference", "locus", "segment", "gene"]).agg(
                n_alleles=pl.len(),
                n_unique_alleles=pl.col("allele").n_unique(),
                n_functional=pl.col("functional").eq(True).sum(),
                n_non_functional=pl.col("functional").eq(False).sum(),
                n_unknown_functionality=pl.col("functional").is_null().sum(),
            )
        )
        .sort(["reference", "_locus_rank", "_segment_rank", "gene"])
        .drop(["_locus_rank", "_segment_rank"])
    )


def build_locus_overview(master: pl.DataFrame) -> pl.DataFrame:
    locus = with_locus_sort_key(
        master.group_by(["reference", "locus"]).agg(
            n_genes=pl.col("gene").n_unique(),
            n_alleles=pl.len(),
            n_unique_alleles=pl.col("allele").n_unique(),
            n_functional=pl.col("functional").eq(True).sum(),
            n_non_functional=pl.col("functional").eq(False).sum(),
            n_unknown_functionality=pl.col("functional").is_null().sum(),
        )
    ).sort(["reference", "_locus_rank"])

    imgt_baseline = (
        locus.filter(pl.col("reference") == "imgt_original")
        .select(
            pl.col("locus"),
            pl.col("_locus_rank"),
            pl.col("n_genes").alias("imgt_n_genes"),
            pl.col("n_alleles").alias("imgt_n_alleles"),
        )
        .unique(subset=["locus"])
    )

    return (
        locus.join(imgt_baseline, on=["locus", "_locus_rank"], how="left")
        .with_columns(
            (
                pl.col("n_genes").cast(pl.Int64) - pl.col("imgt_n_genes").cast(pl.Int64)
            ).alias("delta_genes_vs_imgt"),
            (
                pl.col("n_alleles").cast(pl.Int64)
                - pl.col("imgt_n_alleles").cast(pl.Int64)
            ).alias("delta_alleles_vs_imgt"),
        )
        .sort(["reference", "_locus_rank"])
        .drop(["_locus_rank"])
    )


def build_segment_overview(master: pl.DataFrame) -> pl.DataFrame:
    loci = LOCUS_ORDER
    segments = SEGMENT_ORDER

    return (
        with_sort_keys(
            master.filter(
                pl.col("locus").is_in(loci), pl.col("segment").is_in(segments)
            )
            .group_by(["reference", "locus", "segment"])
            .agg(
                n_genes=pl.col("gene").n_unique(),
                n_alleles=pl.len(),
                n_unique_alleles=pl.col("allele").n_unique(),
                n_functional=pl.col("functional").eq(True).sum(),
                n_non_functional=pl.col("functional").eq(False).sum(),
                n_unknown_functionality=pl.col("functional").is_null().sum(),
            )
        )
        .sort(["_locus_rank", "_segment_rank", "reference"])
        .drop(["_locus_rank", "_segment_rank"])
    )


def build_segment_comparison(
    segment_overview: pl.DataFrame,
    value_col: str,
    output_col: str,
) -> pl.DataFrame:
    base = segment_overview.select(["reference", "locus", "segment", value_col])

    return (
        with_sort_keys(
            base.pivot(on="reference", index=["locus", "segment"], values=value_col)
        )
        .rename(
            {
                "imgt_original": f"imgt_original_{output_col}",
                "ogrdb_complete": f"ogrdb_complete_{output_col}",
                "ogrdb_functional": f"ogrdb_functional_{output_col}",
                "karolinska": f"karolinska_{output_col}",
            }
        )
        .sort(["_locus_rank", "_segment_rank"])
        .drop(["_locus_rank", "_segment_rank"])
    )


def main() -> None:
    args = parse_args()

    master = build_master_table(args)
    gene_overview = build_gene_overview(master)
    locus_overview = build_locus_overview(master)
    segment_overview = build_segment_overview(master)
    segment_allele_comparison = build_segment_comparison(
        segment_overview, "n_alleles", "n_alleles"
    )
    segment_gene_comparison = build_segment_comparison(
        segment_overview, "n_genes", "n_genes"
    )

    out_master = Path(args.out_master)
    out_gene = Path(args.out_gene_overview)
    out_locus = Path(args.out_locus_overview)
    out_segment = Path(args.out_segment_overview)
    out_segment_alleles = Path(args.out_segment_allele_comparison)
    out_segment_genes = Path(args.out_segment_gene_comparison)

    out_master.parent.mkdir(parents=True, exist_ok=True)
    out_gene.parent.mkdir(parents=True, exist_ok=True)
    out_locus.parent.mkdir(parents=True, exist_ok=True)
    out_segment.parent.mkdir(parents=True, exist_ok=True)
    out_segment_alleles.parent.mkdir(parents=True, exist_ok=True)
    out_segment_genes.parent.mkdir(parents=True, exist_ok=True)

    master.write_csv(out_master)
    gene_overview.write_csv(out_gene)
    locus_overview.write_csv(out_locus)
    segment_overview.write_csv(out_segment)
    segment_allele_comparison.write_csv(out_segment_alleles)
    segment_gene_comparison.write_csv(out_segment_genes)


if __name__ == "__main__":
    main()

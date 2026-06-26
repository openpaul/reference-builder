import argparse
import json
from pathlib import Path

from Bio import SeqIO


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Subset FASTA to functional alleles listed in AIRR-C JSON."
    )
    parser.add_argument("--fasta", required=True, help="Input FASTA path")
    parser.add_argument("--json", required=True, help="Input AIRR-C JSON path")
    parser.add_argument("--output", required=True, help="Output FASTA path")
    return parser.parse_args()


def get_functional_labels(json_path: Path) -> set[str]:
    with json_path.open("r", encoding="utf-8") as handle:
        data = json.load(handle)

    functional_labels: set[str] = set()
    for germline_set in data.get("GermlineSet", []):
        for allele in germline_set.get("allele_descriptions", []):
            if allele.get("functional") is True:
                label = allele.get("label")
                if label:
                    functional_labels.add(label)
    return functional_labels


def main() -> None:
    args = parse_args()

    fasta_path = Path(args.fasta)
    json_path = Path(args.json)
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    functional_labels = get_functional_labels(json_path)

    kept_records = [
        record
        for record in SeqIO.parse(str(fasta_path), "fasta")
        if record.id in functional_labels
    ]

    with output_path.open("w", encoding="utf-8") as handle:
        SeqIO.write(kept_records, handle, "fasta")


if __name__ == "__main__":
    main()

import argparse
from pathlib import Path

from Bio import SeqIO


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Subset an IGBlast .aux file using FASTA record IDs."
    )
    parser.add_argument("--fasta", required=True, help="Functional FASTA path")
    parser.add_argument("--aux", required=True, help="Input .aux path")
    parser.add_argument("--output", required=True, help="Output .aux path")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    fasta_path = Path(args.fasta)
    aux_path = Path(args.aux)
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    allowed_ids = {record.id for record in SeqIO.parse(str(fasta_path), "fasta")}

    kept_lines: list[str] = []
    with aux_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                kept_lines.append(raw_line)
                continue

            fields = line.split("\t")
            if fields and fields[0] in allowed_ids:
                kept_lines.append(raw_line)

    with output_path.open("w", encoding="utf-8") as handle:
        handle.writelines(kept_lines)


if __name__ == "__main__":
    main()

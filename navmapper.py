import argparse
from typing import List, Dict


def load_seqs(alignment_fasta: str) -> List[Dict[str, str]]:
    """
    Parse a FASTA alignment into a list of sequence dictionaries.

    FASTA headers must follow:
        >nav1.5-1
    """
    sequences = []

    entries = alignment_fasta.split(">")[1:]
    for entry in entries:
        lines = entry.strip().split("\n")
        header = lines[0]
        seq = "".join(lines[1:])

        name, number = header.split("-")

        sequences.append(
            {
                "name": name,
                "number": number,
                "sequence": seq,
            }
        )

    return sequences


def find_residue(
    seqs: List[Dict[str, str]],
    protein: str,
    isoform: str,
    residue: str,
    resnum: int,
) -> None:
    """
    Find a residue in a reference Nav sequence and map it across
    all aligned Nav isoforms.
    """
    reference_seq = None

    for seq in seqs:
        if seq["name"] == protein and seq["number"] == isoform:
            reference_seq = seq
            break

    if reference_seq is None:
        raise ValueError("Reference sequence not found.")

    ungapped_position = 0
    alignment_position = None

    for i, aa in enumerate(reference_seq["sequence"]):
        if aa != "-":
            ungapped_position += 1

        if ungapped_position == resnum:
            if aa != residue:
                raise ValueError(
                    f"Expected residue '{residue}' at position {resnum}, "
                    f"found '{aa}' instead."
                )
            alignment_position = i
            break

    if alignment_position is None:
        raise ValueError("Residue position not found in alignment.")

    for seq in seqs:
        seq_name = f'{seq["name"]}-{seq["number"]}'
        aligned_residue = seq["sequence"][alignment_position]

        gaps_before = seq["sequence"][:alignment_position].count("-")
        ungapped_resnum = alignment_position - gaps_before + 1
        context = seq["sequence"][alignment_position - 1 : alignment_position + 2]

        print(seq_name)
        print(f"{aligned_residue}{ungapped_resnum} in sequence {context}")
        print("---")


def main() -> None:
    """
    Command-line interface for NavMapper.
    """
    parser = argparse.ArgumentParser(
        description="Map a residue across aligned Nav channel isoforms."
    )
    parser.add_argument(
        "alignment",
        help="Path to FASTA alignment file",
    )
    parser.add_argument(
        "--protein",
        required=True,
        help='Reference protein name (e.g. "nav1.2")',
    )
    parser.add_argument(
        "--isoform",
        default="1",
        help="Isoform number of the reference sequence (default: 1)",
    )
    parser.add_argument(
        "--residue",
        required=True,
        help="Single-letter amino acid code (e.g. Y)",
    )
    parser.add_argument(
        "--resnum",
        type=int,
        required=True,
        help="Residue number in the ungapped reference sequence",
    )

    args = parser.parse_args()

    with open(args.alignment) as f:
        alignment = f.read()

    seqs = load_seqs(alignment)

    find_residue(
        seqs,
        protein=args.protein,
        isoform=args.isoform,
        residue=args.residue,
        resnum=args.resnum,
    )


if __name__ == "__main__":
    main()

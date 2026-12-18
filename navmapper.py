import argparse
from typing import Dict, List, Optional, Tuple

# Bacterial channels are stored as four repeats (NavAb-r1..r4, NavMs-r1..r4).
# Each repeat is the full bacterial sequence placed against one eukaryotic domain.
BACTERIAL = {"navab": "NavAb", "navms": "NavMs"}
DOMAINS = ["I", "II", "III", "IV"]
REPEATS = len(DOMAINS)


def load_seqs(alignment_fasta: str) -> Dict[str, str]:
    """
    Parse a FASTA alignment into {header: aligned sequence}, keeping file order.

    Headers follow name-number, e.g. nav1.5-1 (human isoform 1) or NavAb-r2
    (bacterial repeat 2).
    """
    seqs: Dict[str, str] = {}
    name = None
    for line in alignment_fasta.splitlines():
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = ""
        elif line and name is not None:
            seqs[name] += line
    return seqs


def channel_of(header: str) -> str:
    return header.rsplit("-", 1)[0]


def is_bacterial(header: str) -> bool:
    return channel_of(header).lower() in BACTERIAL


def locate(seq: str, resnum: int, residue: str) -> int:
    """Alignment column of an ungapped residue number. Checks the residue letter."""
    ungapped = 0
    for i, aa in enumerate(seq):
        if aa != "-":
            ungapped += 1
        if ungapped == resnum:
            if aa != residue:
                raise ValueError(
                    f"Expected residue '{residue}' at position {resnum}, found '{aa}' instead."
                )
            return i
    raise ValueError("Residue position not found in alignment.")


def ungapped_number(seq: str, col: int) -> int:
    return col - seq[:col].count("-") + 1


def context(seq: str, col: int) -> str:
    return seq[max(col - 1, 0): col + 2]


def map_residue(
    seqs: Dict[str, str], protein: str, isoform: str, residue: str, resnum: int
) -> dict:
    """
    Bacterial query: return the 4 eukaryotic loci (one per domain) for the residue.
    Eukaryotic query: return the aligned residues in every eukaryotic isoform and,
    for bacteria, the residue in whichever repeat it falls, numbered in repeat 1.
    """
    key = protein.lower()
    if key in BACTERIAL:
        channel = BACTERIAL[key]
        cols = [locate(seqs[f"{channel}-r{r}"], resnum, residue) for r in range(1, REPEATS + 1)]
        groups: Dict[str, list] = {}
        for name, seq in seqs.items():
            if is_bacterial(name):
                continue
            loci = []
            for dom, col in zip(DOMAINS, cols):
                aa = seq[col]
                loci.append({
                    "domain": dom,
                    "aa": aa if aa != "-" else None,
                    "number": ungapped_number(seq, col) if aa != "-" else None,
                    "context": context(seq, col),
                })
            groups.setdefault(channel_of(name), []).append({"name": name, "loci": loci})
        return {"mode": "bacterial", "query": f"{channel}{residue}{resnum}", "groups": groups}

    ref_name = f"{key}-{isoform}"
    if ref_name not in seqs:
        raise ValueError("Reference sequence not found.")
    col = locate(seqs[ref_name], resnum, residue)
    groups = {}
    bacteria = {}
    for name, seq in seqs.items():
        if is_bacterial(name):
            ch = channel_of(name)
            aa = seq[col]
            if aa != "-":
                bacteria.setdefault(ch, []).append({
                    "repeat": int(name.rsplit("-r", 1)[1]),
                    "aa": aa,
                    "number": ungapped_number(seq, col),
                    "context": context(seq, col),
                })
            continue
        aa = seq[col]
        groups.setdefault(channel_of(name), []).append({
            "name": name,
            "aa": aa if aa != "-" else None,
            "number": ungapped_number(seq, col) if aa != "-" else None,
            "context": context(seq, col),
        })
    return {
        "mode": "eukaryotic",
        "query": f"{key}-{isoform} {residue}{resnum}",
        "groups": groups,
        "bacteria": bacteria,
    }


def print_result(res: dict) -> None:
    if res["mode"] == "bacterial":
        for channel, isoforms in res["groups"].items():
            print(channel)
            for iso in isoforms:
                print(f"  {iso['name']}")
                for locus in iso["loci"]:
                    if locus["aa"] is None:
                        print(f"    domain {locus['domain']}: no aligned residue (gap)")
                    else:
                        print(f"    domain {locus['domain']}: {locus['aa']}{locus['number']} "
                              f"in sequence {locus['context']}")
        return

    for channel, isoforms in res["groups"].items():
        print(channel)
        for iso in isoforms:
            if iso["aa"] is None:
                print(f"  {iso['name']}: no aligned residue (gap)")
            else:
                print(f"  {iso['name']}: {iso['aa']}{iso['number']} in sequence {iso['context']}")
    print("Bacterial homologues")
    if not res["bacteria"]:
        print("  none (gap in all bacterial repeats)")
    for ch, hits in res["bacteria"].items():
        for hit in hits:
            print(f"  {ch}: {hit['aa']}{hit['number']} (repeat {hit['repeat']}, "
                  f"numbered in repeat 1) in sequence {hit['context']}")


def main() -> None:
    """
    Command-line interface for NavMapper.
    """
    parser = argparse.ArgumentParser(
        description="Map a residue across aligned Nav channel isoforms and bacterial repeats."
    )
    parser.add_argument(
        "alignment",
        nargs="?",
        default="alignment.fasta",
        help="Path to FASTA alignment file (default: alignment.fasta)",
    )
    parser.add_argument(
        "--protein",
        required=True,
        help='Reference channel (e.g. "nav1.2", "NavAb" or "NavMs")',
    )
    parser.add_argument(
        "--isoform",
        default="1",
        help="Isoform number of the eukaryotic reference (default: 1)",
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
        help="Residue number in the ungapped reference sequence (bacteria: repeat 1 numbering)",
    )

    args = parser.parse_args()

    with open(args.alignment) as f:
        seqs = load_seqs(f.read())

    print_result(map_residue(seqs, args.protein, args.isoform, args.residue, args.resnum))


if __name__ == "__main__":
    main()

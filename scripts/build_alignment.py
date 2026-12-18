"""
Build the NavMapper alignments.

Inputs (in raw/):
  raw/raw_*.fasta  UniProt FASTA downloads of the human SCN1A..SCN11A genes
               (reviewed entries, isoforms included)
  raw/A8EVM5.fasta  NavAb  (Aliarcobacter butzleri)
  raw/A0L5S6.fasta  NavMs  (Magnetococcus marinus)

Method
  1. Human Nav1.1-1.9 (all UniProt isoforms) are aligned globally with MAFFT.
  2. The Nav1.5 canonical sequence defines the four domain blocks: the linker
     midpoints between the TM6/TM7, TM12/TM13 and TM18/TM19 helices (UniProt
     Q14524 transmembrane annotation) become block boundaries.
  3. Each block is re-aligned with MAFFT together with the bacterial channel.
     A bacterial channel occurs once per block, so its 4 "repeats" (NavAb-r1..r4,
     NavMs-r1..r4) are the same protein placed against domains I..IV.
  4. Blocks are concatenated. Each bacterial repeat row holds residues only in
     its own block and gaps elsewhere. Ungapped position in any repeat equals the
     residue number in the first repeat.

Outputs: alignments/<MATRIX>_<BACTERIA>.fasta for every matrix/bacteria choice,
         alignment.fasta (default: BLOSUM62, NavAb+NavMs),
         alignments/isoforms.tsv.

Run: python3 scripts/build_alignment.py
"""

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "raw"
OUT = ROOT / "alignments"

MAFFT = shutil.which("mafft") or "/opt/miniconda3/bin/mafft"

# Substitution matrix choices (MAFFT --bl). BLOSUM62 is the default.
MATRICES = ["BLOSUM62", "BLOSUM45", "BLOSUM80"]
BL_NUMBER = {"BLOSUM45": 45, "BLOSUM62": 62, "BLOSUM80": 80}

# Bacterial channel sets. "NavAb+NavMs" is the default.
BACTERIA_SETS = {"NavAb+NavMs": ["NavAb", "NavMs"], "NavAb": ["NavAb"]}

# Human subtype names keyed by UniProt accession of the canonical entry.
HUMAN = {
    "P35498": "nav1.1",  # SCN1A
    "Q99250": "nav1.2",  # SCN2A
    "Q9NY46": "nav1.3",  # SCN3A
    "P35499": "nav1.4",  # SCN4A
    "Q14524": "nav1.5",  # SCN5A
    "Q9UQD0": "nav1.6",  # SCN8A
    "Q15858": "nav1.7",  # SCN9A
    "Q9Y5Y9": "nav1.8",  # SCN10A
    "Q9UI33": "nav1.9",  # SCN11A
}
BACT = {"A8EVM5": "NavAb", "A0L5S6": "NavMs"}
REPEATS = 4

# Nav1.5 (Q14524) ungapped residue numbers at the start of domains II, III, IV:
# midpoints of the linkers TM6-TM7 (413-720), TM12-TM13 (941-1204), TM18-TM19 (1470-1529).
DOMAIN_STARTS_REF = [566, 1072, 1500]


def read_fasta(path):
    records = []
    header, chunks = None, []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:], []
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def parse_uniprot_header(header):
    """Return (accession, is_isoform_number) from e.g. 'sp|Q14524-2|SCN5A_HUMAN ...'."""
    acc = header.split("|")[1]
    if "-" in acc:
        base, iso = acc.split("-", 1)
        return base, int(iso)
    return acc, 1


def run_mafft(records, bl):
    """records: list of (id, ungapped seq). Returns dict id -> aligned seq."""
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "in.fasta"
        with open(src, "w") as f:
            for name, seq in records:
                f.write(f">{name}\n{seq}\n")
        cmd = [MAFFT, "--quiet", "--bl", str(bl), "--globalpair",
               "--maxiterate", "100", "--thread", "4", str(src)]
        res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    aligned = {}
    name = None
    for line in res.stdout.splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            aligned[name] = ""
        elif line.strip():
            aligned[name] += line.strip()
    return aligned


def load_inputs():
    human = {}  # name -> list of (isoform number, sequence)
    for path in sorted(RAW.glob("raw_*.fasta")):
        for header, seq in read_fasta(path):
            acc, iso = parse_uniprot_header(header)
            if acc not in HUMAN:
                continue
            human.setdefault(HUMAN[acc], []).append((iso, seq))
    bact = {}
    for acc, name in BACT.items():
        recs = read_fasta(RAW / f"{acc}.fasta")
        bact[name] = recs[0][1]
    # Order: subtype, then isoform number
    rows = []
    for name in HUMAN.values():
        for iso, seq in sorted(human.get(name, []), key=lambda x: x[0]):
            rows.append((f"{name}-{iso}", seq))
    return rows, bact


def main():
    rows, bact = load_inputs()
    OUT.mkdir(exist_ok=True)

    with open(OUT / "isoforms.tsv", "w") as f:
        f.write("name\tlength\n")
        for name, seq in rows:
            f.write(f"{name}\t{len(seq)}\n")

    default_text = None
    for matrix in MATRICES:
        bl = BL_NUMBER[matrix]
        # Global human alignment, used only to define the domain blocks.
        glob = run_mafft(rows, bl)
        ref_name = "nav1.5-1"
        ref = glob[ref_name]

        col_of_ungapped = []
        for c, aa in enumerate(ref):
            if aa != "-":
                col_of_ungapped.append(c)
        cuts = [0] + [col_of_ungapped[p - 1] for p in DOMAIN_STARTS_REF] + [len(ref)]
        blocks = list(zip(cuts[:-1], cuts[1:]))

        for bset_name, bset in BACTERIA_SETS.items():
            # Per block: align human segments together with the bacterial channels.
            block_rows = {name: [] for name, _ in rows}
            for name in bset:
                for r in range(1, REPEATS + 1):
                    block_rows[f"{name}-r{r}"] = []
            width_per_block = []

            for b, (start, end) in enumerate(blocks):
                recs = []
                for name, aln in glob.items():
                    seg = aln[start:end].replace("-", "")
                    recs.append((name, seg))
                for name in bset:
                    recs.append((f"BACT_{name}", bact[name]))
                msa = run_mafft(recs, bl)
                width = len(next(iter(msa.values())))
                width_per_block.append(width)
                for name, _ in rows:
                    block_rows[name].append(msa[name])
                for name in bset:
                    for r in range(1, REPEATS + 1):
                        # Each repeat row: its own block gets the aligned bacterium,
                        # all other blocks are gaps.
                        block_rows[f"{name}-r{r}"].append(
                            msa[f"BACT_{name}"] if r - 1 == b else "-" * width
                        )

            out_rows = []
            for name, _ in rows:
                out_rows.append((name, "".join(block_rows[name])))
            for name in bset:
                for r in range(1, REPEATS + 1):
                    out_rows.append((f"{name}-r{r}", "".join(block_rows[f"{name}-r{r}"])))

            fname = OUT / f"{matrix}_{bset_name}.fasta"
            text = "".join(f">{n}\n{s}\n" for n, s in out_rows)
            fname.write_text(text)
            print(f"{fname.name}: {len(out_rows)} rows x {len(out_rows[0][1])} columns, "
                  f"block widths {width_per_block}")

            if matrix == "BLOSUM62" and bset_name == "NavAb+NavMs":
                default_text = text

    (ROOT / "alignment.fasta").write_text(default_text)

    # Bundle every alignment for the website (works from file:// without fetch).
    bundle = {}
    for matrix in MATRICES:
        for bset_name in BACTERIA_SETS:
            key = f"{matrix}|{bset_name}"
            bundle[key] = (OUT / f"{matrix}_{bset_name}.fasta").read_text()
    (ROOT / "alignments.js").write_text(
        "// Generated by scripts/build_alignment.py. Do not edit by hand.\n"
        "window.NAVMAPPER_ALIGNMENTS = " + json.dumps(bundle) + ";\n"
    )
    print("alignment.fasta and alignments.js written")


if __name__ == "__main__":
    main()

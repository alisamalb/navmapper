# Navmapper

NavMapper identifies equivalent residues across aligned Nav channels and outputs their surrounding sequence.

## Alignment

`alignment.fasta` (default) and `alignments/*.fasta` contain:

- Human Nav1.1 to Nav1.9 (SCN1A, SCN2A, SCN3A, SCN4A, SCN5A, SCN8A, SCN9A, SCN10A, SCN11A), all reviewed UniProt isoforms. NaX (SCN7A) is not included.
- Bacterial channels NavAb (UniProt A8EVM5) and NavMs (UniProt A0L5S6). Each is written as four repeats, `NavAb-r1` to `NavAb-r4` and `NavMs-r1` to `NavMs-r4`. Repeat *n* is the bacterial sequence placed against eukaryotic domain *n* (I to IV). Each repeat holds residues only in its own domain block and gaps elsewhere. Ungapped numbering is the same in every repeat, so residue numbers refer to repeat 1.

Headers follow `channel-isoform`, e.g. `>nav1.5-1` or `>NavAb-r2`. The UniProt accession of each isoform is in `alignments/isoforms.tsv`.

Alignments are built with MAFFT (`--globalpair`). Each domain block is then re-aligned with the bacterial channels. The matrices are BLOSUM62 (default), BLOSUM45 and BLOSUM80. Variants are provided with NavAb + NavMs or NavAb only:

| File | Matrix | Bacteria |
|---|---|---|
| `alignments/BLOSUM62_NavAb+NavMs.fasta` | BLOSUM62 | NavAb, NavMs (default, also `alignment.fasta`) |
| `alignments/BLOSUM62_NavAb.fasta` | BLOSUM62 | NavAb |
| `alignments/BLOSUM45_*.fasta`, `alignments/BLOSUM80_*.fasta` | BLOSUM45 / BLOSUM80 | as above |

To rebuild everything (requires MAFFT on the PATH and the inputs in `raw/`):

```
python3 scripts/build_alignment.py
```

This also writes `alignments.js`, which the website loads.

## Query rules

- **Bacterial query** (e.g. NavAb E177): returns, for every human isoform, the four loci in domains I to IV that align to that residue.
- **Eukaryotic query** (e.g. nav1.2 Y1771): returns the aligned residue in every human isoform. For bacteria it returns the aligned residue and its number in repeat 1. If the residue falls in repeat 2, 3 or 4, that number is still the repeat 1 number.

## Website

Open `index.html` in a browser. The alignment is built in, so no upload is needed. Choose the matrix and bacterial set in the alignment panel. Results are shown as one card per channel, with a tab for each isoform. A custom alignment FASTA can be uploaded under "Use my own alignment".

## Command line

```
python navmapper.py alignment.fasta \
    --protein nav1.2 \
    --isoform 1 \
    --residue Y \
    --resnum 1771

python navmapper.py alignment.fasta --protein NavAb --residue E --resnum 177
```

# Navmapper

NavMapper identifies equivalent residues across aligned Nav channels and outputs their surrounding sequence.

The alignment currently contains only the following sequences:
```
>nav1.5-1
>nav1.5-2
>nav1.5-3
>nav1.5-5
>nav1.5-4
>nav1.5-6
>nav1.7-1
>nav1.7-2
>nav1.7-3
>nav1.7-4
>nav1.2-1
>nav1.2-2
>nav1.1-1
>nav1.1-2
>nav1.1-3
```
Each FASTA header follows the format: >protein-isoform

## Usage
```
python navmapper.py alignment.fasta \
    --protein nav1.2 \
    --isoform 1 \
    --residue Y \
    --resnum 1771
```

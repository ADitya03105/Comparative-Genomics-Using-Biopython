# Comparative Genomic Analysis Using Biopython

A reproducible comparative-genomics workflow for *Escherichia coli* K-12 MG1655 and *Salmonella enterica* serovar Typhimurium LT2. The project uses Biopython to retrieve annotated GenBank records from NCBI and compare genome composition, annotation features, coding sequences, codon usage, protein composition, 16S rRNA and selected protein sequences.

## Organisms and reference accessions

| Organism | Reference accession |
|---|---|
| *Escherichia coli* K-12 MG1655 | `NC_000913.3` |
| *Salmonella enterica* serovar Typhimurium LT2 | `NC_003197.2` |

## Analyses included

1. Retrieve GenBank records from NCBI Entrez.
2. Calculate genome length, nucleotide counts, GC content and AT content.
3. Calculate whole-genome GC skew.
4. Count annotated genes, CDS, tRNA, rRNA and ncRNA features; summarize gene strand distribution.
5. Compare annotated gene-symbol sets.
6. Calculate CDS length statistics and CDS GC content.
7. Count codon usage from extracted CDS sequences.
8. Summarize annotated protein lengths and amino-acid composition.
9. Extract annotated 16S rRNA features and perform global pairwise alignment.
10. Match proteins by shared gene symbols and perform global pairwise alignments.
11. Export a comparative summary.

## Key results from the original Colab run

These values are transcribed from the supplied notebook execution and should be regenerated with the script before being treated as a fresh run.

| Measure | *E. coli* | *Salmonella* |
|---|---:|---:|
| Genome length | 4,641,652 bp | 4,857,450 bp |
| GC content | 50.79% | 52.22% |
| Annotated genes | 4,651 | 4,608 |
| CDS features | 4,318 | 4,452 |
| tRNA features | 86 | 85 |
| rRNA features | 22 | 22 |

Additional results from the supplied run:
- 2,370 shared annotated gene names.
- 16S rRNA sequence identity: 98.17% over 1,529 aligned, non-gap positions.
- 2,253 shared protein-associated gene symbols were compared.
- Mean protein identity across the reported aligned blocks: 89.36%.

## Important interpretation notes

- Shared gene symbols are a convenient matching key, not proof of one-to-one orthology. Gene symbols can be absent, duplicated or used differently between annotations.
- The protein comparison code retains one CDS translation per gene symbol (the last encountered feature for a repeated symbol). It is exploratory, not a formal orthology analysis.
- The reported sequence identity is calculated only across aligned blocks and excludes unaligned regions and gaps. It is not full-length sequence coverage.
- Whole-genome GC skew is a genome-wide summary and does not by itself locate the replication origin.
- Codons are counted in triplets from each extracted CDS. Depending on the annotated CDS sequence, terminal stop codons may be included.
- Annotation counts depend on the GenBank records and their annotation versions.

## Requirements

- Python 3.9 or later
- Biopython
- pandas
- matplotlib

Install dependencies:

```bash
python -m pip install -r requirements.txt
```

## Run the analysis

From the repository root:

```bash
python src/comparative_genomics.py
```

The script asks for an email address for NCBI Entrez. Enter an address you can use for NCBI requests. The address is supplied at runtime and is not stored in the source code.

The script requires an internet connection to retrieve the GenBank records. It writes CSV tables to `results/` and figures to `results/figures/`.

## Repository layout

```text
Comparative-Genomics-Using-Biopython/
├── README.md
├── requirements.txt
├── .gitignore
├── notebooks/
│   └── comparative_genomics_biopython.ipynb
├── src/
│   └── comparative_genomics.py
├── data/
│   └── sequences/
│       └── README.md
├── results/
│   └── figures/
│       └── .gitkeep
└── docs/
    └── methodology.md
```

## Data source

NCBI Nucleotide database / GenBank:
- https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3
- https://www.ncbi.nlm.nih.gov/nuccore/NC_003197.2

## Reproducibility

The original notebook is included with its code cells and without saved outputs. Run it in Google Colab or Jupyter after installing the dependencies and entering an NCBI Entrez email address. The standalone Python script is configured to save figures and CSV outputs.

## License

No license has been selected yet. Add a license only after deciding how you want others to reuse this work.

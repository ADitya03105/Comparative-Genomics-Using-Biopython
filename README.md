# Comparative Genomic Analysis Using Biopython

A comparative genomics project analysing *Escherichia coli* K-12 MG1655 and *Salmonella enterica* serovar Typhimurium LT2 using Python and Biopython.

The workflow retrieves annotated genome records from NCBI and compares genome composition, gene annotations, coding sequences, codon usage, amino acid composition, 16S rRNA sequences and protein conservation.

## Project Overview

The objective of this project is to examine genomic similarities and differences between two closely related bacterial model organisms through sequence analysis and computational biology.

## Organisms and Reference Genomes

| Organism | Strain | NCBI Accession |
|---|---|---|
| *Escherichia coli* | K-12 MG1655 | NC_000913.3 |
| *Salmonella enterica* | Typhimurium LT2 | NC_003197.2 |

Genome records are retrieved directly from the NCBI database using Entrez.

## Analysis Workflow

The project consists of 11 analytical stages:

1. **Genome Retrieval:** Download annotated GenBank records using NCBI Entrez.
2. **Genome Composition:** Calculate genome length, nucleotide frequencies, GC content and AT content.
3. **GC Skew:** Examine whole-genome GC skew.
4. **Gene Annotation:** Compare genes, CDS, tRNA, rRNA, ncRNA and strand distribution.
5. **Gene Name Overlap:** Identify shared and organism-specific annotated gene names.
6. **CDS Analysis:** Calculate coding sequence lengths and GC content.
7. **Codon Usage:** Determine codon frequencies and codons per 1,000 codons.
8. **Protein Composition:** Analyse protein lengths and amino acid composition.
9. **16S rRNA Alignment:** Extract 16S rRNA sequences and perform global alignment.
10. **Protein Comparison:** Match proteins using shared gene symbols and perform pairwise alignments.
11. **Comparative Summary:** Compile the genomic and protein-level findings.

## Key Results

The following values are from the original Google Colab analysis.

### 1. Genome Composition

| Parameter | *E. coli* | *Salmonella* |
|---|---:|---:|
| Genome length | 4,641,652 bp | 4,857,450 bp |
| GC content | 50.79% | 52.22% |
| AT content | 49.21% | 47.78% |
| GC skew | -0.0011 | -0.0001 |

*Salmonella* had a larger genome and a higher GC content in this comparison.

### 2. Gene Annotation

| Feature | *E. coli* | *Salmonella* |
|---|---:|---:|
| Genes | 4,651 | 4,608 |
| CDS | 4,318 | 4,452 |
| tRNA | 86 | 85 |
| rRNA | 22 | 22 |
| ncRNA | 108 | 9 |

### 3. Gene Name Comparison

- Common annotated gene names: 2,370
- *E. coli*-specific gene names: 2,280
- *Salmonella*-specific gene names: 973

### 4. Coding Sequence Analysis

| Parameter | *E. coli* | *Salmonella* |
|---|---:|---:|
| Average CDS length | 932.58 bp | 948.05 bp |
| Median CDS length | 825 bp | 825 bp |
| CDS GC content | 51.90% | 53.33% |

### 5. 16S rRNA Sequence Comparison

| Parameter | Result |
|---|---:|
| *E. coli* 16S rRNA length | 1,542 bp |
| *Salmonella* 16S rRNA length | 1,544 bp |
| Identical aligned positions | 1,501 |
| Compared aligned positions | 1,529 |
| Sequence identity | 98.17% |

Sequence identity was calculated over aligned positions, excluding gap positions.

### 6. Protein Sequence Comparison

A total of 2,253 protein comparisons were performed using shared protein-associated gene symbols.

| Parameter | Result |
|---|---:|
| Average sequence identity | 89.36% |
| Median sequence identity | 91.44% |
| Highest identity | 100% |
| Lowest identity | 41.77% |
| Highly conserved (≥90%) | 1,310 |
| Moderately conserved (70–89.99%) | 857 |
| Less conserved (<70%) | 86 |

These comparisons describe sequence similarity among matched proteins; shared gene symbols do not independently establish one-to-one orthology.

## Technologies and Libraries

- Python
- Biopython
- NCBI Entrez
- GenBank
- Pairwise sequence alignment
- Matplotlib
- Pandas
- NumPy

## Repository Structure

```text
Comparative-Genomics-Using-Biopython/
│
├── comparative_genomics.py
├── comparative_genomics_biopython.ipynb
├── methodology.md
├── DATA_SOURCES.md
├── requirements.txt
├── .gitignore
└── README.md
```

## Installation and Execution

Clone the repository:

```bash
git clone https://github.com/ADitya03105/Comparative-Genomics-Using-Biopython.git
cd Comparative-Genomics-Using-Biopython
```

Install the dependencies:

```bash
pip install -r requirements.txt
```

Run the Python script:

```bash
python comparative_genomics.py
```

Alternatively, open the Jupyter notebook in Google Colab and execute the analysis cells.

An active internet connection is required to retrieve genome records from NCBI. Provide a valid email address when prompted by the Entrez workflow.

## Data Sources

NCBI Reference Sequence Database:

- *E. coli* K-12 MG1655: NC_000913.3
- *Salmonella* Typhimurium LT2: NC_003197.2

See [DATA_SOURCES.md](DATA_SOURCES.md) for additional information.

## Project Scope and Limitations

- The analysis uses annotated reference genomes rather than a population-level genomic dataset.
- Gene comparisons rely on annotated gene symbols.
- Protein sequence identity depends on the selected global alignment method.
- Whole-genome GC skew alone cannot identify the replication origin.
- Results should be regenerated against the retrieved NCBI records when reproducing the workflow.

## Author

**Aditya Sharma**

B.Tech Biotechnology

GitHub: [ADitya03105](https://github.com/ADitya03105)

---

This project was developed as a practical application of Python-based bioinformatics and comparative genomic analysis.

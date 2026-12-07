# Methodology

## Data retrieval
GenBank records are retrieved from NCBI Nucleotide with Biopython Entrez `efetch`, using the reference accessions `NC_000913.3` and `NC_003197.2`.

## Genome composition
A, T, G and C counts are obtained from each complete record sequence. GC and AT percentages are calculated relative to genome length.

## Annotation
Feature counts are obtained from GenBank feature types. Gene strand counts use the strand annotation of `gene` features.

## Gene-symbol comparison
The `gene` qualifier is collected from annotated `gene` features and compared as sets. This reports shared and record-specific symbols, not confirmed orthologous relationships.

## CDS and codon analysis
CDS feature locations are extracted in their annotated orientation. CDS lengths and GC content are summarized. Codons are read in consecutive triplets from each extracted CDS; ambiguous triplets are excluded.

## Protein composition
Annotated `translation` qualifiers are used to calculate protein lengths and amino-acid frequencies.

## Sequence alignment
The annotated 16S rRNA features are extracted and globally aligned with Biopython `PairwiseAligner`. Protein translations associated with shared gene symbols are also globally aligned. Identity is calculated over aligned residue blocks; it does not measure full-length coverage.

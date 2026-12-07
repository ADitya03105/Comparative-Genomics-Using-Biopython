"""
COMPARATIVE GENOMIC ANALYSIS USING BIOPYTHON
Organisms:
  1. Escherichia coli K-12 MG1655 (NC_000913.3)
  2. Salmonella enterica serovar Typhimurium LT2 (NC_003197.2)

Install dependencies before running:
    pip install biopython pandas matplotlib

Run:
    python comparative_genomics_biopython.py

The script downloads GenBank records from NCBI. An internet connection and
a valid email address are required by NCBI Entrez.
"""

from collections import Counter
import statistics

import pandas as pd
import matplotlib.pyplot as plt

from Bio import Entrez, SeqIO
from Bio.SeqUtils import gc_fraction
from Bio.Align import PairwiseAligner
from pathlib import Path

OUTPUT_DIR = Path("results")
FIGURE_DIR = OUTPUT_DIR / "figures"
OUTPUT_DIR.mkdir(exist_ok=True)
FIGURE_DIR.mkdir(exist_ok=True)
_figure_number = 0

def save_figure():
    """Save the current Matplotlib figure to results/figures and close it."""
    global _figure_number
    _figure_number += 1
    output_path = FIGURE_DIR / f"figure_{_figure_number:02d}.png"
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    print(f"Saved figure: {output_path}")
    plt.close()


# ---------------------------------------------------------------------------
# STEP 1. NCBI CONFIGURATION AND GENOME DOWNLOAD
# ---------------------------------------------------------------------------

print("=" * 78)
print("COMPARATIVE GENOMIC ANALYSIS USING BIOPYTHON")
print("=" * 78)

email = input("Enter your email address for NCBI Entrez: ").strip()
if not email or "@" not in email:
    raise ValueError("Please provide a valid email address.")

Entrez.email = email

print("\nDownloading GenBank records from NCBI...")

def download_genbank(accession):
    """Download one GenBank record from NCBI."""
    with Entrez.efetch(
        db="nuccore",
        id=accession,
        rettype="gbwithparts",
        retmode="text"
    ) as handle:
        return SeqIO.read(handle, "genbank")


ecoli = download_genbank("NC_000913.3")
salmonella = download_genbank("NC_003197.2")

organisms = {
    "E. coli": ecoli,
    "Salmonella": salmonella
}
genomes = {name: record.seq for name, record in organisms.items()}

for name, record in organisms.items():
    print(f"{name}: {len(record.seq):,} bp | {record.id}")

print("\nGenome records downloaded successfully.")


# ---------------------------------------------------------------------------
# STEP 2. WHOLE-GENOME COMPOSITION
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 2. WHOLE-GENOME COMPOSITION")
print("=" * 78)

genome_stats = []

for name, seq in genomes.items():
    counts = {base: seq.count(base) for base in "ATGC"}
    total = len(seq)
    gc_count = counts["G"] + counts["C"]
    at_count = counts["A"] + counts["T"]

    genome_stats.append({
        "Organism": name,
        "Genome Length (bp)": total,
        "A": counts["A"],
        "T": counts["T"],
        "G": counts["G"],
        "C": counts["C"],
        "GC Content (%)": round(gc_count / total * 100, 2),
        "AT Content (%)": round(at_count / total * 100, 2)
    })

genome_df = pd.DataFrame(genome_stats)
print(genome_df.to_string(index=False))

for name, seq in genomes.items():
    bases = ["A", "T", "G", "C"]
    values = [seq.count(base) for base in bases]
    plt.figure(figsize=(6, 4))
    plt.bar(bases, values)
    plt.title(f"{name} - Nucleotide Distribution")
    plt.xlabel("Nucleotide")
    plt.ylabel("Count")
    plt.tight_layout()
    save_figure()


# ---------------------------------------------------------------------------
# STEP 3. WHOLE-GENOME GC SKEW
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 3. WHOLE-GENOME GC SKEW")
print("=" * 78)

skew_results = []
for name, seq in genomes.items():
    g_count = seq.count("G")
    c_count = seq.count("C")
    skew = (g_count - c_count) / (g_count + c_count) if g_count + c_count else 0
    skew_results.append({
        "Organism": name,
        "G Count": g_count,
        "C Count": c_count,
        "Whole-genome GC Skew": round(skew, 4)
    })

skew_df = pd.DataFrame(skew_results)
print(skew_df.to_string(index=False))
print("Note: Whole-genome GC skew alone does not locate the replication origin.")


# ---------------------------------------------------------------------------
# STEP 4. GENE, CDS AND RNA ANNOTATION
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 4. GENE, CDS AND RNA ANNOTATION")
print("=" * 78)

annotation_results = []
strand_results = []

for name, record in organisms.items():
    counts = Counter(feature.type for feature in record.features)

    annotation_results.append({
        "Organism": name,
        "Genes": counts["gene"],
        "CDS": counts["CDS"],
        "tRNA": counts["tRNA"],
        "rRNA": counts["rRNA"],
        "ncRNA": counts["ncRNA"]
    })

    forward = sum(
        feature.type == "gene" and feature.location.strand == 1
        for feature in record.features
    )
    reverse = sum(
        feature.type == "gene" and feature.location.strand == -1
        for feature in record.features
    )
    strand_results.append({
        "Organism": name,
        "Forward-strand genes": forward,
        "Reverse-strand genes": reverse
    })

annotation_df = pd.DataFrame(annotation_results)
strand_df = pd.DataFrame(strand_results)

print("\nFeature counts:")
print(annotation_df.to_string(index=False))
print("\nGene strand distribution:")
print(strand_df.to_string(index=False))

annotation_df.set_index("Organism").plot(
    kind="bar", figsize=(10, 5)
)
plt.title("Comparative Gene Annotation")
plt.ylabel("Number of Annotated Features")
plt.xlabel("Organism")
plt.xticks(rotation=0)
plt.tight_layout()
save_figure()


# ---------------------------------------------------------------------------
# STEP 5. GENE-NAME OVERLAP
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 5. GENE-NAME OVERLAP")
print("=" * 78)

gene_name_sets = {}
for name, record in organisms.items():
    gene_name_sets[name] = {
        feature.qualifiers.get("gene", [None])[0]
        for feature in record.features
        if feature.type == "gene"
        and feature.qualifiers.get("gene", [None])[0]
    }

ecoli_genes = gene_name_sets["E. coli"]
salmonella_genes = gene_name_sets["Salmonella"]
common_genes = ecoli_genes & salmonella_genes
ecoli_unique = ecoli_genes - salmonella_genes
salmonella_unique = salmonella_genes - ecoli_genes

print("E. coli unique gene names:", len(ecoli_genes))
print("Salmonella unique gene names:", len(salmonella_genes))
print("Common gene names:", len(common_genes))
print("E. coli-specific names:", len(ecoli_unique))
print("Salmonella-specific names:", len(salmonella_unique))
print("First 30 common names:", sorted(common_genes)[:30])

shared_percentages = [
    len(common_genes) / len(ecoli_genes) * 100 if ecoli_genes else 0,
    len(common_genes) / len(salmonella_genes) * 100 if salmonella_genes else 0
]
plt.figure(figsize=(7, 4))
plt.bar(["E. coli", "Salmonella"], shared_percentages)
plt.title("Shared Gene Names Between the Two Genomes")
plt.ylabel("Shared Gene Names (%)")
plt.ylim(0, 100)
plt.tight_layout()
save_figure()

plt.figure(figsize=(7, 4))
plt.bar(
    ["E. coli-specific", "Salmonella-specific"],
    [len(ecoli_unique), len(salmonella_unique)]
)
plt.title("Organism-Specific Annotated Gene Names")
plt.ylabel("Number of Unique Gene Names")
plt.tight_layout()
save_figure()


# ---------------------------------------------------------------------------
# STEP 6. CDS LENGTH AND GC CONTENT
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 6. CDS LENGTH AND GC CONTENT")
print("=" * 78)

cds_lengths = {}
cds_gc_values = {}
cds_total_bases = {}

for name, record in organisms.items():
    lengths = []
    cds_fragments = []

    for feature in record.features:
        if feature.type == "CDS":
            lengths.append(len(feature.location))
            cds_fragments.append(str(feature.extract(record.seq)).upper())

    cds_sequence = "".join(cds_fragments)
    cds_lengths[name] = lengths
    cds_total_bases[name] = len(cds_sequence)
    cds_gc_values[name] = (
        (cds_sequence.count("G") + cds_sequence.count("C"))
        / len(cds_sequence) * 100
        if cds_sequence else 0
    )

    print(f"\n{name}")
    print("Number of CDS:", len(lengths))
    print("Average CDS length:", round(statistics.mean(lengths), 2), "bp")
    print("Median CDS length:", statistics.median(lengths), "bp")
    print("Shortest CDS:", min(lengths), "bp")
    print("Longest CDS:", max(lengths), "bp")
    print("Total CDS bases:", len(cds_sequence))
    print("CDS GC content:", round(cds_gc_values[name], 2), "%")

plt.figure(figsize=(7, 4))
plt.bar(
    list(cds_lengths),
    [statistics.mean(v) for v in cds_lengths.values()]
)
plt.title("Average Protein-Coding Sequence Length")
plt.ylabel("Average CDS Length (bp)")
plt.tight_layout()
save_figure()

plt.figure(figsize=(7, 4))
plt.bar(list(cds_gc_values), list(cds_gc_values.values()))
plt.title("Comparative CDS GC Content")
plt.ylabel("GC Content (%)")
plt.ylim(0, 60)
plt.tight_layout()
save_figure()


# ---------------------------------------------------------------------------
# STEP 7. CODON USAGE
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 7. CODON USAGE")
print("=" * 78)

codon_usage = {}

for name, record in organisms.items():
    codons = []

    for feature in record.features:
        if feature.type == "CDS":
            sequence = str(feature.extract(record.seq)).upper()
            for i in range(0, len(sequence) - 2, 3):
                codon = sequence[i:i + 3]
                if len(codon) == 3 and set(codon) <= set("ATGC"):
                    codons.append(codon)

    codon_usage[name] = Counter(codons)
    total = sum(codon_usage[name].values())

    print(f"\n{name}")
    print("Total codons counted:", total)
    print("Most common codons:", codon_usage[name].most_common(10))
    print("Top 10 codons per 1000 codons:")
    for codon, count in codon_usage[name].most_common(10):
        print(codon, ":", round(count / total * 1000, 2))

top_ecoli = codon_usage["E. coli"].most_common(10)
top_salmonella = codon_usage["Salmonella"].most_common(10)
top_codons = sorted(
    {codon for codon, _ in top_ecoli}
    | {codon for codon, _ in top_salmonella}
)
x_positions = list(range(len(top_codons)))
width = 0.4

plt.figure(figsize=(12, 5))
plt.bar(
    [x - width / 2 for x in x_positions],
    [codon_usage["E. coli"][c] for c in top_codons],
    width=width, label="E. coli"
)
plt.bar(
    [x + width / 2 for x in x_positions],
    [codon_usage["Salmonella"][c] for c in top_codons],
    width=width, label="Salmonella"
)
plt.xticks(x_positions, top_codons)
plt.title("Comparison of Frequently Used Codons")
plt.xlabel("Codon")
plt.ylabel("Count")
plt.legend()
plt.tight_layout()
save_figure()

print(
    "Codon-counting note: codons are read in triplets from each extracted CDS; "
    "terminal stop codons may be included when present in the annotated sequence."
)


# ---------------------------------------------------------------------------
# STEP 8. PROTEIN SEQUENCES AND AMINO ACID COMPOSITION
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 8. PROTEIN SEQUENCES AND AMINO ACID COMPOSITION")
print("=" * 78)

protein_sequences = {}
protein_lengths = {}
amino_acid_counts = {}

for name, record in organisms.items():
    proteins = []
    for feature in record.features:
        if feature.type == "CDS":
            translation = feature.qualifiers.get("translation")
            if translation:
                proteins.append(translation[0])

    protein_sequences[name] = proteins
    lengths = [len(protein) for protein in proteins]
    protein_lengths[name] = lengths
    amino_acid_counts[name] = Counter("".join(proteins))

    print(f"\n{name}")
    print("Protein sequences:", len(proteins))
    if lengths:
        print("Average protein length:", round(statistics.mean(lengths), 2), "aa")
        print("Shortest protein:", min(lengths), "aa")
        print("Longest protein:", max(lengths), "aa")
    print("Total amino acids:", sum(amino_acid_counts[name].values()))
    print("Most common amino acids:", amino_acid_counts[name].most_common(10))

plt.figure(figsize=(7, 4))
plt.bar(
    list(protein_lengths),
    [statistics.mean(v) for v in protein_lengths.values()]
)
plt.title("Average Protein Length Comparison")
plt.ylabel("Average Length (amino acids)")
plt.tight_layout()
save_figure()

amino_acids = list("ACDEFGHIKLMNPQRSTVWY")
plt.figure(figsize=(12, 5))

for name, counts in amino_acid_counts.items():
    total = sum(counts.values())
    percentages = [counts[aa] / total * 100 if total else 0 for aa in amino_acids]
    plt.plot(amino_acids, percentages, marker="o", label=name)

plt.title("Comparative Amino Acid Composition")
plt.xlabel("Amino Acid")
plt.ylabel("Frequency (%)")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()
save_figure()

amino_acid_comparison = []
for aa in amino_acids:
    ecoli_total = sum(amino_acid_counts["E. coli"].values())
    salmonella_total = sum(amino_acid_counts["Salmonella"].values())
    ecoli_percent = amino_acid_counts["E. coli"][aa] / ecoli_total * 100
    salmonella_percent = amino_acid_counts["Salmonella"][aa] / salmonella_total * 100
    amino_acid_comparison.append({
        "Amino Acid": aa,
        "E. coli (%)": round(ecoli_percent, 3),
        "Salmonella (%)": round(salmonella_percent, 3),
        "Difference (%)": round(salmonella_percent - ecoli_percent, 3)
    })

amino_acid_df = pd.DataFrame(amino_acid_comparison)
print("\nAmino acid composition comparison:")
print(
    amino_acid_df.sort_values(
        "Difference (%)", ascending=False
    ).to_string(index=False)
)

plt.figure(figsize=(10, 7))
plt.barh(
    amino_acid_df["Amino Acid"],
    amino_acid_df["Difference (%)"]
)
plt.axvline(0, linewidth=1)
plt.title("Amino Acid Composition Differences")
plt.xlabel("Difference (%) - Salmonella minus E. coli")
plt.ylabel("Amino Acid")
plt.tight_layout()
save_figure()


# ---------------------------------------------------------------------------
# STEP 9. 16S rRNA EXTRACTION AND GLOBAL ALIGNMENT
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 9. 16S rRNA EXTRACTION AND GLOBAL ALIGNMENT")
print("=" * 78)

def extract_16s(record):
    """Extract the annotated 16S rRNA feature from a GenBank record."""
    for feature in record.features:
        if feature.type == "rRNA":
            products = feature.qualifiers.get("product", [""])
            if any("16S" in product for product in products):
                return feature.extract(record.seq)
    return None


ecoli_16s = extract_16s(ecoli)
salmonella_16s = extract_16s(salmonella)

if ecoli_16s is None or salmonella_16s is None:
    raise RuntimeError("Could not find annotated 16S rRNA in one or both records.")

print("E. coli 16S rRNA length:", len(ecoli_16s), "bp")
print("Salmonella 16S rRNA length:", len(salmonella_16s), "bp")

aligner = PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -2
aligner.extend_gap_score = -0.5

rrna_alignment = aligner.align(ecoli_16s, salmonella_16s)[0]
print("\n16S alignment score:", rrna_alignment.score)
print(rrna_alignment)

aligned_ecoli, aligned_salmonella = rrna_alignment.aligned
matches = 0
compared = 0

for (start1, end1), (start2, end2) in zip(aligned_ecoli, aligned_salmonella):
    for i, j in zip(range(start1, end1), range(start2, end2)):
        compared += 1
        if ecoli_16s[i] == salmonella_16s[j]:
            matches += 1

rrna_identity = matches / compared * 100 if compared else 0
different = compared - matches

print("Identical aligned positions:", matches)
print("Compared aligned positions:", compared)
print("16S sequence identity among aligned positions:", round(rrna_identity, 2), "%")
print("Note: identity is calculated over aligned blocks and excludes gap positions.")

plt.figure(figsize=(6, 4))
plt.bar(["Identical", "Different"], [matches, different])
plt.title("16S rRNA Sequence Comparison")
plt.ylabel("Compared Aligned Positions")
plt.tight_layout()
save_figure()


# ---------------------------------------------------------------------------
# STEP 10. PROTEIN GENE MATCHING AND PAIRWISE ALIGNMENT
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 10. PROTEIN GENE MATCHING AND PAIRWISE ALIGNMENT")
print("=" * 78)

# A gene symbol can occur in multiple CDS features. This dictionary retains
# one protein per gene symbol (the last encountered annotated CDS).
# Therefore, these comparisons are exploratory and are not a formal
# orthology/paralogy analysis.

protein_pairs = {}

for name, record in organisms.items():
    gene_to_protein = {}
    protein_id_list = []

    for feature in record.features:
        if feature.type == "CDS":
            protein_id = feature.qualifiers.get("protein_id")
            if protein_id:
                protein_id_list.append(protein_id[0])

            gene = feature.qualifiers.get("gene", [None])[0]
            translation = feature.qualifiers.get("translation")

            if gene and translation:
                gene_to_protein[gene] = translation[0]

    protein_pairs[name] = gene_to_protein
    print(f"\n{name}")
    print("Protein IDs:", len(protein_id_list))
    print("First 10 protein IDs:", protein_id_list[:10])
    print("Unique gene symbols with protein sequences:", len(gene_to_protein))

common_protein_genes = (
    set(protein_pairs["E. coli"])
    & set(protein_pairs["Salmonella"])
)

print("\nCommon protein-associated gene symbols:", len(common_protein_genes))
print("First 30:", sorted(common_protein_genes)[:30])

protein_aligner = PairwiseAligner()
protein_aligner.mode = "global"
protein_aligner.match_score = 2
protein_aligner.mismatch_score = -1
protein_aligner.open_gap_score = -2
protein_aligner.extend_gap_score = -0.5

protein_identity = []

for gene in sorted(common_protein_genes):
    ecoli_protein = protein_pairs["E. coli"].get(gene)
    salmonella_protein = protein_pairs["Salmonella"].get(gene)

    if not ecoli_protein or not salmonella_protein:
        continue

    alignment = protein_aligner.align(
        ecoli_protein, salmonella_protein
    )[0]

    identical = 0
    aligned_residues = 0

    for (start1, end1), (start2, end2) in zip(
        alignment.aligned[0], alignment.aligned[1]
    ):
        for i, j in zip(range(start1, end1), range(start2, end2)):
            aligned_residues += 1
            if ecoli_protein[i] == salmonella_protein[j]:
                identical += 1

    if aligned_residues:
        protein_identity.append({
            "Gene": gene,
            "Identity (%)": round(identical / aligned_residues * 100, 2),
            "Aligned Residues": aligned_residues
        })

identity_df = pd.DataFrame(protein_identity)

if identity_df.empty:
    print("No matched protein sequences were available for alignment.")
else:
    print("\nProtein comparisons completed:", len(identity_df))
    print("Average identity:", round(identity_df["Identity (%)"].mean(), 2), "%")
    print("Median identity:", round(identity_df["Identity (%)"].median(), 2), "%")
    print("Highest identity:", identity_df["Identity (%)"].max(), "%")
    print("Lowest identity:", identity_df["Identity (%)"].min(), "%")

    print("\nTop 10 most similar proteins:")
    print(identity_df.sort_values("Identity (%)", ascending=False).head(10).to_string(index=False))

    print("\nTop 10 least similar proteins:")
    print(identity_df.sort_values("Identity (%)", ascending=True).head(10).to_string(index=False))

    plt.figure(figsize=(9, 5))
    plt.hist(identity_df["Identity (%)"], bins=30, edgecolor="black")
    plt.axvline(
        identity_df["Identity (%)"].mean(),
        linestyle="--",
        label=f"Mean: {identity_df['Identity (%)'].mean():.2f}%"
    )
    plt.axvline(
        identity_df["Identity (%)"].median(),
        linestyle=":",
        label=f"Median: {identity_df['Identity (%)'].median():.2f}%"
    )
    plt.title("Protein Sequence Identity Distribution")
    plt.xlabel("Identity among aligned residue blocks (%)")
    plt.ylabel("Number of Proteins")
    plt.legend()
    plt.tight_layout()
    save_figure()

    highly_conserved = identity_df[identity_df["Identity (%)"] >= 90]
    moderately_conserved = identity_df[
        (identity_df["Identity (%)"] >= 70)
        & (identity_df["Identity (%)"] < 90)
    ]
    less_conserved = identity_df[identity_df["Identity (%)"] < 70]

    conservation_counts = [
        len(highly_conserved),
        len(moderately_conserved),
        len(less_conserved)
    ]

    print("\nHighly conserved (>=90%):", conservation_counts[0])
    print("Moderately conserved (70-89.99%):", conservation_counts[1])
    print("Less conserved (<70%):", conservation_counts[2])

    plt.figure(figsize=(8, 5))
    plt.bar(
        ["Highly conserved", "Moderately conserved", "Less conserved"],
        conservation_counts
    )
    plt.title("Protein Conservation Categories")
    plt.ylabel("Number of Proteins")
    plt.xticks(rotation=15)
    plt.tight_layout()
    save_figure()

    print(
        "Protein identity is calculated over aligned blocks and excludes "
        "unaligned regions/gaps; it should not be interpreted as full-length "
        "coverage or definitive orthology."
    )


# ---------------------------------------------------------------------------
# STEP 11. FINAL COMPARATIVE SUMMARY TABLE
# ---------------------------------------------------------------------------

print("\n" + "=" * 78)
print("STEP 11. FINAL COMPARATIVE SUMMARY")
print("=" * 78)

summary_rows = [
    ("Genome Length (bp)",
     len(ecoli.seq), len(salmonella.seq)),
    ("Genome GC Content (%)",
     gc_fraction(ecoli.seq) * 100,
     gc_fraction(salmonella.seq) * 100),
    ("Annotated Genes",
     sum(f.type == "gene" for f in ecoli.features),
     sum(f.type == "gene" for f in salmonella.features)),
    ("Protein-coding CDS",
     len(cds_lengths["E. coli"]),
     len(cds_lengths["Salmonella"])),
    ("tRNA Features",
     sum(f.type == "tRNA" for f in ecoli.features),
     sum(f.type == "tRNA" for f in salmonella.features)),
    ("rRNA Features",
     sum(f.type == "rRNA" for f in ecoli.features),
     sum(f.type == "rRNA" for f in salmonella.features)),
    ("16S rRNA Length (bp)",
     len(ecoli_16s), len(salmonella_16s)),
    ("CDS GC Content (%)",
     cds_gc_values["E. coli"], cds_gc_values["Salmonella"]),
    ("Average CDS Length (bp)",
     statistics.mean(cds_lengths["E. coli"]),
     statistics.mean(cds_lengths["Salmonella"])),
    ("Protein Sequences",
     len(protein_sequences["E. coli"]),
     len(protein_sequences["Salmonella"])),
    ("Average Protein Length (aa)",
     statistics.mean(protein_lengths["E. coli"]),
     statistics.mean(protein_lengths["Salmonella"]))
]

summary = pd.DataFrame(
    summary_rows,
    columns=["Parameter", "E. coli", "Salmonella"]
)

# Format numerical values for a readable console summary.
for column in ["E. coli", "Salmonella"]:
    summary[column] = summary[column].map(
        lambda value: round(value, 2) if isinstance(value, (int, float)) else value
    )

print(summary.to_string(index=False))

print("\n" + "=" * 78)
print("ANALYSIS FINISHED")
print("=" * 78)
# Export tabular results so the analysis is reusable outside the notebook.
genome_df.to_csv(OUTPUT_DIR / "genome_composition.csv", index=False)
skew_df.to_csv(OUTPUT_DIR / "whole_genome_gc_skew.csv", index=False)
annotation_df.to_csv(OUTPUT_DIR / "feature_annotation_counts.csv", index=False)
strand_df.to_csv(OUTPUT_DIR / "gene_strand_distribution.csv", index=False)
amino_acid_df.to_csv(OUTPUT_DIR / "amino_acid_composition.csv", index=False)
summary.to_csv(OUTPUT_DIR / "comparative_summary.csv", index=False)

gene_overlap_df = pd.DataFrame([
    {"Category": "Common gene names", "Count": len(common_genes)},
    {"Category": "E. coli-specific gene names", "Count": len(ecoli_unique)},
    {"Category": "Salmonella-specific gene names", "Count": len(salmonella_unique)}
])
gene_overlap_df.to_csv(OUTPUT_DIR / "gene_name_overlap.csv", index=False)

cds_summary_rows = []
for organism_name in organisms:
    lengths = cds_lengths[organism_name]
    cds_summary_rows.append({
        "Organism": organism_name,
        "CDS_count": len(lengths),
        "Mean_CDS_length_bp": statistics.mean(lengths),
        "Median_CDS_length_bp": statistics.median(lengths),
        "Minimum_CDS_length_bp": min(lengths),
        "Maximum_CDS_length_bp": max(lengths),
        "Total_CDS_bases": cds_total_bases[organism_name],
        "CDS_GC_content_percent": cds_gc_values[organism_name]
    })
pd.DataFrame(cds_summary_rows).to_csv(
    OUTPUT_DIR / "cds_length_gc_summary.csv", index=False
)

codon_rows = []
for organism_name, counts in codon_usage.items():
    total_codons = sum(counts.values())
    for codon, count in sorted(counts.items()):
        codon_rows.append({
            "Organism": organism_name,
            "Codon": codon,
            "Count": count,
            "Per_1000_codons": count / total_codons * 1000 if total_codons else 0
        })
pd.DataFrame(codon_rows).to_csv(OUTPUT_DIR / "codon_usage.csv", index=False)

protein_identity_path = OUTPUT_DIR / "protein_pairwise_identity.csv"
if not identity_df.empty:
    identity_df.to_csv(protein_identity_path, index=False)

print("\\nExported result tables to the results/ directory.")
print(f"Figures saved: {_figure_number}")
print("\\n" + "=" * 78)
print("ANALYSIS FINISHED")
print("=" * 78)

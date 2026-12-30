###############################################################################
# SWISSPROT-BASED FUNCTIONAL ANNOTATION OF BRAKER4 PROTEINS
#
# Software:
#   DIAMOND 2.1.24
#   UniProtKB/Swiss-Prot
#   Python 3 + pandas
#
# Database:
#   /home/pranav/databases/uniprot
#
# Method:
#   DIAMOND BLASTP against reviewed UniProtKB/Swiss-Prot proteins
#   followed by accession-based retrieval of functional metadata.

###############################################################################
# STEP 1. DEFINE SPECIES AND DIRECTORY PATHS
#
# REPEAT FOR EACH SPECIES.
#
# Change SPECIES and RESULTS for each new genome.
###############################################################################

SPECIES="V_komodoensis"

RESULTS="/home/pranav/genome_assemblies/NCBI_data/V_komodoensis_ncbi/braker_work/output/V_komodoensis/results"

WORKDIR="/home/pranav/genome_assemblies/NCBI_data/V_komodoensis_ncbi/functional_annotation/swissprot"

INPUTDIR="${WORKDIR}/input"
OUTDIR="${WORKDIR}/output"

SWISSPROT="/home/pranav/databases/uniprot"

###############################################################################
# STEP 2. CREATE WORKING DIRECTORIES
#
# REPEAT FOR EACH SPECIES.
###############################################################################

mkdir -p "$INPUTDIR" "$OUTDIR"


###############################################################################
# STEP 3. VERIFY SWISSPROT DATABASE
#
# ONE-TIME DATABASE CHECK.
#
# Swiss-Prot files:
#   uniprot_sprot.fasta.gz
#   swissprot.dmnd
#   swissprot_annotations.tsv
###############################################################################

cd /home/pranav/databases/uniprot

# Check compressed FASTA integrity
gzip -t uniprot_sprot.fasta.gz && echo "FASTA integrity: PASS"

# Count FASTA protein records
zgrep -c '^>' uniprot_sprot.fasta.gz

# Inspect DIAMOND database
diamond dbinfo --db swissprot.dmnd

# Inspect annotation table
head -2 swissprot_annotations.tsv

# Count annotation records (includes header)
wc -l swissprot_annotations.tsv

###############################################################################
# STEP 4. VERIFY FASTA AND ANNOTATION ACCESSION MATCHING
#
# ONE-TIME CHECK.
#
# Ensures that every Swiss-Prot FASTA accession has a corresponding
# functional annotation record.
###############################################################################

python - <<'PY'
import gzip

fasta = set()

with gzip.open("uniprot_sprot.fasta.gz", "rt") as f:
    for line in f:
        if line.startswith(">"):
            fasta.add(line.split("|")[1])

annotations = set()

with open("swissprot_annotations.tsv") as f:
    next(f)
    for line in f:
        annotations.add(line.split("\t", 1)[0])

print("FASTA accessions:", len(fasta))
print("Annotation accessions:", len(annotations))
print("Shared accessions:", len(fasta & annotations))
print("FASTA only:", len(fasta - annotations))
print("Annotations only:", len(annotations - fasta))
PY

###############################################################################
# STEP 5. PREPARE BRAKER4 LONGEST-ISOFORM PROTEINS
#
# REPEAT FOR EACH SPECIES.
#
# Input:
#   braker.longest.aa.gz
#
# One representative (longest) protein isoform per gene.
#
# This maintains consistency with the eggNOG functional annotation workflow.
###############################################################################

zcat "$RESULTS/braker.longest.aa.gz" \
> "${INPUTDIR}/${SPECIES}_longest.faa"

# Count input proteins
grep -c '^>' "${INPUTDIR}/${SPECIES}_longest.faa"

# Check input file size
ls -lh "${INPUTDIR}/${SPECIES}_longest.faa"


###############################################################################
# STEP 6. RUN DIAMOND BLASTP AGAINST SWISSPROT
#
# REPEAT FOR EACH SPECIES.
#
# Search settings:
#   E-value             = 1e-5
#   Sensitivity         = sensitive
#   Maximum target hits = 5
#   CPU threads         = 24
#
# Output fields:
#   qseqid, sseqid, pident, length, qlen, slen,
#   qcovhsp, scovhsp, evalue, bitscore, stitle
###############################################################################

diamond blastp \
    --query "${INPUTDIR}/${SPECIES}_longest.faa" \
    --db "$SWISSPROT/swissprot" \
    --out "${OUTDIR}/${SPECIES}_swissprot_hits.tsv" \
    --evalue 1e-5 \
    --sensitive \
    --max-target-seqs 5 \
    --threads 24 \
    --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp evalue bitscore stitle


###############################################################################
# STEP 7. CHECK DIAMOND SEARCH OUTPUT
#
# REPEAT FOR EACH SPECIES.
###############################################################################

# Number of alignments
wc -l "${OUTDIR}/${SPECIES}_swissprot_hits.tsv"

# Inspect first five alignments
head -5 "${OUTDIR}/${SPECIES}_swissprot_hits.tsv"


###############################################################################
# STEP 8. COUNT PROTEINS WITH HITS AND STRONG ALIGNMENTS
#
# REPEAT FOR EACH SPECIES.
#
# Strong alignment here is defined descriptively as:
#   Identity >= 50%
#   Query coverage >= 50%
#
# These are preliminary reporting thresholds, not universal
# criteria for functional annotation.
###############################################################################

awk -F'\t' '
{
    if (!seen[$1]++) proteins++
    if ($3 >= 50 && $7 >= 50) strong++
}
END {
    print "Proteins with hits:", proteins
    print "Strong alignments (identity >=50%, query coverage >=50%):", strong
}' "${OUTDIR}/${SPECIES}_swissprot_hits.tsv"


###############################################################################
# STEP 9. JOIN DIAMOND HITS WITH UNIPROT FUNCTIONAL METADATA
#
# REPEAT FOR EACH SPECIES.
#
# Extracts UniProt accession from:
#   sp|ACCESSION|ENTRY_NAME
#
# Joins with:
#   swissprot_annotations.tsv
#
# Generates:
#   1. All candidate hits with functional metadata.
#   2. Best hit per query protein, selected by highest bit score.
###############################################################################

python - <<'PY'
import pandas as pd
from pathlib import Path

workdir = Path(WORKDIR)
outdir = workdir / "output"

species = SPECIES

hits_file = outdir / f"{species}_swissprot_hits.tsv"

metadata_file = Path(
    "/home/pranav/databases/uniprot/swissprot_annotations.tsv"
)

columns = [
    "query",
    "subject",
    "identity",
    "alignment_length",
    "query_length",
    "subject_length",
    "query_coverage",
    "subject_coverage",
    "evalue",
    "bitscore",
    "subject_title"
]

hits = pd.read_csv(
    hits_file,
    sep="\t",
    names=columns
)

# Extract UniProt accession
hits["accession"] = hits["subject"].str.split("|").str[1]

# Read Swiss-Prot functional metadata
metadata = pd.read_csv(metadata_file, sep="\t")

# Join DIAMOND hits with UniProt metadata
all_hits = hits.merge(
    metadata,
    left_on="accession",
    right_on="Entry",
    how="left",
    validate="many_to_one"
)

# Save all candidate hits
all_hits.to_csv(
    outdir / f"{species}_swissprot_all_hits.tsv",
    sep="\t",
    index=False
)

# Select highest-bit-score hit per query
best_hits = (
    all_hits.sort_values(
        ["query", "bitscore"],
        ascending=[True, False]
    )
    .drop_duplicates("query", keep="first")
)

best_hits.to_csv(
    outdir / f"{species}_swissprot_best_hits.tsv",
    sep="\t",
    index=False
)

print("Total DIAMOND alignments:", len(hits))
print("All-hit rows with metadata:", all_hits["Protein names"].notna().sum())
print("Queries with best-hit annotations:", best_hits["query"].nunique())
print("Best-hit rows:", len(best_hits))
print("Best-hit rows with protein names:", best_hits["Protein names"].notna().sum())

print("\nOutput files:")
print(f"{species}_swissprot_all_hits.tsv")
print(f"{species}_swissprot_best_hits.tsv")
PY


###############################################################################
# STEP 10. SUMMARISE FUNCTIONAL ANNOTATION COVERAGE
#
# REPEAT FOR EACH SPECIES.
#
# Coverage is calculated against ALL input proteins, including proteins
# without any Swiss-Prot hit.
#
# Annotation fields:
#   Protein names
#   Gene Names
#   Gene Ontology IDs
#   EC number
###############################################################################

python - <<'PY'
import pandas as pd

species = SPECIES
total = 15894

df = pd.read_csv(
    f"{OUTDIR}/{species}_swissprot_best_hits.tsv",
    sep="\t"
)

print("INPUT PROTEINS:", total)
print("Proteins with Swiss-Prot hits:", df["query"].nunique())
print("No-hit proteins:", total - df["query"].nunique())

fields = [
    "Protein names",
    "Gene Names",
    "Gene Ontology IDs",
    "EC number"
]

print("\nANNOTATION COVERAGE")

for col in fields:
    n = df[col].notna().sum()
    print(f"{col}: {n} ({n/total*100:.2f}%)")
PY

# IMPORTANT:
# Update total in the Python block above to the actual number of
# input proteins for each species.


###############################################################################
# STEP 11. ASSESS BEST-HIT QUALITY
#
# REPEAT FOR EACH SPECIES.
#
# Evaluates:
#   1. Sequence identity
#   2. Query coverage
#   3. E-value
#   4. Combined identity and coverage
#   5. UniProt protein evidence level (PE)
#   6. Overall alignment statistics
#
# PE levels describe evidence for the reference UniProt protein,
# NOT confidence in the Varanus annotation itself.
###############################################################################

python - <<'PY'
import pandas as pd

df = pd.read_csv(
    f"{OUTDIR}/{SPECIES}_swissprot_best_hits.tsv",
    sep="\t"
)

total = 15894

for col in ["identity", "query_coverage", "evalue", "bitscore"]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

# Extract UniProt protein evidence level
df["PE"] = df["subject_title"].str.extract(r"PE=(\d+)")[0]

print("\n========== BASIC SUMMARY ==========")
print("Input proteins:", total)
print("Proteins with hits:", len(df))
print("No-hit proteins:", total - len(df))

print("\n========== SEQUENCE IDENTITY ==========")

for label, condition in [
    ("<30%", df["identity"] < 30),
    ("30–50%", (df["identity"] >= 30) & (df["identity"] < 50)),
    ("50–70%", (df["identity"] >= 50) & (df["identity"] < 70)),
    ("70–90%", (df["identity"] >= 70) & (df["identity"] < 90)),
    ("90–100%", df["identity"] >= 90)
]:
    n = condition.sum()
    print(f"{label}: {n} ({n/len(df)*100:.2f}%)")

print("\n========== QUERY COVERAGE ==========")

for label, condition in [
    ("<50%", df["query_coverage"] < 50),
    ("50–70%", (df["query_coverage"] >= 50) & (df["query_coverage"] < 70)),
    ("70–90%", (df["query_coverage"] >= 70) & (df["query_coverage"] < 90)),
    ("90–100%", df["query_coverage"] >= 90)
]:
    n = condition.sum()
    print(f"{label}: {n} ({n/len(df)*100:.2f}%)")

print("\n========== E-VALUE ==========")

for label, condition in [
    ("<= 1e-50", df["evalue"] <= 1e-50),
    ("1e-50 to 1e-20", (df["evalue"] > 1e-50) & (df["evalue"] <= 1e-20)),
    ("1e-20 to 1e-5", (df["evalue"] > 1e-20) & (df["evalue"] <= 1e-5)),
    ("> 1e-5", df["evalue"] > 1e-5)
]:
    n = condition.sum()
    print(f"{label}: {n} ({n/len(df)*100:.2f}%)")

print("\n========== COMBINED IDENTITY + COVERAGE ==========")

for label, condition in [
    ("Identity >=90%, coverage >=90%",
     (df["identity"] >= 90) & (df["query_coverage"] >= 90)),

    ("Identity >=70%, coverage >=70%",
     (df["identity"] >= 70) & (df["query_coverage"] >= 70)),

    ("Identity >=50%, coverage >=50%",
     (df["identity"] >= 50) & (df["query_coverage"] >= 50)),

    ("Identity <50% or coverage <50%",
     (df["identity"] < 50) | (df["query_coverage"] < 50))
]:
    n = condition.sum()
    print(f"{label}: {n} ({n/len(df)*100:.2f}%)")

print("\n========== UNIPROT PROTEIN EVIDENCE ==========")

for pe, n in df["PE"].value_counts().sort_index().items():
    print(f"PE={pe}: {n} ({n/len(df)*100:.2f}%)")

print("\n========== OVERALL STATISTICS ==========")

for col in ["identity", "query_coverage", "evalue", "bitscore"]:
    print(
        f"{col}: median={df[col].median():.4g}, "
        f"minimum={df[col].min():.4g}, "
        f"maximum={df[col].max():.4g}"
    )
PY


###############################################################################
# STEP 12. EXTRACT LOW-QUALITY CANDIDATE MATCHES
#
# REPEAT FOR EACH SPECIES.
#
# Preliminary investigation set:
#   Identity <50% OR query coverage <50%
#
# These matches are NOT automatically discarded.
# They are retained for manual inspection.
###############################################################################

python - <<'PY'
import pandas as pd

species = SPECIES

df = pd.read_csv(
    f"{OUTDIR}/{species}_swissprot_best_hits.tsv",
    sep="\t"
)

low = df[
    (df["identity"] < 50) |
    (df["query_coverage"] < 50)
].copy()

low = low.sort_values(
    ["query_coverage", "identity"],
    ascending=[True, True]
)

low.to_csv(
    f"{OUTDIR}/{species}_swissprot_low_quality_hits.tsv",
    sep="\t",
    index=False
)

print("Low-quality candidate matches:", len(low))

print("\nLowest-coverage examples:")

print(
    low[[
        "query",
        "Protein names",
        "Organism",
        "identity",
        "query_coverage",
        "evalue",
        "bitscore"
    ]].head(20).to_string(index=False)
)
PY


###############################################################################
# STEP 13. FINAL OUTPUT FILES
#
# Generated for each species:
#
# 1. SPECIES_swissprot_hits.tsv
#    Raw DIAMOND alignments (up to five candidate hits per query).
#
# 2. SPECIES_swissprot_all_hits.tsv
#    All candidate hits joined with UniProt metadata.
#
# 3. SPECIES_swissprot_best_hits.tsv
#    Highest-bit-score hit per query, joined with UniProt metadata.
#
# 4. SPECIES_swissprot_low_quality_hits.tsv
#    Best hits with identity <50% OR query coverage <50%.
#
###############################################################################


###############################################################################
# IMPORTANT METHODOLOGICAL NOTES
#
# - Swiss-Prot is a manually reviewed protein database, not an annotation
#   program.
#
# - DIAMOND BLASTP identifies sequence similarity to reviewed proteins.
#
# - The highest-bit-score hit is the primary sequence match, not necessarily
#   a proven orthologue.
#
# - Protein names, gene names, GO terms and EC numbers are transferred from
#   the matching UniProt reference record.
#
# - Retain identity, coverage, E-value and bit score alongside annotations.
#
# - Do not automatically discard low-identity or low-coverage matches.
#
# - Keep Swiss-Prot and eggNOG annotation results separate initially.
#
# - Use the same Swiss-Prot database release, DIAMOND settings and
#   longest-isoform input strategy across all Varanus species.
#
###############################################################################

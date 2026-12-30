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

WORKDIR="/home/pranav/genome_assemblies/NCBI_data/V_komodoensis_ncbi/"

INPUTDIR="${WORKDIR}/input"
OUTDIR="${WORKDIR}/output"

SWISSPROT="/home/pranav/databases/uniprot"

###############################################################################
# STEP 2. CREATE WORKING DIRECTORIES
#
# REPEAT FOR EACH SPECIES.
###############################################################################

mkdir -p "$INPUTDIR" "$OUTDIR"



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

export SPECIES WORKDIR INPUTDIR OUTDIR SWISSPROT RESULTS

python - <<'PY'
import os
import pandas as pd
from pathlib import Path

workdir = Path(os.environ["WORKDIR"])
outdir = Path(os.environ["OUTDIR"])
species = os.environ["SPECIES"]

hits_file = outdir / f"{species}_swissprot_hits.tsv"
metadata_file = Path("/home/pranav/databases/uniprot/swissprot_annotations.tsv")

columns = [
    "query", "subject", "identity", "alignment_length",
    "query_length", "subject_length", "query_coverage",
    "subject_coverage", "evalue", "bitscore", "subject_title"
]

hits = pd.read_csv(hits_file, sep="\t", names=columns)

# Extract UniProt accession
hits["accession"] = hits["subject"].str.split("|").str[1]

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
from pathlib import Path

species = "V_salvator"

input_file = Path(
    f"/home/pranav/genome_assemblies/NCBI_data/V_salvator_2_ncbi/"
    f"functional_annotation/swissprot/input/{species}_longest.faa"
)

hits_file = Path(
    f"/home/pranav/genome_assemblies/NCBI_data/V_salvator_2_ncbi/"
    f"functional_annotation/swissprot/output/{species}_swissprot_best_hits.tsv"
)

total = sum(1 for line in open(input_file) if line.startswith(">"))

df = pd.read_csv(hits_file, sep="\t")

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
import re
from pathlib import Path

species = "V_salvator"

outdir = Path(
    "/home/pranav/genome_assemblies/NCBI_data/V_salvator_2_ncbi/"
    "functional_annotation/swissprot/output"
)

file = outdir / f"{species}_swissprot_best_hits.tsv"

df = pd.read_csv(file, sep="\t")

# Extract UniProt protein evidence level (PE)
df["PE"] = df["subject_title"].str.extract(r"PE=(\d+)").astype(float)

print("========== INPUT SUMMARY ==========")
print("Best-hit proteins:", len(df))
print("Unique queries:", df["query"].nunique())

print("\n========== SEQUENCE IDENTITY ==========")

for label, condition in [
    ("<30%", df["identity"] < 30),
    ("30-50%", (df["identity"] >= 30) & (df["identity"] < 50)),
    ("50-70%", (df["identity"] >= 50) & (df["identity"] < 70)),
    ("70-90%", (df["identity"] >= 70) & (df["identity"] < 90)),
    ("90-100%", df["identity"] >= 90)
]:
    n = condition.sum()
    print(f"{label}: {n} ({n/len(df)*100:.2f}%)")

print("\n========== QUERY COVERAGE ==========")

for label, condition in [
    ("<50%", df["query_coverage"] < 50),
    ("50-70%", (df["query_coverage"] >= 50) & (df["query_coverage"] < 70)),
    ("70-90%", (df["query_coverage"] >= 70) & (df["query_coverage"] < 90)),
    ("90-100%", df["query_coverage"] >= 90)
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
    print(f"PE={int(pe)}: {n} ({n/len(df)*100:.2f}%)")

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
from pathlib import Path

species = "V_salvator"

outdir = Path(
    "/home/pranav/genome_assemblies/NCBI_data/V_salvator_2_ncbi/"
    "functional_annotation/swissprot/output"
)

df = pd.read_csv(
    outdir / f"{species}_swissprot_best_hits.tsv",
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

output = outdir / f"{species}_swissprot_low_quality_hits.tsv"

low.to_csv(output, sep="\t", index=False)

print("Low-quality candidate matches:", len(low))
print("Percentage of best hits:", f"{len(low)/len(df)*100:.2f}%")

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

print("\nSaved:", output)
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


# ============================================================
# FUNCTIONAL ANNOTATION INTEGRATION
# eggNOG + Swiss-Prot
# ============================================================
#
# PURPOSE:
# Integrate eggNOG and Swiss-Prot functional annotations
# into one comprehensive protein-level annotation table.
#
# OUTPUT:
# 1. Integrated annotation table
# 2. Functional annotation coverage summary
# 3. Annotation source summary
#
# IMPORTANT:
# - Run each command block individually.
# - Do not execute the entire file as a script.
# - Original eggNOG and Swiss-Prot files remain unchanged.
# - One row per input protein.
#
# ============================================================


# ============================================================
# 1. SET SPECIES AND DIRECTORY PATHS
# ============================================================
#
# ONCE PER SPECIES
#
# Change SPECIES and BASE for each new species.
#
# Example:
# SPECIES="V_komodoensis"
#
# ============================================================

SPECIES="V_salvator"

BASE="/home/pranav/genome_assemblies/NCBI_data/${SPECIES}_2_ncbi/functional_annotation"

EGG_DIR="${BASE}/eggnog"
SWISS_DIR="${BASE}/swissprot"
INTEGRATED_DIR="${BASE}/integrated"

echo "Species: ${SPECIES}"
echo "Base directory: ${BASE}"


# ============================================================
# 2. CREATE INTEGRATED OUTPUT DIRECTORY
# ============================================================
#
# ONCE PER SPECIES
#
# ============================================================

mkdir -p "${INTEGRATED_DIR}"

echo "Integrated directory created: ${INTEGRATED_DIR}"


# ============================================================
# 3. INTEGRATE eggNOG AND SWISS-PROT ANNOTATIONS
# ============================================================
#
# ONCE PER SPECIES
#
# INPUT:
# - Longest protein FASTA
# - eggNOG annotation output
# - Swiss-Prot best-hit annotation output
#
# OUTPUT:
# ${SPECIES}_integrated_annotation.tsv
#
# ============================================================

python - <<PY
import pandas as pd
import re
from pathlib import Path

# ------------------------------------------------------------
# 1. Define input and output paths
# ------------------------------------------------------------

species = "${SPECIES}"
base = Path("${BASE}")

fasta_file = base / "eggnog/input" / f"{species}_longest.faa"
egg_file = base / "eggnog/output" / f"{species}.emapper.annotations"
swiss_file = base / "swissprot/output" / f"{species}_swissprot_best_hits.tsv"

outdir = base / "integrated"
outdir.mkdir(parents=True, exist_ok=True)

output = outdir / f"{species}_integrated_annotation.tsv"

# ------------------------------------------------------------
# 2. Check input files
# ------------------------------------------------------------

for file in [fasta_file, egg_file, swiss_file]:
    if not file.is_file():
        raise FileNotFoundError(f"Missing input file: {file}")

print("\n========== INPUT FILES ==========")
print("FASTA:", fasta_file)
print("eggNOG:", egg_file)
print("Swiss-Prot:", swiss_file)

# ------------------------------------------------------------
# 3. Read all protein IDs from FASTA
# ------------------------------------------------------------

protein_ids = []

with open(fasta_file) as f:
    for line in f:
        if line.startswith(">"):
            protein_ids.append(line[1:].split()[0])

if not protein_ids:
    raise ValueError("No protein IDs found in input FASTA.")

if len(protein_ids) != len(set(protein_ids)):
    raise ValueError("Duplicate protein IDs found in input FASTA.")

master = pd.DataFrame({"query": protein_ids})

protein_id_set = set(protein_ids)

print("\nInput proteins:", len(master))

# ------------------------------------------------------------
# 4. Read eggNOG annotations
# ------------------------------------------------------------

with open(egg_file) as f:
    header_line = next(
        (line for line in f if line.startswith("#query")),
        None
    )

if header_line is None:
    raise ValueError("Could not find eggNOG #query header.")

egg_columns = header_line.rstrip("\r\n").lstrip("#").split("\t")

egg = pd.read_csv(
    egg_file,
    sep="\t",
    comment="#",
    header=None,
    names=egg_columns,
    dtype=str
)

if "query" not in egg.columns:
    raise ValueError("eggNOG query column not found.")

# Remove potential duplicated annotation records only if identical.
# Conflicting records are not silently discarded.

if egg["query"].duplicated().any():
    raise ValueError("Duplicate query IDs found in eggNOG annotations.")

# Check that all eggNOG queries belong to input FASTA.

unknown_egg = set(egg["query"].dropna()) - protein_id_set

if unknown_egg:
    raise ValueError(
        f"{len(unknown_egg)} eggNOG IDs are absent from input FASTA."
    )

egg = egg.rename(
    columns={
        col: f"eggnog_{col}"
        for col in egg.columns if col != "query"
    }
)

print("eggNOG annotation records:", len(egg))

# ------------------------------------------------------------
# 5. Read Swiss-Prot best-hit annotations
# ------------------------------------------------------------

swiss = pd.read_csv(
    swiss_file,
    sep="\t",
    dtype=str
)

if "query" not in swiss.columns:
    raise ValueError("Swiss-Prot query column not found.")

if "accession" not in swiss.columns:
    raise ValueError("Swiss-Prot accession column not found.")

if swiss["query"].duplicated().any():
    raise ValueError("Duplicate query IDs found in Swiss-Prot best hits.")

unknown_swiss = set(swiss["query"].dropna()) - protein_id_set

if unknown_swiss:
    raise ValueError(
        f"{len(unknown_swiss)} Swiss-Prot IDs are absent from input FASTA."
    )

swiss = swiss.rename(
    columns={
        col: f"swissprot_{col}"
        for col in swiss.columns if col != "query"
    }
)

print("Swiss-Prot annotation records:", len(swiss))

# ------------------------------------------------------------
# 6. Merge both annotation datasets with complete protein list
# ------------------------------------------------------------

integrated = master.merge(
    egg,
    on="query",
    how="left",
    validate="one_to_one"
)

integrated = integrated.merge(
    swiss,
    on="query",
    how="left",
    validate="one_to_one"
)

if len(integrated) != len(master):
    raise ValueError("Integrated row count differs from input protein count.")

if integrated["query"].nunique() != len(master):
    raise ValueError("Duplicate or missing protein IDs after integration.")

# ------------------------------------------------------------
# 7. Combine GO and EC terms
# ------------------------------------------------------------

def combine_terms(*values):

    terms = []
    seen = set()

    for value in values:

        if pd.isna(value):
            continue

        for term in re.split(r"[;,]", str(value)):

            term = term.strip()

            if not term or term == "-":
                continue

            # Standardize eggNOG EC notation.

            term = re.sub(
                r"^ec:",
                "",
                term,
                flags=re.IGNORECASE
            )

            if term not in seen:
                terms.append(term)
                seen.add(term)

    return ";".join(terms) if terms else pd.NA


integrated["combined_GO"] = integrated.apply(
    lambda row: combine_terms(
        row.get("eggnog_GOs"),
        row.get("swissprot_Gene Ontology IDs")
    ),
    axis=1
)

integrated["combined_EC"] = integrated.apply(
    lambda row: combine_terms(
        row.get("eggnog_EC"),
        row.get("swissprot_EC number")
    ),
    axis=1
)

# ------------------------------------------------------------
# 8. Record annotation source
# ------------------------------------------------------------

egg_present = integrated["eggnog_seed_ortholog"].notna()

swiss_present = integrated["swissprot_accession"].notna()

integrated["annotation_source"] = "Neither"

integrated.loc[
    egg_present,
    "annotation_source"
] = "eggNOG only"

integrated.loc[
    swiss_present,
    "annotation_source"
] = "Swiss-Prot only"

integrated.loc[
    egg_present & swiss_present,
    "annotation_source"
] = "Both"

# ------------------------------------------------------------
# 9. Save integrated annotation table
# ------------------------------------------------------------

integrated.to_csv(
    output,
    sep="\t",
    index=False
)

print("\n========== INTEGRATION SUMMARY ==========")

print("Input proteins:", len(master))
print("Integrated rows:", len(integrated))
print("Unique protein IDs:", integrated["query"].nunique())
print("Total columns:", len(integrated.columns))

print("\n========== ANNOTATION SOURCES ==========")

for label, count in integrated["annotation_source"].value_counts().items():
    print(
        f"{label:20s}: "
        f"{count:6d} "
        f"({count/len(integrated)*100:.2f}%)"
    )

print("\n========== CONSOLIDATED ANNOTATIONS ==========")

print(
    "Proteins with GO terms:",
    integrated["combined_GO"].notna().sum()
)

print(
    "Proteins with EC numbers:",
    integrated["combined_EC"].notna().sum()
)

print("\nSaved:", output)

PY


# ============================================================
# 4. VALIDATE INTEGRATED ANNOTATION TABLE
# ============================================================
#
# QC
#
# Check:
# - Total rows
# - Unique protein IDs
# - Column count
# - Annotation source distribution
# - Example records
#
# ============================================================

python - <<PY
import pandas as pd
from pathlib import Path

file = Path("${INTEGRATED_DIR}") / "${SPECIES}_integrated_annotation.tsv"

df = pd.read_csv(file, sep="\t")

print("\n========== INTEGRATION VALIDATION ==========")

print("Rows:", len(df))
print("Unique protein IDs:", df["query"].nunique())
print("Columns:", len(df.columns))
print("Duplicate protein IDs:", df["query"].duplicated().sum())

print("\n========== ANNOTATION SOURCES ==========")
print(df["annotation_source"].value_counts())

print("\n========== FIRST FIVE RECORDS ==========")

print(
    df[[
        "query",
        "eggnog_Preferred_name",
        "swissprot_Protein names",
        "combined_GO",
        "combined_EC",
        "annotation_source"
    ]].head().to_string(index=False)
)

if len(df) != df["query"].nunique():
    raise ValueError("Protein ID validation failed.")

print("\nIntegration validation completed.")

PY


# ============================================================
# 5. FUNCTIONAL ANNOTATION COVERAGE
# ============================================================
#
# QC
#
# Calculate coverage for each annotation category.
#
# Missing values, empty strings and '-' are not counted
# as valid annotations.
#
# ============================================================

python - <<PY
import pandas as pd
from pathlib import Path

file = Path("${INTEGRATED_DIR}") / "${SPECIES}_integrated_annotation.tsv"

df = pd.read_csv(file, sep="\t")

total = len(df)

def valid_annotation(series):

    x = series.fillna("").astype(str).str.strip()

    return ~x.isin(["", "-", "NA", "NaN", "nan"])


columns = {
    "eggNOG preferred names": "eggnog_Preferred_name",
    "Swiss-Prot protein names": "swissprot_Protein names",
    "eggNOG GO terms": "eggnog_GOs",
    "Swiss-Prot GO terms": "swissprot_Gene Ontology IDs",
    "Combined GO terms": "combined_GO",
    "eggNOG EC numbers": "eggnog_EC",
    "Swiss-Prot EC numbers": "swissprot_EC number",
    "Combined EC numbers": "combined_EC",
    "eggNOG KEGG KO": "eggnog_KEGG_ko",
    "eggNOG KEGG pathways": "eggnog_KEGG_Pathway",
    "eggNOG Pfam domains": "eggnog_PFAMs"
}

print("\n========== FUNCTIONAL ANNOTATION COVERAGE ==========")

for label, col in columns.items():

    count = valid_annotation(df[col]).sum()

    print(
        f"{label:30s}: "
        f"{count:6d} "
        f"({count/total*100:6.2f}%)"
    )

# ------------------------------------------------------------
# Unique GO and EC identifiers
# ------------------------------------------------------------

print("\n========== UNIQUE GO TERMS ==========")

go_terms = set()

for value in df["combined_GO"].dropna():

    go_terms.update(
        term.strip()
        for term in value.split(";")
        if term.strip()
    )

print("Unique GO identifiers:", len(go_terms))

print("\n========== UNIQUE EC NUMBERS ==========")

ec_terms = set()

for value in df["combined_EC"].dropna():

    ec_terms.update(
        term.strip()
        for term in value.split(";")
        if term.strip()
    )

print("Unique EC entries:", len(ec_terms))

PY


# ============================================================
# 6. PLACEHOLDER AUDIT
# ============================================================
#
# QC
#
# Distinguish:
# - Missing values
# - '-' placeholders
# - Empty strings
#
# ============================================================

python - <<PY
import pandas as pd
from pathlib import Path

file = Path("${INTEGRATED_DIR}") / "${SPECIES}_integrated_annotation.tsv"

df = pd.read_csv(file, sep="\t")

columns = [
    "eggnog_Preferred_name",
    "swissprot_Protein names",
    "eggnog_GOs",
    "swissprot_Gene Ontology IDs",
    "combined_GO",
    "eggnog_EC",
    "swissprot_EC number",
    "combined_EC",
    "eggnog_KEGG_ko",
    "eggnog_KEGG_Pathway",
    "eggnog_PFAMs"
]

print("\n========== PLACEHOLDER AUDIT ==========")

for col in columns:

    x = df[col].fillna("").astype(str).str.strip()

    print(
        f"{col:35s}: "
        f"missing={df[col].isna().sum():5d}, "
        f"dash={(x == '-').sum():5d}, "
        f"empty={(x == '').sum():5d}"
    )

PY


# ============================================================
# 7. INSPECT CONSOLIDATED GO AND EC ANNOTATIONS
# ============================================================
#
# QC
#
# Check for:
# - Remaining '-' placeholders
# - Empty terms
# - Unique identifiers
#
# ============================================================

python - <<PY
import pandas as pd
from pathlib import Path

file = Path("${INTEGRATED_DIR}") / "${SPECIES}_integrated_annotation.tsv"

df = pd.read_csv(file, sep="\t")

for col in ["combined_GO", "combined_EC"]:

    values = df[col].dropna().astype(str)

    empty_records = 0
    empty_terms = 0

    dash_records = 0

    for value in values:

        terms = value.split(";")

        if any(term.strip() == "" for term in terms):

            empty_records += 1

            empty_terms += sum(
                term.strip() == ""
                for term in terms
            )

        if any(term.strip() == "-" for term in terms):

            dash_records += 1

    unique_terms = set()

    for value in values:

        unique_terms.update(
            term.strip()
            for term in value.split(";")
            if term.strip()
        )

    print(f"\n========== {col} ==========")

    print("Non-missing proteins:", len(values))
    print("Records containing empty terms:", empty_records)
    print("Total empty terms:", empty_terms)
    print("Records containing '-':", dash_records)
    print("Unique identifiers:", len(unique_terms))

    if empty_records > 0 or dash_records > 0:
        raise ValueError(f"QC failed for {col}.")

print("\nConsolidated GO and EC QC completed.")

PY


# ============================================================
# 8. FINAL OUTPUT CHECK
# ============================================================
#
# QC
#
# ============================================================

echo ""
echo "========== FINAL INTEGRATED OUTPUT =========="

ls -lh "${INTEGRATED_DIR}"

echo ""
echo "Functional annotation integration completed."
echo "Species: ${SPECIES}"
echo "Output: ${INTEGRATED_DIR}/${SPECIES}_integrated_annotation.tsv"

# ============================================================
# END
# ============================================================

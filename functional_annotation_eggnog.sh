#Functional annotation of BRAKER4 predicted proteins using eggNOG-mapper and DIAMOND.

###############################################################################

1. DEFINE PATHS

###############################################################################

#BRAKER4 results directory (CHANGE FOR EACH SPECIES)

RESULTS="/path/to/BR​​AKER4/results"

#eggNOG database directory (SAME FOR ALL SPECIES)

EGGNOG_DATA="/home/pranav/databases/eggnog"

#DIAMOND database

DIAMOND_DB="${EGGNOG_DATA}/eggnog_proteins.dmnd"

#Species name (CHANGE FOR EACH SPECIES)

SPECIES="V_komodoensis"

mkdir functional_annotation
#Working directory (CHANGE FOR EACH SPECIES)

WORKDIR="/home/pranav/eggnog_${SPECIES}"
#(put the path for funcitonal_annotation"
#Input and output directories

INPUTDIR="${WORKDIR}/input"
OUTDIR="${WORKDIR}/output"

mkdir -p "$INPUTDIR" "$OUTDIR"

###############################################################################

2. CHECK BRAKER4 PROTEIN FILES

###############################################################################

#List available protein files

ls -lh "$RESULTS"/braker*.aa.gz

#Check compressed FASTA integrity

zcat -t "$RESULTS/braker.aa.gz"
zcat -t "$RESULTS/braker.longest.aa.gz"

#Count all predicted protein isoforms

zcat "$RESULTS/braker.aa.gz" | grep -c '^>'

#Count longest protein isoforms (one representative per gene)

zcat "$RESULTS/braker.longest.aa.gz" | grep -c '^>'

###############################################################################

3. PREPARE PROTEIN FASTA

###############################################################################

#Extract longest protein isoform per gene

zcat "$RESULTS/braker.longest.aa.gz" \
> "${INPUTDIR}/${SPECIES}_longest.faa"


#generally the longest isoforms are used, to reduce the redundancy that can occur by including the other shorter isoforms. Selecting the longest coding isoform gives you one representative protein per locus.

#Check number of proteins

grep -c '^>' "${INPUTDIR}/${SPECIES}_longest.faa"

#Check FASTA headers and sequences

head -n 10 "${INPUTDIR}/${SPECIES}_longest.faa"

#Check FASTA size

ls -lh "${INPUTDIR}/${SPECIES}_longest.faa"

###############################################################################

4. RUN FULL PROTEOME ANNOTATION

###############################################################################

emapper.py \
    -i "${INPUTDIR}/${SPECIES}_longest.faa" \
    --itype proteins \
    -m diamond \
    --dmnd_algo auto \
    --dmnd_db "$DIAMOND_DB" \
    --data_dir "$EGGNOG_DATA" \
    --output "$SPECIES" \
    --output_dir "$OUTDIR" \
    --cpu 24

    #diamond is an analog of blast, works much faster than blast

###############################################################################

5. CHECK FULL ANNOTATION OUTPUTS

###############################################################################

#List output files

ls -lh "$OUTDIR"

#Number of annotation records

grep -vc '^#' "${OUTDIR}/${SPECIES}.emapper.annotations"

#Number of seed ortholog records

grep -vc '^#' "${OUTDIR}/${SPECIES}.emapper.seed_orthologs"

#Inspect annotation table

head -n 20 "${OUTDIR}/${SPECIES}.emapper.annotations"

###############################################################################

6. CALCULATE FULL PROTEOME ANNOTATION COVERAGE

###############################################################################

python - "${OUTDIR}/${SPECIES}.emapper.annotations" \
"${INPUTDIR}/${SPECIES}_longest.faa" <<'PY'

import pandas as pd
import sys

annotation_file = sys.argv[1]
fasta_file = sys.argv[2]

# Count input proteins
with open(fasta_file) as fh:
    input_count = sum(line.startswith(">") for line in fh)

# Read eggNOG header
with open(annotation_file) as fh:
    header = next(line for line in fh if line.startswith("#query"))

columns = header.lstrip("#").strip().split("\t")

# Read annotation records
df = pd.read_csv(
    annotation_file,
    sep="\t",
    comment="#",
    names=columns,
    header=None,
    dtype=str
)

print("\nINPUT AND OUTPUT CHECK")
print("----------------------")
print("Input proteins:", input_count)
print("Annotation records:", len(df))
print("Unique query IDs:", df["query"].nunique())

if len(df) == input_count and df["query"].nunique() == input_count:
    print("Record check: PASSED")
else:
    print("Record check: CHECK REQUIRED")

fields = [
    "Preferred_name",
    "GOs",
    "EC",
    "KEGG_ko",
    "KEGG_Pathway",
    "KEGG_Module",
    "KEGG_Reaction",
    "COG_category",
    "BRITE",
    "KEGG_TC",
    "CAZy",
    "PFAMs"
]

print("\nANNOTATION COVERAGE")
print("-------------------")

for field in fields:
    if field in df.columns:
        valid = df[field].notna() & ~df[field].isin(["-", ""])
        n = valid.sum()
        print(f"{field:20s} {n:6d}/{len(df)} ({n/len(df)*100:.1f}%)")

PY

###############################################################################

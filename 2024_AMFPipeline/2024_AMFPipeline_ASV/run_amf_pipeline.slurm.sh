#!/bin/bash
# ============================================================
# AMF LSU Pipeline - Master Jobscript
# ============================================================
# Orchestrates the full AMF LSU pipeline via SLURM job
# dependencies (afterok). Run with:
#
#   sbatch run_amf_pipeline.slurm.sh
#
# Auto-detects sample count from ./raw/*_R1_001.fastq.gz
# ============================================================
#SBATCH --job-name=AMF_pipeline
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=0-00:10:00
#SBATCH --output=./slurmOutputs/pipeline_master.out
#SBATCH --mail-user=m.dehollander@nioo.knaw.nl
# ============================================================

# ==================== CONFIG (edit here) ====================
R1CUTOFF=280              # forward read truncation length
R2CUTOFF=234              # reverse read truncation length
NSEQS_PER_SUBSET=15       # ASV sequences per RAXML tree-building subset
THREADS=40                 # parallel threads for DADA2 and blastn
C_ENV="amf_pipeline"      # conda environment name
SCRATCH_DIR="/lustre/scratch/NIOO/hollan01"  # shared scratch (must be visible on login + compute nodes)
# =============================================================

# Track submitted jobs for cleanup on failure
JOBS=()
trap 'echo "MASTER FAILED at line $LINENO"; echo "Submitted jobs: ${JOBS[*]}"; exit 1' ERR

set -u -o pipefail

# ---------- helpers ----------
add_job() { JOBS+=("$1"); }

# Resolve script directory (where this file lives)
SCRIPT_DIR="$(readlink -f "$0" | xargs dirname)"
cd "$SCRIPT_DIR"

echo "=== AMF Pipeline Master ==="
echo "Working directory: $SCRIPT_DIR"
echo "Script dir (for steps): $SCRIPT_DIR"

# ---------- preflight checks ----------
echo ""
echo "--- Preflight checks ---"

# Auto-detect sample count
R1_FILES=($(ls -1 ./raw/*_R1_001.fastq.gz 2>/dev/null))
R1_COUNT=${#R1_FILES[@]}
R2_COUNT=$(ls -1 ./raw/*_R2_001.fastq.gz 2>/dev/null | wc -l)

if [ "$R1_COUNT" -eq 0 ]; then
  echo "ERROR: No *_R1_001.fastq.gz files found in ./raw"
  exit 1
fi
if [ "$R1_COUNT" -ne "$R2_COUNT" ]; then
  echo "ERROR: Mismatch between R1 ($R1_COUNT) and R2 ($R2_COUNT) files in ./raw"
  exit 1
fi
NUM_SAMPLES=$R1_COUNT
echo "Detected $NUM_SAMPLES sample pairs in ./raw"

# Check required files
REQUIRED_FILES=(
  "V18_LSUDB_052025.fasta"
  "V18_LSUDB_052025_AMFONLY.fasta"
  "Root_V18_LSUDB_052025.newick"
  "AMFvisualizeRaw.sh"
  "AMFseqTrimParallel.sh"
  "AMFvisualizeTrimmed.sh"
  "AMFtrimmedToASVs.sh"
  "AMFalignseqs.sh"
  "AMFlaunchTrees.sh"
  "AMFbuildTree.sh"
  "AMFcladesExtract.sh"
  "AMFcladeTaxonomy.sh"
)

MISSING=()
for f in "${REQUIRED_FILES[@]}"; do
  if [ ! -f "./$f" ]; then
    MISSING+=("$f")
  fi
done
if [ ${#MISSING[@]} -gt 0 ]; then
  echo "ERROR: Missing required files: ${MISSING[*]}"
  exit 1
fi

# Create slurmOutputs if needed (needed for master output redirection)
mkdir -p ./slurmOutputs

echo "All preflight checks passed."
echo ""

# ---------- Step 1: Visualize raw reads ----------
echo "--- Step 1: Visualize raw reads ---"
job1=$(sbatch --parsable \
  --job-name=AMFvisualizeRaw \
  --export=C_ENV="$C_ENV" \
  AMFvisualizeRaw.sh "$SCRIPT_DIR")
add_job "$job1"
echo "  Submitted: $job1"

# ---------- Step 2: Trim primers (array job) ----------
echo "--- Step 2: Trim primers (array $NUM_SAMPLES samples, all concurrent) ---"
job2=$(sbatch --parsable \
  --job-name=trimseqs \
  --array=1-${NUM_SAMPLES} \
  --export=C_ENV="$C_ENV" \
  AMFseqTrimParallel.sh)
add_job "$job2"
echo "  Submitted: $job2"

# ---------- Step 3: Visualize trimmed reads (depends on steps 1 & 2) ----------
echo "--- Step 3: Visualize trimmed reads (depends on step1=$job1, step2=$job2) ---"
job3=$(sbatch --parsable \
  --job-name=AMFvisualizeTrimmed \
  --dependency=afterok:${job1}:${job2} \
  --export=C_ENV="$C_ENV" \
  AMFvisualizeTrimmed.sh "$SCRIPT_DIR")
add_job "$job3"
echo "  Submitted: $job3"

# ---------- Step 4: DADA2 denoising + chimera removal (depends on step 2 only) ----------
# Step 3 is visualization only — Step 4 needs only trimmed data (step2),
# so it can start as soon as trimming finishes, running in parallel with Step 3.
echo "--- Step 4: DADA2 + chimera removal (depends on step2=$job2) ---"
job4=$(sbatch --parsable \
  --job-name=trm2asv \
  --cpus-per-task=${THREADS} \
  --dependency=afterok:${job2} \
  --export=R1cutoff="$R1CUTOFF",R2cutoff="$R2CUTOFF",C_ENV="$C_ENV",THREADS="$THREADS" \
  AMFtrimmedToASVs.sh "$SCRIPT_DIR")
add_job "$job4"
echo "  Submitted: $job4"

# ---------- Step 5: Align sequences + build alignment (depends on step 4) ----------
echo "--- Step 5: Align sequences (depends on step4=$job4) ---"
job5=$(sbatch --parsable \
  --job-name=Alignseqs \
  --dependency=afterok:${job4} \
  --export=R1cutoff="$R1CUTOFF",R2cutoff="$R2CUTOFF",C_ENV="$C_ENV" \
  AMFalignseqs.sh "$SCRIPT_DIR")
add_job "$job5"
echo "  Submitted: $job5"

# ---------- Step 6: Launch tree building (depends on step 5) ----------
echo "--- Step 6: Launch tree building (depends on step5=$job5) ---"
# AMFlaunchTrees.sh only submits the AMFbuildTree array — it does NOT wait
# for the trees to be built. We wrap it in a job that:
#   1. Runs the launcher (which submits the buildTree array)
#   2. Captures the inner buildTree job ID from stdout
#   3. Waits for the buildTree array to complete before exiting
# This ensures step 7 (cladesExtract) only runs after trees are done.

WRAPPER_SCRIPT="${SCRATCH_DIR}/launch_trees_wrapper.sh"
cat > "$WRAPPER_SCRIPT" << 'WRAPPER_EOF'
#!/bin/bash
set -euo pipefail
SCRIPT_DIR="$1"
C_ENV="$2"
NSEQS_PER_SUBSET="$3"
cd "$SCRIPT_DIR"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate "$C_ENV"

echo "=== Running AMFlaunchTrees.sh ==="
OUTPUT=$(bash AMFlaunchTrees.sh "$C_ENV" "$SCRIPT_DIR" "$NSEQS_PER_SUBSET")
echo "$OUTPUT"

# Extract the inner buildTree array job ID
INNER_JOB=$(echo "$OUTPUT" | grep -oP 'Submitted batch job \K[0-9]+')
echo "Captured inner buildTree job ID: $INNER_JOB"

# Wait for all tree-building array tasks to finish
echo "Waiting for tree building (job $INNER_JOB) to complete..."
while squeue -j $INNER_JOB -h 2>/dev/null | grep -q .; do
  sleep 30
done

# Check final status for any failures
FAILURES=$(sacct -j $INNER_JOB --parsable --format=State 2>/dev/null | tail -n +2 | \
  grep -cE '^(FAILED|TIMEOUT|NODE_FAIL|CANCELLED|OUT_OF_MEMORY|BOOT_FAIL)' || true)

if [ "$FAILURES" -gt 0 ]; then
  echo "ERROR: $FAILURES tree-building task(s) failed:"
  sacct -j $INNER_JOB --parsable --format=JobID,State 2>/dev/null | tail -n +2 | \
    grep -E '^(FAILED|TIMEOUT|NODE_FAIL|CANCELLED|OUT_OF_MEMORY|BOOT_FAIL)'
  exit 1
fi

echo "=== All tree-building tasks completed successfully ==="
WRAPPER_EOF
chmod +x "$WRAPPER_SCRIPT"

job6=$(sbatch --parsable \
  --job-name=launchTrees \
  --ntasks=1 \
  --cpus-per-task=1 \
  --mem-per-cpu=1G \
  --time=0-01:00:00 \
  --output=./slurmOutputs/launchTrees.out \
  --dependency=afterok:${job5} \
  --export=NSEQS_PER_SUBSET="$NSEQS_PER_SUBSET" \
  "$WRAPPER_SCRIPT" "$SCRIPT_DIR" "$C_ENV" "$NSEQS_PER_SUBSET")
add_job "$job6"
echo "  Submitted launcher: $job6 (waits for tree build jobs)"

# ---------- Step 7: Extract clades (depends on step 6 — trees are done) ----------
echo "--- Step 7: Extract clades (depends on step6=$job6, trees built) ---"
job7=$(sbatch --parsable \
  --job-name=AMFcladesExtract \
  --dependency=afterok:${job6} \
  --export=C_ENV="$C_ENV" \
  AMFcladesExtract.sh)
add_job "$job7"
echo "  Submitted: $job7"

# ---------- Step 8: Generate taxonomy table (depends on step 7) ----------
echo "--- Step 8: Generate taxonomy table (depends on step7=$job7) ---"
job8=$(sbatch --parsable \
  --job-name=AMFcladeTaxonomy \
  --dependency=afterok:${job7} \
  --export=C_ENV="$C_ENV" \
  AMFcladeTaxonomy.sh)
add_job "$job8"
echo "  Submitted: $job8"

# ---------- Summary ----------
echo ""
echo "=== Pipeline submission complete ==="
echo "Job chain:"
echo "  Step 1 (visualize raw) : $job1"
echo "  Step 2 (trim)          : $job2 (array 1-${NUM_SAMPLES}, all concurrent)"
echo "  Step 3 (visualize trim): $job3 (afterok: $job1, $job2)"
echo "  Step 4 (DADA2)         : $job4 (afterok: $job2)"
echo "  Step 5 (align)         : $job5 (afterok: $job4)"
echo "  Step 6 (launch trees)  : $job6 (afterok: $job5; waits for inner buildTree)"
echo "  Step 7 (clades)        : $job7 (afterok: $job6)"
echo "  Step 8 (taxonomy)      : $job8 (afterok: $job7)"
echo ""
echo "Monitor with: squeue -u \$USER"
echo "Details with: sacct -j $(echo "${JOBS[@]}" | tr ' ' ',') --format=jobid,jobname,state,exit"

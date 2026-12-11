#!/usr/bin/env bash
#SBATCH --job-name=hnec_pipeline
#SBATCH --partition=xeon_0384
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#
# Hidden Nucleotide-Level Evolutionary Constraints
# Milestone 2: curated CDS -> codon alignment
#
# Runs the whole chain in one go and verifies the result. Every step is
# deterministic, so re-running overwrites the outputs with identical files.
#
#   1. normalise   line endings and record IDs
#   2. nostop      remove the terminal stop codon
#   3. translate   EMBOSS transeq
#   4. align       MUSCLE  (protein alignment)
#   5. backtrans   trimAl  (codon alignment)
#   6. validate    exits non-zero if any check fails
#
# Usage:
#   bash pipeline.sh              run here (fine, takes about a minute)
#   sbatch pipeline.sh            submit to SLURM
#   bash pipeline.sh --skip-align rerun only the preparation steps
#
# set -e  stop at the first failing command, instead of carrying on with
#         half-finished files
# set -u  stop if an unset variable is used, which catches typos in names
# set -o pipefail  a failure anywhere in a pipe fails the whole pipe
set -euo pipefail

# ----------------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------------

PROJECT="${PROJECT:-/lisc/data/scratch/cube/hidden_evoconst}"
BRANCH="${BRANCH:-matej}"
SEGMENTS=(HA NP NA)

MODULE_EMBOSS="EMBOSS/6.6.0-foss-2025a"
MODULE_MUSCLE="MUSCLE/5.3"
MODULE_TRIMAL="trimAl/1.5.1-GCCcore-13.3.0"

# SLURM sets SLURM_CPUS_PER_TASK; fall back to 4 when run interactively.
THREADS="${SLURM_CPUS_PER_TASK:-4}"

SKIP_ALIGN=0
[ "${1:-}" = "--skip-align" ] && SKIP_ALIGN=1

CDS_DIR="${PROJECT}/${BRANCH}/data/processed"
PROT_DIR="${PROJECT}/${BRANCH}/proteins"
ALN_DIR="${PROJECT}/${BRANCH}/alignments"

# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------

log() { printf '[%s] %s\n' "$(date '+%H:%M:%S')" "$*"; }

die() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

# "module" is a shell function and is not always defined in a non-interactive
# shell, so initialise it if necessary.
load_module() {
    if ! command -v module >/dev/null 2>&1; then
        for init in /etc/profile.d/modules.sh /etc/profile.d/lmod.sh \
                    /usr/share/lmod/lmod/init/bash; do
            [ -f "$init" ] && source "$init" && break
        done
    fi
    module load "$1"
}

# Concatenate each FASTA record onto one line as "ID<TAB>SEQUENCE".
# Used for comparisons that must ignore how the lines happen to be wrapped.
FASTA_LINEARISE='/^>/{if(s)print n"\t"s; n=substr($0,2); s=""; next}
                 {s=s $0}
                 END{if(n)print n"\t"s}'

# Length of the first record, i.e. the alignment width.
fasta_width() {
    awk '/^>/{if(n)exit; n=1; next}{s=s $0} END{print length(s)}' "$1"
}

count_records() { grep -c '^>' "$1"; }

count_gaps() { grep -v '^>' "$1" | tr -cd '-' | wc -c; }

# ----------------------------------------------------------------------------
# Step 1: normalise
# ----------------------------------------------------------------------------
# Two problems are fixed here, both of which are silent: nothing crashes,
# the results are simply wrong.
#
#   CRLF line endings  EMBOSS strips \r on read but awk does not, so any
#                      sequence-level editing is off by one character per line.
#   "|" in record IDs  EMBOSS splits sequence names there, which breaks the
#                      CDS <-> protein correspondence back-translation needs.
#
# This step rewrites records, it never removes them, so the record count must
# come through unchanged. Artefact records are excluded upstream instead, by
# scripts/curate_dataset.py, which rejects any CDS whose alphabet is not ACGT.
# Until December 2026 two records were excluded here by accession; they are
# documented in README.md under "Dataset history" and are absent from the
# current download.

step_normalise() {
    log "step 1: normalising line endings and record IDs"
    for SEG in "${SEGMENTS[@]}"; do
        local in="${CDS_DIR}/${SEG}_cds.fasta"
        local out="${CDS_DIR}/${SEG}_cds_u.fasta"
        [ -f "$in" ] || die "missing input: $in"

        sed 's/\r$//; s/|/_/g' "$in" > "$out"

        local before after
        before=$(count_records "$in")
        after=$(count_records "$out")
        [ "$before" -eq "$after" ] \
            || die "${SEG}: ${before} records in, ${after} out -- normalisation lost records"
        log "  ${SEG}: ${after} records"
    done
}

# ----------------------------------------------------------------------------
# Step 2: remove the terminal stop codon
# ----------------------------------------------------------------------------
# "*" is not an amino acid and protein aligners do not treat it consistently.
# It is removed from the CDS rather than trimmed off the protein afterwards,
# so that len(CDS) == 3 * len(protein) keeps holding -- back-translation
# depends on that relation.
#
# The record has to be assembled first because FASTA sequences are wrapped
# across lines, so the final codon cannot be found with a line-wise sed.

step_nostop() {
    log "step 2: removing terminal stop codons"
    for SEG in "${SEGMENTS[@]}"; do
        local in="${CDS_DIR}/${SEG}_cds_u.fasta"
        local out="${CDS_DIR}/${SEG}_cds_nostop.fasta"

        awk '/^>/{if(seq)emit(); print; seq=""; next}
             {seq = seq $0}
             END{if(seq)emit()}
             function emit(   s,i){
                 s = substr(seq, 1, length(seq)-3)
                 for(i=1; i<=length(s); i+=60) print substr(s, i, 60)
             }' "$in" > "$out"

        local width
        width=$(fasta_width "$out")
        (( width % 3 == 0 )) \
            || die "${SEG}: CDS length ${width} is not divisible by 3"
        log "  ${SEG}: ${width} nt per record"
    done
}

# ----------------------------------------------------------------------------
# Step 3: translate
# ----------------------------------------------------------------------------
# transeq appends the frame number to every sequence name ("_1"), which has to
# come off again: back-translation pairs protein and CDS by name.

step_translate() {
    log "step 3: translating (transeq)"
    load_module "$MODULE_EMBOSS"
    mkdir -p "$PROT_DIR"

    for SEG in "${SEGMENTS[@]}"; do
        transeq -sequence "${CDS_DIR}/${SEG}_cds_nostop.fasta" \
                -outseq   "${PROT_DIR}/${SEG}_prot.fasta" \
                -frame 1
        sed -i '/^>/ s/_1$//' "${PROT_DIR}/${SEG}_prot.fasta"
        log "  ${SEG}: $(count_records "${PROT_DIR}/${SEG}_prot.fasta") proteins"
    done
}

# ----------------------------------------------------------------------------
# Step 4: protein alignment
# ----------------------------------------------------------------------------
# MUSCLE 5 uses -align/-output; version 3 used -in/-out, and most tutorials
# online still show the old form.

step_align() {
    log "step 4: aligning proteins (MUSCLE, ${THREADS} threads)"
    load_module "$MODULE_MUSCLE"
    mkdir -p "$ALN_DIR"

    for SEG in "${SEGMENTS[@]}"; do
        local t0 t1
        t0=$(date +%s)
        muscle -align  "${PROT_DIR}/${SEG}_prot.fasta" \
               -output "${ALN_DIR}/${SEG}_prot_aln.afa" \
               -threads "$THREADS"
        t1=$(date +%s)
        log "  ${SEG}: $((t1 - t0)) s, width $(fasta_width "${ALN_DIR}/${SEG}_prot_aln.afa")"
    done
}

# ----------------------------------------------------------------------------
# Step 5: back-translation
# ----------------------------------------------------------------------------
# Replaces every aligned amino acid with the codon it came from, giving a
# nucleotide alignment whose codon boundaries are correct by construction.
# No trimming is applied: the alignments carry no gaps, so there is nothing
# to trim.

step_backtrans() {
    log "step 5: back-translating (trimAl)"
    load_module "$MODULE_TRIMAL"

    for SEG in "${SEGMENTS[@]}"; do
        trimal -in        "${ALN_DIR}/${SEG}_prot_aln.afa" \
               -backtrans "${CDS_DIR}/${SEG}_cds_nostop.fasta" \
               -out       "${ALN_DIR}/${SEG}_codon_aln.fasta"
        log "  ${SEG}: width $(fasta_width "${ALN_DIR}/${SEG}_codon_aln.fasta")"
    done
}

# ----------------------------------------------------------------------------
# Step 6: validation
# ----------------------------------------------------------------------------
# Each of these can fail silently in the steps above, and each would invalidate
# the analysis rather than crash it.

step_validate() {
    log "step 6: validating"
    local failed=0

    for SEG in "${SEGMENTS[@]}"; do
        local cds="${CDS_DIR}/${SEG}_cds_nostop.fasta"
        local prot="${PROT_DIR}/${SEG}_prot.fasta"
        local paln="${ALN_DIR}/${SEG}_prot_aln.afa"
        local caln="${ALN_DIR}/${SEG}_codon_aln.fasta"
        local problems=()

        # same number of records everywhere
        local n_cds n_prot n_caln
        n_cds=$(count_records "$cds")
        n_prot=$(count_records "$prot")
        n_caln=$(count_records "$caln")
        [ "$n_cds" = "$n_prot" ] || problems+=("CDS ${n_cds} vs protein ${n_prot}")
        [ "$n_cds" = "$n_caln" ] || problems+=("CDS ${n_cds} vs codon alignment ${n_caln}")

        # identical IDs in identical order: back-translation pairs by position
        diff <(grep '^>' "$cds") <(grep '^>' "$prot") >/dev/null \
            || problems+=("CDS and protein IDs differ or are out of order")

        # no leftover frame suffix
        grep -q '_1$' "$prot" && problems+=("protein IDs still end in _1")

        # no stop codons left in the protein
        grep -v '^>' "$prot" | grep -q '\*' \
            && problems+=("protein contains a stop codon")

        # len(CDS) == 3 * len(protein)
        local nt aa
        nt=$(grep -v '^>' "$cds"  | tr -d '\n' | wc -c)
        aa=$(grep -v '^>' "$prot" | tr -d '\n' | wc -c)
        [ "$nt" -eq $((aa * 3)) ] || problems+=("nt ${nt} != 3 x aa ${aa}")

        # codon alignment is exactly three times the protein alignment
        local wp wc
        wp=$(fasta_width "$paln")
        wc=$(fasta_width "$caln")
        [ "$wc" -eq $((wp * 3)) ] || problems+=("codon width ${wc} != 3 x ${wp}")

        # back-translation must reproduce the input CDS exactly
        diff <(awk "$FASTA_LINEARISE" "$cds"  | sort) \
             <(awk "$FASTA_LINEARISE" "$caln" | tr -d '-' | sort) >/dev/null \
            || problems+=("back-translation does not match the input CDS")

        if [ ${#problems[@]} -eq 0 ]; then
            log "  ${SEG}: OK  ${n_cds} records, ${wp} aa / ${wc} nt, $(count_gaps "$caln") gaps"
        else
            failed=1
            log "  ${SEG}: FAILED"
            printf '      - %s\n' "${problems[@]}"
        fi
    done

    [ "$failed" -eq 0 ] || die "validation failed, see above"
    log "all segments passed"
}

# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

log "project ${PROJECT}, branch ${BRANCH}"
cd "$PROJECT"

step_normalise
step_nostop
step_translate

if [ "$SKIP_ALIGN" -eq 0 ]; then
    step_align
    step_backtrans
    step_validate
else
    log "skipping alignment, back-translation and validation (--skip-align)"
fi

log "pipeline finished"

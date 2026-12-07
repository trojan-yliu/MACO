#!/usr/bin/env bash
# =============================================================================
# raw_data_preprocessing.sh
#
# Build the two files that maco.py norm reads. Long reads are assembled
# with metaFlye. Hi-C reads are cleaned, mapped to that assembly, and
# name-sorted. Marker search and the 30 bp aligned 5' tip stay inside
# maco.py norm. The script activates the conda environment maco_prep
# before it runs any tool.
#
# Products, in the directory given by --output. There is no default:
#   OUT/assembly/assembly.fasta
#   OUT/hic/MAP_HIC_SORTED.bam
#
# Steps:
#
#   long reads
#       Length and quality cuts follow the datasets behind the paper.
#       ONT raw drops reads shorter than 500 nt and applies no quality cut.
#       ONT R10 / Q20 keeps reads of at least 1,000 nt with mean Phred at
#       least 10, and Flye is called with --nano-hq.
#       PacBio HiFi keeps reads of at least 1,000 nt with mean Phred at
#       least 20. A BAM rq tag, when present, must be at least 0.99.
#       Flye uses --hifi-error 0.003, or --read-error 0.003 on older Flye.
#       PacBio CLR keeps reads of at least 1,000 nt with an
#       error-probability mean Phred of at least 7.
#
#   assembly
#       metaFlye, always with --meta --plasmids. --min-overlap defaults
#       to 2,000. An assembly the user already has skips this step.
#
#   Hi-C
#       bbduk adapters, ktrim=r k=23 mink=11 hdist=1 minlen=50 tpe tbo
#       bbduk trimq=10 qtrim=r ftm=5 minlen=50
#       bbduk ftl=10
#       clumpify dedupe
#       bwa mem -5SP
#       samtools view -F 0x904     unmapped, secondary, supplementary
#       samtools view -q 30
#       samtools sort -n           MACO requires HD-SO:queryname
#
# How to run:
#
#   The same HiFi run, three ways. Change the file names to yours.
#   On a cluster, also change YOUR_PARTITION and YOUR_ACCOUNT.
#   --cpus-per-task=32 is the thread count, because these commands do
#   not pass --threads.
#
#   1. Terminal:
#        bash raw_data_preprocessing.sh \
#            --platform pacbio-hifi \
#            --long-reads hifi.fastq.gz \
#            --hic-r1 hic_R1.fastq.gz \
#            --hic-r2 hic_R2.fastq.gz \
#            --output results/prep
#
#   2. Cluster, one command. This file stays as it is:
#        sbatch --partition=YOUR_PARTITION --account=YOUR_ACCOUNT \
#            --cpus-per-task=32 --mem=128G --time=48:00:00 \
#            raw_data_preprocessing.sh \
#            --platform pacbio-hifi \
#            --long-reads hifi.fastq.gz \
#            --hic-r1 hic_R1.fastq.gz \
#            --hic-r2 hic_R2.fastq.gz \
#            --output results/prep
#
#   3. Cluster, a second file. Save the following as submit.sh, then run
#      sbatch submit.sh. The #SBATCH lines belong only in submit.sh.
#        #!/bin/bash
#        #SBATCH --job-name=maco_prep
#        #SBATCH --partition=YOUR_PARTITION
#        #SBATCH --account=YOUR_ACCOUNT
#        #SBATCH --cpus-per-task=32
#        #SBATCH --mem=128G
#        #SBATCH --nodes=1
#        #SBATCH --time=48:00:00
#        bash raw_data_preprocessing.sh \
#            --platform pacbio-hifi \
#            --long-reads hifi.fastq.gz \
#            --hic-r1 hic_R1.fastq.gz \
#            --hic-r2 hic_R2.fastq.gz \
#            --output results/prep
#
# Layout of this file
#   Startup ........... refuse sh, bash older than 4, and Windows CRLF
#   Settings .......... flags and the values filled in from --platform
#   Help .............. usage text
#   Logging ........... one log, with a banner at the start and end of each step
#   Checkpoints ....... skip a finished step when its inputs are unchanged
#   Command line ...... parse flags
#   Platform .......... six chemistries and their cuts
#   Programs .......... path checks, then flye, BBDuk, Clumpify, bwa, samtools
#   Discover .......... turn paths into a read list
#   Long reads ........ filter, then hand one FASTQ to Flye
#   Assembly .......... metaFlye, or a FASTA the user already has
#   Hi-C clean ........ BBDuk and Clumpify
#   Hi-C map .......... bwa mem -5SP and a name-sorted BAM
#   Finish ............ DONE, and the next command at the end of the log
#   main .............. the order of those steps
#   Embedded Python ... FASTQ discovery, mate pairing, and the length/quality filter
#                       There is no separate .py to copy. python3 comes from maco_prep.
# =============================================================================


# =============================================================================
# Startup
#
# sh does not implement this script. bash 4 is required for ${var,,} and for
# arrays. A CRLF copy breaks line continuations
# on Linux, so the script stops and asks for dos2unix instead of failing
# halfway through Flye.
# set -euo pipefail: a failed command, an unset variable, or a failed pipe
# aborts the run. errtrace lets the ERR trap fire inside functions.
# =============================================================================
if [[ -z "${BASH_VERSION:-}" ]]; then
  echo "ERROR: run this with bash, not sh." >&2
  echo "  bash raw_data_preprocessing.sh --help" >&2
  exit 1
fi
if [[ "${BASH_VERSINFO[0]}" -lt 4 ]]; then
  echo "ERROR: bash 4 or newer is required." >&2
  exit 1
fi
if grep -q $'\r' "$0" 2>/dev/null; then
  echo "ERROR: raw_data_preprocessing.sh has Windows CRLF line endings. Convert it to Unix LF (dos2unix) and rerun." >&2
  exit 1
fi

set -euo pipefail
set -o errtrace


# =============================================================================
# Settings
#
# PREP_VERSION is stored in every checkpoint. Bumping it makes old outputs
# rebuild instead of being reused under new rules.
# Empty strings below mean the user did not pass that flag. Platform cuts
# (MIN_LEN, MIN_Q, Q_MODE, FLYE_FLAG) are filled by apply_platform_defaults.
# ORIGINAL_ARGS is only for the log line.
# =============================================================================
PREP_VERSION=1.0
TAB=$'\t'
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PYTHON="python3"
MACO_PY="${SCRIPT_DIR}/../maco.py"

PLATFORM=""
OUTPUT=""
ASSEMBLY=""
THREADS=""
MIN_OVERLAP=""
USER_MIN_LEN=""
USER_MIN_Q=""
JAVA_MEM=""
FORCE=0
NO_FILTER=0
DRY_RUN=0
LONG_ARGS=()
HIC_PATHS=()
HIC_R1=()
HIC_R2=()
ORIGINAL_ARGS=("$@")

MIN_LEN=""
MIN_Q=""
Q_MODE=""
MAX_AMB=""
CHECK_Q0=0
FLYE_FLAG=""
HIFI_ERROR="none"
FLYE_READS=""
ASSEMBLY_FASTA=""
HIC_BAM=""
BBDUK=""
CLUMPIFY=""
SORT_TMP=""
MAP_PARTIAL=""
WORK=""
HIFI_EXTRA=()
CK_LINES=()
CK_OUTPUTS=()
CK_RESULT=""


# =============================================================================
# Help
#
# Printed by -h / --help and returned before python3 is required, so
# `bash raw_data_preprocessing.sh --help` works on a machine that has not installed
# the read tools yet.
# =============================================================================
usage() {
  cat <<'EOF'
Usage
  bash raw_data_preprocessing.sh --platform PLATFORM --long-reads READS \
      --hic-r1 R1 --hic-r2 R2 --output DIR

  Turn raw long reads and paired-end Hi-C into the two files MACO reads.
  --output is required. Nothing is written next to maco.py:

      OUT/assembly/assembly.fasta
      OUT/hic/MAP_HIC_SORTED.bam

  The log ends with the python maco.py norm command and the runtime
  in days, hours, and minutes.
  The same command can be rerun: finished steps whose inputs did not change
  are skipped. --force rebuilds them.

Required
  --output DIR          where the assembly and the Hi-C BAM are written
  --platform NAME       how the long reads were sequenced (not needed with --assembly)
  --long-reads PATH     a FASTQ/FASTA/BAM file, several files, or a directory
                        repeat the flag, or list several paths before the next flag
  --assembly FASTA      skip metaFlye and map Hi-C to this assembly instead

  and one Hi-C input:
  --hic PATH            a directory of R1/R2 FASTQs, or one paired-end BAM
                        (repeat --hic to add another directory or BAM)
  --hic-r1 R1           explicit mates; repeat once per lane, in the same order
  --hic-r2 R2           as --hic-r1

Platforms
  ont-raw       ONT R9, or raw / HAC / FAST basecalls
                Flye --nano-raw. Drop reads shorter than 500 nt. No quality cut.
  ont-hq        ONT R10, Q20, duplex, or SUP basecalls
                Flye --nano-hq. >= 1000 nt, mean Phred >= 10.
  ont-corr      corrected ONT. Flye --nano-corr. Drop reads shorter than 500 nt.
  pacbio-hifi   PacBio HiFi or CCS (also: hifi, ccs)
                Flye --pacbio-hifi, --meta, --plasmids, --hifi-error 0.003.
                >= 1000 nt, mean Phred >= 20. A BAM with rq tags keeps rq >= 0.99.
                FASTQ that looks uncalled (most reads at Phred 0) is rejected.
  pacbio-raw    PacBio CLR or subreads (also: clr, subreads)
                Flye --pacbio-raw. >= 1000 nt, mean Phred >= 7.
  pacbio-corr   corrected PacBio. Flye --pacbio-corr. Drop reads shorter than 1000 nt.

  "ont" means ont-raw. Say ont-hq for R10 Q20/SUP reads. "pacbio" alone is
  rejected: say pacbio-hifi or pacbio-raw.

  FASTQ, FASTA, and unaligned or aligned BAM are accepted, gzip included.
  FAST5, POD5, SRA, and bz2 are not. Pair names such as _R1/_R2, .R1., _1/_2,
  and Illumina _R1_001 are detected. Anything else needs --hic-r1 and --hic-r2.

Hi-C clean-up (same parameters for every platform)
  bbduk adapter trim, quality trim, 10 bp 5' trim, clumpify duplicate removal,
  then bwa mem -5SP against the assembly. Unmapped, secondary, and supplementary
  alignments are dropped, then MAPQ below 30, then a name sort.
  maco.py norm applies the extra 30 bp aligned-tip rule itself.

Other options
  --threads N         default: SLURM_CPUS_PER_TASK, otherwise all cores
  --min-len N         override the length cut
  --min-q N           override the mean Phred cut; 0 turns the quality cut off
  --min-overlap N     Flye overlap, default 2000
  --java-mem SIZE     BBDuk/Clumpify heap, for example 32g. Default: BBTools decides
  --no-filter         do not length-filter or quality-filter the long reads
  --force             rebuild finished steps
  --dry-run           show the files, the Flye preset, and the cuts, then exit
  -h, --help          this help

Every real run and every --dry-run activates the conda environment maco_prep.
Create it once. It is separate from maco_env.yaml:

  conda env create -f Preprocessing_Scripts/maco_prep.yaml

maco_prep supplies python3, java, gzip, awk, flye, bwa, samtools, bbduk.sh,
and clumpify.sh. bbduk.sh and clumpify.sh are the copies from that
environment's bbmap package.

Examples
  bash raw_data_preprocessing.sh --platform ont-raw --long-reads ont.fastq.gz \
      --hic-r1 hic_R1.fastq.gz --hic-r2 hic_R2.fastq.gz --output results/prep

  bash raw_data_preprocessing.sh --platform pacbio-hifi --long-reads hifi_reads/ \
      --hic hic_lanes/ --output results/prep

  bash raw_data_preprocessing.sh --assembly contigs.fasta \
      --hic-r1 hic_R1.fastq.gz --hic-r2 hic_R2.fastq.gz --output results/prep
EOF
}


# =============================================================================
# Logging and failure
#
# One log. After main redirects, the terminal and
# logs/raw_data_preprocessing.log are the same stream. A step is a banner,
# the program output that belongs to that step, then an END line with the
# elapsed time. Detail lines use INFO. Nothing is split into a second log.
#
# die() is a problem this script understands (bad flags, empty BAM, Flye
# produced no FASTA). The ERR trap is everything else: a program exited
# non-zero. Both write OUT/FAILED and remove OUT/DONE, but only when a real
# run has already created the output directory. --dry-run must not touch an
# existing OUT.
# cleanup_map_tmp removes the name-sort scratch and a .partial BAM so a
# failed map cannot be mistaken for a finished one. cleanup_work removes the
# temporary directory that holds the discovered file lists.
# =============================================================================
LOG_RULE='================================================================================'
RUN_T0=0
STEP_T0=0
STEP_NAME=

ts() { date '+%F %T'; }

fmt_elapsed() {
  local s=$1 h m
  h=$((s / 3600))
  m=$(((s % 3600) / 60))
  s=$((s % 60))
  if [[ "${h}" -gt 0 ]]; then
    printf '%dh %02dm %02ds' "${h}" "${m}" "${s}"
  elif [[ "${m}" -gt 0 ]]; then
    printf '%dm %02ds' "${m}" "${s}"
  else
    printf '%ds' "${s}"
  fi
}

fmt_runtime() {
  local s=$1 total days hours minutes
  local day_word hour_word minute_word
  total=$(( (s + 30) / 60 ))
  if [[ "${s}" -gt 0 && "${total}" -eq 0 ]]; then
    total=1
  fi
  days=$((total / 1440))
  hours=$(( (total % 1440) / 60 ))
  minutes=$((total % 60))
  if [[ "${days}" -eq 1 ]]; then day_word=day; else day_word=days; fi
  if [[ "${hours}" -eq 1 ]]; then hour_word=hour; else hour_word=hours; fi
  if [[ "${minutes}" -eq 1 ]]; then minute_word=minute; else minute_word=minutes; fi
  printf '%d %s %d %s %d %s' \
    "${days}" "${day_word}" "${hours}" "${hour_word}" "${minutes}" "${minute_word}"
}

log_info()  { printf '[%s] %-5s %s\n' "$(ts)" "INFO" "$*"; }
log_warn()  { printf '[%s] %-5s %s\n' "$(ts)" "WARN" "$*"; }
log_error() { printf '[%s] %-5s %s\n' "$(ts)" "ERROR" "$*" >&2; }

log_kv() {
  printf '[%s] %-5s %-12s %s\n' "$(ts)" "INFO" "$1" "$2"
}

log_banner() {
  printf '\n%s\n[%s] %-5s %s\n%s\n' "${LOG_RULE}" "$(ts)" "$1" "$2" "${LOG_RULE}"
}

log_step_begin() {
  STEP_NAME=$1
  STEP_T0=$(date +%s)
  log_banner START "${STEP_NAME}"
}

log_step_end() {
  local elapsed=$(( $(date +%s) - STEP_T0 ))
  printf '[%s] %-5s %s    %s\n' "$(ts)" "END" "${STEP_NAME}" "$(fmt_elapsed "${elapsed}")"
}

cleanup_map_tmp() {
  if [[ -n "${SORT_TMP:-}" && -d "${SORT_TMP}" ]]; then
    rm -rf "${SORT_TMP}" || true
  fi
  if [[ -n "${MAP_PARTIAL:-}" && -f "${MAP_PARTIAL}" ]]; then
    rm -f "${MAP_PARTIAL}" || true
  fi
}

cleanup_work() {
  if [[ -n "${WORK:-}" && -d "${WORK}" ]]; then
    rm -rf "${WORK}" || true
  fi
}

die() {
  log_error "$*"
  cleanup_map_tmp
  cleanup_work
  if [[ "${DRY_RUN:-0}" -eq 0 && -n "${OUTPUT:-}" && -d "${OUTPUT}" ]]; then
    printf '%s\n' "$*" > "${OUTPUT}/FAILED" || true
    rm -f "${OUTPUT}/DONE" || true
  fi
  exit 1
}

on_err() {
  local rc=$?
  local line=$1
  log_error "command failed (exit ${rc}) at line ${line}: ${BASH_COMMAND}"
  cleanup_map_tmp
  cleanup_work
  if [[ "${DRY_RUN:-0}" -eq 0 && -n "${OUTPUT:-}" && -d "${OUTPUT}" ]]; then
    {
      printf 'exit\t%s\n' "${rc}"
      printf 'line\t%s\n' "${line}"
      printf 'command\t%s\n' "${BASH_COMMAND}"
    } > "${OUTPUT}/FAILED" || true
    rm -f "${OUTPUT}/DONE" || true
  fi
  exit "${rc}"
}
trap 'on_err $LINENO' ERR


# =============================================================================
# Paths and checkpoints
#
# abspath
#   python realpath, so a symlink and the file it names compare equal.
# file_sig
#   size, mtime, absolute path. Checkpoints store that triple. This is not a
#   content hash: two different files with the same size and a preserved
#   mtime look the same.
# begin_ckpt / add_param / add_input / add_output
#   Collect the lines for one step. add_input records the user's file, not
#   a product of an earlier step, except where the step really depends on
#   that product (the mapper depends on the deduplicated FASTQ).
# ckpt_inputs_match
#   Compare param and input lines only. The grep sits inside `if` so a
#   checkpoint with no such lines returns "not reusable" under pipefail.
# ckpt_reuse
#   Also require every recorded output to still exist, be non-empty, and
#   have the size and mtime saved at the end of the successful run.
#   Sets CK_RESULT from the result line (the FASTQ Flye should read).
# save_ckpt
#   Write to *.tmp and rename, so a crash does not leave a half checkpoint
#   that a later run would trust.
# =============================================================================
abspath() {
  "${PYTHON}" -c 'import os,sys; print(os.path.realpath(sys.argv[1]))' "$1"
}

file_mtime() {
  if stat -c '%Y' "$1" >/dev/null 2>&1; then
    stat -c '%Y' "$1"
  else
    stat -f '%m' "$1"
  fi
}

file_sig() {
  local sz mt
  sz=$(wc -c < "$1" | tr -d '[:space:]')
  mt=$(file_mtime "$1")
  printf '%s\t%s\t%s' "${sz}" "${mt}" "$(abspath "$1")"
}

begin_ckpt() {
  CK_LINES=()
  CK_OUTPUTS=()
  CK_RESULT=""
}

add_param() { CK_LINES+=("param"$'\t'"$1"$'\t'"$2"); }
add_input() { CK_LINES+=("input"$'\t'"$(file_sig "$1")"); }
add_output() { CK_OUTPUTS+=("$1"); }

ckpt_inputs_match() {
  local ckpt=$1 tmp now
  [[ -f "${ckpt}" ]] || return 1
  tmp=$(mktemp "${STATE}/cmp.XXXXXX")
  now=$(mktemp "${STATE}/cmp.XXXXXX")
  if ! grep -E "^(param|input)${TAB}" "${ckpt}" | LC_ALL=C sort > "${tmp}"; then
    rm -f "${tmp}" "${now}"
    return 1
  fi
  printf '%s\n' "${CK_LINES[@]}" | LC_ALL=C sort > "${now}"
  if cmp -s "${tmp}" "${now}"; then
    rm -f "${tmp}" "${now}"
    return 0
  fi
  rm -f "${tmp}" "${now}"
  return 1
}

ckpt_reuse() {
  # Return 0 when every recorded output still has the size and mtime from a
  # successful run with the current inputs. Prints nothing. Sets CK_RESULT.
  local ckpt=$1 line recorded path sig
  CK_RESULT=""
  ckpt_inputs_match "${ckpt}" || return 1
  local saw_output=0
  while IFS= read -r line || [[ -n "${line}" ]]; do
    case "${line}" in
      result*) CK_RESULT="${line#result$'\t'}" ;;
      output*)
        saw_output=1
        path=$(printf '%s\n' "${line}" | cut -f4-)
        recorded=$(printf '%s\n' "${line}" | cut -f2-)
        [[ -s "${path}" ]] || return 1
        sig=$(file_sig "${path}")
        [[ "${recorded}" == "${sig}" ]] || return 1
        ;;
    esac
  done < "${ckpt}"
  [[ "${saw_output}" -eq 1 ]]
}

save_ckpt() {
  local ckpt=$1 tmp o
  tmp="${ckpt}.tmp"
  : > "${tmp}"
  printf '%s\n' "${CK_LINES[@]}" >> "${tmp}"
  if [[ -n "${CK_RESULT}" ]]; then
    printf 'result\t%s\n' "${CK_RESULT}" >> "${tmp}"
  fi
  for o in "${CK_OUTPUTS[@]}"; do
    printf 'output\t%s\n' "$(file_sig "$o")" >> "${tmp}"
  done
  mv "${tmp}" "${ckpt}"
}

need_value() {
  [[ $# -ge 2 && -n "${2:-}" && "${2:-}" != -* ]] || die "$1 needs a value"
}


# =============================================================================
# Command line
#
# --long-reads and --reads take every following path until the next flag,
# and the flag itself may be repeated.
# --hic is a file or a directory, repeated to add another library path.
# --hic-r1 and --hic-r2 are explicit mates, one pair of flags per lane,
# zipped in the order given. They cannot be combined with --hic.
# --output and --out are the same flag. --help exits here, before any
# directory is created.
# need_value rejects a missing value and a value that looks like another flag.
# positive_int / nonneg_int are used once the raw strings have been stored.
# =============================================================================
parse_args() {
  while [[ $# -gt 0 ]]; do
    case "$1" in
      -h|--help) usage; exit 0 ;;
      --platform)
        need_value "$@"
        PLATFORM=$2
        shift 2
        ;;
      --platform=*) PLATFORM=${1#*=}; shift ;;
      --output|--out)
        need_value "$@"
        OUTPUT=$2
        shift 2
        ;;
      --output=*|--out=*) OUTPUT=${1#*=}; shift ;;
      --assembly)
        need_value "$@"
        ASSEMBLY=$2
        shift 2
        ;;
      --assembly=*) ASSEMBLY=${1#*=}; shift ;;
      --threads)
        need_value "$@"
        THREADS=$2
        shift 2
        ;;
      --threads=*) THREADS=${1#*=}; shift ;;
      --min-overlap)
        need_value "$@"
        MIN_OVERLAP=$2
        shift 2
        ;;
      --min-overlap=*) MIN_OVERLAP=${1#*=}; shift ;;
      --min-len)
        need_value "$@"
        USER_MIN_LEN=$2
        shift 2
        ;;
      --min-len=*) USER_MIN_LEN=${1#*=}; shift ;;
      --min-q)
        need_value "$@"
        USER_MIN_Q=$2
        shift 2
        ;;
      --min-q=*) USER_MIN_Q=${1#*=}; shift ;;
      --java-mem)
        need_value "$@"
        JAVA_MEM=$2
        shift 2
        ;;
      --java-mem=*) JAVA_MEM=${1#*=}; shift ;;
      --long-reads|--reads)
        shift
        [[ $# -gt 0 && "$1" != -* ]] || die "--long-reads needs at least one file or directory"
        while [[ $# -gt 0 && "$1" != -* ]]; do
          LONG_ARGS+=("$1")
          shift
        done
        ;;
      --hic)
        need_value "$@"
        HIC_PATHS+=("$2")
        shift 2
        ;;
      --hic=*) HIC_PATHS+=("${1#*=}"); shift ;;
      --hic-r1)
        need_value "$@"
        HIC_R1+=("$2")
        shift 2
        ;;
      --hic-r1=*) HIC_R1+=("${1#*=}"); shift ;;
      --hic-r2)
        need_value "$@"
        HIC_R2+=("$2")
        shift 2
        ;;
      --hic-r2=*) HIC_R2+=("${1#*=}"); shift ;;
      --force) FORCE=1; shift ;;
      --no-filter) NO_FILTER=1; shift ;;
      --dry-run) DRY_RUN=1; shift ;;
      --) shift; break ;;
      -*) die "unknown option: $1 (see --help)" ;;
      *) die "unexpected argument: $1 (see --help)" ;;
    esac
  done
}

positive_int() {
  [[ "$2" =~ ^[1-9][0-9]*$ ]] || die "$1 must be a positive integer, got: $2"
}

nonneg_int() {
  [[ "$2" =~ ^[0-9]+$ ]] || die "$1 must be a whole number, got: $2"
}


# =============================================================================
# Platform
#
# Aliases collapse onto six names. The cuts are the ones used for the paper:
#   ont-raw, ont-corr     length >= 500, no quality cut, Flye --nano-raw / --nano-corr
#   ont-hq                >= 1000, arithmetic mean Phred >= 10, non-ACGT <= 1%,
#                         Flye --nano-hq
#   pacbio-hifi           >= 1000, arithmetic mean Phred >= 20, non-ACGT <= 1%,
#                         refuse a file whose reads are mostly Phred 0,
#                         Flye --pacbio-hifi and error rate 0.003
#   pacbio-raw            >= 1000, error-probability mean Phred >= 7,
#                         Flye --pacbio-raw. CLR is not held to the 1% N gate.
#   pacbio-corr           >= 1000, no quality cut, Flye --pacbio-corr
# "ont", "nano", and "nanopore" mean ont-raw and warn, because R10/Q20/SUP
# reads need ont-hq. "pacbio" alone is refused.
# Q_MODE is none, arith (mean of Phred), or error (Phred of the mean error).
# --min-len replaces the length. --min-q 0 turns the quality cut off.
# A positive --min-q on a length-only platform switches it to an arithmetic mean.
# --no-filter forces length 1, no quality cut, and no ambiguous-base cut,
# including the HiFi "mostly Phred 0" refusal.
# filter_description is the one-line summary printed in the plan.
# =============================================================================
normalize_platform() {
  local raw=$1 folded
  folded=${raw,,}
  case "${folded}" in
    ont|ont-raw|ont-r9|ont-r9.4|ont-r9.4.1|nano|nano-raw|nanopore|minion|gridion|promethion|ont-hac|ont-fast)
      PLATFORM=ont-raw
      ;;
    ont-hq|ont-r10|ont-r10.4|ont-r10.4.1|ont-q20|nano-hq|ont-sup|ont-duplex|dorado)
      PLATFORM=ont-hq
      ;;
    ont-corr|nano-corr|ont-corrected)
      PLATFORM=ont-corr
      ;;
    pacbio-hifi|hifi|ccs|pacbio-ccs|pacbio-sequel|sequel|sequel-ii|sequel2)
      PLATFORM=pacbio-hifi
      ;;
    pacbio-raw|pacbio-clr|clr|pacbio-subreads|subreads|pacbio-subread)
      PLATFORM=pacbio-raw
      ;;
    pacbio-corr|pacbio-corrected)
      PLATFORM=pacbio-corr
      ;;
    pacbio|pacbio-pacbio)
      die "--platform pacbio is ambiguous. Use pacbio-hifi for HiFi/CCS, or pacbio-raw for CLR/subreads."
      ;;
    "")
      die "pass --platform (ont-raw, ont-hq, ont-corr, pacbio-hifi, pacbio-raw, or pacbio-corr)"
      ;;
    *)
      die "unknown platform: ${raw}. Use ont-raw, ont-hq, ont-corr, pacbio-hifi, pacbio-raw, or pacbio-corr. See --help."
      ;;
  esac
  if [[ "${folded}" == "ont" || "${folded}" == "nano" || "${folded}" == "nanopore" ]]; then
    log_warn "--platform ${raw} means ont-raw (Flye --nano-raw, drop reads under 500 nt). Use ont-hq for R10 Q20/SUP reads."
  fi
}

apply_platform_defaults() {
  case "${PLATFORM}" in
    ont-raw)
      MIN_LEN=500; MIN_Q=0; Q_MODE=none; MAX_AMB=1; CHECK_Q0=0; FLYE_FLAG=--nano-raw
      ;;
    ont-hq)
      MIN_LEN=1000; MIN_Q=10; Q_MODE=arith; MAX_AMB=0.01; CHECK_Q0=0; FLYE_FLAG=--nano-hq
      ;;
    ont-corr)
      MIN_LEN=500; MIN_Q=0; Q_MODE=none; MAX_AMB=1; CHECK_Q0=0; FLYE_FLAG=--nano-corr
      ;;
    pacbio-hifi)
      MIN_LEN=1000; MIN_Q=20; Q_MODE=arith; MAX_AMB=0.01; CHECK_Q0=1; FLYE_FLAG=--pacbio-hifi
      HIFI_ERROR=0.003
      ;;
    pacbio-raw)
      MIN_LEN=1000; MIN_Q=7; Q_MODE=error; MAX_AMB=1; CHECK_Q0=0; FLYE_FLAG=--pacbio-raw
      ;;
    pacbio-corr)
      MIN_LEN=1000; MIN_Q=0; Q_MODE=none; MAX_AMB=1; CHECK_Q0=0; FLYE_FLAG=--pacbio-corr
      ;;
    *) die "internal error: platform ${PLATFORM} has no defaults" ;;
  esac
  if [[ -n "${USER_MIN_LEN}" ]]; then
    positive_int "--min-len" "${USER_MIN_LEN}"
    MIN_LEN=${USER_MIN_LEN}
  fi
  if [[ -n "${USER_MIN_Q}" ]]; then
    nonneg_int "--min-q" "${USER_MIN_Q}"
    MIN_Q=${USER_MIN_Q}
    if [[ "${MIN_Q}" -eq 0 ]]; then
      Q_MODE=none
      CHECK_Q0=0
    elif [[ "${Q_MODE}" == "none" ]]; then
      Q_MODE=arith
    fi
  fi
  if [[ "${NO_FILTER}" -eq 1 ]]; then
    MIN_LEN=1
    MIN_Q=0
    Q_MODE=none
    MAX_AMB=1
    CHECK_Q0=0
  fi
}

filter_description() {
  if [[ "${NO_FILTER}" -eq 1 ]]; then
    printf 'no length or quality filter'
    return
  fi
  printf 'length >= %s' "${MIN_LEN}"
  if [[ "${Q_MODE}" == "none" ]]; then
    printf ', no quality cut'
  elif [[ "${Q_MODE}" == "arith" ]]; then
    printf ', mean Phred >= %s' "${MIN_Q}"
  else
    printf ', error-probability mean Phred >= %s' "${MIN_Q}"
  fi
  if awk "BEGIN{exit !(${MAX_AMB} < 1)}"; then
    printf ', non-ACGT fraction <= %s' "${MAX_AMB}"
  fi
  if [[ "${CHECK_Q0}" -eq 1 ]]; then
    printf ', reject uncalled HiFi (most reads at Phred 0)'
  fi
}


# =============================================================================
# Flag combinations
#
# --output is required. There is no directory next to maco.py.
# Assembly is either --long-reads or --assembly.
# Hi-C is either --hic or a matched set of --hic-r1/--hic-r2.
# Threads: --threads, else SLURM_CPUS_PER_TASK, else nproc, else 4.
# --min-overlap defaults to 2000. --java-mem must look like 8g or 8000m.
# With --assembly, a passed --platform is normalized only so a typo still
# fails, then cleared. It does not change the Hi-C steps.
# =============================================================================
validate_args() {
  if [[ -z "${ASSEMBLY}" && ${#LONG_ARGS[@]} -eq 0 ]]; then
    die "pass --long-reads, or pass --assembly if the contigs already exist"
  fi
  if [[ -n "${ASSEMBLY}" && ${#LONG_ARGS[@]} -gt 0 ]]; then
    die "pass either --long-reads or --assembly, not both"
  fi
  if [[ ${#HIC_PATHS[@]} -gt 0 && ( ${#HIC_R1[@]} -gt 0 || ${#HIC_R2[@]} -gt 0 ) ]]; then
    die "pass either --hic, or --hic-r1 with --hic-r2, not both"
  fi
  if [[ ${#HIC_PATHS[@]} -eq 0 && ${#HIC_R1[@]} -eq 0 ]]; then
    die "pass --hic, or --hic-r1 and --hic-r2"
  fi
  if [[ ${#HIC_R1[@]} -ne ${#HIC_R2[@]} ]]; then
    die "each --hic-r1 needs one --hic-r2 in the same order (${#HIC_R1[@]} R1 vs ${#HIC_R2[@]} R2)"
  fi
  if [[ -z "${OUTPUT}" ]]; then
    die "pass --output DIR. Preprocessing does not write next to maco.py."
  fi
  if [[ -n "${THREADS}" ]]; then
    positive_int "--threads" "${THREADS}"
  elif [[ -n "${SLURM_CPUS_PER_TASK:-}" ]]; then
    THREADS=${SLURM_CPUS_PER_TASK}
    positive_int "SLURM_CPUS_PER_TASK" "${THREADS}"
  elif command -v nproc >/dev/null 2>&1; then
    THREADS=$(nproc)
  else
    THREADS=4
  fi
  if [[ -z "${MIN_OVERLAP}" ]]; then
    MIN_OVERLAP=2000
  fi
  positive_int "--min-overlap" "${MIN_OVERLAP}"
  if [[ -n "${JAVA_MEM}" ]]; then
    [[ "${JAVA_MEM}" =~ ^[0-9]+[gGmM]$ ]] || die "--java-mem must look like 8g or 8000m, got: ${JAVA_MEM}"
  fi
  if [[ -z "${ASSEMBLY}" ]]; then
    normalize_platform "${PLATFORM}"
    apply_platform_defaults
  elif [[ -n "${PLATFORM}" ]]; then
    normalize_platform "${PLATFORM}"
    log_warn "--assembly is set, so --platform ${PLATFORM} is not used for assembly"
    PLATFORM=""
  fi
}


# =============================================================================
# Path checks and required programs
#
# reject_weird_path
#   Tab, newline, or a single quote cannot be passed through the BBDuk
#   command lines this script builds.
# path_is_inside
#   Used to stop a rerun from reading the output directory as new reads.
# require_python
#   python3 >= 3.8. It is used for FASTQ inspection below, realpath, and
#   shell quoting. No third-party module is imported.
# note_tools
#   Dry-run listing. Missing tools are warnings there.
# require_runtime_tools
#   A real run stops. Accepts bbduk or bbduk.sh, and clumpify or clumpify.sh.
#   bwa-mem2 is refused because it has no `bwa mem -5SP`. bbduk -h and
#   clumpify -h are run once so a missing Java or a BBMap install without
#   its adapters file fails before any read is trimmed.
# =============================================================================
reject_weird_path() {
  case "$1" in
    *$'\t'*|*$'\n'*|*$'\r'*) die "path contains a tab or newline: $1" ;;
  esac
  case "$1" in
    *"'"*) die "path contains a single quote, which this script will not pass to BBDuk: $1" ;;
  esac
}

path_is_inside() {
  local child parent
  child=$(abspath "$1")
  parent=$(abspath "$2")
  [[ "${child}" == "${parent}" || "${child}" == "${parent}"/* ]]
}

# =============================================================================
# maco_prep
#
# bash and sbatch do not keep a conda activate from the shell that submitted
# the job. This script activates maco_prep itself, then refuses any flye,
# bbduk.sh, clumpify.sh, bwa, samtools, java, python3, gzip, or awk that
# resolves outside that environment.
# conda.sh reads unset variables, so nounset is off only while it is sourced.
# MACO_CONDA is the Miniconda/Miniforge prefix when it is not under $HOME
# or /opt. A login-shell `conda activate` is not required.
# =============================================================================
activate_maco_prep() {
  local conda_base="" cand rc=0 prefix cmd path
  local -a roots=()
  if [[ -n "${MACO_CONDA:-}" ]]; then
    roots+=("${MACO_CONDA}")
  fi
  if [[ -n "${CONDA_EXE:-}" ]]; then
    roots+=("$(dirname "$(dirname "${CONDA_EXE}")")")
  fi
  roots+=(
    "${HOME:-}/miniforge3"
    "${HOME:-}/mambaforge"
    "${HOME:-}/miniconda3"
    "${HOME:-}/anaconda3"
    "/opt/conda"
    "/opt/miniforge3"
    "/opt/miniconda3"
    "/usr/local/miniforge3"
    "/usr/local/miniconda3"
    "/usr/local/anaconda3"
  )
  if command -v conda >/dev/null 2>&1; then
    set +u
    set +e
    conda_base=$(conda info --base 2>/dev/null)
    set -e
    set -u
  fi
  if [[ -z "${conda_base}" || ! -f "${conda_base}/etc/profile.d/conda.sh" ]]; then
    conda_base=""
    for cand in "${roots[@]}"; do
      if [[ -f "${cand}/etc/profile.d/conda.sh" ]]; then
        conda_base=${cand}
        break
      fi
    done
  fi
  if [[ -z "${conda_base}" ]]; then
    die "conda was not found, so maco_prep cannot be activated. Install Miniforge or Miniconda in your home directory, or set MACO_CONDA to that install. Then: conda env create -f ${SCRIPT_DIR}/maco_prep.yaml"
  fi
  set +u
  set +e
  # shellcheck disable=SC1090
  source "${conda_base}/etc/profile.d/conda.sh"
  rc=$?
  if [[ "${rc}" -eq 0 ]]; then
    conda activate maco_prep
    rc=$?
  fi
  set -e
  set -u
  if [[ "${rc}" -ne 0 || "${CONDA_DEFAULT_ENV:-}" != "maco_prep" ]]; then
    die "conda environment maco_prep is not installed. Create it, then rerun: conda env create -f ${SCRIPT_DIR}/maco_prep.yaml"
  fi
  hash -r || true
  prefix=${CONDA_PREFIX}
  for cmd in python3 java gzip awk flye bbduk.sh clumpify.sh bwa samtools; do
    path=$(command -v "${cmd}" 2>/dev/null || true)
    if [[ -z "${path}" ]]; then
      die "maco_prep does not provide ${cmd}. Recreate it: conda env create -f ${SCRIPT_DIR}/maco_prep.yaml"
    fi
    case "${path}" in
      "${prefix}"/*) ;;
      *)
        die "${cmd} is ${path}, outside maco_prep (${prefix}). This script uses the programs in that environment. Recreate it: conda env create -f ${SCRIPT_DIR}/maco_prep.yaml"
        ;;
    esac
  done
}

require_python() {
  command -v "${PYTHON}" >/dev/null 2>&1 || die "python3 is not in maco_prep. Recreate it: conda env create -f ${SCRIPT_DIR}/maco_prep.yaml"
  "${PYTHON}" -c 'import sys; raise SystemExit(0 if sys.version_info >= (3, 8) else 1)' \
    || die "maco_prep needs python3 3.8 or newer. Recreate it: conda env create -f ${SCRIPT_DIR}/maco_prep.yaml"
}

tool_path() {
  command -v "$1" 2>/dev/null || true
}

note_tools() {
  local missing=0 cmd path
  for cmd in "$@"; do
    path=$(tool_path "${cmd}")
    if [[ -n "${path}" ]]; then
      log_kv "${cmd}" "${path}"
    else
      log_warn "${cmd} is missing"
      missing=1
    fi
  done
  return "${missing}"
}

require_runtime_tools() {
  local missing=0
  command -v gzip >/dev/null 2>&1 || { log_warn "missing gzip"; missing=1; }
  command -v awk >/dev/null 2>&1 || { log_warn "missing awk"; missing=1; }
  command -v java >/dev/null 2>&1 || { log_warn "missing java (BBDuk and Clumpify need it)"; missing=1; }
  if [[ -z "${ASSEMBLY}" ]]; then
    command -v flye >/dev/null 2>&1 || { log_warn "missing flye"; missing=1; }
  fi
  if command -v bbduk.sh >/dev/null 2>&1; then
    BBDUK=bbduk.sh
  elif command -v bbduk >/dev/null 2>&1; then
    BBDUK=bbduk
  else
    log_warn "missing bbduk.sh"
    missing=1
  fi
  if command -v clumpify.sh >/dev/null 2>&1; then
    CLUMPIFY=clumpify.sh
  elif command -v clumpify >/dev/null 2>&1; then
    CLUMPIFY=clumpify
  else
    log_warn "missing clumpify.sh"
    missing=1
  fi
  command -v bwa >/dev/null 2>&1 || { log_warn "missing bwa"; missing=1; }
  command -v samtools >/dev/null 2>&1 || { log_warn "missing samtools"; missing=1; }
  if [[ "${missing}" -ne 0 ]]; then
    die "maco_prep is missing a program this script runs. Recreate it: conda env create -f ${SCRIPT_DIR}/maco_prep.yaml"
  fi
  set +o pipefail
  FLYE_VERSION=$(flye --version 2>&1 | awk 'NF{print; exit}' || true)
  BWA_ID=$(bwa 2>&1 | head -n 5 || true)
  set -o pipefail
  SAMTOOLS_VERSION=$(samtools --version | awk 'NR==1{print $2}')
  BWA_VERSION=$(awk '/^Version:/{print $2; exit}' <<< "${BWA_ID}")
  if grep -qi 'bwa-mem2' <<< "${BWA_ID}"; then
    die "bwa-mem2 does not support 'bwa mem -5SP'. Put BWA itself on PATH."
  fi
  if ! "${BBDUK}" -h > "${OUTPUT}/logs/bbduk.help" 2>&1; then
    die "bbduk.sh failed to start. Java must be on PATH, and the BBMap resources directory (adapters) must be installed with it. See ${OUTPUT}/logs/bbduk.help"
  fi
  if ! "${CLUMPIFY}" -h > "${OUTPUT}/logs/clumpify.help" 2>&1; then
    die "clumpify.sh failed to start. See ${OUTPUT}/logs/clumpify.help"
  fi
}


# =============================================================================
# BBTools wrappers
#
# run_bb
#   Sets _JAVA_OPTIONS=-Xmx... only when --java-mem was passed. Otherwise
#   BBTools chooses its own heap.
# expose_bbduk_path
#   BBDuk splits arguments on spaces and on '='. Such a path is replaced by
#   a symlink under OUT/hic/links. The original file stays where it is.
# =============================================================================
run_bb() {
  if [[ -n "${JAVA_MEM}" ]]; then
    _JAVA_OPTIONS="-Xmx${JAVA_MEM}" "$@"
  else
    "$@"
  fi
}

expose_bbduk_path() {
  # BBDuk splits arguments on spaces and on '='. A path with either is linked
  # under the output directory, and the original file is left where it is.
  local src=$1 slot=$2 dest
  case "${src}" in
    *" "*|*"="*)
      mkdir -p "${OUTPUT}/hic/links"
      dest="${OUTPUT}/hic/links/${slot}.fastq.gz"
      ln -sfn "$(abspath "${src}")" "${dest}"
      printf '%s\n' "${dest}"
      ;;
    *) printf '%s\n' "${src}" ;;
  esac
}


# =============================================================================
# Discover inputs
#
# discover_long
#   Asks the embedded Python for one TSV: kind, path. kind is fastq, fasta,
#   bam, or cram. The output directory is excluded.
# discover_hic_sources
#   Explicit --hic-r1/--hic-r2 pairs are trusted as already paired and written
#   as fastq, r1, r2. --hic paths go through the embedded mate matcher.
# Both die with the Python message still visible above the short summary.
# =============================================================================
discover_long() {
  local list=$1
  [[ ${#LONG_ARGS[@]} -gt 0 ]] || die "internal error: no long-read arguments"
  if ! run_io discover-long --exclude "${OUTPUT}" -- "${LONG_ARGS[@]}" > "${list}"; then
    die "could not read the long-read input (the reason is printed above)"
  fi
  [[ -s "${list}" ]] || die "no long reads found"
}

discover_hic_sources() {
  local list=$1
  if [[ ${#HIC_R1[@]} -gt 0 ]]; then
    local i
    : > "${list}"
    for i in "${!HIC_R1[@]}"; do
      reject_weird_path "${HIC_R1[$i]}"
      reject_weird_path "${HIC_R2[$i]}"
      [[ -f "${HIC_R1[$i]}" ]] || die "Hi-C R1 not found: ${HIC_R1[$i]}"
      [[ -f "${HIC_R2[$i]}" ]] || die "Hi-C R2 not found: ${HIC_R2[$i]}"
      printf 'fastq\t%s\t%s\n' "$(abspath "${HIC_R1[$i]}")" "$(abspath "${HIC_R2[$i]}")" >> "${list}"
    done
    return
  fi
  if ! run_io discover-hic --exclude "${OUTPUT}" -- "${HIC_PATHS[@]}" > "${list}"; then
    die "could not read the Hi-C input (the reason is printed above)"
  fi
  [[ -s "${list}" ]] || die "no Hi-C reads found"
}


# =============================================================================
# Chemistry warning
#
# sniff_first_long_read looks at the first FASTQ header, or at the BAM header
# plus the first record. warn_chemistry prints a warning when that hint
# disagrees with --platform (R9 vs R10, HiFi vs CLR, ONT vs PacBio).
# The platform the user named is the one Flye will use.
# =============================================================================
warn_chemistry() {
  local hint=$1
  [[ -n "${hint}" && "${hint}" != "unknown" ]] || return 0
  case "${PLATFORM}:${hint}" in
    ont-raw:ont-r10)
      log_warn "the first read looks like ONT R10. ont-raw uses Flye --nano-raw. If these are Q20 or SUP reads, rerun with --platform ont-hq."
      ;;
    ont-hq:ont-r9)
      log_warn "the first read looks like ONT R9. ont-hq uses Flye --nano-hq. If these are R9 reads, rerun with --platform ont-raw."
      ;;
    pacbio-raw:pacbio-hifi)
      log_warn "the first read looks like PacBio HiFi/CCS. pacbio-raw uses Flye --pacbio-raw. If these are HiFi reads, rerun with --platform pacbio-hifi."
      ;;
    pacbio-hifi:pacbio-clr)
      log_warn "the first read looks like PacBio CLR/subreads. pacbio-hifi uses Flye --pacbio-hifi. If these are CLR reads, rerun with --platform pacbio-raw."
      ;;
    ont-*:pacbio-*|pacbio-*:ont-*)
      log_warn "the first read looks like ${hint}, but --platform is ${PLATFORM}. Flye will use ${PLATFORM}."
      ;;
  esac
}

sniff_first_long_read() {
  local list=$1 kind path hint hdr
  kind=$(awk -F '\t' 'NR==1{print $1}' "${list}")
  path=$(awk -F '\t' 'NR==1{print $2}' "${list}")
  hint=""
  if [[ "${kind}" == "bam" || "${kind}" == "cram" ]]; then
    if command -v samtools >/dev/null 2>&1; then
      set +o pipefail
      hdr=$(samtools view -H "${path}" 2>/dev/null | head -n 40 || true)
      hdr+=$'\n'"$(samtools view "${path}" 2>/dev/null | head -n 1 || true)"
      set -o pipefail
      hint=$(run_io sniff-text -- "${hdr}" 2>/dev/null || true)
    fi
  else
    hint=$(run_io sniff-file "${path}" 2>/dev/null || true)
  fi
  warn_chemistry "${hint}"
}


# =============================================================================
# Plan, disk space, Flye flags
#
# print_plan
#   The block a user should read before a long run: platform, Flye preset,
#   the length/quality line, and every Hi-C pair.
# disk_warning
#   Warns below about 50 GB free. It does not stop the run.
# flye_supports / prepare_hifi_flag / assert_flye_flags
#   Read `flye -h` once. --meta and --plasmids are required.
#   --nano-hq must be present for ont-hq; there is no silent fall back to
#   --nano-raw. HiFi error 0.003 uses --hifi-error, or --read-error on older
#   Flye that still has that flag.
# =============================================================================
print_plan() {
  local list_long=$1 list_hic=$2 kind path extra
  if [[ -n "${ASSEMBLY}" ]]; then
    log_kv assembly "$(abspath "${ASSEMBLY}")"
  else
    log_kv platform "${PLATFORM}"
    log_kv "flye args" "${FLYE_FLAG} --meta --plasmids --min-overlap ${MIN_OVERLAP}"
    if [[ "${HIFI_ERROR}" != "none" ]]; then
      log_kv "hifi error" "${HIFI_ERROR}"
    fi
    log_kv filter "$(filter_description)"
    while IFS=$'\t' read -r kind path extra || [[ -n "${kind}" ]]; do
      [[ -n "${kind}" ]] || continue
      log_kv "long read" "${path}"
    done < "${list_long}"
  fi
  while IFS=$'\t' read -r kind path extra || [[ -n "${kind}" ]]; do
    [[ -n "${kind}" ]] || continue
    if [[ "${kind}" == "bam" ]]; then
      log_kv "hic bam" "${path}"
    else
      log_kv "hic R1" "${path}"
      log_kv "hic R2" "${extra}"
    fi
  done < "${list_hic}"
  log_kv "hic clean" "adapters; trimq=10 qtrim=r ftm=5 minlen=50; ftl=10; clumpify dedupe"
  log_kv "hic map" "bwa mem -5SP; drop non-primary (-F 0x904); MAPQ >= 30; name sort"
  log_kv fasta "${OUTPUT}/assembly/assembly.fasta"
  log_kv bam "${OUTPUT}/hic/MAP_HIC_SORTED.bam"
}

log_assembly_summary() {
  local seq bases
  seq=$(awk -F '\t' '$1=="sequences"{print $2; exit}' "$1")
  bases=$(awk -F '\t' '$1=="bases"{print $2; exit}' "$1")
  log_kv assembly "${seq} contigs    ${bases} bp"
}

disk_warning() {
  local free_kb free_gb
  free_kb=$(df -Pk "${OUTPUT}" 2>/dev/null | awk 'NR==2{print $4}') || true
  [[ -n "${free_kb}" ]] || return 0
  free_gb=$((free_kb / 1024 / 1024))
  if [[ "${free_gb}" -lt 50 ]]; then
    log_warn "disk has about ${free_gb} GB free. metaFlye and the Hi-C BAM often need much more."
  else
    log_kv disk "about ${free_gb} GB free"
  fi
}

flye_supports() {
  [[ "${FLYE_HELP}" == *"$1"* ]]
}

prepare_hifi_flag() {
  HIFI_EXTRA=()
  [[ "${HIFI_ERROR}" != "none" ]] || return 0
  if flye_supports "--hifi-error"; then
    HIFI_EXTRA=(--hifi-error "${HIFI_ERROR}")
  elif flye_supports "--read-error"; then
    HIFI_EXTRA=(--read-error "${HIFI_ERROR}")
    log_warn "this Flye has --read-error rather than --hifi-error; using --read-error ${HIFI_ERROR}"
  else
    die "this Flye has neither --hifi-error nor --read-error. Install Flye >= 2.8."
  fi
}

assert_flye_flags() {
  FLYE_HELP=$(flye -h 2>&1 || true)
  flye_supports "--meta" || die "this Flye has no --meta. Install metaFlye (Flye >= 2.8)."
  flye_supports "--plasmids" || die "this Flye has no --plasmids. Install Flye >= 2.8."
  flye_supports "${FLYE_FLAG}" || die "this Flye does not support ${FLYE_FLAG}. Install a newer Flye, or choose another --platform. ont-hq (--nano-hq) needs Flye >= 2.9."
  prepare_hifi_flag
}


# =============================================================================
# Long reads
#
# gzip_ok / ensure_gzip
#   Some samtools builds write plain text to a path that ends in .gz.
# convert_long_bam
#   Flye is given FASTQ, not BAM. For pacbio-hifi, if the first records
#   carry an rq tag, reads with rq >= 0.99 are kept first. samtools >= 1.10
#   is required for that filter. No rq tag: keep every read and let the
#   FASTQ Phred cut decide. --no-filter skips the rq cut.
# convert_hic_bam
#   Extract pairs. -G 0x900 drops secondary and supplementary. Unmapped
#   reads stay, because this is the library, not an alignment.
#   A coordinate-sorted BAM is allowed and warned about: samtools may use
#   a lot of memory to rebuild pairs.
# filter_long_files
#   One streaming pass. Writes dest.partial, then renames it. The report
#   is long_reads/filter_report.tsv.
# stage_long_reads
#   BAM/CRAM is converted first. One FASTQ/FASTA plus --no-filter is passed
#   to Flye without a copy when it has no ASCII NUL. NUL bytes are replaced
#   with N in a new file; the user's file is not edited. Every other case
#   becomes long_reads/long_reads.fastq.gz.
# prepare_long_reads
#   Skip all of the above when logs/state/long_reads.ckpt still matches
#   these files and these cuts.
# =============================================================================
gzip_ok() {
  if gzip -t "$1" 2>/dev/null; then
    return 0
  fi
  return 1
}

ensure_gzip() {
  # samtools sometimes writes plain text to a .gz name on older builds.
  local dest=$1
  if gzip_ok "${dest}"; then
    return 0
  fi
  log_warn "${dest} is not gzip; compressing it"
  mv "${dest}" "${dest}.plain"
  gzip -c "${dest}.plain" > "${dest}.partial"
  mv "${dest}.partial" "${dest}"
  rm -f "${dest}.plain"
  gzip_ok "${dest}" || die "could not gzip ${dest}"
}

convert_long_bam() {
  local bam=$1 dest=$2 use_rq=$3 n partial
  partial="${dest}.partial"
  rm -f "${partial}" "${dest}"
  mkdir -p "$(dirname "${dest}")"
  if [[ "${use_rq}" -eq 1 ]]; then
    # samtools >= 1.15 prints "-e, --expr". Older builds print "-e STR".
    # The help is read to the end. grep -q exits at the first hit, samtools
    # then gets SIGPIPE, and pipefail reports that a working -e is missing.
    local help
    help=$(samtools view --help 2>&1 || true)
    case "${help}" in
      *"--expr"*|*" -e,"*|*" -e "*) ;;
      *)
        die "this samtools cannot filter HiFi rq tags (need samtools >= 1.10). Upgrade it, or pass --no-filter."
        ;;
    esac
    set +o pipefail
    n=$(samtools view "${bam}" 2>/dev/null | head -n 200 | grep -c 'rq:f:' || true)
    set -o pipefail
    if [[ "${n:-0}" -gt 0 ]]; then
      log_info "HiFi BAM has rq tags; keeping reads with rq >= 0.99: ${bam}"
      samtools view -e '[rq]>=0.99' -u -o - "${bam}" \
        | samtools fastq -n - \
        | gzip -c > "${partial}"
    else
      log_warn "no rq tag in the first 200 records of ${bam}. Keeping every read and applying the FASTQ Phred cut."
      samtools fastq -n "${bam}" | gzip -c > "${partial}"
    fi
  else
    log_info "converting BAM to FASTQ: ${bam}"
    samtools fastq -n "${bam}" | gzip -c > "${partial}"
  fi
  [[ -s "${partial}" ]] || die "BAM conversion produced an empty file: ${bam}"
  mv "${partial}" "${dest}"
  gzip_ok "${dest}" || die "BAM conversion did not produce valid gzip: ${dest}"
}

# The @HD line, after the whole header has been read. awk must not exit
# on the first hit. Under pipefail that closes the pipe while samtools is
# still writing @SQ lines, samtools dies with SIGPIPE (exit 141), and the
# ERR trap deletes a BAM that has already passed quickcheck.
bam_hd_line() {
  samtools view -H "$1" | awk '$1=="@HD" && line==""{line=$0} END{if (line != "") print line}'
}

convert_hic_bam() {
  local bam=$1 r1=$2 r2=$3 single=$4
  mkdir -p "$(dirname "${r1}")"
  rm -f "${r1}" "${r2}" "${single}" "${single}.mate"
  log_info "extracting paired reads from Hi-C BAM: ${bam}"
  local hd
  hd=$(bam_hd_line "${bam}")
  if [[ "${hd}" == *"SO:coordinate"* ]]; then
    log_warn "${bam} is coordinate-sorted. samtools may use a lot of memory to rebuild pairs. A raw FASTQ pair, or a name-sorted BAM, is safer."
  fi
  samtools fastq -G 0x900 -n \
    -1 "${r1}" -2 "${r2}" \
    -0 "${single}" -s "${single}.mate" \
    "${bam}"
  ensure_gzip "${r1}"
  ensure_gzip "${r2}"
  [[ -s "${r1}" && -s "${r2}" ]] || die "no paired Hi-C reads could be extracted from ${bam}"
  rm -f "${single}" "${single}.mate"
}

filter_long_files() {
  local dest=$1 report=$2
  shift 2
  local -a cmd extra=()
  [[ $# -gt 0 ]] || die "internal error: filter called with no files"
  if [[ "${CHECK_Q0}" -eq 1 ]]; then
    extra+=(--check-uncalled)
  fi
  cmd=(
    run_io filter
    --out "${dest}.partial"
    --report "${report}"
    --min-len "${MIN_LEN}"
    --min-q "${MIN_Q}"
    --q-mode "${Q_MODE}"
    --max-ambiguous "${MAX_AMB}"
  )
  if [[ ${#extra[@]} -gt 0 ]]; then
    cmd+=("${extra[@]}")
  fi
  cmd+=(-- "$@")
  if ! "${cmd[@]}"; then
    rm -f "${dest}.partial"
    die "long-read filter failed. The report, if one was written, is ${report}"
  fi
  [[ -s "${dest}.partial" ]] || die "long-read filter wrote an empty file"
  mv "${dest}.partial" "${dest}"
}

stage_long_reads() {
  local list=$1 kind path dest n nul
  local -a staged=()
  local i=0 use_rq n_converted=0
  mkdir -p "${OUTPUT}/long_reads/from_bam"
  while IFS=$'\t' read -r kind path; do
    i=$((i + 1))
    case "${kind}" in
      fastq|fasta) staged+=("${path}") ;;
      bam|cram)
        dest=$(printf '%s/long_reads/from_bam/bam_%03d.fastq.gz' "${OUTPUT}" "${i}")
        use_rq=0
        if [[ "${PLATFORM}" == "pacbio-hifi" && "${NO_FILTER}" -eq 0 ]]; then
          use_rq=1
        fi
        convert_long_bam "${path}" "${dest}" "${use_rq}"
        staged+=("${dest}")
        n_converted=$((n_converted + 1))
        ;;
      *) die "unexpected long-read type: ${kind}" ;;
    esac
  done < "${list}"

  dest="${OUTPUT}/long_reads/long_reads.fastq.gz"

  # A single FASTQ/FASTA with --no-filter can be Flye's input directly.
  if [[ "${NO_FILTER}" -eq 1 && ${#staged[@]} -eq 1 && "${n_converted}" -eq 0 ]]; then
    log_info "checking the long reads for ASCII NUL bytes"
    if ! run_io scan-nul "${staged[0]}" > "${STATE}/nul.tsv"; then
      die "could not scan long reads (the reason is printed above)"
    fi
    nul=$(awk -F '\t' '$1=="nul"{print $2; exit}' "${STATE}/nul.tsv")
    n=$(awk -F '\t' '$1=="reads"{print $2; exit}' "${STATE}/nul.tsv")
    nul=${nul:-0}
    n=${n:-0}
    log_info "long reads: ${n} records, ${nul} ASCII NUL bytes"
    [[ "${n}" -gt 0 ]] || die "long-read input has no reads: ${staged[0]}"
    if [[ "${nul}" -eq 0 ]]; then
      FLYE_READS=${staged[0]}
      CK_RESULT=${FLYE_READS}
      CK_OUTPUTS=("${FLYE_READS}")
      return
    fi
    log_warn "ASCII NUL bytes were replaced with N in a copy. The original file was not modified."
    filter_long_files "${dest}" "${OUTPUT}/long_reads/filter_report.tsv" "${staged[@]}"
  else
    log_info "filtering long reads -> ${dest}"
    log_info "cuts: $(filter_description)"
    filter_long_files "${dest}" "${OUTPUT}/long_reads/filter_report.tsv" "${staged[@]}"
  fi
  FLYE_READS=${dest}
  CK_RESULT=${FLYE_READS}
  CK_OUTPUTS=("${FLYE_READS}")
}

prepare_long_reads() {
  local list=$1
  begin_ckpt
  add_param prep_version "${PREP_VERSION}"
  add_param step long-reads
  add_param platform "${PLATFORM}"
  add_param no_filter "${NO_FILTER}"
  add_param min_len "${MIN_LEN}"
  add_param min_q "${MIN_Q}"
  add_param q_mode "${Q_MODE}"
  add_param max_amb "${MAX_AMB}"
  add_param check_q0 "${CHECK_Q0}"
  local kind path
  while IFS=$'\t' read -r kind path; do
    add_input "${path}"
  done < "${list}"
  if [[ "${FORCE}" -eq 0 ]] && ckpt_reuse "${STATE}/long_reads.ckpt"; then
    [[ -n "${CK_RESULT}" && -s "${CK_RESULT}" ]] || die "long-read checkpoint has no usable FASTQ"
    FLYE_READS=${CK_RESULT}
    log_info "long reads already prepared: ${FLYE_READS}"
    return
  fi
  stage_long_reads "${list}"
  save_ckpt "${STATE}/long_reads.ckpt"
  log_info "long reads for Flye: ${FLYE_READS}"
}


# =============================================================================
# Assembly
#
# link_user_assembly
#   Point OUT/assembly/assembly.fasta at the user's FASTA. bwa index files
#   are created beside that link, not in the directory the FASTA came from.
#   Duplicate first-token headers are refused: BWA and MACO both treat that
#   token as the contig name.
# run_flye
#   Skip when flye.ckpt matches. Otherwise look at the Flye directory:
#     params.json matches and assembly.fasta is usable  -> adopt it
#     params.json matches and assembly.fasta is absent  -> flye --resume
#     anything else, or --force                         -> delete and start
#   A directory built from different reads is not resumed. The new command is
#   flye PRESET READS --meta --plasmids --min-overlap N, plus the HiFi error
#   flag when the platform is pacbio-hifi.
# =============================================================================
link_user_assembly() {
  local target dest
  target=$(abspath "${ASSEMBLY}")
  [[ -f "${target}" ]] || die "assembly FASTA not found: ${ASSEMBLY}"
  mkdir -p "${OUTPUT}/assembly"
  dest="${OUTPUT}/assembly/assembly.fasta"
  if [[ "$(abspath "${dest}")" != "${target}" ]]; then
    rm -rf "${OUTPUT}/assembly"
    mkdir -p "${OUTPUT}/assembly"
    ln -sfn "${target}" "${dest}"
  fi
  ASSEMBLY_FASTA=${dest}
  if ! run_io check-fasta "${ASSEMBLY_FASTA}" > "${STATE}/assembly_check.tsv"; then
    die "the assembly FASTA cannot be used (the reason is printed above)"
  fi
  log_info "using existing assembly: ${target}"
  log_assembly_summary "${STATE}/assembly_check.tsv"
}

run_flye() {
  local out="${OUTPUT}/assembly" fasta="${OUTPUT}/assembly/assembly.fasta"
  begin_ckpt
  add_param prep_version "${PREP_VERSION}"
  add_param step flye
  add_param preset "${FLYE_FLAG}"
  add_param overlap "${MIN_OVERLAP}"
  add_param hifi_error "${HIFI_ERROR}"
  add_input "${FLYE_READS}"
  add_output "${fasta}"
  if [[ "${FORCE}" -eq 0 ]] && ckpt_reuse "${STATE}/flye.ckpt"; then
    ASSEMBLY_FASTA=${fasta}
    log_info "Flye assembly already matches these reads: ${fasta}"
    return
  fi
  assert_flye_flags
  local -a cmd
  local params_state=""
  if [[ "${FORCE}" -eq 1 ]]; then
    rm -rf "${out}"
  fi
  if [[ -f "${out}/params.json" && "${FORCE}" -eq 0 ]]; then
    params_state=$(run_io flye-params -- "${out}/params.json" "${FLYE_READS}" "${FLYE_FLAG}" "${MIN_OVERLAP}" "${HIFI_ERROR}" || true)
    params_state=${params_state%%$'\t'*}
  fi

  # Same reads, preset, overlap, and HiFi error, and a FASTA is already there.
  if [[ "${params_state}" == "match" && -s "${fasta}" ]]; then
    if ! run_io check-fasta "${fasta}" > "${STATE}/assembly_check.tsv"; then
      die "Flye params.json names these reads, but ${fasta} is not a usable assembly (the reason is printed above). Rerun with --force."
    fi
    log_info "using the existing Flye assembly; params.json names these reads: ${fasta}"
    log_assembly_summary "${STATE}/assembly_check.tsv"
    begin_ckpt
    add_param prep_version "${PREP_VERSION}"
    add_param step flye
    add_param preset "${FLYE_FLAG}"
    add_param overlap "${MIN_OVERLAP}"
    add_param hifi_error "${HIFI_ERROR}"
    add_input "${FLYE_READS}"
    add_output "${fasta}"
    save_ckpt "${STATE}/flye.ckpt"
    ASSEMBLY_FASTA=${fasta}
    return
  fi

  # Flye recorded these reads but has not written assembly.fasta yet.
  if [[ "${params_state}" == "match" && ! -s "${fasta}" ]]; then
    log_info "resuming incomplete Flye in ${out}"
    if ! flye --resume --out-dir "${out}" --threads "${THREADS}"; then
      die "Flye --resume failed. Rerun with --force to start the assembly over. Log: ${out}/flye.log"
    fi
  else
    # params.json is absent, unreadable, or belongs to a different command.
    if [[ -d "${out}" ]]; then
      if [[ -n "${params_state}" && "${params_state}" != "missing" ]]; then
        log_info "replacing ${out} because the existing Flye run does not match this command (${params_state})"
      fi
      rm -rf "${out}"
    fi
    mkdir -p "${out}"
    cmd=(flye "${FLYE_FLAG}" "${FLYE_READS}" --meta --plasmids --min-overlap "${MIN_OVERLAP}" --out-dir "${out}" --threads "${THREADS}")
    if [[ ${#HIFI_EXTRA[@]} -gt 0 ]]; then
      cmd+=("${HIFI_EXTRA[@]}")
    fi
    log_info "command: ${cmd[*]}"
    if ! "${cmd[@]}"; then
      die "Flye failed. Rerunning the same command resumes this directory if Flye wrote params.json. Log: ${out}/flye.log"
    fi
  fi
  [[ -s "${fasta}" ]] || die "Flye did not write ${fasta}. See ${out}/flye.log"
  if ! run_io check-fasta "${fasta}" > "${STATE}/assembly_check.tsv"; then
    die "Flye wrote an assembly MACO cannot read (the reason is printed above)"
  fi
  log_assembly_summary "${STATE}/assembly_check.tsv"
  begin_ckpt
  add_param prep_version "${PREP_VERSION}"
  add_param step flye
  add_param preset "${FLYE_FLAG}"
  add_param overlap "${MIN_OVERLAP}"
  add_param hifi_error "${HIFI_ERROR}"
  add_input "${FLYE_READS}"
  add_output "${fasta}"
  save_ckpt "${STATE}/flye.ckpt"
  ASSEMBLY_FASTA=${fasta}
}


# =============================================================================
# Hi-C clean
#
# materialize_hic_pairs
#   Turn each discovered BAM into an R1/R2 FASTQ, count the two mates, and
#   repair ASCII NUL into OUT/hic/repaired when needed. Paths with a space
#   or '=' are swapped for the BBDuk-safe symlink. R1 and R2 counts must
#   be equal; pairing is by file order, not by a second name-join.
# concat_mates
#   Several lanes become one library. All-gzip inputs are concatenated.
#   A mix of gzip and plain text is rewritten as one gzip FASTQ.
# clean_hic
#   One pass for the whole library, threads=N, ow=t so BBDuk cannot stop
#   to ask about an existing file:
#     bbduk  ref=adapters ktrim=r k=23 mink=11 hdist=1 minlen=50 tpe tbo
#     bbduk  trimq=10 qtrim=r ftm=5 minlen=50
#     bbduk  ftl=10
#     clumpify dedupe
#   Intermediate step1/step2 files are removed. hic_R1/R2.fastq.gz and
#   hic_dedup_R1/R2.fastq.gz are kept. The deduplicated pair is counted
#   again; unequal counts stop the run before bwa.
#   logs/state/hic_clean.ckpt skips this when the inputs are unchanged.
# =============================================================================
materialize_hic_pairs() {
  # Fill HIC_USE_R1 and HIC_USE_R2 from the discovered source list.
  local list=$1 line kind a b lane r1 r2 nul fixed fixed2 exposed
  HIC_USE_R1=()
  HIC_USE_R2=()
  mkdir -p "${OUTPUT}/hic/from_bam" "${OUTPUT}/hic/repaired"
  lane=0
  while IFS=$'\t' read -r kind a b || [[ -n "${kind}" ]]; do
    [[ -n "${kind}" ]] || continue
    lane=$((lane + 1))
    if [[ "${kind}" == "bam" ]]; then
      r1=$(printf '%s/hic/from_bam/lane_%03d_R1.fastq.gz' "${OUTPUT}" "${lane}")
      r2=$(printf '%s/hic/from_bam/lane_%03d_R2.fastq.gz' "${OUTPUT}" "${lane}")
      convert_hic_bam "${a}" "${r1}" "${r2}" "${OUTPUT}/hic/from_bam/unpaired.fastq"
    else
      r1=${a}
      r2=${b}
    fi
    log_info "counting Hi-C mates (this reads both files once)"
    if ! run_io count-pair "${r1}" "${r2}" > "${STATE}/pair_${lane}.tsv"; then
      die "Hi-C pair check failed (the reason is printed above)"
    fi
    nul=$(awk -F '\t' '$1=="r1_nul"{print $2; exit}' "${STATE}/pair_${lane}.tsv")
    nul=${nul:-0}
    if [[ "${nul}" -gt 0 ]]; then
      log_warn "R1 contains ASCII NUL. Writing a repaired copy and leaving the original untouched."
      fixed=$(printf '%s/hic/repaired/lane_%03d_R1.fastq.gz' "${OUTPUT}" "${lane}")
      if ! run_io repair-nul "${r1}" "${fixed}" > "${STATE}/repair.tsv"; then
        die "could not repair ASCII NUL in ${r1}"
      fi
      r1=$(awk -F '\t' '$1=="path"{print $2; exit}' "${STATE}/repair.tsv")
    fi
    nul=$(awk -F '\t' '$1=="r2_nul"{print $2; exit}' "${STATE}/pair_${lane}.tsv")
    nul=${nul:-0}
    if [[ "${nul}" -gt 0 ]]; then
      log_warn "R2 contains ASCII NUL. Writing a repaired copy and leaving the original untouched."
      fixed2=$(printf '%s/hic/repaired/lane_%03d_R2.fastq.gz' "${OUTPUT}" "${lane}")
      if ! run_io repair-nul "${r2}" "${fixed2}" > "${STATE}/repair.tsv"; then
        die "could not repair ASCII NUL in ${r2}"
      fi
      r2=$(awk -F '\t' '$1=="path"{print $2; exit}' "${STATE}/repair.tsv")
    fi
    exposed=$(expose_bbduk_path "${r1}" "$(printf 'lane_%03d_R1' "${lane}")")
    if [[ "${exposed}" != "${r1}" ]]; then
      log_info "Hi-C R1 path is not safe for BBDuk; using ${exposed}"
    fi
    r1=${exposed}
    exposed=$(expose_bbduk_path "${r2}" "$(printf 'lane_%03d_R2' "${lane}")")
    if [[ "${exposed}" != "${r2}" ]]; then
      log_info "Hi-C R2 path is not safe for BBDuk; using ${exposed}"
    fi
    r2=${exposed}
    HIC_USE_R1+=("${r1}")
    HIC_USE_R2+=("${r2}")
  done < "${list}"
  [[ ${#HIC_USE_R1[@]} -gt 0 ]] || die "no Hi-C pairs to clean"
}

concat_mates() {
  local dest=$1
  shift
  local partial="${dest}.partial" f all_gz=1
  mkdir -p "$(dirname "${dest}")"
  for f in "$@"; do
    [[ "${f}" == *.gz ]] || all_gz=0
  done
  if [[ "${all_gz}" -eq 1 ]]; then
    cat "$@" > "${partial}"
    gzip_ok "${partial}" || die "concatenated Hi-C FASTQ is not valid gzip: ${dest}"
  else
    run_io filter \
      --out "${partial}" \
      --report "${dest}.report.tsv" \
      --min-len 1 --min-q 0 --q-mode none --max-ambiguous 1 \
      -- "$@" \
      || die "could not merge Hi-C lanes into ${dest}"
  fi
  mv "${partial}" "${dest}"
}

clean_hic() {
  local list=$1
  local clean_r1="${OUTPUT}/hic/clean/hic_R1.fastq.gz"
  local clean_r2="${OUTPUT}/hic/clean/hic_R2.fastq.gz"
  local dedup_r1="${OUTPUT}/hic/clean/hic_dedup_R1.fastq.gz"
  local dedup_r2="${OUTPUT}/hic/clean/hic_dedup_R2.fastq.gz"
  local kind a b
  begin_ckpt
  add_param prep_version "${PREP_VERSION}"
  add_param step hic-clean
  add_param protocol "bbduk-adapters-ktrim-r-k23-mink11-hdist1-minlen50-tpe-tbo; trimq10-qtrim-r-ftm5-minlen50; ftl10; clumpify-dedupe"
  while IFS=$'\t' read -r kind a b || [[ -n "${kind}" ]]; do
    [[ -n "${kind}" ]] || continue
    if [[ "${kind}" == "bam" ]]; then
      add_input "${a}"
    else
      add_input "${a}"
      add_input "${b}"
    fi
  done < "${list}"
  add_output "${dedup_r1}"
  add_output "${dedup_r2}"
  if [[ "${FORCE}" -eq 0 ]] && ckpt_reuse "${STATE}/hic_clean.ckpt"; then
    log_info "Hi-C clean reads already match these inputs: ${dedup_r1}"
    return
  fi
  materialize_hic_pairs "${list}"
  mkdir -p "${OUTPUT}/hic/clean" "${OUTPUT}/hic/lanes"
  local r1_in r2_in
  if [[ ${#HIC_USE_R1[@]} -eq 1 ]]; then
    r1_in=${HIC_USE_R1[0]}
    r2_in=${HIC_USE_R2[0]}
  else
    log_info "merging ${#HIC_USE_R1[@]} Hi-C lanes in R1 filename order"
    concat_mates "${OUTPUT}/hic/lanes/hic_R1.fastq.gz" "${HIC_USE_R1[@]}"
    concat_mates "${OUTPUT}/hic/lanes/hic_R2.fastq.gz" "${HIC_USE_R2[@]}"
    r1_in="${OUTPUT}/hic/lanes/hic_R1.fastq.gz"
    r2_in="${OUTPUT}/hic/lanes/hic_R2.fastq.gz"
    if ! run_io count-pair "${r1_in}" "${r2_in}" > "${STATE}/merged_pair.tsv"; then
      die "merged Hi-C lanes do not have equal read counts (the reason is printed above)"
    fi
  fi
  local dir="${OUTPUT}/hic/clean"
  shopt -s nullglob
  rm -f "${dir}/hic_step1_"*.fq.gz "${dir}/hic_step2_"*.fq.gz
  shopt -u nullglob
  rm -f "${clean_r1}" "${clean_r2}" "${dedup_r1}" "${dedup_r2}"
  log_info "BBDuk adapter trim"
  run_bb "${BBDUK}" \
    in1="${r1_in}" in2="${r2_in}" \
    out1="${dir}/hic_step1_R1.fq.gz" out2="${dir}/hic_step1_R2.fq.gz" \
    ref=adapters ktrim=r k=23 mink=11 hdist=1 minlen=50 tpe tbo \
    threads="${THREADS}" ow=t
  log_info "BBDuk quality trim"
  run_bb "${BBDUK}" \
    in1="${dir}/hic_step1_R1.fq.gz" in2="${dir}/hic_step1_R2.fq.gz" \
    out1="${dir}/hic_step2_R1.fq.gz" out2="${dir}/hic_step2_R2.fq.gz" \
    trimq=10 qtrim=r ftm=5 minlen=50 \
    threads="${THREADS}" ow=t
  log_info "BBDuk 5' 10 bp trim"
  run_bb "${BBDUK}" \
    in1="${dir}/hic_step2_R1.fq.gz" in2="${dir}/hic_step2_R2.fq.gz" \
    out1="${clean_r1}" out2="${clean_r2}" \
    ftl=10 threads="${THREADS}" ow=t
  shopt -s nullglob
  rm -f "${dir}/hic_step1_"*.fq.gz "${dir}/hic_step2_"*.fq.gz
  shopt -u nullglob
  [[ -s "${clean_r1}" && -s "${clean_r2}" ]] || die "BBDuk did not write the cleaned Hi-C FASTQ files"
  log_info "Clumpify duplicate removal"
  run_bb "${CLUMPIFY}" \
    in1="${clean_r1}" in2="${clean_r2}" \
    out1="${dedup_r1}" out2="${dedup_r2}" \
    dedupe threads="${THREADS}" ow=t
  [[ -s "${dedup_r1}" && -s "${dedup_r2}" ]] || die "Clumpify did not write the deduplicated Hi-C FASTQ files"
  if ! run_io count-pair "${dedup_r1}" "${dedup_r2}" > "${STATE}/dedup_pair.tsv"; then
    die "deduplicated Hi-C mates do not have the same read count, so they cannot be mapped as pairs. Rerun with --force. If it fails again, the two input files are not mates."
  fi
  log_info "deduplicated Hi-C: $(awk -F '\t' '$1=="r1_reads"{print $2}' "${STATE}/dedup_pair.tsv") pairs"
  begin_ckpt
  add_param prep_version "${PREP_VERSION}"
  add_param step hic-clean
  add_param protocol "bbduk-adapters-ktrim-r-k23-mink11-hdist1-minlen50-tpe-tbo; trimq10-qtrim-r-ftm5-minlen50; ftl10; clumpify-dedupe"
  while IFS=$'\t' read -r kind a b || [[ -n "${kind}" ]]; do
    [[ -n "${kind}" ]] || continue
    if [[ "${kind}" == "bam" ]]; then
      add_input "${a}"
    else
      add_input "${a}"
      add_input "${b}"
    fi
  done < "${list}"
  add_output "${dedup_r1}"
  add_output "${dedup_r2}"
  save_ckpt "${STATE}/hic_clean.ckpt"
}


# =============================================================================
# Hi-C map
#
# Index the assembly when OUT/assembly/assembly.fasta.bwt is missing or older
# than the FASTA. Then:
#   bwa mem -5SP
#   samtools view -F 0x904     drop unmapped, secondary, supplementary
#   samtools view -q 30
#   samtools sort -n           scratch is OUT/hic/sort_tmp, not /tmp
# The pipe is not written out as SAM. The result lands in MAP_HIC_SORTED.bam.partial
# and is renamed only after samtools quickcheck and a header that contains
# SO:queryname. A failure deletes the partial. Zero alignments after the
# filters is an error. The 30 bp aligned-tip rule is left for maco.py norm.
# logs/state/hic_map.ckpt skips this when the assembly and the deduplicated
# Hi-C still match.
# =============================================================================
map_hic() {
  local fasta=$1
  local dedup_r1="${OUTPUT}/hic/clean/hic_dedup_R1.fastq.gz"
  local dedup_r2="${OUTPUT}/hic/clean/hic_dedup_R2.fastq.gz"
  local bam="${OUTPUT}/hic/MAP_HIC_SORTED.bam"
  local flagstat="${OUTPUT}/hic/mapping_flagstat.txt"
  [[ -s "${dedup_r1}" && -s "${dedup_r2}" ]] || die "cleaned Hi-C reads are missing. Expected ${dedup_r1}"
  [[ -s "${fasta}" ]] || die "assembly is missing: ${fasta}"
  begin_ckpt
  add_param prep_version "${PREP_VERSION}"
  add_param step hic-map
  add_param protocol "bwa-mem-5SP; view -F 0x904; view -q 30; sort -n"
  add_input "${fasta}"
  add_input "${dedup_r1}"
  add_input "${dedup_r2}"
  add_output "${bam}"
  if [[ "${FORCE}" -eq 0 ]] && ckpt_reuse "${STATE}/hic_map.ckpt"; then
    HIC_BAM=${bam}
    log_info "Hi-C BAM already matches this assembly and these reads: ${bam}"
    return
  fi
  if [[ ! -s "${fasta}.bwt" || "${fasta}" -nt "${fasta}.bwt" ]]; then
    log_info "bwa index ${fasta}"
    bwa index "${fasta}"
  else
    log_info "bwa index is current: ${fasta}.bwt"
  fi
  SORT_TMP="${OUTPUT}/hic/sort_tmp"
  MAP_PARTIAL="${bam}.partial"
  rm -rf "${SORT_TMP}"
  mkdir -p "${SORT_TMP}"
  rm -f "${MAP_PARTIAL}" "${bam}"
  log_info "bwa mem -5SP, then primary MAPQ >= 30, then name sort"
  if ! bwa mem -5SP -t "${THREADS}" "${fasta}" "${dedup_r1}" "${dedup_r2}" \
      | samtools view -@ "${THREADS}" -b -F 0x904 - \
      | samtools view -@ "${THREADS}" -b -q 30 - \
      | samtools sort -n -@ "${THREADS}" -T "${SORT_TMP}/name" -o "${MAP_PARTIAL}" -; then
    die "Hi-C mapping failed. The partial BAM was removed. Fix the error above and rerun; finished earlier steps will be skipped."
  fi
  samtools quickcheck -v "${MAP_PARTIAL}" || die "the Hi-C BAM is truncated. It was removed. Rerun the same command and the mapping step starts again."
  local hd
  hd=$(bam_hd_line "${MAP_PARTIAL}")
  [[ "${hd}" == *SO:queryname* ]] || die "the Hi-C BAM is not sorted by query name (${hd:-no @HD line}). MACO prepare requires HD-SO:queryname."
  mv "${MAP_PARTIAL}" "${bam}"
  MAP_PARTIAL=""
  rm -rf "${SORT_TMP}"
  SORT_TMP=""
  samtools flagstat "${bam}" > "${flagstat}"
  log_info "alignment summary written to ${flagstat}"
  local n_align
  n_align=$(awk 'NR==1{print $1}' "${flagstat}")
  [[ "${n_align}" =~ ^[0-9]+$ && "${n_align}" -gt 0 ]] || die "no Hi-C alignments survived the primary-alignment and MAPQ 30 filters. The reads may not belong to this assembly. See ${flagstat}"
  log_info "alignments kept: ${n_align}"
  begin_ckpt
  add_param prep_version "${PREP_VERSION}"
  add_param step hic-map
  add_param protocol "bwa-mem-5SP; view -F 0x904; view -q 30; sort -n"
  add_input "${fasta}"
  add_input "${dedup_r1}"
  add_input "${dedup_r2}"
  add_output "${bam}"
  save_ckpt "${STATE}/hic_map.ckpt"
  HIC_BAM=${bam}
}


# =============================================================================
# Finish
#
# shell_quote
#   shlex.quote, so the next command printed in the log survives spaces.
# finish_run
#   DONE is the success marker. FAILED from an earlier attempt is removed
#   only here. The next `python maco.py norm` command is the last block
#   of the log, followed by the runtime in days, hours, and minutes.
# guard_inputs_against_output
#   Refuse an input that lives inside --output. The output directory may
#   live inside an input directory; discovery excludes it.
# wipe_products
#   --force deletes assembly/, hic/, long_reads/, checkpoints, DONE, and
#   FAILED. logs/raw_data_preprocessing.log is kept.
# =============================================================================
shell_quote() {
  "${PYTHON}" -c 'import shlex,sys; print(shlex.quote(sys.argv[1]))' "$1"
}

finish_run() {
  local maco next fasta bam elapsed
  fasta=$(abspath "${ASSEMBLY_FASTA}")
  bam=$(abspath "${HIC_BAM}")
  if [[ -f "${MACO_PY}" ]]; then
    maco=$(abspath "${MACO_PY}")
  else
    maco="maco.py"
  fi
  next="python $(shell_quote "${maco}") norm --bam $(shell_quote "${bam}") --fasta $(shell_quote "${fasta}") --output $(shell_quote "${OUTPUT}/maco")"
  {
    echo "version=${PREP_VERSION}"
    echo "finished=$(date -Iseconds 2>/dev/null || date '+%F %T')"
    echo "assembly=${fasta}"
    echo "hic_bam=${bam}"
  } > "${OUTPUT}/DONE"
  rm -f "${OUTPUT}/FAILED" "${OUTPUT}/maco_inputs.txt"
  elapsed=$(( $(date +%s) - RUN_T0 ))
  log_banner DONE "preprocessing"
  log_kv fasta "${fasta}"
  log_kv bam "${bam}"
  log_kv next "${next}"
  log_kv time "$(fmt_runtime "${elapsed}")"
}

guard_inputs_against_output() {
  local p
  if [[ -n "${ASSEMBLY}" ]] && path_is_inside "${ASSEMBLY}" "${OUTPUT}"; then
    die "the assembly FASTA is inside the output directory: ${ASSEMBLY}"
  fi
  for p in "${LONG_ARGS[@]+"${LONG_ARGS[@]}"}" "${HIC_PATHS[@]+"${HIC_PATHS[@]}"}" "${HIC_R1[@]+"${HIC_R1[@]}"}" "${HIC_R2[@]+"${HIC_R2[@]}"}"; do
    [[ -n "${p}" ]] || continue
    reject_weird_path "${p}"
    if path_is_inside "${p}" "${OUTPUT}"; then
      die "an input path is inside the output directory, so a rerun would treat products as reads: ${p}"
    fi
  done
}

wipe_products() {
  log_warn "--force: removing previous assembly, Hi-C products, prepared reads, and checkpoints under ${OUTPUT}"
  rm -rf "${OUTPUT}/assembly" "${OUTPUT}/hic" "${OUTPUT}/long_reads" "${STATE}"
  rm -f "${OUTPUT}/maco_inputs.txt" "${OUTPUT}/DONE" "${OUTPUT}/FAILED"
  mkdir -p "${STATE}"
}


# =============================================================================
# main
#
# Order:
#   parse and validate, including --help
#   activate maco_prep, then require its python3
#   discover long reads and Hi-C into a temporary directory
#   --dry-run: print the plan, list missing programs, exit without mkdir
#   otherwise: create OUT, append the log, take an flock if flock exists,
#   --force wipes products, check programs, warn on low disk, then
#     existing assembly, or long-read filter + metaFlye
#     Hi-C clean
#     Hi-C map
#     DONE, and the next command in the log
# =============================================================================
main() {
  parse_args "$@"
  validate_args
  activate_maco_prep
  require_python
  OUTPUT=$(abspath "${OUTPUT}")
  guard_inputs_against_output
  STATE="${OUTPUT}/logs/state"
  local list_long list_hic
  WORK=$(mktemp -d "${TMPDIR:-/tmp}/maco_prep.XXXXXX")
  list_long="${WORK}/long.tsv"
  list_hic="${WORK}/hic.tsv"
  if [[ -z "${ASSEMBLY}" ]]; then
    discover_long "${list_long}"
  else
    [[ -f "${ASSEMBLY}" ]] || die "assembly FASTA not found: ${ASSEMBLY}"
  fi
  discover_hic_sources "${list_hic}"

  # Discovery already happened. Do not create OUTPUT.
  if [[ "${DRY_RUN}" -eq 1 ]]; then
    log_banner RUN "MACO preprocessing ${PREP_VERSION}    dry run"
    log_kv conda "maco_prep (${CONDA_PREFIX})"
    log_kv output "${OUTPUT}"
    log_kv threads "${THREADS}"
    if [[ -z "${ASSEMBLY}" ]]; then
      sniff_first_long_read "${list_long}"
    else
      if ! run_io check-fasta "${ASSEMBLY}" > /dev/null; then
        die "the assembly FASTA cannot be used (the reason is printed above)"
      fi
    fi
    print_plan "${list_long}" "${list_hic}"
    log_kv mode "dry run; no files will be written"
    local -a needed=(python3 gzip awk java bwa samtools)
    local missing=0
    if [[ -z "${ASSEMBLY}" ]]; then
      needed+=(flye)
    fi
    note_tools "${needed[@]}" || missing=1
    if [[ -z "$(tool_path bbduk.sh)" && -z "$(tool_path bbduk)" ]]; then
      log_warn "bbduk.sh is missing"
      missing=1
    fi
    if [[ -z "$(tool_path clumpify.sh)" && -z "$(tool_path clumpify)" ]]; then
      log_warn "clumpify.sh is missing"
      missing=1
    fi
    if [[ "${missing}" -ne 0 ]]; then
      log_warn "a real run stops until every missing program is on PATH"
    fi
    cleanup_work
    exit 0
  fi
  mkdir -p "${STATE}" "${OUTPUT}/logs"
  exec > >(tee -a "${OUTPUT}/logs/raw_data_preprocessing.log") 2>&1
  RUN_T0=$(date +%s)
  log_banner RUN "MACO preprocessing ${PREP_VERSION}"
  log_kv conda "maco_prep (${CONDA_PREFIX})"
  log_kv host "$(hostname 2>/dev/null || echo unknown)"
  log_kv directory "$(pwd)"
  log_kv command "${ORIGINAL_ARGS[*]}"
  log_kv output "${OUTPUT}"
  log_kv threads "${THREADS}"
  if command -v flock >/dev/null 2>&1; then
    exec 8>"${OUTPUT}/.raw_data_preprocessing.lock"
    if ! flock -n 8; then
      die "another raw_data_preprocessing.sh is already writing ${OUTPUT}"
    fi
  fi
  if [[ "${FORCE}" -eq 1 ]]; then
    wipe_products
  fi
  mkdir -p "${STATE}"
  find "${OUTPUT}/long_reads" "${OUTPUT}/hic" -name '*.partial' -delete 2>/dev/null || true
  require_runtime_tools
  log_kv flye "${FLYE_VERSION:-unknown}"
  log_kv samtools "${SAMTOOLS_VERSION:-unknown}"
  log_kv bwa "${BWA_VERSION:-unknown}"
  disk_warning
  if [[ -z "${ASSEMBLY}" ]]; then
    sniff_first_long_read "${list_long}"
  fi
  print_plan "${list_long}" "${list_hic}"
  if [[ -n "${ASSEMBLY}" ]]; then
    log_step_begin "assembly"
    link_user_assembly
    log_step_end
  else
    log_step_begin "long reads"
    prepare_long_reads "${list_long}"
    log_step_end
    log_step_begin "assembly"
    run_flye
    log_step_end
  fi
  log_step_begin "Hi-C clean"
  clean_hic "${list_hic}"
  log_step_end
  log_step_begin "Hi-C map"
  map_hic "${ASSEMBLY_FASTA}"
  log_step_end
  finish_run
  cleanup_work
}


# =============================================================================
# Embedded Python
#
# run_io forwards every argument to `python3 -`. sys.argv[0] is "-" and the
# subcommand starts at argv[1]. The quoted heredoc is the program; bash does
# not expand it. Subcommands:
#   discover-long   list long-read files
#   discover-hic    pair Hi-C FASTQ, or list BAM inputs
#   count-pair      require equal mate counts; report ASCII NUL
#   repair-nul      copy a FASTQ with NUL replaced by N
#   filter          length, quality, and ambiguous-base filter
#   scan-nul        count reads and NUL bytes without copying
#   check-fasta     unique first-token contig names
#   flye-params     decide adopt / resume / start over
#   sniff-file      chemistry hint from the first read
#   sniff-text      same hint from a header already loaded by the shell
# Exit 0 is success. Exit 2 is a user-input error whose text starts with
# "ERROR:". Exit 1 is an OS error.
# =============================================================================
run_io() {
  "${PYTHON}" - "$@" <<'MACO_PY_EOF'
#!/usr/bin/env python3
"""Read-file helper for raw_data_preprocessing.sh.

The shell script is the user entry point. This file discovers FASTQ/FASTA/BAM
inputs, checks Hi-C pairs, and filters long reads. It uses only the standard
library so it runs with the same python3 as the shell script.
"""

from __future__ import annotations

import argparse
import array
import gzip
import json
import math
import os
import re
import sys
from datetime import datetime
from typing import BinaryIO, Iterable, Iterator



# =============================================================================
# File types
#
# Longer suffixes are tested first, so ".fastq.gz" is not read as ".fastq".
# FAST5, POD5, SRA, bz2, and
# partial downloads are handled later as errors, not as reads.
# _ASSEMBLY_FASTA matches only during a directory scan. Passing
# assembly.fasta itself on the command line keeps that file.
# _R_TOKEN is the R1/R2 token. _N_TOKEN is the bare _1/_2 token, tried only
# when no R token exists, so reads_R10 and contig_12 do not form a pair.
# _ERR is Phred 0..93 as error probabilities, for the CLR mean.
# =============================================================================
SUFFIXES: tuple[tuple[str, str], ...] = (
    (".fastq.gz", "fastq"),
    (".fq.gz", "fastq"),
    (".fasta.gz", "fasta"),
    (".fa.gz", "fasta"),
    (".fna.gz", "fasta"),
    (".fas.gz", "fasta"),
    (".fastq", "fastq"),
    (".fq", "fastq"),
    (".fasta", "fasta"),
    (".fa", "fasta"),
    (".fna", "fasta"),
    (".fas", "fasta"),
    (".bam", "bam"),
    (".cram", "cram"),
)

# Directory scan only. An explicit file path is never skipped for this reason.
_ASSEMBLY_FASTA = re.compile(
    r"(?i)(?:^|[._-])(?:assembly|contigs|scaffolds|final\.contigs)(?:\.|$)"
)
_R_TOKEN = re.compile(r"(?i)(?:^|[._-])R([12])(?=[._]|$)")
_N_TOKEN = re.compile(r"(?:^|[._-])([12])(?=[._]|$)")
_ERR = tuple(10 ** (-q / 10.0) for q in range(94))


class InputError(Exception):
    """A user-facing input problem. The message is already the whole explanation."""


def eprint(text: str, level: str = "INFO") -> None:
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    lines = str(text).splitlines() or [""]
    for line in lines:
        print(f"[{now}] {level:<5} {line}", file=sys.stderr, flush=True)


def kind_of(name: str) -> str | None:
    folded = name.casefold()
    for suffix, kind in SUFFIXES:
        if folded.endswith(suffix):
            return kind
    return None


def resolve(path: str) -> str:
    if os.path.islink(path) and not os.path.exists(path):
        raise InputError(f"broken symbolic link: {path}")
    if not os.path.exists(path):
        raise InputError(f"not found: {path}")
    return os.path.realpath(path)


def under(path: str, parent: str) -> bool:
    path = os.path.abspath(path)
    parent = os.path.abspath(parent)
    return path == parent or path.startswith(parent + os.sep)


def open_read(path: str) -> BinaryIO:
    if path.casefold().endswith(".gz"):
        try:
            handle = gzip.open(path, "rb")
        except OSError as exc:
            raise InputError(f"cannot read {path}: {exc}") from exc
        return handle
    try:
        return open(path, "rb")
    except OSError as exc:
        raise InputError(f"cannot read {path}: {exc}") from exc


def _unsupported_name(name: str) -> bool:
    folded = name.casefold()
    return (
        folded.endswith((".part", ".partial", ".bz2", ".sra", ".fast5", ".pod5"))
        or ".part." in folded
    )



# =============================================================================
# Finding files
#
# _iter_dir_files
#   Use files in the directory itself when any of them is a read, or when
#   any of them is an unsupported name (.fast5, .part, ...). The unsupported
#   name has to be returned so the caller can say what is wrong. Descend one
#   level only when the top level has neither. Hidden directories are skipped.
#   The output directory, passed as exclude, is never entered.
# iter_inputs
#   A path that is a file stays a file (from_dir False). A directory becomes
#   the list above, with from_dir True. Realpaths are deduplicated.
# classify_inputs
#   Unknown names inside a directory are ignored. An unknown name passed as
#   a file is an error. Directory-scanned FASTA that looks like an assembly
#   is skipped with a warning, and only when reads=True (long reads).
# discover_long
#   Print kind and path. Warn if BAM and FASTQ/FASTA were both found.
# =============================================================================
def _iter_dir_files(root: str, exclude: str | None) -> list[str]:
    """Files in a directory, or one level down when that directory has no reads."""
    try:
        names = sorted(os.listdir(root))
    except OSError as exc:
        raise InputError(f"cannot list {root}: {exc}") from exc
    files = [os.path.join(root, name) for name in names if os.path.isfile(os.path.join(root, name))]
    recognized = [path for path in files if kind_of(os.path.basename(path))]
    if recognized or any(_unsupported_name(os.path.basename(path)) for path in files):
        return files
    found: list[str] = []
    for name in names:
        if name.startswith("."):
            continue
        folder = os.path.join(root, name)
        if not os.path.isdir(folder):
            continue
        if exclude and under(folder, exclude):
            continue
        try:
            inner = sorted(os.listdir(folder))
        except OSError as exc:
            raise InputError(f"cannot list {folder}: {exc}") from exc
        for item in inner:
            path = os.path.join(folder, item)
            if os.path.isfile(path):
                found.append(path)
    if not found and files:
        return files
    return found


def iter_inputs(paths: Iterable[str], exclude: str | None) -> list[tuple[str, bool]]:
    """Return (realpath, came_from_a_directory_scan). Explicit files are never dropped later."""
    found: list[tuple[str, bool]] = []
    seen: set[str] = set()
    for raw in paths:
        if raw == "":
            raise InputError("an input path is empty")
        if "\n" in raw or "\x00" in raw:
            raise InputError(f"path contains a newline or NUL: {raw!r}")
        real_root = resolve(raw)
        if os.path.isfile(real_root):
            candidates = [(real_root, False)]
        elif os.path.isdir(real_root):
            candidates = [(path, True) for path in _iter_dir_files(real_root, exclude)]
        else:
            raise InputError(f"not a file or directory: {raw}")
        for path, from_dir in candidates:
            if exclude and under(path, exclude):
                continue
            real = resolve(path)
            if real in seen:
                continue
            seen.add(real)
            found.append((real, from_dir))
    return found


def _warn_odd_name(name: str) -> None:
    folded = name.casefold()
    if folded.endswith(".part") or folded.endswith(".partial") or ".part." in folded:
        raise InputError(
            f"incomplete download left in the input: {name}\n"
            "Finish or remove it, then rerun."
        )
    if folded.endswith(".bz2") or folded.endswith(".sra") or folded.endswith(".fast5") or folded.endswith(".pod5"):
        raise InputError(
            f"unsupported file {name}\n"
            "Use FASTQ, FASTA, or BAM. Basecalled FASTQ/BAM is required; "
            "FAST5/POD5 need a basecaller first, and SRA needs fasterq-dump."
        )


def classify_inputs(items: list[tuple[str, bool]], *, reads: bool) -> list[tuple[str, str]]:
    """Return (kind, path). A directory scan skips FASTA whose name looks like an assembly."""
    rows: list[tuple[str, str]] = []
    skipped: list[str] = []
    ignored: list[str] = []
    for path, from_dir in items:
        name = os.path.basename(path)
        _warn_odd_name(name)
        kind = kind_of(name)
        if kind is None:
            if not from_dir:
                raise InputError(
                    f"unrecognized read file: {path}\n"
                    "Expected FASTQ, FASTA, or BAM (.gz is fine). "
                    "FAST5, POD5, SRA, and bz2 are not accepted."
                )
            ignored.append(name)
            continue
        if reads and from_dir and kind == "fasta" and _ASSEMBLY_FASTA.search(name):
            skipped.append(path)
            continue
        if "undetermined" in name.casefold():
            eprint(
                "including barcode-undetermined reads "
                f"{path}. Move that file out if it should not be used.",
                "WARN",
            )
        rows.append((kind, path))
    if skipped:
        eprint(
            "skipped FASTA that looks like an assembly, not reads:\n  "
            + "\n  ".join(skipped)
            + "\nPass it with --assembly to map Hi-C, or pass the file itself "
            "with --long-reads if it really is the read set.",
            "WARN",
        )
    if not rows and ignored:
        sample = "\n  ".join(ignored[:12])
        extra = "" if len(ignored) <= 12 else f"\n  ... and {len(ignored) - 12} more"
        raise InputError(
            "no FASTQ, FASTA, or BAM reads found. Files that were not reads:\n  "
            f"{sample}{extra}"
        )
    if not rows and skipped:
        raise InputError(
            "found an assembly FASTA but no long reads. "
            "Map Hi-C to it with --assembly, or pass the FASTA file itself to --long-reads."
        )
    return rows


def discover_long(paths: list[str], exclude: str | None) -> int:
    rows = classify_inputs(iter_inputs(paths, exclude), reads=True)
    if not rows:
        raise InputError(
            "no long reads found. Pass a FASTQ, FASTA, or BAM file, "
            "or a directory that contains them."
        )
    kinds = {kind for kind, _ in rows}
    if "bam" in kinds and ("fastq" in kinds or "fasta" in kinds):
        eprint(
            "the long-read input contains both BAM and FASTQ/FASTA. "
            "Both will be used. If they are the same library, pass only one.",
            "WARN",
        )
    for kind, path in rows:
        print(f"{kind}\t{path}", flush=True)
    return 0



# =============================================================================
# Hi-C mate names
#
# mate_token finds the 1 or the 2. R1/R2 wins over _1/_2.
# _lookup_mate compares basenames. A case-only difference warns and is used.
# discover_hic
#   FASTA is not Hi-C. BAM and FASTQ together are an error. Several BAMs are
#   several libraries and are all listed. FASTQ is paired by filename:
#   every R1 must have its R2, an extra FASTQ beside real pairs is an error,
#   and names with no mate token at all ask for --hic-r1/--hic-r2.
#   Output lines are "fastq\tR1\tR2" or "bam\tpath".
# =============================================================================
def mate_token(name: str) -> tuple[int, int] | None:
    """Return (1 or 2, index of that digit) from an R1/R2 or _1/_2 token."""
    match = _R_TOKEN.search(name)
    if match:
        return int(match.group(1)), match.start(1)
    match = _N_TOKEN.search(name)
    if match:
        return int(match.group(1)), match.start(1)
    return None


def _lookup_mate(wanted: str, by_exact: dict[str, str], by_fold: dict[str, str]) -> str | None:
    """Return the basename of the mate, or None."""
    if wanted in by_exact:
        return wanted
    folded = wanted.casefold()
    if folded in by_fold:
        real = by_fold[folded]
        eprint(f"mate name differs by case; using {real}", "WARN")
        return real
    return None


def discover_hic(paths: list[str], exclude: str | None) -> int:
    rows = classify_inputs(iter_inputs(paths, exclude), reads=False)
    if not rows:
        raise InputError(
            "no Hi-C reads found. Pass a directory of R1/R2 FASTQ files, "
            "one paired-end BAM, or --hic-r1 and --hic-r2."
        )
    bams = [path for kind, path in rows if kind in {"bam", "cram"}]
    fastq = [path for kind, path in rows if kind == "fastq"]
    other = [path for kind, path in rows if kind not in {"bam", "cram", "fastq"}]
    if other:
        raise InputError(
            "Hi-C input must be paired FASTQ or BAM, not FASTA:\n  " + "\n  ".join(other)
        )
    if bams and fastq:
        raise InputError(
            "Hi-C input mixes BAM and FASTQ. Pass one paired-end BAM, "
            "or the R1/R2 FASTQ files, not both."
        )
    if bams and not fastq:
        for path in bams:
            print(f"bam\t{path}", flush=True)
        return 0

    names = [os.path.basename(path) for path in fastq]
    if len({name.casefold() for name in names}) != len(names):
        raise InputError("two Hi-C files differ only by case. Rename one of them.")
    by_exact = {os.path.basename(path): path for path in fastq}
    by_fold = {name.casefold(): name for name in by_exact}
    used: set[str] = set()
    missing: list[str] = []
    unpaired: list[str] = []
    pairs: list[tuple[str, str]] = []
    for name in sorted(by_exact):
        if name in used:
            continue
        token = mate_token(name)
        if token is None:
            unpaired.append(by_exact[name])
            continue
        side, index = token
        if side == 2:
            continue
        wanted = name[:index] + "2" + name[index + 1 :]
        mate_base = _lookup_mate(wanted, by_exact, by_fold)
        if mate_base is None:
            missing.append(f"{by_exact[name]}\n    expected mate name: {wanted}")
            continue
        used.add(name)
        used.add(mate_base)
        pairs.append((by_exact[name], by_exact[mate_base]))
    orphan_r2 = [
        by_exact[name]
        for name in by_exact
        if name not in used and mate_token(name) is not None and mate_token(name)[0] == 2
    ]
    if missing or orphan_r2 or (unpaired and pairs) or (not pairs and unpaired):
        lines: list[str] = []
        if missing:
            lines.append("Hi-C R1 files with no matching R2:")
            lines.extend(f"  {item}" for item in missing)
        if orphan_r2:
            lines.append("Hi-C R2 files with no matching R1:")
            lines.extend(f"  {item}" for item in orphan_r2)
        if unpaired and pairs:
            lines.append("These FASTQ files are in the Hi-C input but are not a pair:")
            lines.extend(f"  {item}" for item in unpaired)
        if not pairs and unpaired:
            shown = "\n  ".join(unpaired[:12])
            lines.append(
                "could not tell R1 from R2. Names need an _R1/_R2 or _1/_2 token.\n"
                f"  {shown}\n"
                "Or pass the mates explicitly with --hic-r1 and --hic-r2."
            )
        raise InputError("\n".join(lines))
    if not pairs:
        raise InputError("no Hi-C pairs found.")
    for r1, r2 in pairs:
        if r1 == r2:
            raise InputError(f"Hi-C R1 and R2 are the same file: {r1}")
        print(f"fastq\t{r1}\t{r2}", flush=True)
    return 0



# =============================================================================
# Reading records and scoring quality
#
# FASTQ must be four lines per read. Wrapped FASTQ is refused.
# mean_arith is the mean Phred (HiFi, ONT-hq). mean_error is the Phred of
# the mean error probability (PacBio CLR). amb_fraction is the non-ACGT
# fraction. _iter_fasta joins wrapped sequence lines; FASTA is accepted
# only when no quality cut is on, and is written out later as FASTQ with
# a dummy Phred-40 quality ("I").
# =============================================================================
def _strip(line: bytes) -> bytes:
    if line.endswith(b"\n"):
        line = line[:-1]
    if line.endswith(b"\r"):
        line = line[:-1]
    return line


def _phred(base: int) -> int:
    quality = base - 33
    if quality < 0:
        return 0
    if quality > 93:
        return 93
    return quality


def mean_arith(qual: bytes) -> float:
    if not qual:
        return 0.0
    return sum(_phred(base) for base in qual) / len(qual)


def mean_error(qual: bytes) -> float:
    if not qual:
        return 0.0
    probability = sum(_ERR[_phred(base)] for base in qual) / len(qual)
    if probability <= 0.0:
        return 93.0
    return -10.0 * math.log10(probability)


def amb_fraction(seq: bytes) -> float:
    if not seq:
        return 1.0
    bad = sum(1 for base in seq if base not in b"ACGTacgt")
    return bad / len(seq)


def _read_fastq(handle: BinaryIO, path: str, index: int) -> tuple[bytes, bytes, bytes] | None:
    header = handle.readline()
    if not header:
        return None
    seq = handle.readline()
    plus = handle.readline()
    qual = handle.readline()
    if not qual:
        raise InputError(f"truncated FASTQ at record {index + 1} in {path}")
    header_s = _strip(header)
    plus_s = _strip(plus)
    if not header_s.startswith(b"@"):
        raise InputError(
            f"record {index + 1} in {path} does not start with @. "
            "The file is not 4-line FASTQ, or it is truncated."
        )
    if not plus_s.startswith(b"+"):
        raise InputError(
            f"record {index + 1} in {path} is not 4-line FASTQ "
            "(the third line does not start with +). Wrapped FASTQ is not supported. "
            "Reformat it with a tool that writes one sequence line per read."
        )
    return header_s, _strip(seq), _strip(qual)


def _iter_fasta(handle: BinaryIO, path: str) -> Iterator[tuple[bytes, bytes]]:
    name: bytes | None = None
    chunks: list[bytes] = []
    index = 0
    for raw in handle:
        line = _strip(raw)
        if not line:
            continue
        if line.startswith(b">"):
            if name is not None:
                yield name, b"".join(chunks)
            if line[1:].split()[0] == b"":
                raise InputError(f"empty FASTA header in {path}")
            name = line
            chunks = []
            index += 1
        elif name is None:
            raise InputError(f"{path} looks like FASTA but the first line has no '>' header.")
        else:
            chunks.append(line)
    if name is not None:
        yield name, b"".join(chunks)
    if index == 0:
        raise InputError(f"no FASTA records in {path}")


def _first_byte(handle: BinaryIO) -> bytes:
    blob = handle.read(1)
    if hasattr(handle, "seek"):
        try:
            handle.seek(0)
        except OSError:
            pass
    return blob



# =============================================================================
# Pair counts and NUL repair
#
# count_pair reads both mates once. The counts must be equal, and the two
# paths must not be the same file. The first names are compared after
# stripping @ and a trailing /1 or /2; a mismatch warns, because pairing
# stays by file order. NUL counts are reported separately for R1 and R2.
# Progress is every 5 million records.
# repair_nul writes a gzip copy with NUL in the sequence replaced by N.
# If the file has no NUL, the copy is deleted and the original path is
# printed. The source file is never opened for writing.
# =============================================================================
def count_pair(r1: str, r2: str) -> int:
    if resolve(r1) == resolve(r2):
        raise InputError(f"Hi-C R1 and R2 are the same file: {r1}")
    c1, nul1, name1 = _count_one(r1)
    c2, nul2, name2 = _count_one(r2)
    print(f"r1_reads\t{c1}")
    print(f"r2_reads\t{c2}")
    print(f"r1_nul\t{nul1}")
    print(f"r2_nul\t{nul2}")
    print(f"r1_first\t{name1}")
    print(f"r2_first\t{name2}")
    if c1 == 0 or c2 == 0:
        raise InputError(f"Hi-C file has no reads:\n  R1 {c1}  {r1}\n  R2 {c2}  {r2}")
    if c1 != c2:
        raise InputError(
            "Hi-C mates do not have the same number of reads, so they cannot be paired by order.\n"
            f"  R1  {c1}  {r1}\n"
            f"  R2  {c2}  {r2}\n"
            "One file may be truncated, or these two files are not a pair."
        )
    if _pair_names_agree(name1, name2):
        print("names\tmatch")
    else:
        print("names\tmismatch")
        eprint(
            "the first Hi-C read names do not look like a pair. "
            "Reads will still be paired by file order.\n"
            f"  R1 {name1}\n  R2 {name2}",
            "WARN",
        )
    return 0


def _pair_names_agree(name1: str, name2: str) -> bool:
    def core(name: str) -> str:
        token = name.split()[0]
        if token.startswith("@"):
            token = token[1:]
        for suffix in ("/1", "/2"):
            if token.endswith(suffix):
                token = token[: -len(suffix)]
        return token

    return core(name1) == core(name2) and core(name1) != ""


def _count_one(path: str) -> tuple[int, int, str]:
    reads = 0
    nuls = 0
    first = ""
    try:
        with open_read(path) as handle:
            while True:
                record = _read_fastq(handle, path, reads)
                if record is None:
                    break
                header, seq, _qual = record
                reads += 1
                nuls += seq.count(0)
                if reads == 1:
                    first = header.decode("ascii", "replace")
                if reads % 5000000 == 0:
                    eprint(f"counted {reads} Hi-C reads from {os.path.basename(path)}")
    except EOFError as exc:
        raise InputError(f"gzip file is truncated: {path} ({exc})") from exc
    except gzip.BadGzipFile as exc:
        raise InputError(f"not a valid gzip file: {path} ({exc})") from exc
    return reads, nuls, first


def repair_nul(src: str, dest: str) -> int:
    """Copy a FASTQ, replacing ASCII NUL in sequence lines with N. Never edits src."""
    replaced = 0
    partial = dest + ".partial"
    try:
        with open_read(src) as handle, gzip.open(partial, "wb", compresslevel=1) as out:
            index = 0
            while True:
                record = _read_fastq(handle, src, index)
                if record is None:
                    break
                header, seq, qual = record
                index += 1
                if b"\x00" in seq:
                    replaced += seq.count(b"\x00")
                    seq = seq.replace(b"\x00", b"N")
                out.write(header + b"\n" + seq + b"\n+\n" + qual + b"\n")
    except (EOFError, gzip.BadGzipFile) as exc:
        _drop(partial)
        raise InputError(f"cannot repair {src}: {exc}") from exc
    except Exception:
        _drop(partial)
        raise
    if replaced == 0:
        _drop(partial)
        print("replaced\t0")
        print(f"path\t{os.path.realpath(src)}")
        return 0
    os.replace(partial, dest)
    print(f"replaced\t{replaced}")
    print(f"path\t{os.path.realpath(dest)}")
    eprint(f"replaced {replaced} ASCII NUL bytes with N in a copy of {os.path.basename(src)}")
    return 0


def _drop(path: str) -> None:
    try:
        os.remove(path)
    except OSError:
        pass


def _n50(lengths: array.array, bases: int) -> int:
    if bases <= 0 or len(lengths) == 0:
        return 0
    half = bases / 2.0
    running = 0
    for length in sorted(lengths, reverse=True):
        running += int(length)
        if running >= half:
            return int(length)
    return int(lengths[0])



# =============================================================================
# Long-read filter
#
# One gzip FASTQ on the way out (compresslevel 1). Per read:
#   replace ASCII NUL in the sequence with N, in this copy only
#   q_mode none keeps the read; a bad quality line becomes dummy "I"
#   q_mode arith or error drops a quality line of the wrong length
#   a mean Phred of 0 is counted before the length cut, so a short
#   uncalled HiFi file still trips --check-uncalled
#   then length, then the non-ACGT fraction
# If every record is damaged, that error is raised before "kept 0".
# HiFi (--check-uncalled) is refused when more than half the reads have
# mean Phred 0. FASTA plus a quality mode is refused: FASTA has no Phred.
# Stdout is one summary line. The TSV report lists the cuts and the counts.
# _n50 uses an array of 32-bit lengths. A read longer than 4 Gbp is refused.
# =============================================================================
def filter_reads(args: argparse.Namespace) -> int:
    if not args.inputs:
        raise InputError("filter needs at least one input file")
    if args.q_mode not in {"none", "arith", "error"}:
        raise InputError("--q-mode must be none, arith, or error")
    if args.min_len < 1:
        raise InputError("--min-len must be a positive integer")
    if args.min_q < 0:
        raise InputError("--min-q cannot be negative")
    if not 0.0 <= args.max_ambiguous <= 1.0:
        raise InputError("--max-ambiguous must be between 0 and 1")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    partial = args.out + ".partial"
    counts = {
        "in": 0,
        "kept": 0,
        "short": 0,
        "lowq": 0,
        "ambiguous": 0,
        "bad_format": 0,
        "no_qual": 0,
        "q0": 0,
        "nul": 0,
        "fasta": 0,
    }
    bases = 0
    kept_min = 0
    kept_max = 0
    lengths: array.array = array.array("I")
    saw_fastq = False
    saw_fasta = False

    def accept_length(length: int) -> None:
        nonlocal bases, kept_min, kept_max
        counts["kept"] += 1
        bases += length
        if counts["kept"] == 1:
            kept_min = length
            kept_max = length
        else:
            kept_min = min(kept_min, length)
            kept_max = max(kept_max, length)
        if length >= 2**32:
            raise InputError(f"a read is longer than 4 Gbp; this filter cannot store its length ({length})")
        lengths.append(length)

    try:
        with gzip.open(partial, "wb", compresslevel=1) as out:
            for path in args.inputs:
                kind = kind_of(os.path.basename(path))
                if kind == "fasta":
                    saw_fasta = True
                    if args.q_mode != "none":
                        _drop(partial)
                        raise InputError(
                            f"{path} is FASTA, so it has no Phred scores. "
                            f"This platform expects quality scores ({args.q_mode}). "
                            "Pass FASTQ or BAM, or set --min-q 0 if length is the only cut you want."
                        )
                    _filter_fasta(path, out, args, counts, accept_length)
                elif kind == "fastq":
                    saw_fastq = True
                    _filter_fastq(path, out, args, counts, accept_length)
                else:
                    _drop(partial)
                    raise InputError(f"filter input must be FASTQ or FASTA, not {path}")
    except InputError:
        _drop(partial)
        raise
    except (EOFError, gzip.BadGzipFile) as exc:
        _drop(partial)
        raise InputError(f"gzip file is truncated or corrupt ({exc})") from exc
    except Exception:
        _drop(partial)
        raise

    if saw_fastq and saw_fasta and args.q_mode != "none":
        _drop(partial)
        raise InputError("FASTA and FASTQ cannot be filtered together when a quality cut is on.")

    if counts["in"] == 0:
        _drop(partial)
        raise InputError("long-read input has no reads.")
    if counts["bad_format"] == counts["in"]:
        _drop(partial)
        raise InputError(
            "every read has a quality string of a different length from its sequence. "
            "The FASTQ is damaged."
        )
    if args.check_uncalled and counts["q0"] * 2 > counts["in"]:
        _drop(partial)
        raise InputError(
            "these HiFi reads look uncalled: "
            f"{counts['q0']} of {counts['in']} reads have mean Phred 0. "
            "Refusing to assemble them. The file is not CCS/HiFi quality, "
            "or the quality strings are missing."
        )
    if counts["kept"] == 0:
        _drop(partial)
        raise InputError(
            "the long-read filter kept 0 reads "
            f"(in={counts['in']} short={counts['short']} lowq={counts['lowq']} "
            f"ambiguous={counts['ambiguous']} bad_format={counts['bad_format']} "
            f"no_qual={counts['no_qual']}). "
            "Check --platform, or relax --min-len / --min-q."
        )

    os.replace(partial, args.out)
    n50 = _n50(lengths, bases)
    report_lines = [
        f"output\t{os.path.realpath(args.out)}",
        f"min_len\t{args.min_len}",
        f"min_q\t{args.min_q:g}",
        f"q_mode\t{args.q_mode}",
        f"max_ambiguous\t{args.max_ambiguous:g}",
        f"n_in\t{counts['in']}",
        f"n_kept\t{counts['kept']}",
        f"n_short\t{counts['short']}",
        f"n_lowq\t{counts['lowq']}",
        f"n_ambiguous\t{counts['ambiguous']}",
        f"n_bad_format\t{counts['bad_format']}",
        f"n_no_qual\t{counts['no_qual']}",
        f"n_q0\t{counts['q0']}",
        f"n_nul\t{counts['nul']}",
        f"n_fasta\t{counts['fasta']}",
        f"bases_kept\t{bases}",
        f"n50_kept\t{n50}",
        f"min_len_kept\t{kept_min}",
        f"max_len_kept\t{kept_max}",
    ]
    for path in args.inputs:
        report_lines.append(f"input\t{os.path.realpath(path)}")
    report_text = "\n".join(report_lines) + "\n"
    os.makedirs(os.path.dirname(os.path.abspath(args.report)) or ".", exist_ok=True)
    with open(args.report, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(report_text)
    eprint(
        f"kept {counts['kept']} of {counts['in']} long reads"
        f"    short {counts['short']}    lowq {counts['lowq']}"
        f"    ambiguous {counts['ambiguous']}"
        f"    {bases} bp    N50 {n50}"
    )
    return 0


def _filter_fastq(path: str, out: BinaryIO, args: argparse.Namespace, counts: dict[str, int], accept_length) -> None:
    with open_read(path) as handle:
        while True:
            try:
                record = _read_fastq(handle, path, counts["in"])
            except (EOFError, gzip.BadGzipFile) as exc:
                raise InputError(f"gzip file is truncated or corrupt: {path} ({exc})") from exc
            if record is None:
                return
            header, seq, qual = record
            counts["in"] += 1
            if counts["in"] % 1000000 == 0:
                eprint(f"scanned {counts['in']} long reads")
            if b"\x00" in seq:
                counts["nul"] += seq.count(b"\x00")
                seq = seq.replace(b"\x00", b"N")
            length = len(seq)
            qual_ok = len(qual) == length and length > 0
            if args.q_mode == "none":
                if not qual_ok:
                    qual = b"I" * length
                    counts["no_qual"] += 1
            elif not qual_ok:
                counts["bad_format"] += 1
                counts["no_qual"] += 1
                continue
            else:
                score = mean_arith(qual) if args.q_mode == "arith" else mean_error(qual)
                if score == 0.0:
                    counts["q0"] += 1
                if score < args.min_q:
                    counts["lowq"] += 1
                    continue
            if length < args.min_len:
                counts["short"] += 1
                continue
            if args.max_ambiguous < 1.0 and amb_fraction(seq) > args.max_ambiguous:
                counts["ambiguous"] += 1
                continue
            out.write(header + b"\n" + seq + b"\n+\n" + qual + b"\n")
            accept_length(length)


def _filter_fasta(path: str, out: BinaryIO, args: argparse.Namespace, counts: dict[str, int], accept_length) -> None:
    with open_read(path) as handle:
        for header, seq in _iter_fasta(handle, path):
            counts["in"] += 1
            counts["fasta"] += 1
            if b"\x00" in seq:
                counts["nul"] += seq.count(b"\x00")
                seq = seq.replace(b"\x00", b"N")
            length = len(seq)
            if length < args.min_len:
                counts["short"] += 1
                continue
            if args.max_ambiguous < 1.0 and amb_fraction(seq) > args.max_ambiguous:
                counts["ambiguous"] += 1
                continue
            # Dummy Phred 40 so the prepared file stays FASTQ for Flye either way.
            out.write(b"@" + header[1:] + b"\n" + seq + b"\n+\n" + (b"I" * length) + b"\n")
            accept_length(length)


def scan_nul(path: str) -> int:
    """Read a FASTQ or FASTA once and report ASCII NUL bytes in sequences."""
    kind = kind_of(os.path.basename(path))
    reads = 0
    nuls = 0
    try:
        with open_read(path) as handle:
            if kind == "fasta":
                for _header, seq in _iter_fasta(handle, path):
                    reads += 1
                    nuls += seq.count(b"\x00")
            elif kind == "fastq":
                while True:
                    record = _read_fastq(handle, path, reads)
                    if record is None:
                        break
                    _header, seq, _qual = record
                    reads += 1
                    nuls += seq.count(b"\x00")
                    if reads % 5000000 == 0:
                        eprint(f"scanned {reads} long reads")
            else:
                raise InputError(f"cannot scan {path}; expected FASTQ or FASTA")
    except (EOFError, gzip.BadGzipFile) as exc:
        raise InputError(f"gzip file is truncated or corrupt: {path} ({exc})") from exc
    print(f"reads\t{reads}")
    print(f"nul\t{nuls}")
    return 0


def _json_values(value: object) -> list[object]:
    found: list[object] = []

    def walk(item: object) -> None:
        if isinstance(item, dict):
            for key, child in item.items():
                found.append(key)
                walk(child)
        elif isinstance(item, list):
            for child in item:
                walk(child)
        else:
            found.append(item)

    walk(value)
    return found



# =============================================================================
# Flye directory, assembly FASTA, chemistry hint
#
# flye_params walks every JSON value. A raw text search fails on Windows
# because json escapes backslashes, and it is the wrong test on Linux too.
# The read path matches by realpath. The preset matches --nano-raw, nano-raw,
# or nano_raw. Overlap matches the integer or its digits, and a JSON boolean
# is not treated as 0 or 1. HiFi error matches a float within 1e-9, or the
# same text. hifi_error "none" means this platform has no error flag.
# Prints one token and exits 0 only for match:
#   match, missing, unreadable, reads-differ, preset-differ,
#   overlap-differ, hifi-error-differ
# check_fasta uses the first token of each header, rejects duplicates, and
# prints the sequence count and the base count.
# sniff_text / sniff_file look at the first read only: r10 before r9,
# subread before ccs, rq= as HiFi. The result is a hint, not a platform.
# =============================================================================
def flye_params(params: str, reads: str, preset: str, overlap: str, hifi_error: str) -> int:
    """Say whether an existing Flye directory was started with this command.

    Prints one token: match, missing, unreadable, reads-differ, preset-differ,
    overlap-differ, or hifi-error-differ. Exit 0 only for match.
    """
    if not os.path.isfile(params):
        print("missing")
        return 1
    try:
        with open(params, encoding="utf-8") as handle:
            data = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        print(f"unreadable\t{exc}")
        return 1
    values = _json_values(data)
    texts = [item for item in values if isinstance(item, str)]
    reads_real = os.path.realpath(reads)
    found_reads = False
    for text in texts:
        if text == reads or text == reads_real:
            found_reads = True
            break
        try:
            if os.path.realpath(text) == reads_real:
                found_reads = True
                break
        except OSError:
            continue
    if not found_reads:
        print("reads-differ")
        return 1
    bare = preset[2:] if preset.startswith("--") else preset
    preset_names = {preset, bare, "--" + bare, bare.replace("-", "_")}
    if not any(text in preset_names for text in texts):
        print("preset-differ")
        return 1
    try:
        overlap_n = int(overlap)
    except ValueError:
        print("unreadable\toverlap")
        return 1
    if not any(item == overlap_n or item == str(overlap_n) for item in values if not isinstance(item, bool)):
        print("overlap-differ")
        return 1
    if hifi_error != "none":
        try:
            target = float(hifi_error)
        except ValueError:
            print("unreadable\thifi-error")
            return 1
        found_error = False
        for item in values:
            if isinstance(item, bool):
                continue
            if isinstance(item, (int, float)) and abs(float(item) - target) < 1e-9:
                found_error = True
            if isinstance(item, str) and item == hifi_error:
                found_error = True
        if not found_error:
            print("hifi-error-differ")
            return 1
    print("match")
    return 0


def check_fasta(path: str) -> int:
    if kind_of(os.path.basename(path)) not in {"fasta", None} and not path.casefold().endswith(
        (".fasta", ".fa", ".fna", ".fas", ".fasta.gz", ".fa.gz", ".fna.gz")
    ):
        # Flye writes assembly.fasta. Also accept an explicit fasta-like file.
        pass
    sequences = 0
    bases = 0
    seen: set[str] = set()
    try:
        with open_read(path) as handle:
            for header, seq in _iter_fasta(handle, path):
                name = header[1:].split()[0].decode("utf-8", "replace")
                if name in seen:
                    raise InputError(
                        f"duplicate contig id {name} in {path}. "
                        "BWA and MACO both use the first token of the FASTA header."
                    )
                seen.add(name)
                sequences += 1
                bases += len(seq)
    except (EOFError, gzip.BadGzipFile) as exc:
        raise InputError(f"cannot read assembly {path}: {exc}") from exc
    if sequences == 0:
        raise InputError(f"assembly FASTA has no sequences: {path}")
    print(f"sequences\t{sequences}")
    print(f"bases\t{bases}")
    return 0


def sniff_text(text: str) -> int:
    folded = text.casefold()
    if any(token in folded for token in ("r10.4", "dna_r10", "kit14")):
        print("ont-r10")
        return 0
    if any(token in folded for token in ("r9.4", "dna_r9")):
        print("ont-r9")
        return 0
    if "subread" in folded:
        print("pacbio-clr")
        return 0
    if "ccs" in folded or re.search(r"(?:^|[^a-z])rq=", folded) is not None:
        print("pacbio-hifi")
        return 0
    print("unknown")
    return 0


def sniff_file(path: str) -> int:
    try:
        with open_read(path) as handle:
            blob = handle.read(4000)
    except (EOFError, gzip.BadGzipFile) as exc:
        raise InputError(f"cannot sniff {path}: {exc}") from exc
    return sniff_text(blob.decode("ascii", "replace"))



# =============================================================================
# Subcommands
#
# The shell always passes "--" before values that can start with a dash
# (a Flye preset such as --nano-raw, or a file path). Exit status is 2 for
# InputError and 1 for OSError.
# =============================================================================
def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="raw_data_preprocessing.sh",
        description="FASTQ helper embedded in raw_data_preprocessing.sh.",
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("paths", nargs="+")
    common.add_argument("--exclude", default="")

    discover_long_p = sub.add_parser("discover-long", parents=[common])
    discover_long_p.set_defaults(func=lambda a: discover_long(a.paths, a.exclude or None))
    discover_hic_p = sub.add_parser("discover-hic", parents=[common])
    discover_hic_p.set_defaults(func=lambda a: discover_hic(a.paths, a.exclude or None))

    count = sub.add_parser("count-pair")
    count.add_argument("r1")
    count.add_argument("r2")
    count.set_defaults(func=lambda a: count_pair(a.r1, a.r2))

    repair = sub.add_parser("repair-nul")
    repair.add_argument("src")
    repair.add_argument("dest")
    repair.set_defaults(func=lambda a: repair_nul(a.src, a.dest))

    filt = sub.add_parser("filter")
    filt.add_argument("--out", required=True)
    filt.add_argument("--report", required=True)
    filt.add_argument("--min-len", type=int, required=True)
    filt.add_argument("--min-q", type=float, required=True)
    filt.add_argument("--q-mode", required=True)
    filt.add_argument("--max-ambiguous", type=float, required=True)
    filt.add_argument("--check-uncalled", action="store_true")
    filt.add_argument("inputs", nargs="+")
    filt.set_defaults(func=filter_reads)

    flye = sub.add_parser("flye-params")
    flye.add_argument("params")
    flye.add_argument("reads")
    flye.add_argument("preset")
    flye.add_argument("overlap")
    flye.add_argument("hifi_error")
    flye.set_defaults(
        func=lambda a: flye_params(a.params, a.reads, a.preset, a.overlap, a.hifi_error)
    )

    scan = sub.add_parser("scan-nul")
    scan.add_argument("path")
    scan.set_defaults(func=lambda a: scan_nul(a.path))

    fasta = sub.add_parser("check-fasta")
    fasta.add_argument("path")
    fasta.set_defaults(func=lambda a: check_fasta(a.path))

    sniff = sub.add_parser("sniff-file")
    sniff.add_argument("path")
    sniff.set_defaults(func=lambda a: sniff_file(a.path))

    text = sub.add_parser("sniff-text")
    text.add_argument("text")
    text.set_defaults(func=lambda a: sniff_text(a.text))
    return parser


def main(argv: list[str] | None = None) -> int:
    if argv is None:
        argv = sys.argv[1:]
    if not argv:
        eprint("This helper is invoked by raw_data_preprocessing.sh. Run that script.", "ERROR")
        return 2
    try:
        args = build_parser().parse_args(argv)
        return int(args.func(args))
    except InputError as exc:
        eprint(str(exc), "ERROR")
        return 2
    except OSError as exc:
        eprint(str(exc), "ERROR")
        return 1


if __name__ == "__main__":
    sys.exit(main())
MACO_PY_EOF
}

main "$@"

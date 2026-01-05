#!/usr/bin/env bash

# ==============================================================================
# AutoMetaPipe: minimap2 QC pipeline (V10)
# - fastp (QC) + minimap2 host removal (streaming)
# - Kraken2 (+ Bracken)
# - MetaPhlAn
# - Live terminal dashboard
#
# Author: Runze Yang
# Updated: 2025-05-13
# ==============================================================================

# ==========================
# 0. Configuration
# ==========================
# Paths are intentionally not hard-coded to keep this script portable.
# Provide them via environment variables or CLI flags.
#
# Required (env or flags):
#   SSD_BASE_DIR          Directory on fast storage for temporary files
#   HOST_INDEX_COMMON     minimap2 index (*.mmi) for common host removal
#   KRAKEN_DB             Kraken2 database directory
#   METAPHLAN_DB_DIR      MetaPhlAn database directory
#   METAPHLAN_INDEX       MetaPhlAn index name (e.g., mpa_v..._CHOCOPhlAnSGB_...)
#
SSD_BASE_DIR="${SSD_BASE_DIR:-}"
HOST_INDEX_COMMON="${HOST_INDEX_COMMON:-}"
KRAKEN_DB="${KRAKEN_DB:-}"
METAPHLAN_DB_DIR="${METAPHLAN_DB_DIR:-}"
METAPHLAN_INDEX="${METAPHLAN_INDEX:-}"

# SSD usage threshold (%). Can also be set via -t.
SSD_THRESHOLD="${SSD_THRESHOLD:-70}"

# ==========================
# 1. Resource sizing
# ==========================
# Estimate the max number of concurrent Kraken2 jobs from total system memory.
TOTAL_MEM_GB=$(free -g | awk '/Mem/{print $2}')
KRAKEN_LIMIT=$(( (TOTAL_MEM_GB - 60) / 100 ))
if [ "$KRAKEN_LIMIT" -lt 1 ]; then KRAKEN_LIMIT=1; fi

# ==========================
# 2. Argument parsing
# ==========================
usage() {
    cat <<EOF
Usage: $0 -i INPUT_DIR -o OUTPUT_DIR -j JOBS -p THREADS [options]

Required:
  -i  Input directory containing FASTQ(.gz)
  -o  Output directory
  -j  Number of parallel samples
  -p  Threads per sample

Options:
  -x  minimap2 index (*.mmi) for an additional host-removal pass
  -s  SSD base directory (or set SSD_BASE_DIR)
  -c  Common host index (*.mmi) (or set HOST_INDEX_COMMON)
  -k  Kraken2 database directory (or set KRAKEN_DB)
  -d  MetaPhlAn database directory (or set METAPHLAN_DB_DIR)
  -m  MetaPhlAn index name (or set METAPHLAN_INDEX)
  -t  SSD usage threshold percent (default: ${SSD_THRESHOLD})

Notes:
  If -x is not provided, only the common host-removal index is used.
EOF
    exit 1
}

INPUT_DIR=""
OUTPUT_DIR=""
JOBS_PARALLEL=""
THREADS_PER_JOB=""
HOST_INDEX_SPECIFIC=""

while getopts "i:o:x:j:p:s:c:k:d:m:t:h" opt; do
  case $opt in
    i) INPUT_DIR="$OPTARG" ;;
    o) OUTPUT_DIR="$OPTARG" ;;
    x) HOST_INDEX_SPECIFIC="$OPTARG" ;;
    j) JOBS_PARALLEL="$OPTARG" ;;
    p) THREADS_PER_JOB="$OPTARG" ;;
    s) SSD_BASE_DIR="$OPTARG" ;;
    c) HOST_INDEX_COMMON="$OPTARG" ;;
    k) KRAKEN_DB="$OPTARG" ;;
    d) METAPHLAN_DB_DIR="$OPTARG" ;;
    m) METAPHLAN_INDEX="$OPTARG" ;;
    t) SSD_THRESHOLD="$OPTARG" ;;
    h|*) usage ;;
  esac
done

if [ -z "$INPUT_DIR" ] || [ -z "$OUTPUT_DIR" ] || [ -z "$JOBS_PARALLEL" ] || [ -z "$THREADS_PER_JOB" ]; then
    usage
fi

if [ -z "$SSD_BASE_DIR" ] || [ -z "$HOST_INDEX_COMMON" ] || [ -z "$KRAKEN_DB" ] || [ -z "$METAPHLAN_DB_DIR" ] || [ -z "$METAPHLAN_INDEX" ]; then
    echo "ERROR: Missing required database/temp paths. Provide via flags or environment variables." >&2
    echo "  Required: SSD_BASE_DIR, HOST_INDEX_COMMON, KRAKEN_DB, METAPHLAN_DB_DIR, METAPHLAN_INDEX" >&2
    exit 1
fi

if [ ! -d "$SSD_BASE_DIR" ]; then
    echo "ERROR: SSD_BASE_DIR does not exist or is not a directory: $SSD_BASE_DIR" >&2
    exit 1
fi
if [ ! -f "$HOST_INDEX_COMMON" ]; then
    echo "ERROR: HOST_INDEX_COMMON not found: $HOST_INDEX_COMMON" >&2
    exit 1
fi
if [ ! -d "$KRAKEN_DB" ]; then
    echo "ERROR: KRAKEN_DB does not exist or is not a directory: $KRAKEN_DB" >&2
    exit 1
fi
if [ ! -d "$METAPHLAN_DB_DIR" ]; then
    echo "ERROR: METAPHLAN_DB_DIR does not exist or is not a directory: $METAPHLAN_DB_DIR" >&2
    exit 1
fi
if [ -n "$HOST_INDEX_SPECIFIC" ] && [ ! -f "$HOST_INDEX_SPECIFIC" ]; then
    echo "WARN: HOST_INDEX_SPECIFIC was provided but not found; it will be ignored: $HOST_INDEX_SPECIFIC" >&2
    HOST_INDEX_SPECIFIC=""
fi

# Create a named session directory after INPUT_DIR is known.
INPUT_NAME=$(basename "${INPUT_DIR}")
SAFE_INPUT_NAME=$(echo "$INPUT_NAME" | sed 's/[^a-zA-Z0-9_]/_/g')

# Session ID: input_name + time + pid
BATCH_ID="${SAFE_INPUT_NAME}_$(date +%H%M%S)_$$"
SSD_SESSION_DIR="${SSD_BASE_DIR}/${BATCH_ID}"

# Create output directories
mkdir -p "${OUTPUT_DIR}/logs" "${OUTPUT_DIR}/01_clean_reads" \
         "${OUTPUT_DIR}/02_kraken2" "${OUTPUT_DIR}/03_metaphlan" \
         "${OUTPUT_DIR}/reports/fastp" "${OUTPUT_DIR}/reports/fastqc" "${OUTPUT_DIR}/.status_monitor" \
         "${OUTPUT_DIR}/04_summary_report"
mkdir -p "$SSD_SESSION_DIR"

# Export environment variables for GNU parallel workers
export PIGZ_THREADS=4
export INPUT_DIR OUTPUT_DIR SSD_BASE_DIR SSD_SESSION_DIR HOST_INDEX_COMMON HOST_INDEX_SPECIFIC
export KRAKEN_DB METAPHLAN_DB_DIR METAPHLAN_INDEX THREADS_PER_JOB KRAKEN_LIMIT SSD_THRESHOLD
export STATUS_DIR="${OUTPUT_DIR}/.status_monitor"

# ==========================
# 3. Core functions
# ==========================

update_status() {
    # Args: $1=sample_id, $2=status_text, $3=color_code
    echo -e "${1}\t$(date +%H:%M:%S)\t\033[1;${3}m${2}\033[0m" > "${STATUS_DIR}/${1}.status"
}
export -f update_status

ensure_ssd_space() {
    sample=$1; input_file=$2
    input_size_kb=$(du -k "$input_file" | cut -f1)
    input_size_gb=$((input_size_kb / 1024 / 1024))
    if [ "$input_size_gb" -lt 1 ]; then input_size_gb=1; fi
    required_space_gb=$input_size_gb
    
    while true; do
        # Monitor available space on SSD_BASE_DIR
        ssd_avail_kb=$(df -k "$SSD_BASE_DIR" | awk 'NR==2 {print $4}')
        ssd_avail_gb=$((ssd_avail_kb / 1024 / 1024))
        ssd_usage_pct=$(df -h "$SSD_BASE_DIR" | awk 'NR==2 {print $5}' | sed 's/%//')
        
        if [ "$ssd_usage_pct" -ge "$SSD_THRESHOLD" ] || [ "$ssd_avail_gb" -lt "$required_space_gb" ]; then
            # 31 = red (readable on a white terminal background)
            update_status "$sample" "[QUEUE] Insufficient SSD space (${ssd_usage_pct}%)" "31"
            sleep $((30 + RANDOM % 30))
        else
            break
        fi
    done
}
export -f ensure_ssd_space

# ==========================
# 4. Pipeline worker
# ==========================
run_pipeline() {
    sample_id=$1
    fq1=$2
    fq2=$3
    
    # Determine single-end vs paired-end
    is_single=0
    if [ -z "$fq2" ] || [ "$fq2" = "NA" ] || [ "$fq2" = "None" ]; then
        is_single=1
    fi
    
    log_file="${OUTPUT_DIR}/logs/${sample_id}.log"
    
    start_delay=$((RANDOM % 30))
    # 35 = magenta (readable on a white terminal background)
    update_status "$sample_id" "Queued (startup delay ${start_delay}s)" "35"
    sleep $start_delay
    
    echo "Task: $sample_id" > "$log_file"
    echo "R1: $fq1" >> "$log_file"
    if [ "$is_single" -eq 0 ]; then
        echo "R2: $fq2" >> "$log_file"
    else
        echo "Mode: SINGLE_END" >> "$log_file"
    fi
    echo "Start: $(date)" >> "$log_file"

    if [ ! -f "$fq1" ]; then
        update_status "$sample_id" "ERROR: R1 missing" "31"; exit 1
    fi
    if [ "$is_single" -eq 0 ] && [ ! -f "$fq2" ]; then
        update_status "$sample_id" "ERROR: R2 missing" "31"; exit 1
    fi
    
    # Create per-sample temp directory under the session dir
    SAMPLE_SSD_DIR="${SSD_SESSION_DIR}/${sample_id}_tmp"
    mkdir -p "$SAMPLE_SSD_DIR"
    
    ssd_clean_1="${SAMPLE_SSD_DIR}/${sample_id}_clean_1.fq.gz"
    ssd_clean_2="${SAMPLE_SSD_DIR}/${sample_id}_clean_2.fq.gz"
    hdd_final_1="${OUTPUT_DIR}/01_clean_reads/${sample_id}_clean_1.fq.gz"
    hdd_final_2="${OUTPUT_DIR}/01_clean_reads/${sample_id}_clean_2.fq.gz"
    mpa_out="${OUTPUT_DIR}/03_metaphlan/${sample_id}_profile.txt"
    kraken_report="${OUTPUT_DIR}/02_kraken2/${sample_id}.kreport"

    # Skip only when core outputs exist (avoid false skips)
    if [ "$is_single" -eq 1 ]; then
        if [ -s "$hdd_final_1" ] && [ -s "$mpa_out" ] && [ -s "$kraken_report" ]; then
            update_status "$sample_id" "[SKIP] Already completed" "36"; rm -rf "$SAMPLE_SSD_DIR"; return
        fi
    else
        if [ -s "$hdd_final_1" ] && [ -s "$hdd_final_2" ] && [ -s "$mpa_out" ] && [ -s "$kraken_report" ]; then
            update_status "$sample_id" "[SKIP] Already completed" "36"; rm -rf "$SAMPLE_SSD_DIR"; return
        fi
    fi

    # [Step 1] Streaming host removal
    ensure_ssd_space "$sample_id" "$fq1"
    
    PIPE_THREADS=$((THREADS_PER_JOB / 2))
    if [ "$PIPE_THREADS" -lt 1 ]; then PIPE_THREADS=1; fi
    SINGLE_THREADS=$THREADS_PER_JOB
    if [ "$SINGLE_THREADS" -lt 1 ]; then SINGLE_THREADS=1; fi

    if [ "$is_single" -eq 0 ]; then
        if [ -n "$HOST_INDEX_SPECIFIC" ] && [ -f "$HOST_INDEX_SPECIFIC" ]; then
            update_status "$sample_id" "[1/3] Host removal (common+specific, PE)" "34"
            fastp --in1 "$fq1" --in2 "$fq2" --stdout --thread 4 --detect_adapter_for_pe --json /dev/null --html /dev/null 2>> "$log_file" \
            | minimap2 -ax sr -t "$PIPE_THREADS" "$HOST_INDEX_COMMON" - 2>> "$log_file" \
            | samtools fastq -f 12 -N - 2>> "$log_file" \
            | minimap2 -ax sr -t "$PIPE_THREADS" "$HOST_INDEX_SPECIFIC" - 2>> "$log_file" \
            | samtools fastq -f 12 -N -1 >(pigz -p 4 > "$ssd_clean_1") -2 >(pigz -p 4 > "$ssd_clean_2") - 2>> "$log_file"
        else
            update_status "$sample_id" "[1/3] Host removal (common only, PE)" "34"
            fastp --in1 "$fq1" --in2 "$fq2" --stdout --thread 4 --detect_adapter_for_pe --json /dev/null --html /dev/null 2>> "$log_file" \
            | minimap2 -ax sr -t "$SINGLE_THREADS" "$HOST_INDEX_COMMON" - 2>> "$log_file" \
            | samtools fastq -f 12 -N -1 >(pigz -p 4 > "$ssd_clean_1") -2 >(pigz -p 4 > "$ssd_clean_2") - 2>> "$log_file"
        fi
    else
        if [ -n "$HOST_INDEX_SPECIFIC" ] && [ -f "$HOST_INDEX_SPECIFIC" ]; then
            update_status "$sample_id" "[1/3] Host removal (common+specific, SE)" "34"
            fastp --in1 "$fq1" --stdout --thread 4 --json /dev/null --html /dev/null 2>> "$log_file" \
            | minimap2 -ax sr -t "$PIPE_THREADS" "$HOST_INDEX_COMMON" - 2>> "$log_file" \
            | samtools fastq -f 4 -N - 2>> "$log_file" \
            | minimap2 -ax sr -t "$PIPE_THREADS" "$HOST_INDEX_SPECIFIC" - 2>> "$log_file" \
            | samtools fastq -f 4 -N - 2>> "$log_file" \
            | pigz -p 4 > "$ssd_clean_1"
        else
            update_status "$sample_id" "[1/3] Host removal (common only, SE)" "34"
            fastp --in1 "$fq1" --stdout --thread 4 --json /dev/null --html /dev/null 2>> "$log_file" \
            | minimap2 -ax sr -t "$SINGLE_THREADS" "$HOST_INDEX_COMMON" - 2>> "$log_file" \
            | samtools fastq -f 4 -N - 2>> "$log_file" \
            | pigz -p 4 > "$ssd_clean_1"
        fi
    fi

    if [ ! -s "$ssd_clean_1" ]; then
        update_status "$sample_id" "ERROR: streaming step failed" "31"; rm -rf "$SAMPLE_SSD_DIR"; exit 1
    fi

    # [Step 1.1] FastQC report (after cleaning)
    FASTQC_DIR="${OUTPUT_DIR}/reports/fastqc"
    fq_base1=$(basename "$ssd_clean_1"); fq_base1=${fq_base1%.gz}; fq_base1=${fq_base1%.fastq}; fq_base1=${fq_base1%.fq}
    fastqc_zip1="${FASTQC_DIR}/${fq_base1}_fastqc.zip"
    if [ ! -s "$fastqc_zip1" ]; then
        fastqc -t 4 -o "$FASTQC_DIR" "$ssd_clean_1" >> "$log_file" 2>&1
    fi
    if [ "$is_single" -eq 0 ]; then
        fq_base2=$(basename "$ssd_clean_2"); fq_base2=${fq_base2%.gz}; fq_base2=${fq_base2%.fastq}; fq_base2=${fq_base2%.fq}
        fastqc_zip2="${FASTQC_DIR}/${fq_base2}_fastqc.zip"
        if [ ! -s "$fastqc_zip2" ]; then
            fastqc -t 4 -o "$FASTQC_DIR" "$ssd_clean_2" >> "$log_file" 2>&1
        fi
    fi

    # [Step 2] Kraken2 (read from SSD)
    if [ "$is_single" -eq 1 ]; then
        kraken_cmd="update_status '$sample_id' '[2/3] Kraken2 (SSD)' '35'; \
kraken2 --db '$KRAKEN_DB' --threads '$THREADS_PER_JOB' --report '$kraken_report' --output /dev/null \
    --memory-mapping --single <(pigz -cd -p 4 '$ssd_clean_1') >> '$log_file' 2>&1"
    else
        kraken_cmd="update_status '$sample_id' '[2/3] Kraken2 (SSD)' '35'; \
kraken2 --db '$KRAKEN_DB' --threads '$THREADS_PER_JOB' --paired --report '$kraken_report' --output /dev/null \
    --memory-mapping <(pigz -cd -p 4 '$ssd_clean_1') <(pigz -cd -p 4 '$ssd_clean_2') >> '$log_file' 2>&1"
    fi
    sem --id kraken_guard --fg -j "$KRAKEN_LIMIT" "$kraken_cmd"
    
    bracken -d "$KRAKEN_DB" -i "$kraken_report" -o "${OUTPUT_DIR}/02_kraken2/${sample_id}.bracken" -r 150 -l S -t 4 >> "$log_file" 2>&1

    # [Step 3] MetaPhlAn (read from SSD)
    metaphlan_out="${OUTPUT_DIR}/03_metaphlan/${sample_id}_profile.txt"
    metaphlan_bowtie2="${OUTPUT_DIR}/03_metaphlan/${sample_id}.bowtie2.bz2"
    if [ "$is_single" -eq 1 ]; then
        metaphlan_input="$ssd_clean_1"
    else
        metaphlan_input="${ssd_clean_1},${ssd_clean_2}"
    fi
    
    update_status "$sample_id" "[3/3] MetaPhlAn (SSD)" "35"
    metaphlan --input_type fastq \
              --nproc "$THREADS_PER_JOB" \
              --db_dir "$METAPHLAN_DB_DIR" \
              -x "$METAPHLAN_INDEX" \
              --stat_q 0.05 \
              --mapout "$metaphlan_bowtie2" \
              -o "$metaphlan_out" \
              "$metaphlan_input" >> "$log_file" 2>&1

    # [Archive] Move cleaned reads to HDD
    update_status "$sample_id" "[ARCHIVE] Moving to HDD..." "36"
    mv "$ssd_clean_1" "${OUTPUT_DIR}/01_clean_reads/"
    if [ "$is_single" -eq 0 ]; then
        mv "$ssd_clean_2" "${OUTPUT_DIR}/01_clean_reads/"
    fi
    
    if [ -f "${OUTPUT_DIR}/01_clean_reads/${sample_id}_clean_1.fq.gz" ]; then
        if [ "$is_single" -eq 1 ] || [ -f "${OUTPUT_DIR}/01_clean_reads/${sample_id}_clean_2.fq.gz" ]; then
            rm -rf "$SAMPLE_SSD_DIR"
        else
            echo "Error: Move failed for R2" >> "$log_file"
        fi
    else
        echo "Error: Move failed" >> "$log_file"
    fi

    update_status "$sample_id" "[DONE] Finished" "32"
    echo "Task $sample_id Finished." >> "$log_file"
    sleep 10; rm -f "${STATUS_DIR}/${sample_id}.status"
}
export -f run_pipeline update_status ensure_ssd_space

# ==========================
# 5. Main: smart manifest generation
# ==========================
rm -f "${STATUS_DIR}"/*.status

echo "Scanning input directory (smart discovery)..."
MANIFEST="${OUTPUT_DIR}/sample_manifest.tsv"
> "$MANIFEST"

find "$INPUT_DIR" -type f -name "*.gz" | grep -E "(_1|_R1|_r1|_f1)\.(fastq|fq)\.gz$" | sort > "${OUTPUT_DIR}/raw_r1_search.tmp"
find "$INPUT_DIR" -type f -name "*.gz" | grep -E "\.(fastq|fq)\.gz$" | sort > "${OUTPUT_DIR}/all_fastq_search.tmp"

count_ok=0
declare -A used_files
while read -r r1_path; do
    fname=$(basename "$r1_path")
    fdir=$(dirname "$r1_path")
    sample_id=$(echo "$fname" | sed -E 's/(_1|_R1|_r1|_f1)\.(fastq|fq)\.gz$//')

    # Skip files that were already used
    if [[ -n "${used_files[$r1_path]}" ]]; then
        continue
    fi
    
    r2_path=""
    declare -a candidates=()
    if [[ "$fname" =~ _1\. ]]; then candidates+=("${fname/_1./_2.}"); fi
    if [[ "$fname" =~ _R1\. ]]; then candidates+=("${fname/_R1./_R2.}"); fi
    if [[ "$fname" =~ _r1\. ]]; then candidates+=("${fname/_r1./_r2.}"); fi
    if [[ "$fname" =~ _f1\. ]]; then
        candidates+=("${fname/_f1./_r2.}")
        candidates+=("${fname/_f1./_r1.}")
        candidates+=("${fname/_f1./_f2.}")
    fi

    for cand in "${candidates[@]}"; do
        if [ -f "${fdir}/${cand}" ]; then
            r2_path="${fdir}/${cand}"; break
        fi
    done
    
    if [ -n "$r2_path" ]; then
        echo -e "${sample_id}\t${r1_path}\t${r2_path}" >> "$MANIFEST"
        used_files["$r1_path"]=1
        used_files["$r2_path"]=1
        ((count_ok++))
    else
        echo -e "${sample_id}\t${r1_path}\tNA" >> "$MANIFEST"
        used_files["$r1_path"]=1
        ((count_ok++))
    fi
done < "${OUTPUT_DIR}/raw_r1_search.tmp"

# Second pass: detect single-end files without _1/_R1 suffix
while read -r fq_path; do
    [ -z "$fq_path" ] && continue
    if [[ -n "${used_files[$fq_path]}" ]]; then
        continue
    fi
    fq_name=$(basename "$fq_path")
    # Skip obvious R2 files
    if [[ "$fq_name" =~ (_2|_R2|_r2|_f2)\.(fastq|fq)\.gz$ ]]; then
        continue
    fi
    sample_id=$(echo "$fq_name" | sed -E 's/\.(fastq|fq)\.gz$//')
    echo -e "${sample_id}\t${fq_path}\tNA" >> "$MANIFEST"
    used_files["$fq_path"]=1
    ((count_ok++))
done < "${OUTPUT_DIR}/all_fastq_search.tmp"

if [ "$count_ok" -eq 0 ]; then echo "ERROR: No samples found."; exit 1; fi
echo "Detected $count_ok sample(s) (mixed single/paired-end supported)."

# Mode banner
if [ -n "$HOST_INDEX_SPECIFIC" ] && [ -f "$HOST_INDEX_SPECIFIC" ]; then
    echo -e "Mode: \033[1;32mDual host removal (Common + Specific)\033[0m"
else
    echo -e "Mode: \033[1;33mSingle host removal (Common only)\033[0m"
fi
sleep 3

# Cleanup on interrupt
cleanup_and_exit() {
    echo -e "\n\033[1;41;37m >>> WARNING: Interrupt detected (Ctrl+C) <<< \033[0m"
    kill $PARALLEL_PID 2>/dev/null
    echo "Cleaning temp files for this session: $SSD_SESSION_DIR"
    rm -rf "${SSD_SESSION_DIR}"
    exit 1
}
trap cleanup_and_exit SIGINT SIGTERM

echo "Starting parallel processing..."
cat "$MANIFEST" | parallel \
    --colsep '\t' --no-notice --line-buffer --joblog "${OUTPUT_DIR}/joblog.txt" --resume \
    -j "$JOBS_PARALLEL" run_pipeline {1} {2} {3} > /dev/null 2>&1 &

PARALLEL_PID=$!
start_time=$(date +%s)
TOTAL_SAMPLES=$count_ok

# ==========================
# 6. Dashboard (optimized for white terminal backgrounds)
# ==========================

while kill -0 $PARALLEL_PID 2>/dev/null; do
    cpu_info=$(LC_ALL=C top -bn1 | grep "Cpu(s)" | sed "s/.*, *\([0-9.]*\)%* id.*/\1/" | awk '{print 100 - $1"%"}')
    mem_info=$(LC_ALL=C free -h | grep Mem | awk '{print $3 "/" $2}')
    ssd_info=$(LC_ALL=C df -h "$SSD_BASE_DIR" | awk 'NR==2 {print $3 "/" $2 " (" $5 ")"}')
    
    clear
    current_time=$(date +%s)
    elapsed=$((current_time - start_time))
    
    if ls "${OUTPUT_DIR}/logs"/*.log 1> /dev/null 2>&1; then
        completed=$(cat "${OUTPUT_DIR}/logs"/*.log | grep -c "Finished")
    else
        completed=0
    fi
    
    if [ "$TOTAL_SAMPLES" -gt 0 ]; then
        percent=$(( completed * 100 / TOTAL_SAMPLES ))
    else
        percent=0
    fi
    
    # Title bar (blue)
    echo -e "\033[1;34m==============================================================\033[0m"
    echo -e "\033[1;30m   AutoMetaPipe Hybrid Storage Dashboard (V10) \033[0m"
    echo -e "\033[1;34m==============================================================\033[0m"
    
    echo -e " Total: \033[1;32m$TOTAL_SAMPLES\033[0m  |  Completed: \033[1;32m$completed\033[0m  |  Progress: \033[1;32m${percent}%\033[0m  |  Elapsed: ${elapsed}s"
    
    echo -e " \033[1;35m[System]\033[0m CPU: \033[1;32m$cpu_info\033[0m | MEM: \033[1;32m$mem_info\033[0m | SSD: \033[1;32m$ssd_info\033[0m"
    
    echo -e " \033[1;35m[Params]\033[0m Parallel: \033[1;32m$JOBS_PARALLEL\033[0m | SSD threshold: \033[1;32m${SSD_THRESHOLD}%\033[0m | Kraken limit: \033[1;32m$KRAKEN_LIMIT\033[0m"
    
    echo -e " \033[1;35m[Temp dir]\033[0m \033[1;30m$(basename "$SSD_SESSION_DIR")\033[0m"

    echo -e "\033[1;34m--------------------------------------------------------------\033[0m"
    echo -e "\033[1;30m Sample\t\tUpdated\tStage\033[0m"
    echo -e "\033[1;34m--------------------------------------------------------------\033[0m"
    
    if ls "${STATUS_DIR}"/*.status 1> /dev/null 2>&1; then
        cat "${STATUS_DIR}"/*.status | sort -k2r | head -n 15 | column -t -s $'\t'
    else
        echo -e "\033[1;34m (Scanning / waiting for workers to start...)\033[0m"
    fi
    sleep 2
done

# ==========================
# 7. Optional report generation
# ==========================
echo -e "\n\033[1;32m================ All analyses finished. Generating taxonomy tables (CSV) ================\033[0m"

echo "Cleaning temp files: $SSD_SESSION_DIR"
rm -rf "$SSD_SESSION_DIR"

SUMMARY_DIR="${OUTPUT_DIR}/04_summary_report"
REPORT_PREFIX="${SUMMARY_DIR}/Taxonomy_Report"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" >/dev/null 2>&1 && pwd)"
MERGE_SCRIPT="${SCRIPT_DIR}/generate_taxonomy_tables_csv.py"

echo "[SUMMARY] Parsing MetaPhlAn and Kraken2 outputs to generate 7-rank taxonomy tables..."

if [ -f "$MERGE_SCRIPT" ]; then
    if python3 "$MERGE_SCRIPT" \
        --mpa_dir "${OUTPUT_DIR}/03_metaphlan" \
        --kraken_dir "${OUTPUT_DIR}/02_kraken2" \
        --out_prefix "$REPORT_PREFIX"; then
        
        echo -e " -> \033[1;32mSuccess.\033[0m"
        echo "    - Bacteria/Archaea (MetaPhlAn): ${REPORT_PREFIX}_Bacteria_Archaea.csv"
        echo "    - Fungi/Viruses/Protozoa (Kraken2): ${REPORT_PREFIX}_Fungi_Viruses_Protozoa.csv"
    else
        echo -e " -> \033[1;31mERROR: Merge script failed.\033[0m"
    fi
else
    echo -e " -> \033[1;33mWARN: Merge script not found; skipping taxonomy tables: $MERGE_SCRIPT\033[0m"
fi

echo -e "\033[1;32m================ Pipeline finished. ================\033[0m"

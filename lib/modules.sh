#!/bin/bash

# lib/modules.sh - Analysis modules for CLIPittyClip

source "$(dirname "${BASH_SOURCE[0]}")/utils.sh"

# ═══════════════════════════════════════════════════════════════════════════
# Group File Parsing for CIMS/CITS Aggregation
# ═══════════════════════════════════════════════════════════════════════════

# Check if GNU parallel is installed
has_gnu_parallel() {
    command -v parallel &>/dev/null && parallel --version 2>&1 | head -1 | grep -q "GNU parallel"
}

# Calculate optimal number of parallel jobs based on available RAM and file size
# Arguments: $1 = user_threads, $2 = input_file, $3 = min_ram_per_job_gb (default: 2)
# Output: echoes optimal job count
calculate_optimal_parallel_jobs() {
    local user_threads="$1"
    local input_file="$2"
    local min_ram_per_job="${3:-2}"  # Default: 2GB per job minimum
    
    # Get available RAM in GB (use 'available' column from free)
    local available_ram_gb
    available_ram_gb=$(free -g 2>/dev/null | awk '/^Mem:/ {print $7}')
    
    # Fallback if free -g fails
    if [[ -z "$available_ram_gb" ]] || [[ "$available_ram_gb" -eq 0 ]]; then
        available_ram_gb=8  # Conservative default
    fi
    
    # Get file size and estimate RAM per job
    # Rule of thumb: jobs processing large files need more RAM
    local file_lines=0
    if [[ -f "$input_file" ]]; then
        file_lines=$(wc -l < "$input_file" 2>/dev/null || echo 0)
    fi
    
    # Estimate: for files with >1M lines, use more RAM per job
    local ram_per_job=$min_ram_per_job
    if [[ "$file_lines" -gt 5000000 ]]; then
        ram_per_job=6  # Very large files need 6GB per job
    elif [[ "$file_lines" -gt 1000000 ]]; then
        ram_per_job=4  # Large files need 4GB per job
    fi
    
    # Calculate RAM-based job limit
    local ram_based_jobs=$((available_ram_gb / ram_per_job))
    ram_based_jobs=$((ram_based_jobs > 0 ? ram_based_jobs : 1))  # At least 1
    
    # Final = minimum of user threads and RAM-based limit
    local optimal_jobs=$((user_threads < ram_based_jobs ? user_threads : ram_based_jobs))
    optimal_jobs=$((optimal_jobs > 0 ? optimal_jobs : 1))  # At least 1
    
    echo "$optimal_jobs"
}

# parse_groups_file - Parse groups.txt and output sample→group mapping
# Input: groups_file path, output_map temp file path
# Format: sample_name<TAB>group_name (lines starting with # are comments)
parse_groups_file() {
    local groups_file="$1"
    local output_map="$2"
    
    log_info "Parsing groups file: $groups_file"
    
    > "$output_map"  # Clear output file
    
    while IFS=$'\t' read -r sample group || [[ -n "$sample" ]]; do
        # Normalize CRLF (Windows line endings)
        sample="${sample%$'\r'}"
        group="${group%$'\r'}"

        # Skip comments and empty lines
        [[ "$sample" =~ ^#.*$ ]] && continue
        [[ -z "$sample" ]] && continue

        # Validate tab delimiter — if group is empty the line has no tab
        if [[ -z "$group" ]]; then
            log_error "Groups file parse error: line '${sample}' has no tab separator. Groups file must be tab-delimited (sample<TAB>group). Spaces in names are allowed but the delimiter must be a tab."
            return 1
        fi

        # Strip common extensions from sample name only
        sample="${sample%.fastq.gz}"
        sample="${sample%.fq.gz}"
        sample="${sample%.fastq}"
        sample="${sample%.fq}"
        
        # Write mapping
        echo -e "${sample}\t${group}" >> "$output_map"
    done < "$groups_file"
    
    local group_count=$(cut -f2 "$output_map" | sort -u | wc -l | tr -d ' ')
    local sample_count=$(wc -l < "$output_map" | tr -d ' ')
    log_info "Parsed $sample_count samples into $group_count groups"
}

# ═══════════════════════════════════════════════════════════════════════════

# Write the barcode FASTA that cutadapt demultiplexes against.
# Standard layouts have the inline barcode at a fixed position, so each barcode is
# anchored there: ^ = read start, one N per UMI base ([UMI][BC]), no Ns with
# --bc-first ([BC][UMI]). An unanchored search matches barcode look-alikes
# anywhere in the read, including inside the 3' adapter.
# eCLIP and PAR-CLIP have no fixed 5' barcode position and keep the unanchored search.
write_demux_barcodes() {
    local barcode_file="$1"
    local out_fasta="$2"
    local umi_len="${3:-0}"
    local anchor="^" pad=""

    if [[ "${PARCLIP_MODE:-false}" == "true" || -n "${ECLIP_MODE:-}" ]]; then
        anchor=""
        log_warning "eCLIP/PAR-CLIP demultiplexing searches the whole read for barcodes; check the per-sample counts."
    else
        [[ "${BC_FIRST:-false}" == "true" ]] && umi_len=0
        pad=$(awk -v n="$umi_len" 'BEGIN{for (i=0; i<n; i++) printf "N"}')
        log_info "Barcodes are matched only at read position $((umi_len + 1))"
    fi

    awk -F'\t' -v prefix="${anchor}${pad}" '!/^#/ && NF {print ">"$1"\n"prefix $2}' "$barcode_file" > "$out_fasta"
}

# 0. Demultiplexing
function run_demultiplexing {
    local input_fastq="$1"
    local barcode_file="$2"
    local run_sample_size="$3"
    local demux_out="${4:-demux_fastq}"
    # Note: dedup_mode parameter ignored - dedup is now handled by caller
    local mismatches="${DEMUX_MISMATCHES:-1}" # Default to 1 if unset/passed global

    log_info "Starting Demultiplexing with cutadapt..."
    log_info "Barcode File: $barcode_file"
    log_info "Allowed Mismatches: $mismatches"
    
    # Input is either the original pooled file or already-deduplicated file
    local work_input="$input_fastq"
    # We call the script relative to the repo root
    local checker_script="${SCRIPT_DIR}/check_barcodes.sh"
    
    if [[ ! -x "$checker_script" ]]; then
        # Fallback if not executable or found (chmod just in case)
        chmod +x "$checker_script" 2>/dev/null
    fi

    "$checker_script" -f "$barcode_file" -m "$mismatches"
    if [ $? -ne 0 ]; then
        log_error "Barcode collisions detected. Aborting pipeline to prevent data mix-up."
        exit 1
    fi
    log_info "Barcode safety check PASSED."

    # Create demux output directory
    mkdir -p "$demux_out"
    
    # Convert barcodes for cutadapt
    local fasta_barcodes="${demux_out}/barcodes.fasta"
    write_demux_barcodes "$barcode_file" "$fasta_barcodes" "${UMI_LEN:-0}"

    # cutadapt reads -e >= 1 as a mismatch count, and 0 as exact match
    local cmd="cutadapt \
        -e $mismatches --no-indels \
        -m 1 \
        --action=none \
        -g file:$fasta_barcodes \
        -o \"$demux_out/{name}.fastq\" \
        $work_input \
        -j ${THREADS:-1}"
    
    log_info "Running demultiplexing..."
    execute_cmd "$cmd"

    # Check outputs
    count=$(ls "$demux_out"/*.fastq 2>/dev/null | wc -l)
    if [ "$count" -eq 0 ]; then
        log_error "Demultiplexing failed. No output files created."
        exit 1
    fi
    log_info "Demultiplexing complete. Created $count sample files in '$demux_out/'."

    # Cleanup barcodes FASTA (no longer needed after demux)
    rm -f "$fasta_barcodes"
    
    # Cleanup Deduplicated Temp File if it exists
    if [[ "$work_input" != "$input_fastq" ]] && [[ -f "$work_input" ]]; then
        log_info "Deleting temporary deduplicated file: $work_input"
        rm -f "$work_input"
    fi
}

# run_geo_demux — GEO mode: raw barcode-based splitting, no read modification
# Splits pooled FASTQ by barcode (cutadapt --action=none) and writes gzipped
# per-sample files. No dedup, no fastp. Reads written exactly as received.
# Barcodes are matched at their fixed position (see write_demux_barcodes),
# the same as standard demux.
#
# Args: $1 = input_fastq  (.fastq.gz or .fastq)
#       $2 = barcode_file (name<TAB>sequence format)
#       $3 = out_dir      (output directory for split files)
#       $4 = umi_offset   (UMI length before the barcode; default: 0)
#       $5 = allowed_mm   (mismatches; default: 1)
run_geo_demux() {
    local input_fastq="$1"
    local barcode_file="$2"
    local out_dir="$3"
    local umi_offset="${4:-0}"
    local allowed_mm="${5:-1}"

    log_info "GEO demux: raw split (no read modification)"
    log_info "UMI offset: ${umi_offset}bp | Mismatches: $allowed_mm"

    # Barcode collision check
    local checker_script="${SCRIPT_DIR}/check_barcodes.sh"
    if [[ -x "$checker_script" ]]; then
        "$checker_script" -f "$barcode_file" -m "$allowed_mm"
        if [[ $? -ne 0 ]]; then
            log_error "Barcode collisions detected. Aborting."
            exit 1
        fi
        log_info "Barcode safety check PASSED."
    fi

    mkdir -p "$out_dir"

    # Convert barcodes to FASTA for cutadapt
    local fasta_barcodes="${out_dir}/.barcodes_geo.fasta"
    write_demux_barcodes "$barcode_file" "$fasta_barcodes" "$umi_offset"

    # Run cutadapt: --action=none preserves reads exactly as received
    # Output is gzipped (.fastq.gz) since these are final GEO deposit files
    local cmd="cutadapt \
        -e $allowed_mm --no-indels \
        -m 1 \
        --action=none \
        -g file:$fasta_barcodes \
        -o \"${out_dir}/{name}.fastq.gz\" \
        $input_fastq \
        -j ${THREADS:-1}"

    log_info "Running GEO demux..."
    execute_cmd "$cmd"
    local demux_exit=$?
    rm -f "$fasta_barcodes"

    local count
    count=$(ls "${out_dir}"/*.fastq.gz 2>/dev/null | wc -l)
    if [[ $demux_exit -ne 0 || "$count" -eq 0 ]]; then
        log_error "GEO demux failed. No output files created."
        exit 1
    fi
    log_info "GEO demux complete. Created $count files in ${out_dir}/"

    log_info "Calculating MD5 checksums for GEO submission..."
    if command -v md5sum >/dev/null 2>&1; then
        (cd "${out_dir}" && md5sum *.fastq.gz > md5sums.txt)
    elif command -v md5 >/dev/null 2>&1; then
        (cd "${out_dir}" && md5 -r *.fastq.gz > md5sums.txt)
    else
        log_warning "Neither md5sum nor md5 found. Skipping MD5 calculation."
    fi

    # Print summary table
    local total_reads=0
    for f in "${out_dir}"/*.fastq.gz; do
        [[ -f "$f" ]] || continue
        local lines
        lines=$(gzip -dc "$f" | wc -l)
        total_reads=$((total_reads + lines / 4))
    done

    echo ""
    printf "  %-25s %-12s %s\n" "Sample" "Reads" "% of Total"
    echo "  -----------------------------------------------"
    for f in "${out_dir}"/*.fastq.gz; do
        [[ -f "$f" ]] || continue
        local sname
        sname=$(basename "$f" .fastq.gz)
        local lines
        lines=$(gzip -dc "$f" | wc -l)
        local count=$((lines / 4))
        local pct
        pct=$(awk "BEGIN {printf \"%.1f\", ($total_reads > 0) ? ($count / $total_reads) * 100 : 0}")
        printf "  %-25s %-12s %s%%\n" "$sname" "$count" "$pct"
    done
    echo "  -----------------------------------------------"
    echo "  Total: $total_reads reads"
}


# Removes contigs like GL000220.1, KI270733.1, etc.
# This reduces data size and improves downstream processing speed
filter_canonical_chromosomes() {
    local input_bam="$1"
    local output_bam="$2"

    # Detect chromosome naming convention from BAM header.
    # Ensembl uses bare numbers + MT (1, 2, ..., X, Y, MT).
    # UCSC uses chr-prefixed names (chr1, chr2, ..., chrX, chrY, chrM).
    # We read the actual @SQ lines from the header so this works for any
    # organism (human chr1-22, mouse chr1-19, etc.) without hard-coding a list.
    # Detect naming convention from BAM header.
    # Uses sed to extract the SN field value (SN:<name>\t...) — portable across
    # macOS BSD sed, GNU sed (Linux), and avoids gawk extensions.
    local sq_names
    sq_names=$(samtools view -H "$input_bam" \
        | grep '^@SQ' \
        | sed 's/.*SN:\([^	]*\).*/\1/')   # extract value between SN: and next tab

    # Use grep -q (no output) to avoid the grep -c stdout+exit-code double-zero bug:
    # grep -c with no matches outputs "0" AND exits 1, so "|| echo 0" would append
    # a second "0", producing "0\n0" and breaking the [[ -gt 0 ]] comparison.
    local has_chr=0
    echo "$sq_names" | grep -q '^chr' 2>/dev/null && has_chr=1 || true

    local chr_list
    if [[ "$has_chr" -gt 0 ]]; then
        # UCSC style: keep chrN, chrX, chrY, chrM
        log_info "Filtering to canonical chromosomes (UCSC style: chrN/X/Y/M)..."
        chr_list=$(echo "$sq_names" \
            | grep -E '^chr([0-9]+|X|Y|M)$' \
            | tr '\n' ' ')
    else
        # Ensembl style: keep bare numbers, X, Y, MT
        log_info "Filtering to canonical chromosomes (Ensembl style: N/X/Y/MT)..."
        chr_list=$(echo "$sq_names" \
            | grep -E '^([0-9]+|X|Y|MT)$' \
            | tr '\n' ' ')
    fi

    if [[ -z "$chr_list" ]]; then
        log_warning "Could not identify canonical chromosomes from BAM header. Using unfiltered BAM."
        cp "$input_bam" "$output_bam"
        samtools index "$output_bam"
        return
    fi

    log_info "Canonical chromosomes found: $chr_list"

    # Count reads before filtering
    local before_count
    before_count=$(samtools view -c "$input_bam")

    # Filter BAM to canonical chromosomes
    samtools view -b "$input_bam" $chr_list > "$output_bam" 2>> "${LOG_FILE:-/dev/null}"

    if [[ $? -eq 0 && -s "$output_bam" ]]; then
        samtools index "$output_bam"
        local after_count
        after_count=$(samtools view -c "$output_bam")
        local filtered=$(( before_count - after_count ))
        log_info "Chromosome filtering: $after_count reads kept, $filtered reads on non-canonical contigs removed"
    else
        log_warning "Chromosome filtering produced empty BAM. Using unfiltered BAM."
        cp "$input_bam" "$output_bam"
        samtools index "$output_bam"
    fi
}

# ── Deduplication functions moved to lib/dedup.sh ───────────────────────────
# run_dedup(), _fastq_collapse_core(), detect_eclip_umi_length(),
# reformat_eclip_umi_to_sequence(), strip_eclip_barcode()
# are defined in lib/dedup.sh, sourced by CLIPittyClip.sh directly.
# ─────────────────────────────────────────────────────────────────────────────

# ── eCLIP Input Validation ────────────────────────────────────────────────────
# validate_eclip_input — checks that the input FASTQ matches the expected eCLIP mode
# Args: $1 = fastq_file (gzipped or plain)
#       $2 = expected_mode ("pe" or "se")
# Exits 1 with a clear error message on any mismatch.
validate_eclip_input() {
    local fastq_file="$1"
    local expected_mode="$2"

    log_info "Validating eCLIP input: $fastq_file (expected mode: $expected_mode)"

    # --- Step 1: Read first 1000 headers ---
    local headers
    if [[ "$fastq_file" == *.gz ]]; then
        headers=$(gzip -cd "$fastq_file" 2>/dev/null | awk 'NR%4==1' | head -1000)
    else
        headers=$(awk 'NR%4==1' "$fastq_file" | head -1000)
    fi

    if [[ -z "$headers" ]]; then
        log_error "eCLIP input validation failed: could not read headers from $fastq_file"
        exit 1
    fi

    # --- Step 2: Detect R1 vs R2 from Illumina comment field ---
    local r1_count r2_count total_count
    r1_count=$(echo "$headers" | awk '{n=split($0,a," "); if(n>1 && a[2]~/^1:N:/) count++} END{print count+0}')
    r2_count=$(echo "$headers" | awk '{n=split($0,a," "); if(n>1 && a[2]~/^2:N:/) count++} END{print count+0}')
    total_count=$(echo "$headers" | wc -l | tr -d ' ')

    local detected_read_end=""
    if [[ "$total_count" -gt 0 ]]; then
        local r1_pct r2_pct
        r1_pct=$(awk "BEGIN {printf \"%.0f\", ($r1_count / $total_count) * 100}")
        r2_pct=$(awk "BEGIN {printf \"%.0f\", ($r2_count / $total_count) * 100}")
        if [[ "$r1_pct" -ge 95 ]]; then
            detected_read_end="1"
        elif [[ "$r2_pct" -ge 95 ]]; then
            detected_read_end="2"
        fi
    fi

    if [[ -z "$detected_read_end" ]]; then
        log_error "eCLIP input validation failed: could not determine R1 or R2 from read headers (checked $total_count headers; ${r1_count} matched 1:N:, ${r2_count} matched 2:N:). Headers must contain a standard Illumina comment field (e.g. 1:N:0:... or 2:N:0:...). Check your FASTQ source."
        exit 1
    fi
    log_info "Detected read end: R${detected_read_end} (from ${total_count} headers)"

    # --- Step 3: Detect UMI location from first header ---
    local first_header
    first_header=$(echo "$headers" | head -1)
    local read_name="${first_header%% *}"   # everything before first space
    local read_name_no_at="${read_name#@}"  # strip leading @
    local token0="${read_name_no_at%%:*}"   # token before first colon

    local umi_location="sequence"
    local detected_umi_len=0
    if [[ "${#token0}" -ge 5 && "${#token0}" -le 10 ]] && [[ "$token0" =~ ^[ACGTN]+$ ]]; then
        umi_location="header_colon"
        detected_umi_len="${#token0}"
    elif [[ "$read_name_no_at" =~ _[ACGTN]{5,10}$ ]]; then
        umi_location="header_underscore"
    fi
    log_info "Detected UMI location: $umi_location"

    # --- Step 4: Validate against expected mode ---
    if [[ "$expected_mode" == "pe" ]]; then
        if [[ "$detected_read_end" == "1" ]]; then
            log_error "Input validation failed for --eclip pe: detected Read 1 input. PE eCLIP analysis requires Read 2, which contains the cross-link site at its 5' end. Please supply the corresponding R2 fastq file. See README section eCLIP-PE."
            exit 1
        fi
        # detected_read_end == "2" from here
        if [[ "$umi_location" == "sequence" ]]; then
            log_error "Input validation failed for --eclip pe: detected R2 read with UMI in sequence (raw/pre-eclipdemux format). CLIPittyClip --eclip pe requires post-eclipdemux files where the UMI has been moved to the read header by eclipdemux. Please obtain the post-eclipdemux R2 fastq from ENCODE. See README section eCLIP-PE."
            exit 1
        elif [[ "$umi_location" == "header_underscore" ]]; then
            log_error "Input validation failed for --eclip pe: detected umi_tools-style UMI in read header. CLIPittyClip --eclip pe expects post-eclipdemux format (UMI as colon-prefixed token, e.g. @NTACGTTGAT:...). Please use the post-eclipdemux file from ENCODE."
            exit 1
        fi
        # PASS: R2, header_colon
        log_info "Validation passed: PE eCLIP R2, post-eclipdemux format. UMI ${detected_umi_len}nt detected in read header."
        return 0

    elif [[ "$expected_mode" == "se" ]]; then
        if [[ "$detected_read_end" == "2" ]]; then
            log_error "Input validation failed for --eclip se: detected Read 2 input. --eclip se expects Read 1 from single-end eCLIP (seCLIP) sequencing. If you have paired-end eCLIP data, use --eclip pe with the R2 file instead."
            exit 1
        fi
        # detected_read_end == "1" from here
        if [[ "$umi_location" == "header_colon" ]]; then
            log_error "Input validation failed for --eclip se: detected UMI in read header (eclipdemux-style). --eclip se expects raw seCLIP fastq where the UMI is still in the read sequence (first 10nt). Please supply the unprocessed fastq from ENCODE."
            exit 1
        elif [[ "$umi_location" == "header_underscore" ]]; then
            log_error "Input validation failed for --eclip se: detected umi_tools-style UMI in read header. --eclip se expects raw seCLIP fastq where the UMI is still in the read sequence. Please supply the unprocessed fastq."
            exit 1
        fi
        # PASS: R1, sequence
        log_info "Validation passed: SE eCLIP R1, raw format. UMI assumed 10nt in sequence (seCLIP standard, Blue et al. 2022)."
        return 0
    fi
}

# ── eCLIP PE Preprocessing ───────────────────────────────────────────────────
# run_eclip_pe_preprocessing — full PE eCLIP preprocessing chain
# Expected input: post-eclipdemux R2 fastq (UMI in read header as colon-prefix token)
# Flow: validate → UMI to seq → Deduplicate → Extract UMI → Adapter Trim
# Args: $1 = input_file, $2 = output_prefix, $3 = threads, $4 = sample_size, $5 = umi_len (hint)
run_eclip_pe_preprocessing() {
    local input_file="$1"
    local output_prefix="$2"
    local threads="$3"
    local sample_size="$4"
    local umi_len="${5:-0}"

    # Get path to eCLIP adapter FASTA (same dir as this script)
    local script_dir="$(dirname "${BASH_SOURCE[0]}")"
    local eclip_adapters_fasta="${script_dir}/eclip_adapters.fa"

    log_info "eCLIP PE mode: Expecting Read 2, post-eclipdemux format (UMI in read header)."
    validate_eclip_input "$input_file" "pe"

    log_info "eCLIP PE mode: Preprocessing workflow (validate → UMI to seq → Deduplicate → Extract UMI → Adapter Trim)"

    # Step 1: Detect UMI length from header
    local detected_umi_len
    detected_umi_len=$(detect_eclip_umi_length "$input_file" "$umi_len")
    umi_len="$detected_umi_len"

    # Step 2: Move UMI from header to sequence (required before collapse)
    update_status "eCLIP PE Preprocessing"
    echo -ne "(UMI to Sequence"
    local umi_seq_file="${output_prefix}_umi_in_seq.fastq.gz"
    reformat_eclip_umi_to_sequence "$input_file" "$umi_seq_file" "$umi_len"
    if [[ ! -s "$umi_seq_file" ]]; then
        log_error "Failed to reformat eCLIP UMI to sequence"
        exit 1
    fi

    # Step 3: Deduplicate (collapse exact duplicates with UMI in sequence)
    echo -ne " → Deduplicating"
    local collapsed_file="${output_prefix}_collapsed.fastq"
    local collapsed_file_gz="${output_prefix}_collapsed.fastq.gz"
    gzip -dc "$umi_seq_file" > "${output_prefix}_umi_temp.fastq"
    _fastq_collapse_core "${output_prefix}_umi_temp.fastq" "$collapsed_file"
    if [[ ! -s "$collapsed_file" ]]; then
        log_error "Deduplication (eCLIP PE collapse) failed"
        exit 1
    fi
    gzip -c "$collapsed_file" > "$collapsed_file_gz"
    rm -f "${output_prefix}_umi_temp.fastq" "$collapsed_file" "$umi_seq_file"

    # Step 4: Strip UMI from sequence, attach to header after count (CTK format: READ#count#UMI)
    echo -ne " → Extract UMI"
    local stripped_file="${output_prefix}_stripped.fastq.gz"
    strip_eclip_barcode "$collapsed_file_gz" "$stripped_file" "$umi_len"
    rm -f "$collapsed_file_gz"
    if [[ ! -s "$stripped_file" ]]; then
        log_error "stripBarcode.pl failed"
        exit 1
    fi

    # Step 5: Adapter trimming with fastp (using all eCLIP inline-barcode + TruSeq R2 adapters)
    echo -ne " → Adapter Trim) > "
    local final_file="${output_prefix}_cleaned.fastq"
    local fastp_cmd="fastp -i ${stripped_file} -o ${final_file} \
        --thread ${threads} \
        --adapter_fasta ${eclip_adapters_fasta} \
        --length_required 20 \
        --cut_tail --cut_tail_mean_quality 5 \
        --overlap_len_require 1 \
        --html ${output_prefix}_fastp.html \
        --json ${output_prefix}_fastp.json"
    if [ "$sample_size" -gt 0 ]; then fastp_cmd+=" --reads_to_process $sample_size"; fi
    log_info "Running: $fastp_cmd"
    execute_cmd "$fastp_cmd"
    rm -f "$stripped_file"

    if [[ ! -s "$final_file" ]]; then
        log_error "fastp failed to create cleaned file"
        exit 1
    fi

    log_info "eCLIP PE preprocessing complete: $final_file"
    log_info "Read ID format: READ#count#UMI (CTK-compatible)"

    # Export detected UMI length for downstream tag2collapse.pl
    ECLIP_UMI_LEN="$umi_len"
}

# ── eCLIP SE Preprocessing ───────────────────────────────────────────────────
# run_eclip_se_preprocessing — full SE eCLIP (seCLIP) preprocessing chain
# Expected input: raw Read 1 fastq (UMI in first 10nt of sequence, Blue et al. 2022)
# Flow: validate → Deduplicate → Extract UMI → Adapter Trim
# Args: $1 = input_file, $2 = output_prefix, $3 = threads, $4 = sample_size
run_eclip_se_preprocessing() {
    local input_file="$1"
    local output_prefix="$2"
    local threads="$3"
    local sample_size="$4"

    # Hardcoded SE parameters (Blue et al. 2022 — not user-configurable)
    local umi_len=10
    local adapter_seq="AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"  # TruSeq Read 1 adapter

    log_info "eCLIP SE mode: Expecting raw Read 1, seCLIP format (UMI in read sequence)."
    log_info "SE eCLIP UMI length: ${umi_len}nt (seCLIP standard, Blue et al. 2022)"
    log_info "SE eCLIP adapter: TruSeq R1 (${adapter_seq})"
    validate_eclip_input "$input_file" "se"

    log_info "eCLIP SE mode: Preprocessing workflow (validate → Deduplicate → Extract UMI → Adapter Trim)"

    update_status "eCLIP SE Preprocessing"

    # Step 1: Deduplicate (UMI is in sequence — collapse on full read including UMI prefix)
    echo -ne "(Deduplicating"
    local temp_fastq="${output_prefix}_se_temp.fastq"
    local collapsed_plain="${output_prefix}_collapsed.fastq"
    local collapsed_gz="${output_prefix}_collapsed.fastq.gz"
    if [[ "$input_file" == *.gz ]]; then
        gzip -dc "$input_file" > "$temp_fastq"
    else
        cp "$input_file" "$temp_fastq"
    fi
    _fastq_collapse_core "$temp_fastq" "$collapsed_plain"
    if [[ ! -s "$collapsed_plain" ]]; then
        log_error "Deduplication (eCLIP SE collapse) failed"
        exit 1
    fi
    gzip -c "$collapsed_plain" > "$collapsed_gz"
    rm -f "$temp_fastq" "$collapsed_plain"

    # Step 2: Strip UMI from sequence, attach to header after count (CTK format: READ#count#UMI)
    echo -ne " → Extract UMI"
    local stripped_gz="${output_prefix}_stripped.fastq.gz"
    strip_eclip_barcode "$collapsed_gz" "$stripped_gz" "$umi_len"
    rm -f "$collapsed_gz"
    if [[ ! -s "$stripped_gz" ]]; then
        log_error "stripBarcode.pl failed"
        exit 1
    fi

    # Step 3: Adapter trimming with fastp (TruSeq R1 adapter, passed as sequence string)
    echo -ne " → Adapter Trim) > "
    local final_file="${output_prefix}_cleaned.fastq"
    local fastp_cmd="fastp -i ${stripped_gz} -o ${final_file} \
        --thread ${threads} \
        --adapter_sequence ${adapter_seq} \
        --length_required 20 \
        --cut_tail --cut_tail_mean_quality 5 \
        --overlap_len_require 1 \
        --html ${output_prefix}_fastp.html \
        --json ${output_prefix}_fastp.json"
    if [ "$sample_size" -gt 0 ]; then fastp_cmd+=" --reads_to_process $sample_size"; fi
    log_info "Running: $fastp_cmd"
    execute_cmd "$fastp_cmd"
    rm -f "$stripped_gz"

    if [[ ! -s "$final_file" ]]; then
        log_error "fastp failed to create cleaned file"
        exit 1
    fi

    log_info "eCLIP SE preprocessing complete: $final_file"
    log_info "Read ID format: READ#count#UMI (CTK-compatible)"

    # Export detected UMI length for downstream tag2collapse.pl
    ECLIP_UMI_LEN="$umi_len"
}

# ── PAR-CLIP Preprocessing ───────────────────────────────────────────────────
# run_parclip_preprocessing — PAR-CLIP preprocessing chain
#
# Read layout: [UMI (umi_len nt)][READ][2nt spacer][6mer barcode][adapter]
#   e.g. NNNNREADNNTGACTGTGGAATTCTCGGGTGCCAAGG  (UMI=4nt, MDX-O-84 barcode)
#
# Flow: validate → Pass 1 (UMI extract + barcode+adapter trim) → Pass 2 (2nt spacer trim)
#
# The 2-pass design is required because fastp --trim_tail1 runs BEFORE adapter
# trimming in a single pass, so it would bite off 2nt of live read rather than
# the exposed spacer. Pass 2 runs --trim_tail1 2 after the adapter is already gone.
#
# Args: $1 = input_file    (.fastq or .fastq.gz)
#       $2 = output_prefix
#       $3 = umi_len       (from -u flag; required)
#       $4 = threads
#       $5 = sample_size   (0 = no limit)
#       $6 = adapters_fasta (optional override; default = lib/parclip_adapters.fa)
run_parclip_preprocessing() {
    local input_file="$1"
    local output_prefix="$2"
    local umi_len="${3:-0}"
    local threads="${4:-1}"
    local sample_size="${5:-0}"
    local adapters_fasta="${6:-}"

    # Resolve default adapter FASTA relative to this script's directory
    local script_dir
    script_dir="$(dirname "${BASH_SOURCE[0]}")"
    if [[ -z "$adapters_fasta" ]]; then
        adapters_fasta="${script_dir}/parclip_adapters.fa"
    fi

    if [[ ! -f "$adapters_fasta" ]]; then
        log_error "PAR-CLIP adapter FASTA not found: $adapters_fasta"
        log_error "Expected at lib/parclip_adapters.fa or supply --parclip-adapters <path>"
        exit 1
    fi

    if [[ "${umi_len:-0}" -eq 0 ]]; then
        log_error "PAR-CLIP mode requires a UMI length (-u / --umi-length). "
        log_error "Typical PAR-CLIP UMI lengths: 4nt (compact) or 5nt (extended)."
        exit 1
    fi

    log_info "PAR-CLIP mode: UMI=${umi_len}nt | Adapters: $(basename "$adapters_fasta")"
    log_info "Flow: UMI extract → barcode+adapter trim → 2nt spacer trim"

    update_status "PAR-CLIP Preprocessing"
    echo -ne "(UMI extract + adapter trim"

    # ── Pass 1: UMI extraction + barcode+adapter trimming ────────────────────
    local pass1_file="${output_prefix}_parclip_pass1.fastq"

    local pass1_cmd="fastp \
        -i ${input_file} \
        -o ${pass1_file} \
        --thread ${threads} \
        --length_required 16 \
        --average_qual 30 \
        --umi --umi_loc=read1 --umi_len=${umi_len} --umi_delim=# \
        --adapter_fasta ${adapters_fasta} \
        --html ${output_prefix}_fastp.html \
        --json ${output_prefix}_fastp.json"
    if [[ "$sample_size" -gt 0 ]]; then
        pass1_cmd+=" --reads_to_process ${sample_size}"
    fi

    log_info "Running PAR-CLIP pass 1: $pass1_cmd"
    execute_cmd "$pass1_cmd"

    if [[ ! -s "$pass1_file" ]]; then
        log_error "PAR-CLIP pass 1 (UMI extract + adapter trim) failed or produced empty output"
        exit 1
    fi

    echo -ne " → spacer trim) > "

    # ── Pass 2: trim 2nt spacer from 3' end ──────────────────────────────────
    # After pass 1 the read is [READ][2nt spacer]; remove the trailing spacer.
    # Quality/length filtering already done in pass 1; disable here to avoid
    # re-filtering and to keep reads that are borderline after spacer removal.
    local final_file="${output_prefix}_cleaned.fastq"

    local pass2_cmd="fastp \
        -i ${pass1_file} \
        -o ${final_file} \
        --thread ${threads} \
        --trim_tail1 2 \
        --disable_adapter_trimming \
        --disable_quality_filtering \
        --disable_length_filtering \
        --html /dev/null \
        --json /dev/null"

    log_info "Running PAR-CLIP pass 2 (spacer trim): $pass2_cmd"
    execute_cmd "$pass2_cmd"
    rm -f "$pass1_file"

    if [[ ! -s "$final_file" ]]; then
        log_error "PAR-CLIP pass 2 (spacer trim) failed or produced empty output"
        exit 1
    fi

    log_info "PAR-CLIP preprocessing complete: $final_file"
    log_info "Read name format: READ_ID#COUNT#UMI (CTK-compatible, count from FASTQ dedup)"
}

# 1b. Adapter trimming and quality filtering with fastp (standard mode only)
run_fastp() {
    local input_file="$1"
    local output_prefix="$2"
    local umi_len="$3"
    local adapter3="$4"
    local threads="$5"
    local sample_size="$6"
    local bc_len="${7:-0}"
    local spacer_len="${8:-0}"
    local bc_first="${9:-false}"   # --bc-first: layout is [BC][UMI][sp][READ] not [UMI][BC][sp][READ]
    local fastp_min_qual="${10:-30}"
    local trim3_len="${11:-0}"     # --trim3: bases to trim from 3' end AFTER adapter removal

    local cleaned="${output_prefix}_cleaned.fastq"

    update_status "Adapter Trimming"

    # Detect SRA /1 /2 pair suffixes (produced by old fastq-dump, not fasterq-dump).
    # STAR truncates read names at '/', which strips the fastp-appended #count#UMI
    # field and crashes tag2collapse.pl in the CTK/CIMS path.
    # Detection reads one line from the input — effectively free even for large gz files.
    local first_header
    if [[ "$input_file" == *.gz ]]; then
        first_header=$(gzip -dc "$input_file" 2>/dev/null | head -1)
    else
        first_header=$(head -1 "$input_file")
    fi
    local has_slash_suffix=false
    if [[ "$first_header" =~ ^@[^[:space:]]+/[12]([[:space:]]|$) ]]; then
        has_slash_suffix=true
        log_warning "SRA /1 /2 pair suffixes detected in read names (old fastq-dump format)."
        log_warning "  Will strip after adapter trimming — STAR truncates read names at '/', which"
        log_warning "  drops the fastp-appended #count#UMI field and crashes tag2collapse.pl."
    fi

    # ── Common fastp quality / length flags ───────────────────────────────────
    local qc_flags="--thread ${threads} --length_required 16 --average_qual ${fastp_min_qual}"
    local sample_flag=""
    if [ "$sample_size" -gt 0 ]; then sample_flag="--reads_to_process $sample_size"; fi
    local adapter_flag=""
    if [ -n "$adapter3" ]; then adapter_flag="--adapter_sequence ${adapter3}"; fi

    if [[ "$bc_first" == "true" ]]; then
        # ── BC-first layout: [BC][UMI][spacer][READ] ─────────────────────────
        # fastp --umi_loc=read1 always extracts from position 0, so if we ran
        # UMI extraction on the raw read we would grab part of the barcode.
        # Solution: two fastp passes.
        #   Pass 1 — strip BC only  →  [UMI][spacer][READ]
        #   Pass 2 — extract UMI, strip spacer, trim adapter  →  [READ]
        log_info "BC-first mode: [BC($bc_len)][UMI($umi_len)][sp($spacer_len)][READ]"
        log_info "  Pass 1: trim ${bc_len}nt barcode from 5' end"

        local tmp="${output_prefix}_bcfirst_tmp.fastq"

        local pass1="fastp -i ${input_file} -o ${tmp} \
            ${qc_flags} \
            --disable_adapter_trimming \
            --html /dev/null --json /dev/null"
        if [ "$bc_len" -gt 0 ]; then pass1+=" --trim_front1 ${bc_len}"; fi
        if [ "$sample_size" -gt 0 ]; then pass1+=" $sample_flag"; fi

        log_info "Running (pass 1): $pass1"
        execute_cmd "$pass1"
        if [ $? -ne 0 ] || [ ! -s "$tmp" ]; then
            log_error "fastp BC-first pass 1 failed."
            rm -f "$tmp"; exit 1
        fi

        log_info "  Pass 2: extract UMI(${umi_len}nt), trim spacer(${spacer_len}nt), trim adapter"
        local pass2="fastp -i ${tmp} -o ${cleaned} \
            ${qc_flags} \
            --html ${output_prefix}_fastp.html \
            --json ${output_prefix}_fastp.json \
            ${adapter_flag}"
        if [ "$umi_len" -gt 0 ]; then pass2+=" --umi --umi_loc=read1 --umi_len=${umi_len} --umi_delim=#"; fi
        if [ "$spacer_len" -gt 0 ]; then pass2+=" --trim_front1 ${spacer_len}"; fi

        log_info "Running (pass 2): $pass2"
        execute_cmd "$pass2"
        local exit_code=$?
        rm -f "$tmp"

    else
        # ── UMI-first layout (default): [UMI][BC][spacer][READ] ──────────────
        log_info "Standard mode: fastp adapter trimming"

        local fastp_cmd="fastp -i ${input_file} -o ${cleaned} \
            ${qc_flags} \
            --html ${output_prefix}_fastp.html \
            --json ${output_prefix}_fastp.json \
            ${adapter_flag}"
        if [ "$umi_len" -gt 0 ]; then fastp_cmd+=" --umi --umi_loc=read1 --umi_len=${umi_len} --umi_delim=#"; fi
        local front_trim=$(( bc_len + spacer_len ))
        if [ "$front_trim" -gt 0 ]; then fastp_cmd+=" --trim_front1 ${front_trim}"; fi
        if [ "$sample_size" -gt 0 ]; then fastp_cmd+=" $sample_flag"; fi

        log_info "Running: $fastp_cmd"
        execute_cmd "$fastp_cmd"
        local exit_code=$?
    fi

    if [ $exit_code -eq 0 ] && [ "$trim3_len" -gt 0 ]; then
        # --trim_tail1 runs BEFORE adapter trimming inside a single fastp
        # pass, so it can't reach a UMI/spacer sitting between [READ] and
        # [adapter] — that's only exposed as the new 3' end after adapter
        # removal (same constraint PAR-CLIP mode's spacer trim works around
        # above). One more pass on the already-adapter-trimmed output.
        log_info "Trimming ${trim3_len}nt from 3' end (post-adapter, e.g. iCLIP3 UMI2)..."
        local trim3_tmp="${output_prefix}_trim3_tmp.fastq"
        local trim3_cmd="fastp -i ${cleaned} -o ${trim3_tmp} \
            --thread ${threads} \
            --trim_tail1 ${trim3_len} \
            --disable_adapter_trimming --disable_quality_filtering --disable_length_filtering \
            --html /dev/null --json /dev/null"
        log_info "Running (3' trim pass): $trim3_cmd"
        execute_cmd "$trim3_cmd"
        if [ $? -eq 0 ] && [ -s "$trim3_tmp" ]; then
            mv "$trim3_tmp" "$cleaned"
        else
            log_error "fastp 3' trim pass failed."
            rm -f "$trim3_tmp"
            exit 1
        fi
    fi

    if [ $exit_code -eq 0 ]; then
        log_info "Adapter trimming complete."
        # Strip /1 /2 suffixes only when detected — no-op cost on clean files.
        # Pattern: /1 or /2 followed by space, #, or EOL.
        # Avoids touching any other '/' that may appear legitimately mid-name.
        if [[ "$has_slash_suffix" == true ]]; then
            log_info "Stripping /1 /2 suffixes from read names in cleaned output..."
            sed -i '/^@/s|/\([12]\)\([[:space:]#]\)|\2|; /^@/s|/[12]$||' \
                "${output_prefix}_cleaned.fastq"
            log_info "Read name normalization complete."
        fi
    else
        log_error "fastp failed."
        exit 1
    fi
}

# 1c. Repeat Element Pre-filtering with Bowtie2
# Filters out rRNA, tRNA, and repeat element (TE) reads before genome alignment
# Input: FASTQ from fastp
# Output: Unmapped reads (for genome alignment), Mapped reads (QC/quantification)
run_repeat_filter() {
    local input_fastq="$1"
    local output_unmapped="$2"    # Reads that didn't map to repeats (continue to genome)
    local output_dir="$3"         # Directory for repeat mapping outputs
    local index_dir="$4"
    local threads="$5"
    local sample_name="$6"

    # Create output directory
    mkdir -p "$output_dir"

    local repeat_bam="${output_dir}/${sample_name}_repeat.bam"
    local repeat_stats="${output_dir}/${sample_name}_repeat_stats.txt"

    update_status "Repeat Filter"

    # Run Bowtie2 mapping to repeat index
    # --un: write unmapped reads to plain .fastq (these go to genome mapping)
    # Mapped reads are saved to BAM for QC/quantification
    local bt2_cmd="bowtie2 -x \"${index_dir}/repeat\" \
        -U \"$input_fastq\" \
        --un \"$output_unmapped\" \
        --local --very-sensitive-local \
        -p $threads \
        2> \"$repeat_stats\" \
        | samtools sort -@ $threads -o \"$repeat_bam\" -"

    log_info "Running repeat filter: $bt2_cmd"

    if execute_cmd "$bt2_cmd"; then
        # Index the BAM for potential downstream use
        samtools index "$repeat_bam" 2>/dev/null || true

        # Extract alignment rate from stats and display on console
        local align_rate=$(grep "overall alignment rate" "$repeat_stats" | grep -oE "[0-9]+\.[0-9]+%" || echo "N/A")
        local total_reads=$(grep "reads; of these:" "$repeat_stats" | grep -oE "^[0-9]+" || echo "N/A")
        local aligned_reads=$(grep "aligned exactly 1 time" "$repeat_stats" | grep -oE "^[[:space:]]*[0-9]+" | tr -d ' ' || echo "0")
        local multi_aligned=$(grep "aligned >1 times" "$repeat_stats" | grep -oE "^[[:space:]]*[0-9]+" | tr -d ' ' || echo "0")
        local repeat_reads=$((aligned_reads + multi_aligned))

        log_info "Repeat alignment rate: $align_rate"
        # Note: Per-sample stats logged to file; summary table shown after batch

        return 0
    else
        log_error "Repeat filtering failed"
        return 1
    fi
}

# 1d. Repeat Element Quantification
# Parses the repeat BAM from run_repeat_filter into per-element and per-family TSVs.
# Reference name formats handled:
#   Dfam:  Name#Class/Family  (e.g. AluSx#SINE/Alu)
#   tRNA:  GtRNAdb names containing "tRNA"
#   rDNA:  NCBI accessions lacking '#' (fallback to rRNA/rDNA)
run_repeat_quantify() {
    local repeat_bam="$1"
    local repeat_stats_file="$2"
    local output_dir="$3"
    local sample_name="$4"

    local element_tsv="${output_dir}/${sample_name}_repeat_elements.tsv"
    local family_tsv="${output_dir}/${sample_name}_repeat_families.tsv"

    update_status "Repeat Quantify"

    # Total input reads from bowtie2 stats for RPM normalization
    local total_reads
    total_reads=$(grep "reads; of these:" "$repeat_stats_file" 2>/dev/null | grep -oE "^[0-9]+" || echo "0")
    [[ "$total_reads" -eq 0 ]] && log_warning "Could not parse total reads from $repeat_stats_file; RPM will be 0"

    log_info "Quantifying repeat element assignments for $sample_name (total input reads: $total_reads)..."

    # Per-element counts: one row per reference sequence with >= 1 mapped read
    samtools idxstats "$repeat_bam" 2>/dev/null | \
    awk -v total="$total_reads" '
    BEGIN { OFS="\t"; print "element", "class", "family", "raw_reads", "rpm" }
    $1 == "*" || $3 == 0 { next }
    {
        name = $1; raw = $3
        rpm  = (total > 0) ? raw / total * 1e6 : 0

        if (index(name, "#") > 0) {
            split(name, p, "#")
            element = p[1]; cf = p[2]
            if (index(cf, "/") > 0) {
                split(cf, cfp, "/")
                class = cfp[1]; family = cf
            } else {
                class = cf; family = cf
            }
        } else if (index(name, "tRNA") > 0) {
            element = name; class = "tRNA"; family = "tRNA"
        } else {
            element = name; class = "rRNA"; family = "rRNA/rDNA"
        }

        printf "%s\t%s\t%s\t%d\t%.2f\n", element, class, family, raw, rpm
    }' > "$element_tsv"

    # Per-family counts: sum raw reads and RPM across all elements in the same family
    { printf "class\tfamily\traw_reads\trpm\n"
      awk 'NR > 1 {
          fam_raw[$3] += $4; fam_rpm[$3] += $5; fam_cls[$3] = $2
      }
      END {
          for (f in fam_raw)
              printf "%s\t%s\t%d\t%.2f\n", fam_cls[f], f, fam_raw[f], fam_rpm[f]
      }' "$element_tsv" | sort -t$'\t' -k3 -rn
    } > "$family_tsv"

    local n_elements
    n_elements=$(awk 'NR > 1' "$element_tsv" | wc -l | tr -d ' ')
    log_info "Repeat quantification complete: $n_elements elements with mapped reads"

    # Log top 5 families for quick inspection
    log_info "Top repeat families:"
    awk 'NR > 1 && NR <= 6 { printf "  %-25s %-12s reads=%-8d rpm=%.1f\n", $2, $1, $3, $4 }' "$family_tsv" | \
        while IFS= read -r line; do log_info "$line"; done

    return 0
}

# 2. Mapping with STAR
run_mapping_star() {
    local input_fastq="$1"
    local output_prefix="$2"
    local genome_dir="$3"
    local threads="$4"
    local mismatch_max="$5"

    # Resolve to absolute path — STAR's --readFilesCommand spawns cat/gzip in its
    # own temp dir, so relative paths in --readFilesIn will not be found.
    input_fastq="$(cd "$(dirname "$input_fastq")" && pwd)/$(basename "$input_fastq")"

    update_status "Mapping (STAR)"
    log_info "Starting mapping with STAR..."

    # For .fastq.gz: use --readFilesCommand gzip -dc (STAR spawns a decompressor).
    # For plain .fastq: omit --readFilesCommand entirely so STAR reads the file
    # directly without spawning a subprocess. Using --readFilesCommand cat forces
    # STAR into FIFO mode which fails on macOS even with absolute paths.
    local reads_command_flag=""
    if [[ "$input_fastq" == *.gz ]]; then
        reads_command_flag="--readFilesCommand gzip -dc"
    fi

    # Create temp directory for STAR (prevents FIFO errors on exFAT/NTFS drives)
    local star_tmp="${TMPDIR:-/tmp}/star_$(basename "$output_prefix")_$$"
    mkdir -p "$star_tmp"
    log_info "STAR temp directory: $star_tmp"

    local cmd="STAR --runThreadN ${threads} \
        --genomeDir ${genome_dir} \
        --readFilesIn ${input_fastq} \
        ${reads_command_flag} \
        --outFileNamePrefix ${output_prefix}. \
        --outTmpDir ${star_tmp}/STARtmp \
        --outSAMtype BAM SortedByCoordinate \
        --outFilterMultimapNmax 10 \
        --outFilterMismatchNoverReadLmax 0.1 \
        --outFilterMismatchNmax 5 \
        --outSAMattributes NH HI AS nM NM MD \
        --alignEndsType EndToEnd \
        --scoreDelOpen -1 --scoreDelBase -1 \
        --scoreInsOpen -1 --scoreInsBase -1 \
        $ADV_ALIGNER_ARGS"
    # Mismatch filtering:
    #   --outFilterMismatchNoverReadLmax 0.1: fractional filter (allows ~3 mismatches in 30bp,
    #   ~2 in 20bp). Scales with post-trim read length like BWA's -n 0.06 philosophy.
    #   This is the primary filter; replaces the old absolute --outFilterMismatchNmax 2 which
    #   would discard reads carrying a genuine crosslink deletion + 2 sequencing errors (NM=3).
    #   --outFilterMismatchNmax 5: hard backstop only — blocks extreme cases.
    # Gap penalties:
    #   --scoreDelOpen/Base -1: lower deletion penalty to match mismatch cost.
    #   --scoreInsOpen/Base -1: lower insertion penalty symmetrically.
    #   STAR's default gap penalties (-2 open, -2 base) make 1-nt indels score worse than
    #   substitutions on short reads (~20-30bp post-trim iCLIP), causing CIMS-relevant
    #   deletion-containing reads to be suppressed or realigned as mismatches.

    log_info "Running: $cmd"
    execute_cmd "$cmd"
    local star_exit=$?
    
    # Cleanup temp directory (always, even on failure)
    rm -rf "$star_tmp"
    
    if [ $star_exit -ne 0 ]; then
        log_error "STAR mapping failed. Check the log file for details."
        exit 1
    fi
    
    # STAR exits 0 even when it read nothing, and the zero then flows silently through
    # every downstream step. Known cause: STAR 2.7.11b built with libc++ (macOS) reads
    # 0 reads from any input. Fail here, loudly, instead of producing empty results.
    local star_log="${output_prefix}.Log.final.out"
    if [[ -s "$input_fastq" && -f "$star_log" ]]; then
        local n_input_reads
        n_input_reads=$(awk -F'|' '/Number of input reads/{gsub(/[ \t]/,"",$2); print $2}' "$star_log")
        if [[ "$n_input_reads" == "0" ]]; then
            log_error "STAR reported 0 input reads, but the input is not empty: $input_fastq"
            log_error "On macOS this is a known STAR 2.7.11b defect (libc++); re-run install_macos.sh to install a patched STAR."
            log_error "Otherwise, check that the input FASTQ is valid. STAR log: $star_log"
            exit 1
        fi
    fi

    samtools index "${output_prefix}.Aligned.sortedByCoord.out.bam"
    if [ $? -ne 0 ]; then
        log_error "samtools index failed. The BAM file might be empty or invalid."
        exit 1
    fi

    log_info "Mapping complete. Output: ${output_prefix}.Aligned.sortedByCoord.out.bam"
}


# 2c. Parse Alignment for CIMS/CITS
# parseAlignment.pl requires SAM input (not BAM)
# This function converts BAM→SAM, optionally runs calmd for MD tags, then parses
run_parse_alignment() {
    local bam_file="$1"
    local output_bed="$2"
    local mutation_file="$3"
    local genome_index="$4"
    
    update_status "Processing Alignment"
    log_info "Parsing alignment for CIMS/CITS..."
    log_info "Input BAM: $bam_file"
    
    # Step 1: Convert BAM to SAM (parseAlignment.pl requires SAM input)
    local sam_file="${bam_file%.bam}.sam"
    log_info "Converting BAM to SAM for parseAlignment.pl..."
    samtools view -h "$bam_file" > "$sam_file"

    if [[ ! -s "$sam_file" ]]; then
        log_error "BAM to SAM conversion failed or empty output: $sam_file"
        rm -f "$sam_file" 2>/dev/null   # clean up partial file before early exit
        return 1
    fi
    
    local work_sam="$sam_file"

    # Step 2: (Optional) Run samtools calmd for MD tag standardization
    # calmd recalculates MD tags from the reference FASTA authoritatively.
    # parseAlignment.pl uses both CIGAR and MD to classify mutations; inconsistent MD
    # (especially at deletion boundaries in homopolymer runs) = missed/misclassified deletions.
    # Priority: --genome-fasta flag > find in index dir (STAR index dirs never contain FASTA).
    local ref_fasta=""
    if [[ -n "${GENOME_FASTA:-}" ]] && [[ -f "$GENOME_FASTA" ]]; then
        ref_fasta="$GENOME_FASTA"
        log_info "Using provided genome FASTA for calmd: $ref_fasta"
    else
        # Fallback: search genome index directory (works for Bowtie2, not STAR)
        ref_fasta=$(find "$genome_index" -maxdepth 2 -name "*.fa" -o -name "*.fasta" 2>/dev/null | grep -v '^\._' | head -n 1)
        if [[ -n "$ref_fasta" ]]; then
            log_info "Reference FASTA found in index dir: $ref_fasta"
        fi
    fi

    if [[ -n "$ref_fasta" ]]; then
        log_info "Running 'samtools calmd' to standardize MD tags..."

        local calmd_sam="${sam_file%.sam}_calmd.sam"
        # calmd can take BAM input and output SAM (-S flag forces SAM output)
        samtools calmd -S "$bam_file" "$ref_fasta" > "$calmd_sam" 2>/dev/null

        if [[ -s "$calmd_sam" ]]; then
            work_sam="$calmd_sam"
            log_info "Using calmd-processed SAM: $calmd_sam"
        else
            log_warning "samtools calmd failed or empty. Using native tags."
            rm -f "$calmd_sam" 2>/dev/null
        fi
    else
        if [[ "${RUN_CIMS:-false}" == "true" ]]; then
            log_warning "CIMS WARNING: No reference FASTA available for samtools calmd."
            log_warning "  MD tags from STAR may be inconsistent at deletion boundaries,"
            log_warning "  which can cause parseAlignment.pl to miss or misclassify crosslink"
            log_warning "  deletions. Provide --genome-fasta for optimal CIMS detection."
        else
            log_info "No reference FASTA found. Relying on aligner's native MD tags."
        fi
    fi

    # Step 3: Run parseAlignment.pl
    # Options:
    #   -v: verbose
    #   --map-qual 1: Require unique mapping (MAPQ >= 1)
    #   --min-len 16: Minimum read length
    #   --mutation-file: Output mutation file for CIMS
    log_info "Running parseAlignment.pl..."
    local cmd="parseAlignment.pl -v --map-qual 1 --min-len 16 --mutation-file '$mutation_file' '$work_sam' '$output_bed'"
    
    execute_cmd "$cmd"
    local parse_exit=$?
    
    # Step 4: Cleanup temp SAM files
    rm -f "$sam_file" 2>/dev/null
    if [[ -f "${sam_file%.sam}_calmd.sam" ]]; then
        rm -f "${sam_file%.sam}_calmd.sam" 2>/dev/null
    fi
    
    if [[ $parse_exit -ne 0 ]]; then
        log_error "parseAlignment.pl failed with exit code $parse_exit"
        return $parse_exit
    fi
    
    # Verify outputs
    if [[ ! -s "$output_bed" ]]; then
        log_warning "parseAlignment.pl produced empty BED file: $output_bed"
    else
        local bed_count=$(wc -l < "$output_bed")
        log_info "parseAlignment.pl output: $bed_count tags in $output_bed"
    fi
    
    if [[ ! -s "$mutation_file" ]]; then
        log_warning "parseAlignment.pl produced empty mutation file: $mutation_file"
    else
        local mut_count=$(wc -l < "$mutation_file")
        log_info "parseAlignment.pl output: $mut_count mutations in $mutation_file"
    fi
    
    log_info "Alignment parsing complete."
}

# 2b. Mapping with Bowtie2
run_mapping_bowtie2() {
    local input_file="$1"
    local output_prefix="$2"
    local genome_index="$3"
    local threads="$4"
    
    update_status "Mapping (Bowtie2)"
    log_info "Starting mapping with Bowtie2..."
    log_info "Input: $input_file"
    log_info "Index: $genome_index"
    
    # Verify index (look for .1.bt2 or .1.bt2l, excluding Repeat/ subfolder)
    # First try top-level (maxdepth 1), then fall back to deeper search
    local found_idx=""

    # Try .1.bt2 at top level first, excluding repeat index
    found_idx=$(find "$genome_index" -maxdepth 1 -name "*.1.bt2" ! -name "*repeat*" ! -name "*.rev.*" 2>/dev/null | head -n 1)

    # If not found, try .1.bt2l at top level
    if [[ -z "$found_idx" ]]; then
        found_idx=$(find "$genome_index" -maxdepth 1 -name "*.1.bt2l" ! -name "*repeat*" ! -name "*.rev.*" 2>/dev/null | head -n 1)
    fi

    # Fall back to deeper search (excluding Repeat/ subfolder)
    if [[ -z "$found_idx" ]]; then
        found_idx=$(find "$genome_index" -name "*.1.bt2" ! -path "*/Repeat/*" ! -name "*repeat*" ! -name "*.rev.*" 2>/dev/null | head -n 1)
    fi
    if [[ -z "$found_idx" ]]; then
        found_idx=$(find "$genome_index" -name "*.1.bt2l" ! -path "*/Repeat/*" ! -name "*repeat*" ! -name "*.rev.*" 2>/dev/null | head -n 1)
    fi
    
    if [[ -z "$found_idx" ]]; then
        log_error "Bowtie2 index files (*.1.bt2) not found in $genome_index"
        return 1
    fi
    
    # Construct base name for index
    # Standard: /path/hg38.1.bt2 -> Base: /path/hg38
    # We strip the .1.bt2 suffix
    local idx_base="${found_idx%.1.bt2}"
    if [[ "$idx_base" == "$found_idx" ]]; then
         idx_base="${found_idx%.1.bt2l}"
    fi

    local sam_file="${output_prefix}.sam"
    local bam_file="${output_prefix}.Aligned.sortedByCoord.out.bam" # Match STAR naming for compatibility

    # CIMS-optimized Bowtie2 parameters (BWA aln -n 0.06 equivalent):
    #
    #   --end-to-end          No soft clipping; BWA aln is also end-to-end
    #   --mp 2,2              Uniform mismatch penalty (removes quality weighting);
    #                         BWA counts edits, not quality-weighted costs
    #   --rdg 1,1             Read gap open=1, extend=1 → 1-base deletion costs 2 pts
    #   --rfg 1,1             Ref gap (insertion) same → equal to 1 mismatch at --mp 2,2
    #                         This gives deletion/mismatch parity, matching BWA's edit budget
    #   --score-min L,0,-0.12 Linear floor: 0.06 edits/bp × 2 pts/edit = 0.12 pts/bp
    #                         Mirrors BWA -n 0.06 fractional edit distance, scaled by read length
    #                         e.g. 36bp → -4.3 (≈2 edits), 50bp → -6.0 (≈3 edits)
    #   -N 1                  Allow 1 mismatch in seed (BWA backtracking is natively more sensitive)
    #   -L 16                 Short seed for CLIP read lengths (25-50bp); more anchor positions
    #   -k 10                 Report up to 10 alignments (consistent with STAR multimapper cap)
    #   --no-unal             Suppress unaligned reads from SAM output
    local cmd="bowtie2 -p $threads \
  --end-to-end \
  --mp 2,2 \
  --rdg 1,1 \
  --rfg 1,1 \
  --score-min L,0,-0.12 \
  -N 1 \
  -L 16 \
  -k 10 \
  --no-unal \
  -x '$idx_base' -U '$input_file' -S '$sam_file' $ADV_ALIGNER_ARGS"

    log_info "Running Bowtie2 (CIMS-tuned, BWA aln -n 0.06 equivalent)..."
    execute_cmd "$cmd"
    
    if [ $? -ne 0 ]; then
        log_error "Bowtie2 alignment failed."
        return 1
    fi
    
    # Convert to BAM -> Sort -> Index
    # Note: "Processing Alignment" status is now in run_parse_alignment
    
    local sort_cmd="samtools view -bS '$sam_file' | samtools sort -@ $threads -o '$bam_file' -"
    execute_cmd "$sort_cmd"
    
    if [ -f "$bam_file" ]; then
        samtools index "$bam_file"
        rm -f "$sam_file" # Cleanup SAM
    else
        log_error "BAM conversion failed."
        return 1
    fi
    log_info "Mapping complete. Output: $bam_file"
}

# 3. PCR Duplicate Removal (using -c for chromosome-based processing to prevent OOM)
run_collapse_pcr() {
    local input_bed="$1"
    local output_bed="$2"
    local umi_len="${3:-0}"  # Optional: UMI length, defaults to 0
    local dedup_mode="${4:-true}"  # Was fastq2collapse.pl run? If not, no count in read names

    update_status "Collapsing"
    log_info "Collapsing PCR duplicates with CTK tag2collapse.pl..."

    # Only use --random-barcode when UMI is present in read names
    local barcode_flag=""
    local weight_flags=""
    if [ "${umi_len:-0}" -gt 0 ]; then
        barcode_flag="--random-barcode"
        if [[ "$dedup_mode" == "true" ]]; then
            # fastq2collapse.pl ran first: read names are READ#count#UMI
            # --weight: use tag count as weight
            # --weight-in-name: read count from #count# in read ID
            # -EM 30: EM iterations for barcode collapse
            # --seq-error-model alignment: estimate error from alignment
            weight_flags="--weight --weight-in-name -EM 30 --seq-error-model alignment"
            log_info "UMI mode (length=$umi_len): using random barcode collapse with EM weighting"
        else
            # No fastq2collapse.pl: read names are READ#UMI only, no count embedded
            # Use EM barcode collapse without weight-in-name
            weight_flags="-EM 30 --seq-error-model alignment"
            log_info "UMI mode (length=$umi_len): using random barcode collapse (no pre-collapse counts)"
        fi
    else
        log_info "No UMI: using position-only collapse"
    fi
    
    # Create temp cache directory path for -c option (tag2collapse.pl creates it)
    local cache_dir=$(mktemp -u "${TMPDIR:-/tmp}/collapse_cache.XXXXXX")
    
    # Use -big (memory-mapped BIG format) and -c (chromosome-based) for max memory efficiency
    local cmd="$CONDA_PREFIX/bin/perl $(which tag2collapse.pl) -big -c \"${cache_dir}\" --keep-tag-name --keep-max-score ${barcode_flag} ${weight_flags} \
        \"${input_bed}\" \"${output_bed}\""

    # Always log tag2collapse output to file only — never tee to console.
    # The --seq-error-model alignment flag prints every UMI at every covered
    # position (thousands of lines); this is useful for debugging but not the console.
    log_info "CMD = $cmd"
    eval "$cmd" >> "${LOG_FILE:-/dev/null}" 2>&1
    local exit_code=$?
    
    # Cleanup cache directory
    rm -rf "$cache_dir"

    if [ $exit_code -eq 0 ] && [[ -s "$output_bed" ]]; then
        local output_count=$(wc -l < "$output_bed")
        log_info "Collapsing complete. Output: $output_count tags"
    else
        log_error "PCR duplicate removal failed."
        exit 1
    fi
}

# make_tag_bed DEDUP_BAM OUT_BED
# Writes the BED that HOMER builds its tags from: one line per alignment,
# holding only the aligned block that contains the read's 5' end (the first
# block on + strand, the last block on - strand).
#   - bamtobed -split gives one line per block, so each splice junction adds a
#     fake tag at the downstream exon start.
#   - bamtobed without -split gives one line per read, but the line spans the
#     intron. HOMER counts tags as duplicates only when start, strand and
#     length all match, so the long lengths change which tags it keeps.
# Works one alignment at a time (no grouping by read name), so two alignments
# of the same read never merge.
make_tag_bed() {
    local bam_in="$1"
    local out_bed="$2"
    bedtools bamtobed -bed12 -i "$bam_in" 2>/dev/null \
        | awk 'BEGIN{OFS="\t"} {n=split($11,sz,","); split($12,st,","); if (sz[n]=="") n--;
               if ($6=="+") {s=$2+st[1]; e=s+sz[1]} else {s=$2+st[n]; e=s+sz[n]}
               print $1,s,e,$4,$5,$6}' \
        | sort -k1,1 -k2,2n > "$out_bed"
}

# check_homer_tag_count TAG_DIR EXPECTED_TAGS [LABEL]
# Warns when the tag directory holds a different number of tags than the
# input BED has lines. With a one-line-per-read tag BED, that line count is
# the read count, so the check confirms one tag per read.
check_homer_tag_count() {
    local tag_dir="$1"
    local expected="$2"
    local label="${3:-$(basename "$tag_dir")}"
    local info="${tag_dir%/}/tagInfo.txt"
    if [[ ! -f "$info" ]]; then
        log_warning "HOMER tag check ($label): no tagInfo.txt in $tag_dir"
        return 0
    fi
    local total
    total=$(awk -F'\t' 'NR==2 {printf "%d", $3}' "$info")
    if [[ "$total" == "$expected" ]]; then
        log_info "HOMER tag check ($label): $total tags = $expected input lines"
    else
        log_warning "HOMER tag check ($label): $total tags but the input BED has $expected lines"
    fi
}

# 4. Peak Calling (HOMER)
run_peak_calling_homer() {
    local input_bed="$1"
    local out_dir="$2"
    local peak_dist="$3"
    local peak_size="$4"
    local frag_len="$5"
    local log_file="${out_dir}_homer.log"

    update_status "Peaks"
    log_info "Calling peaks with HOMER..."

    echo "Running HOMER makeTagDirectory..." > "$log_file"
    makeTagDirectory "${out_dir}" "${input_bed}" -single -format bed >> "$log_file" 2>&1
    check_homer_tag_count "${out_dir}" "$(wc -l < "${input_bed}" | tr -d ' ')" "$(basename "${out_dir}")"

    echo "Running HOMER findPeaks..." >> "$log_file"
    findPeaks "${out_dir}" -o auto -style factor -L 2 -localSize 1000 -strand separate \
        -minDist "${peak_dist}" -size "${peak_size}" -fragLength "${frag_len}" $ADV_PEAK_CALLER_ARGS >> "$log_file" 2>&1

    if [[ -f "${out_dir}/peaks.txt" ]]; then
        echo "Converting peaks.txt to BED format..." >> "$log_file"
        sed '/^[[:blank:]]*#/d;s/#.*//' "${out_dir}/peaks.txt" > "${out_dir}/peaksTemp.bed"
        awk 'OFS="\t" {print $2, $3, $4, $1, $6, $5}' "${out_dir}/peaksTemp.bed" > "${out_dir}/peaks.bed"
        rm "${out_dir}/peaksTemp.bed"
        sort -k1,1 -k2,2n "${out_dir}/peaks.bed" > "${out_dir}/peaks_Sorted.bed"
    fi

    log_info "Peak calling complete. Log saved to $log_file"
}

# 4. Peak Calling (CTK tag2peak.pl)
run_peak_calling_ctk() {
    local input_bed="$1"
    local out_dir="$2"
    local peak_dist="$3"
    local log_file="${out_dir}_ctk.log"

    update_status "Peaks"
    log_info "Calling peaks with CTK tag2peak.pl..."

    local cache_dir=$(mktemp -u "${TMPDIR:-/tmp}/tag2peak_cache.XXXXXX")
    local raw_peaks="${out_dir}_raw.bed"

    echo "Running CTK tag2peak.pl..." > "$log_file"
    $CONDA_PREFIX/bin/perl $(which tag2peak.pl) -big -ss --valley-seeking -gap "${peak_dist}" \
        ${ADV_PEAK_CALLER_ARGS} -c "${cache_dir}" "${input_bed}" "${raw_peaks}" >> "$log_file" 2>&1
    local exit_code=$?
    rm -rf "$cache_dir"

    if [[ $exit_code -eq 0 && -s "$raw_peaks" ]]; then
        log_info "Peak calling complete. Log saved to $log_file"
    else
        log_error "CTK tag2peak.pl failed."
        rm -f "$raw_peaks"
        exit 1
    fi
}

# 4. Peak Calling - dispatcher
run_peak_calling() {
    if [[ "${PEAK_CALLER:-homer}" == "ctk" ]]; then
        run_peak_calling_ctk "$@"
    else
        run_peak_calling_homer "$@"
    fi
}

# 4b. Add Enhanced Columns to Peak Coverage Matrix
# Adds: BC (groups), Normalized Counts, optionally Raw Group Counts and BedGraph Stats
# Column Order: BC -> TC_ -> NormedTC_ -> BG Stats
#
# Parameters:
#   $1  peak_matrix        Path to peakCoverage.txt
#   $2  peaks_bed          Path to peaks_Sorted.bed
#   $3  bg_dir             BedGraph directory
#   $4  scale_file         Scale factors TSV
#   $5  groups_file        Optional groups file
#   $6  enable_raw_tc_group   "true"/"false" — add raw TC_<group> sum columns  (default: false)
#   $7  enable_bg_sample      "true"/"false" — add per-sample BedGraph stats   (default: false)
#   $8  enable_bg_group       "true"/"false" — add per-group BedGraph stats    (default: false)
#   $9  enable_raw_tc_sample  "true"/"false" — include TC_<sample> raw counts in output (default: false)
add_matrix_columns() {
    local peak_matrix="$1"      # Path to peakCoverage.txt
    local peaks_bed="$2"        # Path to peaks_Sorted.bed
    local bg_dir="$3"           # BedGraph directory
    local scale_file="$4"       # Scale factors TSV
    local groups_file="$5"      # Optional groups file
    local enable_raw_tc_group="${6:-false}"   # Toggle TC_<group> raw sum columns
    local enable_bg_sample="${7:-false}"      # Toggle per-sample BedGraph stats
    local enable_bg_group="${8:-false}"       # Toggle per-group BedGraph stats
    local enable_raw_tc_sample="${9:-false}" # Toggle TC_<sample> raw count columns in output
    
    log_info "Adding enhanced columns to peak matrix..."
    
    # Validate inputs
    if [[ ! -f "$peak_matrix" ]]; then
        log_error "Peak matrix not found: $peak_matrix"
        return 1
    fi
    
    # Extract sample names from scale_factors.tsv (reliable source of actual samples)
    # NOT from matrix header (which may include CTK columns)
    if [[ ! -f "$scale_file" ]]; then
        log_warning "Scale factors file not found: $scale_file. Enhanced columns will be limited."
        local samples=()
    else
        local samples=($(cut -f1 "$scale_file"))
    fi
    
    log_info "  Samples detected: ${samples[*]}"
    
    # Prepare temp files for new columns
    local new_cols_file=$(mktemp)
    local new_header=""
    
    # -------------------------------------------
    # STEP 1: Biological Complexity (BC) - Groups Only
    # -------------------------------------------
    if [[ -n "$groups_file" && -f "$groups_file" ]]; then
        log_info "  Calculating Biological Complexity (BC)..."
        local unique_groups=$(awk '{gsub(/^[ \t]+|[ \t]+$/, "", $2); print $2}' "$groups_file" | sort -u)
        
        for group in $unique_groups; do
            log_info "    Group: $group"
            # Get sample column indices for this group
            local group_samples=$(awk -v g="$group" '{gsub(/^[ \t]+|[ \t]+$/, "", $1); gsub(/^[ \t]+|[ \t]+$/, "", $2)} $2==g {print $1}' "$groups_file" | tr '\n' ' ')
            
            # For each peak (row), count samples with count > 0
            awk -F'\t' -v samples="$group_samples" -v allsamples="${samples[*]}" '
            BEGIN {
                split(samples, gs, " ")
                split(allsamples, as, " ")
                # Build map of sample name -> column index (1-based, offset by 6)
                for(i=1; i<=length(as); i++) col_map[as[i]] = i + 6
            }
            NR==1 { print "BC_'"$group"'"; next }
            {
                bc=0
                for(i in gs) {
                    s = gs[i]
                    if(s in col_map) {
                        c = col_map[s]
                        if($c + 0 > 0) bc++
                    }
                }
                print bc
            }
            ' "$peak_matrix" > "bc_${group}.col"
            
            # Add to new columns
            if [[ ! -s "$new_cols_file" ]]; then
                cat "bc_${group}.col" > "$new_cols_file"
            else
                paste "$new_cols_file" "bc_${group}.col" > "${new_cols_file}.tmp"
                mv "${new_cols_file}.tmp" "$new_cols_file"
            fi
            rm -f "bc_${group}.col"
        done
    fi
    
    # -------------------------------------------
    # STEP 2: Normalized Read Counts (Per Sample)
    # -------------------------------------------
    if [[ -f "$scale_file" ]]; then
        log_info "  Adding normalized read counts..."
        
        for sample in "${samples[@]}"; do
            # Get scale factor for this sample using awk for reliable tab-delimited matching
            local sf=$(awk -F'\t' -v s="$sample" '$1==s {print $3; exit}' "$scale_file")
            if [[ -z "$sf" ]]; then
                log_warning "    Scale factor not found for $sample, using 1.0"
                sf="1.0"
            fi
            
            # Get column index for this sample (1-based)
            local col_idx=0
            for i in "${!samples[@]}"; do
                if [[ "${samples[$i]}" == "$sample" ]]; then
                    col_idx=$((i + 7))  # Offset by 6 base columns + 1 for 1-indexing
                    break
                fi
            done
            
            # Calculate normalized value: raw_count * scale_factor
            awk -F'\t' -v col="$col_idx" -v sf="$sf" '
            NR==1 { print "NormedTC_'"${sample}"'"; next }
            { printf "%.4f\n", $col * sf }
            ' "$peak_matrix" > "normed_${sample}.col"
            
            # Add to new columns
            if [[ ! -s "$new_cols_file" ]]; then
                cat "normed_${sample}.col" > "$new_cols_file"
            else
                paste "$new_cols_file" "normed_${sample}.col" > "${new_cols_file}.tmp"
                mv "${new_cols_file}.tmp" "$new_cols_file"
            fi
            rm -f "normed_${sample}.col"
        done
    fi
    
    # -------------------------------------------
    # STEP 3: Group Columns (Raw Sum + Normalized Sum) - Groups Only
    # -------------------------------------------
    if [[ -n "$groups_file" && -f "$groups_file" ]]; then
        log_info "  Adding group aggregate columns..."
        local unique_groups=$(awk '{gsub(/^[ \t]+|[ \t]+$/, "", $2); print $2}' "$groups_file" | sort -u)
        
        for group in $unique_groups; do
            local group_samples=$(awk -v g="$group" '{gsub(/^[ \t]+|[ \t]+$/, "", $1); gsub(/^[ \t]+|[ \t]+$/, "", $2)} $2==g {print $1}' "$groups_file" | tr '\n' ' ')
            
            # Sum raw counts for group (optional)
            if [[ "$enable_raw_tc_group" == "true" ]]; then
                awk -F'\t' -v samples="$group_samples" -v allsamples="${samples[*]}" '
                BEGIN {
                    split(samples, gs, " ")
                    split(allsamples, as, " ")
                    for(i=1; i<=length(as); i++) col_map[as[i]] = i + 6
                }
                NR==1 { print "TC_'"$group"'"; next }
                {
                    sum=0
                    for(i in gs) {
                        s = gs[i]
                        if(s in col_map) sum += $col_map[s]
                    }
                    print sum
                }
                ' "$peak_matrix" > "grp_raw_${group}.col"
                
                paste "$new_cols_file" "grp_raw_${group}.col" > "${new_cols_file}.tmp"
                mv "${new_cols_file}.tmp" "$new_cols_file"
                rm -f "grp_raw_${group}.col"
            fi
            
            # Sum normalized counts for group
            # Recalculate using scale factors (avoids referencing column indices of not-yet-final matrix)
            awk -F'\t' -v samples="$group_samples" -v allsamples="${samples[*]}" -v sf_file="$scale_file" '
            BEGIN {
                split(samples, gs, " ")
                split(allsamples, as, " ")
                for(i=1; i<=length(as); i++) col_map[as[i]] = i + 6
                # Load scale factors
                while((getline line < sf_file) > 0) {
                    split(line, sf_parts, "\t")
                    # Extract sample name from path
                    n = split(sf_parts[1], path_parts, "/")
                    sname = path_parts[n]
                    scale[sname] = sf_parts[3]
                }
            }
            NR==1 { print "NormedTC_'"$group"'"; next }
            {
                sum=0
                for(i in gs) {
                    s = gs[i]
                    if(s in col_map && s in scale) {
                        sum += $col_map[s] * scale[s]
                    }
                }
                printf "%.4f\n", sum
            }
            ' "$peak_matrix" > "grp_normed_${group}.col"
            
            paste "$new_cols_file" "grp_normed_${group}.col" > "${new_cols_file}.tmp"
            mv "${new_cols_file}.tmp" "$new_cols_file"
            rm -f "grp_normed_${group}.col"
        done
    fi
    
    # -------------------------------------------
    # STEP 4: BedGraph Stats (Sum/Avg/Max) Per Sample
    # -------------------------------------------
    if [[ "$enable_bg_sample" == "true" ]] && [[ -d "$bg_dir" ]] && [[ ${#samples[@]} -gt 0 ]]; then
        log_info "  Adding BedGraph statistics..."
        
        # Split peaks by strand and sort for bedtools compatibility (same as STEP 5)
        awk -F'\t' '$6=="+"' "$peaks_bed" | sort -k1,1 -k2,2n > peaks_pos.tmp.bed
        awk -F'\t' '$6=="-"' "$peaks_bed" | sort -k1,1 -k2,2n > peaks_neg.tmp.bed
        
        for sample in "${samples[@]}"; do
            local bg_pos="${bg_dir}/${sample}_pos.bedgraph"
            local bg_neg="${bg_dir}/${sample}_neg.bedgraph"
            
            if [[ ! -f "$bg_pos" || ! -f "$bg_neg" ]]; then
                log_warning "    BedGraph not found for $sample, skipping."
                continue
            fi
            
            # Sort bedgraphs for bedtools compatibility (strip track header if present)
            grep -v "^track" "$bg_pos" | sort -k1,1 -k2,2n > "${sample}_pos_sorted.bg.tmp"
            grep -v "^track" "$bg_neg" | sort -k1,1 -k2,2n > "${sample}_neg_sorted.bg.tmp"
            
            for stat in sum mean max; do
                # Run bedtools map on sorted files (same as STEP 5)
                bedtools map -a peaks_pos.tmp.bed -b "${sample}_pos_sorted.bg.tmp" -c 4 -o "$stat" -null 0 > "bg_pos_${stat}.tmp" 2>/dev/null
                bedtools map -a peaks_neg.tmp.bed -b "${sample}_neg_sorted.bg.tmp" -c 4 -o "$stat" -null 0 > "bg_neg_${stat}.tmp" 2>/dev/null
                
                # Build lookup and match to original peak order (same logic as STEP 5)
                awk -F'\t' '
                BEGIN { 
                    while((getline < "bg_pos_'"$stat"'.tmp") > 0) { pos[$1"\t"$2"\t"$3] = $NF }
                    while((getline < "bg_neg_'"$stat"'.tmp") > 0) { neg[$1"\t"$2"\t"$3] = $NF }
                }
                NR==1 { print "Cov" toupper(substr("'"$stat"'",1,1)) substr("'"$stat"'",2) "_'"$sample"'"; next }
                {
                    key = $1"\t"$2"\t"$3
                    if($6 == "+") print (key in pos) ? pos[key] : 0
                    else print (key in neg) ? neg[key] : 0
                }
                ' "$peaks_bed" > "bg_${sample}_${stat}.col"
                
                paste "$new_cols_file" "bg_${sample}_${stat}.col" > "${new_cols_file}.tmp"
                mv "${new_cols_file}.tmp" "$new_cols_file"
                rm -f "bg_${sample}_${stat}.col"
            done
            
            rm -f "${sample}_pos_sorted.bg.tmp" "${sample}_neg_sorted.bg.tmp"
        done
        
        rm -f peaks_pos.tmp.bed peaks_neg.tmp.bed "bg_pos_"*.tmp "bg_neg_"*.tmp
        
        # -------------------------------------------
        # STEP 5: Group BedGraph Stats (from combined bedgraph) - Groups Only
        # -------------------------------------------
        if [[ "$enable_bg_group" == "true" ]] && [[ -n "$groups_file" && -f "$groups_file" ]]; then
            log_info "  Adding group BedGraph statistics..."
            local combined_bg_dir="${bg_dir}/COMBINED_BEDGRAPH"
            local unique_groups=$(awk '{gsub(/^[ \t]+|[ \t]+$/, "", $2); print $2}' "$groups_file" | sort -u)
            
            # Re-split and sort peaks for bedtools compatibility
            awk -F'\t' '$6=="+"' "$peaks_bed" | sort -k1,1 -k2,2n > peaks_pos.tmp.bed
            awk -F'\t' '$6=="-"' "$peaks_bed" | sort -k1,1 -k2,2n > peaks_neg.tmp.bed
            
            for group in $unique_groups; do
                local grp_bg_pos="${combined_bg_dir}/${group}_combined_pos.bedgraph"
                local grp_bg_neg="${combined_bg_dir}/${group}_combined_neg.bedgraph"
                
                if [[ ! -f "$grp_bg_pos" || ! -f "$grp_bg_neg" ]]; then
                    log_warning "    Combined BedGraph not found for $group, skipping."
                    continue
                fi
                
                # Sort group bedgraphs for bedtools compatibility (strip track header, ensure TABs)
                grep -v "^track" "$grp_bg_pos" | tr ' ' '\t' | sort -k1,1 -k2,2n > "${group}_pos_sorted.bg.tmp"
                grep -v "^track" "$grp_bg_neg" | tr ' ' '\t' | sort -k1,1 -k2,2n > "${group}_neg_sorted.bg.tmp"
                
                for stat in sum mean max; do
                    bedtools map -a peaks_pos.tmp.bed -b "${group}_pos_sorted.bg.tmp" -c 4 -o "$stat" -null 0 > "bg_pos_${stat}.tmp"
                    bedtools map -a peaks_neg.tmp.bed -b "${group}_neg_sorted.bg.tmp" -c 4 -o "$stat" -null 0 > "bg_neg_${stat}.tmp"
                    
                    awk -F'\t' '
                    BEGIN { 
                        while((getline < "bg_pos_'"$stat"'.tmp") > 0) { pos[$1"\t"$2"\t"$3] = $NF }
                        while((getline < "bg_neg_'"$stat"'.tmp") > 0) { neg[$1"\t"$2"\t"$3] = $NF }
                    }
                    NR==1 { print "Cov" toupper(substr("'$stat'",1,1)) substr("'$stat'",2) "_'$group'"; next }
                    {
                        key = $1"\t"$2"\t"$3
                        if($6 == "+") print (key in pos) ? pos[key] : 0
                        else print (key in neg) ? neg[key] : 0
                    }
                    ' "$peaks_bed" > "bg_${group}_${stat}.col"
                    
                    paste "$new_cols_file" "bg_${group}_${stat}.col" > "${new_cols_file}.tmp"
                    mv "${new_cols_file}.tmp" "$new_cols_file"
                    rm -f "bg_${group}_${stat}.col"
                done
                
                rm -f "${group}_pos_sorted.bg.tmp" "${group}_neg_sorted.bg.tmp"
            done
            
            rm -f peaks_pos.tmp.bed peaks_neg.tmp.bed "bg_pos_"*.tmp "bg_neg_"*.tmp
        fi
    fi
    
    # -------------------------------------------
    # FINAL: Paste all new columns to matrix
    # -------------------------------------------
    if [[ -s "$new_cols_file" ]]; then
        paste "$peak_matrix" "$new_cols_file" > "${peak_matrix}.enhanced"
        mv "${peak_matrix}.enhanced" "$peak_matrix"
        log_info "Enhanced columns added to $peak_matrix"
    fi
    
    # -------------------------------------------
    # REORDER: Group columns by type (prefix)
    # Order: base -> [TC_ if enhanced] -> NormedTC_ -> BC_ -> DEL_ -> SUB_ -> TRUNC_ -> BG*
    # TC_<sample> raw count columns are suppressed unless enable_raw_tc_sample=true
    # -------------------------------------------
    log_info "Reordering columns by type..."
    awk -F'\t' -v skip_raw_tc="$enable_raw_tc_sample" '
    BEGIN { OFS="\t" }
    NR==1 {
        # Parse header and categorize columns by prefix
        for(i=1; i<=NF; i++) {
            h = $i
            if(h ~ /^(chr|start|end|name|score|strand)$/) { order[i] = 1; base[i] = h }
            else if(h ~ /^TC_/)      { order[i] = 2; tc[i] = h }
            else if(h ~ /^NormedTC_/) { order[i] = 3; ntc[i] = h }
            else if(h ~ /^BC_/)      { order[i] = 4; bc[i] = h }
            else if(h ~ /^DEL_/)     { order[i] = 5; del[i] = h }
            else if(h ~ /^SUB_/)     { order[i] = 6; sub_[i] = h }
            else if(h ~ /^TRUNC_/)   { order[i] = 7; trunc[i] = h }
            else if(h ~ /^BG/)       { order[i] = 8; bg[i] = h }
            else                     { order[i] = 9; other[i] = h }
            headers[i] = h
        }
        # Build column order; skip TC_ bucket (order=2) when raw sample counts suppressed
        n = 0
        for(o=1; o<=9; o++) {
            for(i=1; i<=NF; i++) {
                if(order[i] == o && (o != 2 || skip_raw_tc == "true")) { col_order[++n] = i }
            }
        }
        total_cols = n
        # Print reordered header
        for(j=1; j<=total_cols; j++) {
            printf "%s%s", headers[col_order[j]], (j<total_cols ? OFS : ORS)
        }
        next
    }
    {
        # Print reordered data
        for(j=1; j<=total_cols; j++) {
            printf "%s%s", $col_order[j], (j<total_cols ? OFS : ORS)
        }
    }
    ' "$peak_matrix" > "${peak_matrix}.reordered"
    mv "${peak_matrix}.reordered" "$peak_matrix"
    log_info "Columns reordered by type prefix"
    
    rm -f "$new_cols_file"
}

# 4b. Add CTK columns to peak coverage matrix
# Adds _del, _sub, _trunc columns for each sample/group with CTK outputs
add_ctk_columns_to_peak_matrix() {
    local peak_matrix="$1"         # Input/output: peak coverage matrix file
    local peaks_bed="$2"           # Sorted peaks BED file for bedtools
    local ctk_dir="$3"             # Directory containing CTK outputs
    local cims_fdr="${4:-0.05}"    # FDR threshold for CIMS filtering

    local cits_pval="${5:-0.05}"   # P-value threshold for CITS filtering
    local groups_file="$6"         # Optional: Groups file for aggregation
    
    log_info "Adding CTK site counts to peak matrix..."
    log_info "CTK directory: $ctk_dir"
    

    
    # Helper function to add column from CTK file
    add_ctk_column() {
        local ctk_file="$1"
        local column_name="$2"
        local ctk_type="$3"  # "cims" or "cits"
        local threshold="$4"
        
        if [[ ! -s "$ctk_file" ]]; then
            log_warning "CTK file not found or empty: $ctk_file"
            return 1
        fi
        
        local temp_filtered="${ctk_file}.filtered.bed"
        local temp_coverage="${ctk_file}.coverage.txt"
        
        # Filter by threshold and convert to BED
        if [[ "$ctk_type" == "cims" ]]; then
            # CIMS: Column 9 is FDR, skip header line
            grep -v "^#" "$ctk_file" | awk -F'\t' '{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6}' > "$temp_filtered"
        else
            # CITS: P-value is embedded in name as [P=value]
            grep -v "^#" "$ctk_file" | awk -F'\t' '{print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6}' > "$temp_filtered"
        fi
        
        local site_count=$(wc -l < "$temp_filtered")
        log_info "  $column_name: $site_count significant sites"
        
        if [[ "$site_count" -eq 0 ]]; then
            # Add column of zeros
            local num_rows=$(($(wc -l < "$peak_matrix") - 1))  # Subtract header
            echo "$column_name" > temp_col.txt
            yes "0" | head -n "$num_rows" >> temp_col.txt
        else
            # Count sites per peak using bedtools
            bedtools coverage -s -a "$peaks_bed" -b "$temp_filtered" > "$temp_coverage"
            
            # Extract count column (7th) and combine with header
            echo "$column_name" > temp_col.txt
            awk '{print $7}' "$temp_coverage" >> temp_col.txt
        fi
        
        # Paste to matrix
        paste "$peak_matrix" temp_col.txt > temp_matrix.txt
        mv temp_matrix.txt "$peak_matrix"
        
        # Cleanup
        rm -f "$temp_filtered" "$temp_coverage" temp_col.txt
    }
    

    
    # -------------------------------------------------------------------------
    # Scenario A: Group Aggregation Mode (if groups_file provided)
    # -------------------------------------------------------------------------
    if [[ -n "$groups_file" ]]; then
        log_info "Using Groups File for CTK Aggregation..."
        
        # Parse groups
        local groups_map=$(mktemp)
        parse_groups_file "$groups_file" "$groups_map"
        local unique_groups=$(cut -f2 "$groups_map" | sort -u)
        
        for group in $unique_groups; do
            # Get samples for this group
            local samples=$(awk -F'\t' -v g="$group" '$2==g {print $1}' "$groups_map" | tr '\n' ' ')
            
            # --- Aggregate CIMS (Deletions) ---
            local group_del_bed="${ctk_dir}/${group}_aggregated_CIMS_del.txt"
            local precalc_del="${ctk_dir}/${group}/CIMS/${group}_CIMS_del.txt"
            if [[ -s "$precalc_del" ]]; then
                cp "$precalc_del" "$group_del_bed"
            else
                > "$group_del_bed"
                local samples=$(awk -F'\t' -v g="$group" '$2==g {print $1}' "$groups_map" | tr '\n' ' ')
                for sample in $samples; do
                    # Look for sample CIMS file in CTK dir or subdirs
                    local s_file=$(find "$ctk_dir" -name "${sample}_CIMS_del.txt" 2>/dev/null | head -n 1)
                    [[ -s "$s_file" ]] && cat "$s_file" >> "$group_del_bed"
                done
            fi
            if [[ -s "$group_del_bed" ]]; then
                add_ctk_column "$group_del_bed" "DEL_${group}" "cims" "$cims_fdr"
            else
                # still add empty column for consistency?
                add_ctk_column "$group_del_bed" "DEL_${group}" "cims" "$cims_fdr"
            fi
            
            # --- Aggregate CIMS (Substitutions) ---
            local group_sub_bed="${ctk_dir}/${group}_aggregated_CIMS_sub.txt"
            local precalc_sub="${ctk_dir}/${group}/CIMS/${group}_CIMS_sub.txt"
             if [[ -s "$precalc_sub" ]]; then
                cp "$precalc_sub" "$group_sub_bed"
            else
                > "$group_sub_bed"
                local samples=$(awk -F'\t' -v g="$group" '$2==g {print $1}' "$groups_map" | tr '\n' ' ')
                for sample in $samples; do
                    local s_file=$(find "$ctk_dir" -name "${sample}_CIMS_sub.txt" 2>/dev/null | head -n 1)
                    [[ -s "$s_file" ]] && cat "$s_file" >> "$group_sub_bed"
                done
            fi
            if [[ -s "$group_sub_bed" ]]; then
                add_ctk_column "$group_sub_bed" "SUB_${group}" "cims" "$cims_fdr"
            else
                add_ctk_column "$group_sub_bed" "SUB_${group}" "cims" "$cims_fdr"
            fi
            
            # --- Aggregate CITS (Truncations) ---
            local group_cits_bed="${ctk_dir}/${group}_aggregated_CITS.txt"
            local precalc_cits="${ctk_dir}/${group}/CITS/${group}_CITS.bed"
            # Try .bed first, then .txt
            if [[ ! -s "$precalc_cits" ]]; then precalc_cits="${ctk_dir}/${group}/CITS/${group}_CITS.txt"; fi
            
             if [[ -s "$precalc_cits" ]]; then
                cp "$precalc_cits" "$group_cits_bed"
            else
                > "$group_cits_bed"
                local samples=$(awk -F'\t' -v g="$group" '$2==g {print $1}' "$groups_map" | tr '\n' ' ')
                for sample in $samples; do
                    local s_file=$(find "$ctk_dir" -name "${sample}_CITS.txt" 2>/dev/null | head -n 1)
                    [[ -s "$s_file" ]] && cat "$s_file" >> "$group_cits_bed"
                done
            fi
            if [[ -s "$group_cits_bed" ]]; then
                add_ctk_column "$group_cits_bed" "TRUNC_${group}" "cits" "$cits_pval"
            else
                add_ctk_column "$group_cits_bed" "TRUNC_${group}" "cits" "$cits_pval"
            fi
            
            # Cleanup aggregated files
            rm -f "$group_del_bed" "$group_sub_bed" "$group_cits_bed"
        done
        
        rm "$groups_map"
        return 0
    fi
    
    # -------------------------------------------------------------------------
    # Scenario B: Default / Legacy Mode (All found in dir)
    # -------------------------------------------------------------------------
    # Find and process CIMS deletion files
    # Check both: 1) Direct structure: ctk_dir/CIMS/  2) Group structure: ctk_dir/*/CIMS/
    local cims_found=false
    
    # First try direct structure
    if [[ -d "${ctk_dir}/CIMS" ]]; then
        cims_found=true
        for cims_del_file in "${ctk_dir}/CIMS/"*_CIMS_del.txt; do
            if [[ -f "$cims_del_file" ]]; then
                local name=$(basename "$cims_del_file" _CIMS_del.txt)
                add_ctk_column "$cims_del_file" "DEL_${name}" "cims" "$cims_fdr"
            fi
        done
        
        for cims_sub_file in "${ctk_dir}/CIMS/"*_CIMS_sub.txt; do
            if [[ -f "$cims_sub_file" ]]; then
                local name=$(basename "$cims_sub_file" _CIMS_sub.txt)
                add_ctk_column "$cims_sub_file" "SUB_${name}" "cims" "$cims_fdr"
            fi
        done
    fi
    
    # If no direct CIMS folder, try group subfolders (ctk_dir/*/CIMS/)
    if [[ "$cims_found" == "false" ]]; then
        for group_dir in "${ctk_dir}"/*/; do
            if [[ -d "${group_dir}CIMS" ]]; then
                cims_found=true
                for cims_del_file in "${group_dir}CIMS/"*_CIMS_del.txt; do
                    if [[ -f "$cims_del_file" ]]; then
                        local name=$(basename "$cims_del_file" _CIMS_del.txt)
                        add_ctk_column "$cims_del_file" "DEL_${name}" "cims" "$cims_fdr"
                    fi
                done
                
                for cims_sub_file in "${group_dir}CIMS/"*_CIMS_sub.txt; do
                    if [[ -f "$cims_sub_file" ]]; then
                        local name=$(basename "$cims_sub_file" _CIMS_sub.txt)
                        add_ctk_column "$cims_sub_file" "SUB_${name}" "cims" "$cims_fdr"
                    fi
                done
            fi
        done
    fi
    
    # Find and process CITS files
    # Check both: 1) Direct structure: ctk_dir/CITS/  2) Group structure: ctk_dir/*/CITS/
    local cits_found=false
    
    # First try direct structure
    if [[ -d "${ctk_dir}/CITS" ]]; then
        cits_found=true
        for cits_file in "${ctk_dir}/CITS/"*_CITS.txt "${ctk_dir}/CITS/"*_CITS.bed; do
            if [[ -f "$cits_file" ]]; then
                local name=$(basename "$cits_file" | sed 's/_CITS\.\(txt\|bed\)$//')
                add_ctk_column "$cits_file" "TRUNC_${name}" "cits" "$cits_pval"
            fi
        done
    fi
    
    # If no direct CITS folder, try group subfolders
    if [[ "$cits_found" == "false" ]]; then
        for group_dir in "${ctk_dir}"/*/; do
            if [[ -d "${group_dir}CITS" ]]; then
                cits_found=true
                for cits_file in "${group_dir}CITS/"*_CITS.txt "${group_dir}CITS/"*_CITS.bed; do
                    if [[ -f "$cits_file" ]]; then
                        local name=$(basename "$cits_file" | sed 's/_CITS\.\(txt\|bed\)$//')
                        add_ctk_column "$cits_file" "TRUNC_${name}" "cits" "$cits_pval"
                    fi
                done
            fi
        done
    fi
    
    log_info "CTK columns added to peak matrix."
}

# 5. CIMS Analysis (CTK)
# Detects crosslinking-induced mutation sites
# ═══════════════════════════════════════════════════════════════════════════
# CTK CIMS/CITS ANALYSIS FUNCTIONS
# Verified workflow based on CTK documentation (Dec 2024)
# ═══════════════════════════════════════════════════════════════════════════

# CTK Preprocessing: Filter mutations and extract mutation types
# Called after tag2collapse.pl, before CIMS/CITS
run_ctk_preprocessing() {
    local collapsed_bed="$1"
    local raw_mutation_file="$2"
    local output_dir="$3"
    
    # Status update removed - preprocessing is already done in main pipeline
    log_info "Preprocessing mutations for CTK analysis..."
    
    mkdir -p "$output_dir"
    
    # Step 1: Filter mutations to only those in collapsed tags
    # selectRow.pl uses zero-based column indexing: column 3 = read name
    log_info "Filtering mutations to collapsed tags (selectRow.pl -q 3 -f 3)..."
    local matched_file="${output_dir}/mutations_matched.txt"
    
    selectRow.pl -q 3 -f 3 "$raw_mutation_file" "$collapsed_bed" > "$matched_file"
    
    if [[ ! -s "$matched_file" ]]; then
        log_warning "No matching mutations found after filtering."
        return 1
    fi
    
    local matched_count=$(wc -l < "$matched_file")
    log_info "Matched mutations: $matched_count"
    
    # Step 2: Extract mutation types using getMutationType.pl
    log_info "Extracting deletion mutations..."
    local del_file="${output_dir}/deletions.bed"
    getMutationType.pl -t del "$matched_file" "$del_file"
    
    log_info "Extracting substitution mutations..."
    local sub_file="${output_dir}/substitutions.bed"
    getMutationType.pl -t sub "$matched_file" "$sub_file"
    
    # Report counts
    if [[ -s "$del_file" ]]; then
        local del_count=$(wc -l < "$del_file")
        log_info "Deletions extracted: $del_count"
    else
        log_warning "No deletions found."
    fi
    
    if [[ -s "$sub_file" ]]; then
        local sub_count=$(wc -l < "$sub_file")
        log_info "Substitutions extracted: $sub_count"
    else
        log_warning "No substitutions found."
    fi
    
    log_info "CTK preprocessing complete. Output: $output_dir"
}

# 5. CIMS Analysis (CTK) - with parallel chromosome processing
# Detects crosslinking-induced mutation sites
# Input: collapsed BED + mutation file (deletions or substitutions)
# Output: CIMS.txt with significant mutation sites
run_cims() {
    local input_collapsed_bed="$1"
    local mutation_bed="$2"          # Already BED6 from getMutationType.pl
    local output_file="$3"
    local cims_iterations="${4:-10}"  # Default: 10 iterations
    local cims_fdr="${5:-0.001}"      # Default: FDR 0.001
    local threads="${THREADS:-4}"     # Use global THREADS or default
    
    log_info "Running CIMS analysis..."
    log_info "Input tags: $input_collapsed_bed"
    log_info "Input mutations: $mutation_bed"
    log_info "Iterations: $cims_iterations, FDR threshold: $cims_fdr"
    
    # Verify inputs exist
    if [[ ! -s "$input_collapsed_bed" ]]; then
        log_error "CIMS: Collapsed BED file is empty or missing: $input_collapsed_bed"
        return 1
    fi
    if [[ ! -s "$mutation_bed" ]]; then
        log_error "CIMS: Mutation BED file is empty or missing: $mutation_bed"
        return 1
    fi
    
    # Set up CTK environment
    export PERL5LIB="${CONDA_PREFIX}/lib/czplib:$PERL5LIB"
    
    # Check if parallel processing is available and beneficial
    local use_parallel="false"
    local chr_count=$(cut -f1 "$input_collapsed_bed" | sort -u | wc -l)
    
    if has_gnu_parallel && [[ $chr_count -gt 1 ]]; then
        use_parallel="true"
        log_info "Using parallel processing ($chr_count chromosomes, $threads threads)"
    fi
    
    if [[ "$use_parallel" == "true" ]]; then
        # Parallel mode: split BOTH collapsed.bed AND mutation file by chromosome
        local chunk_dir=$(mktemp -d "${TMPDIR:-/tmp}/cims_parallel.XXXXXX")
        
        # Split collapsed BED by chromosome (standard chromosomes only: chr1-22, X, Y, M)
        # This filters out contigs like KI270737.1, GL000220.1, etc.
        grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)[[:space:]]' "$input_collapsed_bed" | \
            awk -v dir="$chunk_dir" '{print > (dir"/chr_"$1".bed")}'
        
        # CRITICAL FIX: Also split mutation file by chromosome to match collapsed.bed chunks
        grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)[[:space:]]' "$mutation_bed" | \
            awk -v dir="$chunk_dir" '{print > (dir"/chr_"$1".mut.bed")}'
        
        # Create processing script (updated to use per-chromosome mutation file)
        local process_script="$chunk_dir/run_cims_chunk.sh"
        cat > "$process_script" << 'CIMS_SCRIPT'
#!/bin/bash
chunk_file="$1"
iterations="$2"
output_dir="$3"
chunk_name=$(basename "$chunk_file" .bed)
# Use matching mutation file for this chromosome
mutation_chunk="${output_dir}/${chunk_name}.mut.bed"
output_chunk="${output_dir}/${chunk_name}.cims.txt"
cache_dir=$(mktemp -u "${TMPDIR:-/tmp}/cims_cache.XXXXXX")
export PERL5LIB="${CONDA_PREFIX}/lib/czplib:$PERL5LIB"
# Only run CIMS if both chunk files exist and are non-empty
if [[ -s "$chunk_file" && -s "$mutation_chunk" ]]; then
    CIMS.pl -big -c "$cache_dir" -n "$iterations" "$chunk_file" "$mutation_chunk" "$output_chunk" >/dev/null 2>&1
fi
rm -rf "$cache_dir" 2>/dev/null
CIMS_SCRIPT
        chmod +x "$process_script"
        
        # Calculate optimal parallel jobs based on RAM and file size
        local optimal_jobs=$(calculate_optimal_parallel_jobs "$threads" "$input_collapsed_bed")
        local parallel_jobs=$(( optimal_jobs < chr_count ? optimal_jobs : chr_count ))
        log_info "CIMS: Using $parallel_jobs/$threads threads based on available RAM"
        
        # Pass only chunk_file, iterations, and chunk_dir (mutation file is derived from chunk name)
        ls "$chunk_dir"/chr_*.bed 2>/dev/null | grep -v '\.mut\.bed$' | \
            parallel --memfree 4G -j "$parallel_jobs" \
            "$process_script" {} "$cims_iterations" "$chunk_dir"
        
        # Merge results: CIMS.pl writes its header last (starting with #), so we can't
        # use tail -n +2 (that would strip data lines). Instead collect all data lines
        # first, then prepend the header from whichever chunk had it.
        local merged_header=""
        > "$output_file"
        for result in "$chunk_dir"/*.cims.txt; do
            if [[ -s "$result" ]]; then
                [[ -z "$merged_header" ]] && merged_header=$(grep "^#" "$result")
                grep -v "^#" "$result" >> "$output_file"
            fi
        done
        # Prepend header so it sits at the top of the merged file
        if [[ -n "$merged_header" ]]; then
            local tmp_header=$(mktemp)
            echo "$merged_header" > "$tmp_header"
            cat "$output_file" >> "$tmp_header"
            mv "$tmp_header" "$output_file"
        fi

        # Cleanup
        rm -rf "$chunk_dir"
    else
        # Sequential mode (fallback)
        if [[ "$use_parallel" == "false" ]] && has_gnu_parallel; then
            log_info "Single chromosome detected, using sequential processing"
        elif ! has_gnu_parallel; then
            log_info "GNU parallel not available, using sequential processing"
        fi
        # Use -big -c for memory efficiency in sequential mode
        local cache_dir=$(mktemp -u "${TMPDIR:-/tmp}/cims_cache.XXXXXX")
        # No -v: per-chromosome verbose output suppressed on console; captured in LOG_FILE
        local cmd="CIMS.pl -big -c '$cache_dir' -n $cims_iterations '$input_collapsed_bed' '$mutation_bed' '$output_file'"
        execute_cmd "$cmd" 2>>"${LOG_FILE:-/dev/null}"
        rm -rf "$cache_dir" 2>/dev/null

        # Normalize: CIMS.pl writes header last; move it to top so downstream tools see it first
        if [[ -s "$output_file" ]] && grep -q "^#" "$output_file"; then
            local tmp_norm=$(mktemp)
            grep "^#" "$output_file" > "$tmp_norm"
            grep -v "^#" "$output_file" >> "$tmp_norm"
            mv "$tmp_norm" "$output_file"
        fi
    fi

    # Process results
    if [[ -s "$output_file" ]]; then
        local raw_count=$(grep -v "^#" "$output_file" | wc -l)
        log_info "CIMS complete: $raw_count total sites in $output_file"

        # Filter for significance only if FDR < 1
        if (( $(echo "$cims_fdr < 1" | bc -l) )); then
            # Preserve raw output when -k is passed (for threshold exploration)
            if [[ "${KEEP_INTERMEDIATE:-no}" == "yes" ]]; then
                cp "$output_file" "${output_file%.txt}_raw.txt"
                log_info "CIMS raw output preserved: ${output_file%.txt}_raw.txt"
            fi
            log_info "Filtering CIMS results by FDR < $cims_fdr..."
            local temp_file="${output_file}.tmp"
            # Header is now at top (^#); sort only data lines, then reattach header
            local cims_header=$(grep "^#" "$output_file")
            {
                [[ -n "$cims_header" ]] && echo "$cims_header"
                grep -v "^#" "$output_file" | \
                    awk -F'\t' -v fdr="$cims_fdr" '$9+0 < fdr' | \
                    sort -k9,9n -k8,8nr -k7,7n
            } > "$temp_file"
            mv "$temp_file" "$output_file"

            local filtered_count=$(grep -v "^#" "$output_file" | wc -l)
            log_info "CIMS filtered: $filtered_count sites (FDR < $cims_fdr)"
        fi
    else
        echo -e "[WARNING] CIMS produced empty output: $output_file" >> "${LOG_FILE}"
        echo -ne "${YELLOW}[WARNING] Empty Output${NC} > "
        return 1
    fi
    
    return 0
}

# 6. CITS Analysis (CTK) - with parallel chromosome processing
# Detects crosslinking-induced truncation sites
# Input: collapsed BED + deletion file (used to EXCLUDE read-through tags)
# Output: CITS.txt with significant truncation sites (single-nucleotide singletons)
run_cits() {
    local input_collapsed_bed="$1"
    local deletion_bed="$2"           # Used to exclude read-through tags
    local output_file="$3"            # Should be .txt extension
    local cits_pvalue="${4:-0.001}"   # Default: p-value 0.001
    local cits_gap="${5:-25}"         # Default: gap 25 for clustering
    local threads="${THREADS:-4}"     # Use global THREADS or default
    
    log_info "Running CITS analysis..."
    log_info "Input tags: $input_collapsed_bed"
    log_info "Deletion file (to exclude): $deletion_bed"
    log_info "P-value: $cits_pvalue, Gap: $cits_gap"
    
    # Verify inputs exist
    if [[ ! -s "$input_collapsed_bed" ]]; then
        log_error "CITS: Collapsed BED file is empty or missing: $input_collapsed_bed"
        return 1
    fi
    if [[ ! -s "$deletion_bed" ]]; then
        log_warning "CITS: Deletion file is empty. Running without read-through filtering."
    fi
    
    # Set up CTK environment
    export PERL5LIB="${CONDA_PREFIX}/lib/czplib:$PERL5LIB"
    
    # Check if parallel processing is available and beneficial
    local use_parallel="false"
    local chr_count=$(cut -f1 "$input_collapsed_bed" | sort -u | wc -l)
    
    if has_gnu_parallel && [[ $chr_count -gt 1 ]]; then
        use_parallel="true"
        log_info "Using parallel processing ($chr_count chromosomes, $threads threads)"
    fi
    
    local cits_raw="${output_file%.txt}_tmp.bed"
    
    if [[ "$use_parallel" == "true" ]]; then
        # Parallel mode: split BOTH collapsed.bed AND deletion file by chromosome
        local chunk_dir=$(mktemp -d "${TMPDIR:-/tmp}/cits_parallel.XXXXXX")
        
        # Split collapsed BED by chromosome (standard chromosomes only: chr1-22, X, Y, M)
        # This filters out contigs like KI270737.1, GL000220.1, etc.
        grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)[[:space:]]' "$input_collapsed_bed" | \
            awk -v dir="$chunk_dir" '{print > (dir"/chr_"$1".bed")}'
        
        # CRITICAL FIX: Also split deletion file by chromosome to match collapsed.bed chunks
        grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y|M)[[:space:]]' "$deletion_bed" | \
            awk -v dir="$chunk_dir" '{print > (dir"/chr_"$1".del.bed")}'
        
        # Create processing script (updated to use per-chromosome deletion file)
        local process_script="$chunk_dir/run_cits_chunk.sh"
        cat > "$process_script" << 'CITS_SCRIPT'
#!/bin/bash
chunk_file="$1"
pvalue="$2"
gap="$3"
output_dir="$4"
chunk_name=$(basename "$chunk_file" .bed)
# Use matching deletion file for this chromosome
deletion_chunk="${output_dir}/${chunk_name}.del.bed"
output_chunk="${output_dir}/${chunk_name}.cits.bed"
cache_dir=$(mktemp -u "${TMPDIR:-/tmp}/cits_cache.XXXXXX")
export PERL5LIB="${CONDA_PREFIX}/lib/czplib:$PERL5LIB"
# Only run CITS if collapsed chunk exists (deletion chunk may be absent/empty)
if [[ -s "$chunk_file" ]]; then
    actual_del="$deletion_chunk"
    if [[ ! -s "$deletion_chunk" ]]; then
        # No deletions for this chromosome: pass an empty file so CITS.pl
        # retains all reads as truncation candidates rather than skipping entirely
        actual_del=$(mktemp "${TMPDIR:-/tmp}/empty_del.XXXXXX")
    fi
    CITS.pl -big -c "$cache_dir" -p "$pvalue" --gap "$gap" "$chunk_file" "$actual_del" "$output_chunk" >/dev/null 2>&1
    [[ "$actual_del" != "$deletion_chunk" ]] && rm -f "$actual_del"
fi
rm -rf "$cache_dir" 2>/dev/null
CITS_SCRIPT
        chmod +x "$process_script"
        
        # Calculate optimal parallel jobs based on RAM and file size
        local optimal_jobs=$(calculate_optimal_parallel_jobs "$threads" "$input_collapsed_bed")
        local parallel_jobs=$(( optimal_jobs < chr_count ? optimal_jobs : chr_count ))
        log_info "CITS: Using $parallel_jobs/$threads threads based on available RAM"
        
        # Pass only chunk_file, pvalue, gap, and chunk_dir (deletion file is derived from chunk name)
        ls "$chunk_dir"/chr_*.bed 2>/dev/null | grep -v '\.del\.bed$' | \
            parallel --memfree 4G -j "$parallel_jobs" \
            "$process_script" {} "$cits_pvalue" "$cits_gap" "$chunk_dir"
        
        # Merge results
        > "$cits_raw"
        for result in "$chunk_dir"/*.cits.bed; do
            if [[ -s "$result" ]]; then
                cat "$result" >> "$cits_raw"
            fi
        done
        
        # Cleanup
        rm -rf "$chunk_dir"
    else
        # Sequential mode (fallback)
        if [[ "$use_parallel" == "false" ]] && has_gnu_parallel; then
            log_info "Single chromosome detected, using sequential processing"
        elif ! has_gnu_parallel; then
            log_info "GNU parallel not available, using sequential processing"
        fi
        # Use -big -c for memory efficiency in sequential mode
        local cache_dir=$(mktemp -u "${TMPDIR:-/tmp}/cits_cache.XXXXXX")
        # No -v: per-chromosome verbose output suppressed on console; captured in LOG_FILE
        local cmd="CITS.pl -big -c '$cache_dir' -p $cits_pvalue --gap $cits_gap '$input_collapsed_bed' '$deletion_bed' '$cits_raw'"
        execute_cmd "$cmd"
        rm -rf "$cache_dir" 2>/dev/null
    fi
    
    # Process results
    if [[ -s "$cits_raw" ]]; then
        local raw_count=$(wc -l < "$cits_raw")
        log_info "CITS raw output: $raw_count sites"
        
        # Preserve raw output when -k is passed (for threshold exploration)
        if [[ "${KEEP_INTERMEDIATE:-no}" == "yes" ]]; then
            cp "$cits_raw" "${output_file%.txt}_raw.bed"
            log_info "CITS raw output preserved: ${output_file%.txt}_raw.bed"
        fi
        
        # Filter to single-nucleotide sites (singleton) - this is the main output
        # Add header for consistency with CIMS output
        echo -e "#chrom\tchromStart\tchromEnd\tname\tscore\tstrand" > "$output_file"
        awk '{if($3-$2==1) {print $0}}' "$cits_raw" >> "$output_file"
        
        local singleton_count=$(($(wc -l < "$output_file") - 1))  # Subtract header
        log_info "CITS complete: $singleton_count singleton sites in $output_file"
        
        # Remove intermediate raw file
        rm -f "$cits_raw"
    else
        echo -e "[WARNING] CITS produced empty output" >> "${LOG_FILE}"
        echo -ne "${YELLOW}[WARNING] Empty Output${NC} > "
        return 1
    fi
    
    return 0
}

# 7. Flanked BED Generation for Motif Analysis
# Generates ±10nt flanked regions around CIMS/CITS sites
# Creates flanked BED file alongside the input file (same directory)
# Users can run their own motif analysis tools on these files
generate_flanked_bed() {
    local input_bed="$1"
    local flank_nt="${2:-10}"         # Default: ±10 nucleotides
    
    if [[ ! -s "$input_bed" ]]; then
        return 1
    fi
    
    # Create flanked file alongside input: sample_CIMS_sub.txt → sample_CIMS_sub_flanked.bed
    local flanked_bed="${input_bed%.txt}_flanked.bed"
    
    awk -v n="$flank_nt" 'BEGIN{OFS="\t"} /^#/{next} {
        start = $2 - n
        if (start < 0) start = 0
        print $1, start, $3 + n, $4, $5, $6
    }' "$input_bed" > "$flanked_bed"
    
    local site_count=$(wc -l < "$flanked_bed")
    log_info "Generated flanked BED (±${flank_nt}nt, $site_count sites): $(basename "$flanked_bed")"
}

# 9. CTK Analysis Pipeline (Streamlined - uses pre-existing collapsed.bed and mutations.txt)
# This function reuses the standard pipeline's outputs to avoid duplicate preprocessing
run_ctk_analysis() {
    local collapsed_bed="$1"          # From standard pipeline
    local mutation_file="$2"          # From standard pipeline
    local output_dir="$3"
    local genome_fasta="$4"
    local sample_name="$5"
    local cims_iterations="${6:-10}"
    local cims_fdr="${7:-0.05}"
    local cits_pvalue="${8:-0.05}"
    local cits_gap="${9:-25}"
    local motif_flank="${10:-10}"
    local run_motif="${11:-yes}"
    local run_cims="${12:-true}"
    local run_cits="${13:-true}"
    
    log_info "═══════════════════════════════════════════════════════════════"
    log_info "  CTK CIMS/CITS ANALYSIS"
    log_info "  Sample: $sample_name"
    log_info "  CIMS: $run_cims | CITS: $run_cits"
    log_info "═══════════════════════════════════════════════════════════════"
    
    # Create directories based on what's enabled
    [[ "$run_cims" == "true" ]] && mkdir -p "$output_dir/CIMS"
    [[ "$run_cits" == "true" ]] && mkdir -p "$output_dir/CITS"
    
    # Verify inputs exist
    if [[ ! -s "$collapsed_bed" ]]; then
        log_error "CTK: Collapsed BED file is empty or missing: $collapsed_bed"
        return 1
    fi
    if [[ ! -s "$mutation_file" ]]; then
        log_warning "CTK: Mutation file is empty or missing: $mutation_file"
        log_warning "CTK: CIMS/CITS requires mutation information. Skipping."
        return 1
    fi
    
    # Step 1: CTK Preprocessing (selectRow + getMutationType)
    log_info "Step 1: Filtering and extracting mutation types..."
    run_ctk_preprocessing "$collapsed_bed" "$mutation_file" "$output_dir"
    
    local del_bed="${output_dir}/deletions.bed"
    local sub_bed="${output_dir}/substitutions.bed"
    
    # Step 2: CIMS Analysis (only if enabled)
    if [[ "$run_cims" == "true" ]]; then
        update_status "CIMS"
        
        local cims_del_file="${output_dir}/CIMS/${sample_name}_CIMS_del.txt"
        local cims_sub_file="${output_dir}/CIMS/${sample_name}_CIMS_sub.txt"
        
        # CIMS on deletions: the primary signal for standard/iCLIP crosslink-induced mutations.
        # CTK is designed around deletion-based CIMS (BWA alignment produces deletions readily).
        # STAR EndToEnd tends to realign deletion reads as substitutions due to gap penalties,
        # so deletion counts may be very low with STAR. If del_bed is empty, CIMS is skipped.
        if [[ -s "$del_bed" ]]; then
            run_cims "$collapsed_bed" "$del_bed" "$cims_del_file" \
                "$cims_iterations" "$cims_fdr"
        else
            log_warning "CIMS: No deletions found — CIMS deletion analysis skipped."
            log_warning "  This is expected with STAR EndToEnd alignment on short reads."
            log_warning "  Consider BWA (--mapper bowtie2 or external BWA) for richer deletion signal."
        fi

        # CIMS on substitutions: secondary signal; useful for C→T transitions (iCLIP crosslink signature).
        # CIMS.pl is patched (tagNum==0 guard + count>0 q-value guard) so this is safe to run.
        if [[ -s "$sub_bed" ]]; then
            run_cims "$collapsed_bed" "$sub_bed" "$cims_sub_file" \
                "$cims_iterations" "$cims_fdr"
        fi

        # Generate flanked BED for CIMS results (for user's motif analysis)
        if [[ "$run_motif" == "yes" ]]; then
            [[ -s "$cims_del_file" ]] && generate_flanked_bed "$cims_del_file" "$motif_flank"
            [[ -s "$cims_sub_file" ]] && generate_flanked_bed "$cims_sub_file" "$motif_flank"
        fi
    fi
    
    # Step 3: CITS Analysis (only if enabled)
    if [[ "$run_cits" == "true" ]]; then
        update_status "CITS"

        local cits_file="${output_dir}/CITS/${sample_name}_CITS.txt"

        # run_cits handles missing/empty deletion file internally (runs without read-through filter).
        # Do NOT gate CITS on [[ -s "$del_bed" ]]: that silently skips all standard iCLIP samples.
        run_cits "$collapsed_bed" "$del_bed" "$cits_file" \
            "$cits_pvalue" "$cits_gap"

        # Generate flanked BED for CITS results (for user's motif analysis)
        if [[ "$run_motif" == "yes" ]]; then
            [[ -s "$cits_file" ]] && generate_flanked_bed "$cits_file" "$motif_flank"
        fi
    fi
    
    log_info "═══════════════════════════════════════════════════════════════"
    log_info "  CTK ANALYSIS COMPLETE"
    log_info "  Output: $output_dir"
    log_info "═══════════════════════════════════════════════════════════════"
}

# 7. Coverage Analysis (Bedgraph)
# 7. Coverage Analysis (Bedgraph)
run_coverage() {
    local input_bed="$1"      
    local output_prefix="$2"
    local genome_file="$3"     
    local bam_file="$4"       # [NEW] Explicit BAM path

    update_status "Bedgraph"
    log_info "generating normalized, filtered bedGraphs..."
    
    # Validation
    if [[ ! -f "$bam_file" ]]; then
         log_error "Combined/Normalized BedGraph requires BAM input, but could not locate: $bam_file"
         return 1
    fi
    
    # 2. Calculate Scale Factor for Normalization
    # Count mapped reads (primary alignments only? or all mapped?)
    # usually -F 4 (mapped). User script used -F 4.
    local mapped=$(samtools view -c -F 4 "$bam_file")
    
    if [[ "$mapped" -eq 0 ]]; then
        log_warning "No mapped reads found in $bam_file. Skipping BedGraph."
        return 0
    fi
    
    local scale=$(echo "scale=6; 1000000 / $mapped" | bc)
    log_info "  Mapped Reads: $mapped | Scale Factor: $scale"
    
    # Store scale factor for later use (normalized counts)
    # Use same directory as bedgraph output (output_prefix parent) to avoid OUTPUT_ROOT scoping issues
    local bg_dir=$(dirname "$output_prefix")
    local scale_file="${bg_dir}/scale_factors.tsv"
    echo -e "$(basename "$output_prefix")\t${mapped}\t${scale}" >> "$scale_file"
    
    # 3. Generate BedGraph (Filtered & Normalized)
    # Using 'cigar !~ "N"' to remove junction reads
    # Streaming samtools -> bedtools genomecov
    
    # Extract sample name from output_prefix for track header
    local sample_name
    sample_name=$(basename "$output_prefix")

    # Positive Strand: generate sorted bedgraph then prepend track header
    local pos_bg="${output_prefix}_pos.bedgraph"
    local pos_tmp="${output_prefix}_pos.bedgraph.tmp"
    samtools view -h -e 'cigar !~ "N"' "$bam_file" | \
    bedtools genomecov -ibam stdin -bg -strand + -scale "$scale" | \
    sort -k1,1 -k2,2n > "$pos_tmp"
    echo "track type=bedGraph name=\"${sample_name}\" description=\"Positive Strand\"" > "$pos_bg"
    cat "$pos_tmp" >> "$pos_bg"
    rm -f "$pos_tmp"

    # Negative Strand: generate sorted bedgraph then prepend track header
    local neg_bg="${output_prefix}_neg.bedgraph"
    local neg_tmp="${output_prefix}_neg.bedgraph.tmp"
    samtools view -h -e 'cigar !~ "N"' "$bam_file" | \
    bedtools genomecov -ibam stdin -bg -strand - -scale "$scale" | \
    sort -k1,1 -k2,2n > "$neg_tmp"
    echo "track type=bedGraph name=\"${sample_name}\" description=\"Negative Strand\"" > "$neg_bg"
    cat "$neg_tmp" >> "$neg_bg"
    rm -f "$neg_tmp"

    log_info "Bedgraphs generated: ${output_prefix}_pos.bedgraph, ${output_prefix}_neg.bedgraph"
}

# 8. Combined BedGraph Generation (Group Averaging)
run_combined_bedgraph() {
    local output_dir="$1"
    local groups_file="$2"
    local bedgraph_dir="$3"
    
    log_info "Generating combined average bedgraphs..."
    
    mkdir -p "$bedgraph_dir/COMBINED_BEDGRAPH"
    
    # Identify Groups
    # If groups file provided, use it. Else, maybe regex?
    # For robust implementation, we'll assume GROUPS_FILE structure: SampleName<TAB>GroupName
    
    if [[ -z "$groups_file" || ! -f "$groups_file" ]]; then
        log_warning "No valid groups file provided. Skipping combined bedgraph generation."
        return 0
    fi
    
    # Extract unique groups
    local groups=$(awk '{gsub(/^[ \t]+|[ \t]+$/, "", $2); print $2}' "$groups_file" | sort | uniq)
    
    for group in $groups; do
        log_info "Processing Group: $group"
        
        # Get samples for this group
        local samples=$(awk -v g="$group" '{gsub(/^[ \t]+|[ \t]+$/, "", $1); gsub(/^[ \t]+|[ \t]+$/, "", $2)} $2==g {print $1}' "$groups_file")
        
        # Process Positive and Negative strands separately
        for strand in "pos" "neg"; do
            local bg_files=""
            local count=0
            
            for sample in $samples; do
                # Construct expected filename from run_coverage output
                # {sample}_pos.bedgraph
                local f="$bedgraph_dir/${sample}_${strand}.bedgraph"
                if [[ -f "$f" ]]; then
                    bg_files="$bg_files $f"
                    ((count++))
                fi
            done
            
            if [[ $count -eq 1 ]]; then
                # Single sample in group — copy directly (no union needed)
                local output_file="$bedgraph_dir/COMBINED_BEDGRAPH/${group}_combined_${strand}.bedgraph"
                local strand_desc
                if [[ "$strand" == "pos" ]]; then strand_desc="Combined Positive Strand"; else strand_desc="Combined Negative Strand"; fi
                echo "track type=bedGraph name=\"${group}\" description=\"${strand_desc}\"" > "$output_file"
                grep -v "^track" $bg_files >> "$output_file"
                log_info "  Generated: $(basename "$output_file") (1 sample, copied directly)"
            elif [[ $count -gt 1 ]]; then
                # Union and Average
                # Unionbedg produces: chrom start end val1 val2 ... valN
                # Column 1,2,3 are coords. Columns 4 to 3+N are values.
                # Average = sum(col 4..NF) / (NF-3)
                
                local output_file="$bedgraph_dir/COMBINED_BEDGRAPH/${group}_combined_${strand}.bedgraph"
                local strand_desc
                if [[ "$strand" == "pos" ]]; then
                    strand_desc="Combined Positive Strand"
                else
                    strand_desc="Combined Negative Strand"
                fi
                local combined_tmp="${output_file}.tmp"

                # unionbedg cannot read multiple files from stdin — strip track
                # headers to individual temp files and pass as explicit args
                local tmp_dir
                tmp_dir=$(mktemp -d)
                local tmp_files=()
                for bg in $bg_files; do
                    local tmp_bg="${tmp_dir}/$(basename "$bg")"
                    grep -v "^track" "$bg" > "$tmp_bg"
                    tmp_files+=("$tmp_bg")
                done

                bedtools unionbedg -i "${tmp_files[@]}" | \
                awk -v N="$count" 'BEGIN{OFS="\t"} {sum=0; for(i=4;i<=NF;i++) sum+=$i; print $1,$2,$3,sum/N}' | \
                sort -k1,1 -k2,2n > "$combined_tmp"
                echo "track type=bedGraph name=\"${group}\" description=\"${strand_desc}\"" > "$output_file"
                cat "$combined_tmp" >> "$output_file"
                rm -f "$combined_tmp"
                rm -rf "$tmp_dir"

                log_info "  Generated: $(basename "$output_file") ($count replicates)"
            else
                log_warning "  No bedgraph files found for group $group ($strand)"
            fi
        done
    done
}

# ═══════════════════════════════════════════════════════════════════════════
# Group-Based CTK Analysis (Bash 3.x Compatible)
# Aggregates samples by group before running CIMS/CITS
# ═══════════════════════════════════════════════════════════════════════════

run_group_ctk_analysis() {
    local groups_file="$1"
    local output_root="$2"
    local genome_index="$3"
    local cims_iterations="$4"
    local cims_fdr="$5"
    local cits_pvalue="$6"
    local cits_gap="$7"
    local motif_flank="$8"
    local run_motif="$9"
    local run_cims="${10}"
    local run_cits="${11}"
    local work_dir="${12:-$(pwd)}"   # directory containing *_analysis subdirs
    
    console_msg "\n[GROUP CTK ANALYSIS]"
    
    # 1. Parse groups file into temp file (sample<TAB>group format)
    local groups_map=$(mktemp)
    parse_groups_file "$groups_file" "$groups_map"
    
    # 2. Create temp file for group→samples mapping
    local group_samples_file=$(mktemp)
    
    # 3. Find all sample analysis directories (in work_dir) and assign to groups
    for sample_dir in "${work_dir}"/*_analysis; do
        [[ ! -d "$sample_dir" ]] && continue
        
        local sample_name="$(basename "${sample_dir%_analysis}")"
        
        # Look up group for this sample using grep (bash 3.x compatible)
        local group=$(grep -w "^${sample_name}" "$groups_map" 2>/dev/null | cut -f2)
        
        if [[ -z "$group" ]]; then
            # Sample not in groups file → individual group (use sample name)
            group="$sample_name"
            log_info "Sample '$sample_name' not in groups file, treating as individual"
        fi
        
        # Append to group_samples_file: group<TAB>sample
        echo -e "${group}\t${sample_name}" >> "$group_samples_file"
    done
    
    # 4. Determine CTK output folder name
    local ctk_folder_name
    if [[ "$run_cims" == "true" ]] && [[ "$run_cits" == "true" ]]; then
        ctk_folder_name="05_CTK_Analysis"
    elif [[ "$run_cims" == "true" ]]; then
        ctk_folder_name="05_CIMS_Analysis"
    elif [[ "$run_cits" == "true" ]]; then
        ctk_folder_name="05_CITS_Analysis"
    fi
    
    # 5. Get unique groups and process alphabetically (skip unknown)
    local unique_groups=$(cut -f1 "$group_samples_file" | sort -u | grep -v "^unknown$")
    
    for group in $unique_groups; do
        # Get all samples for this group
        local samples=$(grep -w "^${group}" "$group_samples_file" | cut -f2 | tr '\n' ' ')
        local sample_count=$(echo $samples | wc -w | tr -d ' ')
        
        # Print group header on same line (no newline) so status updates appear after it
        if [[ "$sample_count" -eq 1 ]]; then
            printf "  > Processing %s: " "$group"
        else
            printf "  > Processing %s (%d samples): " "$group" "$sample_count"
        fi
        
        # 6. Create group CTK directory
        local group_ctk_dir="$output_root/$ctk_folder_name/$group"
        mkdir -p "$group_ctk_dir"
        
        # 7. Aggregate collapsed.bed files
        local group_collapsed="$group_ctk_dir/${group}_collapsed.bed"
        > "$group_collapsed"  # Clear file
        for sample in $samples; do
            local sample_dir="${work_dir}/${sample}_analysis"
            if [[ -d "$sample_dir" ]]; then
                local sample_collapsed=$(find "$sample_dir" -name "*_ctk_collapsed.bed" 2>/dev/null | head -n 1)
                if [[ -s "$sample_collapsed" ]]; then
                    cat "$sample_collapsed" >> "$group_collapsed"
                    log_info "Added $sample_collapsed to group $group"
                else
                    log_warning "Collapsed BED not found for sample: $sample"
                fi
            else
                log_warning "Analysis directory not found: $sample_dir"
            fi
        done
        
        # 8. Aggregate mutations.txt files
        local group_mutations="$group_ctk_dir/${group}_mutations.txt"
        > "$group_mutations"  # Clear file
        for sample in $samples; do
            local sample_dir="${work_dir}/${sample}_analysis"
            if [[ -d "$sample_dir" ]]; then
                local sample_mutations=$(find "$sample_dir" -name "*_mutations.txt" 2>/dev/null | head -n 1)
                if [[ -s "$sample_mutations" ]]; then
                    cat "$sample_mutations" >> "$group_mutations"
                fi
            fi
        done
        
        # 9. Get genome fasta for motif analysis (prioritize genome/primary, exclude repeat sequences)
        local genome_fasta=$(find "$genome_index" -maxdepth 1 \( -name "*genome*.fa" -o -name "*genome*.fasta" \) 2>/dev/null | head -n 1)
        if [[ -z "$genome_fasta" ]]; then
            genome_fasta=$(find "$genome_index" -maxdepth 1 \( -name "*primary*.fa" -o -name "*primary*.fasta" \) 2>/dev/null | head -n 1)
        fi
        if [[ -z "$genome_fasta" ]]; then
            genome_fasta=$(find "$genome_index" -maxdepth 1 \( -name "*.fa" -o -name "*.fasta" \) ! -name "*repeat*" 2>/dev/null | head -n 1)
        fi
        
        # 10. Run CTK analysis on aggregated data
        if [[ -s "$group_collapsed" ]]; then
            run_ctk_analysis "$group_collapsed" "$group_mutations" \
                "$group_ctk_dir" "$genome_fasta" "$group" \
                "$cims_iterations" "$cims_fdr" "$cits_pvalue" "$cits_gap" \
                "$motif_flank" "$run_motif" "$run_cims" "$run_cits"
        else
            log_error "CTK: Collapsed BED file is empty or missing: $group_collapsed"
        fi
        
        update_status_done
    done
    
    # Cleanup temp files
    rm -f "$groups_map" "$group_samples_file"
    
    console_msg "  > Group CTK analysis complete"
}


# ═══════════════════════════════════════════════════════════════════════════════
# CLINK PIPELINE  (UMI-tools + Python pileup engine)
# Replaces: tag2collapse.pl + parseAlignment.pl + CIMS.pl + CITS.pl
# ═══════════════════════════════════════════════════════════════════════════════

# Resolve the path to the Clink Python scripts bundled in lib/clink/
_clink_dir() {
    echo "$(dirname "${BASH_SOURCE[0]}")/clink"
}

# Execute a Clink Python command, respecting VERBOSE (mirrors execute_cmd behavior).
# All Clink Python scripts print progress to stderr; with VERBOSE=true those lines
# are teed to the console so the user can watch in real time.
_clink_exec() {
    local log="${LOG_FILE:-/dev/null}"
    if [[ "${VERBOSE:-false}" == "true" ]]; then
        eval "$*" 2>&1 | tee -a "$log"
        return "${PIPESTATUS[0]}"
    else
        eval "$*" >> "$log" 2>&1
        return $?
    fi
}

# ---------------------------------------------------------------------------
# check_clink_deps — hard dependency check, called once before any Clink work
# ---------------------------------------------------------------------------
check_clink_deps() {
    local ok=true

    # Python packages: pysam, numpy, scipy
    if ! python3 -c "import pysam, numpy, scipy" 2>/dev/null; then
        log_error "Clink requires Python packages: pysam, numpy, scipy"
        log_error "  Install with: conda install -n clipittyclip pysam umi_tools -c bioconda"
        ok=false
    fi

    # umi_tools binary: check PATH first, then common conda env locations
    local umi_bin
    umi_bin=$(command -v umi_tools 2>/dev/null)
    if [[ -z "$umi_bin" ]]; then
        local candidates=(
            "$CONDA_PREFIX/bin/umi_tools"
            "$HOME/anaconda3/envs/umi_tools/bin/umi_tools"
            "$HOME/miniconda3/envs/umi_tools/bin/umi_tools"
            "/opt/anaconda3/envs/umi_tools/bin/umi_tools"
            "/opt/miniconda3/envs/umi_tools/bin/umi_tools"
        )
        for p in "${candidates[@]}"; do
            if [[ -x "$p" ]]; then umi_bin="$p"; break; fi
        done
    fi
    if [[ -z "$umi_bin" ]]; then
        log_error "Clink requires umi_tools. Not found in PATH or common conda locations."
        log_error "  Install with: conda install -n clipittyclip umi_tools -c bioconda"
        log_error "  Or in a separate env: conda create -n umi_tools -c bioconda umi_tools python=3.11"
        ok=false
    else
        export CLINK_UMI_TOOLS="$umi_bin"
        log_info "umi_tools found: $umi_bin"
    fi

    [[ "$ok" == "true" ]]
}

# ---------------------------------------------------------------------------
# run_clink_collapse — BAM-level UMI deduplication via umi_tools dedup
#
# Args:
#   $1  input sorted BAM
#   $2  output deduplicated BAM path
#   $3  UMI length (0 = position-only; -1 = auto-detect)
#   $4  threads (default 4)
# ---------------------------------------------------------------------------
run_clink_collapse() {
    local bam_in="$1"
    local bam_out="$2"
    local umi_len="${3:--1}"
    local threads="${4:-4}"
    local clink_dir
    clink_dir=$(_clink_dir)

    log_info "Clink collapse: UMI-aware deduplication (umi_tools directional)"
    log_info "  Input:  $bam_in"
    log_info "  Output: $bam_out"

    local extra_args=""
    if [[ -n "${CLINK_UMI_TOOLS:-}" ]]; then
        extra_args="--umi-tools $CLINK_UMI_TOOLS"
    fi
    if [[ "$umi_len" -ge 0 ]] 2>/dev/null; then
        extra_args="$extra_args --umi-len $umi_len"
    fi
    if [[ "${CLINK_MULTI_MAP:-false}" == "true" ]]; then
        extra_args="$extra_args --multi-map"
    fi

    _clink_exec python3 "$clink_dir/collapse.py" \
        --bam     "$bam_in" \
        --out     "$bam_out" \
        --threads "$threads" \
        $extra_args

    if [[ $? -ne 0 ]] || [[ ! -s "$bam_out" ]]; then
        log_error "Clink collapse failed. Check log for details."
        return 1
    fi
    log_info "Clink collapse complete: $bam_out"
}

# ---------------------------------------------------------------------------
# run_clink_pileup — single BAM scan → compressed NPZ
#
# Args:
#   $1  deduplicated BAM
#   $2  output .npz path
#   $3  threads (default 1; passed to pileup.py --threads for chromosome-level parallelism)
# ---------------------------------------------------------------------------
run_clink_pileup() {
    local bam_in="$1"
    local npz_out="$2"
    local threads="${3:-1}"
    local clink_dir
    clink_dir=$(_clink_dir)

    # Honour --no-chr-filter here too. pileup.py applies its OWN canonical-chromosome
    # filter (is_standard_chrom), independent of the BAM-level filter, so without this
    # a scaffold-level assembly scans zero chromosomes and produces an empty .npz.
    local extra=""
    [[ "${FILTER_CHR:-true}" != "true" ]] && extra="--all-chroms"

    # Pileup RAM scales with concurrent workers × covered positions per chromosome.
    # Group-merged BAMs are far denser than single samples, which is where this
    # OOMs first. Cap workers independently of the global -t, which mapping wants
    # set high; override with --clink-threads on a machine with more headroom.
    local pileup_threads="${CLINK_THREADS:-}"
    [[ -z "$pileup_threads" ]] && pileup_threads=$(( threads > 8 ? 8 : threads ))

    log_info "Clink pileup: scanning BAM → $npz_out (threads=$pileup_threads${extra:+ $extra})"

    _clink_exec python3 "$clink_dir/pileup.py" \
        "$bam_in" \
        --out "$npz_out" \
        --threads "$pileup_threads" \
        $extra

    if [[ $? -ne 0 ]] || [[ ! -s "$npz_out" ]]; then
        log_error "Clink pileup failed. Check log for details."
        return 1
    fi
    log_info "Clink pileup saved: $npz_out"
}

# ---------------------------------------------------------------------------
# run_clink_cits — truncation site calling from NPZ
#
# Args:
#   $1  pileup .npz
#   $2  output prefix
#   $3  min coverage (default 5)
#   $4  min fraction (default 0.05)
#   $5  FDR threshold (default 0.05)
# ---------------------------------------------------------------------------
run_clink_cits() {
    local npz_in="$1"
    local prefix="$2"
    local min_cov="${3:-5}"
    local min_frac="${4:-0.05}"
    local fdr="${5:-0.05}"
    local clink_dir
    clink_dir=$(_clink_dir)

    log_info "Clink CITS: truncation site calling"

    _clink_exec python3 "$clink_dir/cits.py" \
        --pileup  "$npz_in" \
        --prefix  "$prefix" \
        --min-cov "$min_cov" \
        --min-frac "$min_frac" \
        --fdr     "$fdr"

    if [[ $? -ne 0 ]]; then
        log_error "Clink CITS failed. Check log for details."
        return 1
    fi

    local out_bed="${prefix}_truncations.bed"
    local n=0
    [[ -f "$out_bed" ]] && n=$(grep -c '' "$out_bed" 2>/dev/null || echo 0)
    log_info "Clink CITS complete: $(( n > 0 ? n - 1 : 0 )) significant sites → $out_bed"
}

# ---------------------------------------------------------------------------
# run_crosslink_bigwig — generate strand-specific crosslink-site bigWigs from BAM
#
# Extracts the 5' end (crosslink position) of each deduplicated read, separated
# by strand, and converts to bigWig format. Suitable as per-replicate input for
# tools such as BindingSiteFinder that require crosslink-count coverage tracks.
#
# Convention (matches CLIPittyClip/CTK):
#   + strand read: crosslink = read start (leftmost mapped base)
#   - strand read: crosslink = read end   (rightmost mapped base)
#
# Args:
#   $1  input BAM (sorted, deduplicated)
#   $2  output directory
#   $3  sample name (used as file prefix)
#   $4  chrom.sizes file
# ---------------------------------------------------------------------------
run_crosslink_bigwig() {
    local bam_in="$1"
    local out_dir="$2"
    local sample_name="$3"
    local chrom_sizes="$4"

    mkdir -p "$out_dir"

    if ! command -v bedGraphToBigWig &>/dev/null; then
        log_warning "bedGraphToBigWig not found — skipping crosslink bigWig for $sample_name"
        log_warning "Install with: conda install -c bioconda ucsc-bedgraphtobigwig"
        return 0
    fi

    local tmp_xl
    tmp_xl=$(mktemp /tmp/${sample_name}_xl_XXXXXX.bed)
    local pos_bg="$out_dir/${sample_name}_xl_pos.bedgraph"
    local neg_bg="$out_dir/${sample_name}_xl_neg.bedgraph"
    local pos_bw="$out_dir/${sample_name}_xl_pos.bw"
    local neg_bw="$out_dir/${sample_name}_xl_neg.bw"

    log_info "Crosslink bigWig: extracting 5' crosslink positions for $sample_name"

    # Extract 5' crosslink position per read, preserve strand
    bedtools bamtobed -i "$bam_in" 2>/dev/null \
      | awk 'BEGIN{OFS="\t"} $6=="+" {print $1,$2,$2+1,".",1,"+"} $6=="-" {print $1,$3-1,$3,".",1,"-"}' \
      | sort -k1,1 -k2,2n > "$tmp_xl"

    # Plus strand → bedgraph → bigWig
    awk 'BEGIN{OFS="\t"} $6=="+"' "$tmp_xl" | cut -f1-3,5 \
      | bedtools genomecov -i - -g "$chrom_sizes" -bg \
      | sort -k1,1 -k2,2n > "$pos_bg"
    bedGraphToBigWig "$pos_bg" "$chrom_sizes" "$pos_bw" 2>/dev/null

    # Minus strand → bedgraph → bigWig
    awk 'BEGIN{OFS="\t"} $6=="-"' "$tmp_xl" | cut -f1-3,5 \
      | bedtools genomecov -i - -g "$chrom_sizes" -bg \
      | sort -k1,1 -k2,2n > "$neg_bg"
    bedGraphToBigWig "$neg_bg" "$chrom_sizes" "$neg_bw" 2>/dev/null

    rm -f "$tmp_xl" "$pos_bg" "$neg_bg"

    if [[ -s "$pos_bw" && -s "$neg_bw" ]]; then
        log_info "Crosslink bigWig complete → $pos_bw  $neg_bw"
    else
        log_warning "Crosslink bigWig: output empty for $sample_name — check BAM and chrom.sizes"
    fi
}

# ---------------------------------------------------------------------------
# run_clink_extract_crosslinks — export all crosslink positions from pileup NPZ
#
# Writes a BED6 of every position with truncations >= min_truncations (default 1),
# with no significance filtering. Required by tools such as PEKA.
#
# Args:
#   $1  pileup .npz
#   $2  output prefix
#   $3  min truncations (default 1)
# ---------------------------------------------------------------------------
run_clink_extract_crosslinks() {
    local npz_in="$1"
    local prefix="$2"
    local min_trunc="${3:-1}"
    local clink_dir
    clink_dir=$(_clink_dir)

    log_info "Clink extract_crosslinks: exporting all crosslink positions"

    _clink_exec python3 "$clink_dir/extract_crosslinks.py" \
        --pileup           "$npz_in" \
        --prefix           "$prefix" \
        --min-truncations  "$min_trunc"

    if [[ $? -ne 0 ]]; then
        log_error "Clink extract_crosslinks failed. Check log for details."
        return 1
    fi

    local out_bed="${prefix}_all_crosslinks.bed"
    local n=0
    [[ -f "$out_bed" ]] && n=$(grep -c '' "$out_bed" 2>/dev/null || echo 0)
    log_info "Clink extract_crosslinks complete: ${n} sites → $out_bed"
}

# ---------------------------------------------------------------------------
# run_clink_cims — deletion + substitution site calling from NPZ
#
# Args:
#   $1  pileup .npz
#   $2  output prefix
#   $3  min coverage (default 5)
#   $4  min fraction (default 0.05)
#   $5  FDR threshold (default 0.05)
#   $6  sub-types to output (e.g. "TC" for PAR-CLIP; "" = all)
#   $7  no-subs flag: "true" = deletions only
# ---------------------------------------------------------------------------
run_clink_cims() {
    local npz_in="$1"
    local prefix="$2"
    local min_cov="${3:-5}"
    local min_frac="${4:-0.05}"
    local fdr="${5:-0.05}"
    local sub_types="${6:-}"
    local no_subs="${7:-false}"
    local clink_dir
    clink_dir=$(_clink_dir)

    log_info "Clink CIMS: deletion + substitution site calling"

    local extra_args=""
    [[ "$no_subs" == "true" ]]   && extra_args="$extra_args --no-subs"
    [[ -n "$sub_types" ]]        && extra_args="$extra_args --sub-types $sub_types"

    _clink_exec python3 "$clink_dir/cims.py" \
        --pileup   "$npz_in" \
        --prefix   "$prefix" \
        --min-cov  "$min_cov" \
        --min-frac "$min_frac" \
        --fdr      "$fdr" \
        $extra_args

    if [[ $? -ne 0 ]]; then
        log_error "Clink CIMS failed. Check log for details."
        return 1
    fi
    log_info "Clink CIMS complete → ${prefix}_deletions.bed + substitution beds"
}

# ---------------------------------------------------------------------------
# run_clink_full — orchestrates the full Clink sub-pipeline for one sample
#
# Args:
#   $1  input sorted BAM (from STAR/Bowtie2)
#   $2  output directory  (e.g. 6_Clink/{sample}/)
#   $3  sample name
#   $4  UMI length (-1 = auto)
#   $5  threads
#   $6  run_cits  "true"|"false"
#   $7  run_cims  "true"|"false"
#   $8  min coverage
#   $9  min fraction
#   $10 FDR threshold
# ---------------------------------------------------------------------------
run_clink_full() {
    local bam_in="$1"
    local out_dir="$2"
    local sample_name="$3"
    local umi_len="${4:--1}"
    local threads="${5:-4}"
    local run_cits="${6:-true}"
    local run_cims="${7:-true}"
    local min_cov="${8:-5}"
    local min_frac="${9:-0.05}"
    local fdr="${10:-0.05}"
    local prebuilt_dedup="${11:-}"  # optional: pre-existing dedup BAM from early Clink-only path

    mkdir -p "$out_dir"

    local dedup_bam="${out_dir}/${sample_name}_dedup.bam"
    local npz="${out_dir}/${sample_name}_pileup.npz"
    local prefix="${out_dir}/${sample_name}"

    # Collapse step: skip if dedup BAM was already built in the early Clink-only path
    if [[ -n "$prebuilt_dedup" ]] && [[ -f "$prebuilt_dedup" ]]; then
        log_info "Clink collapse: reusing pre-built dedup BAM: $prebuilt_dedup"
        dedup_bam="$prebuilt_dedup"
    else
        update_status "Clink collapse"
        run_clink_collapse "$bam_in" "$dedup_bam" "$umi_len" "$threads" || return 1
    fi

    update_status "Clink pileup"
    run_clink_pileup "$dedup_bam" "$npz" "$threads" || return 1

    update_status "Clink crosslinks"
    run_clink_extract_crosslinks "$npz" "$prefix" || true

    if [[ "$run_cits" == "true" ]]; then
        update_status "Clink CITS"
        run_clink_cits "$npz" "$prefix" "$min_cov" "$min_frac" "$fdr" || true
    fi

    if [[ "$run_cims" == "true" ]]; then
        update_status "Clink CIMS"
        run_clink_cims "$npz" "$prefix" "$min_cov" "$min_frac" "$fdr" || true
    fi

    # Split collapsed BED for this Clink output folder. It is not used for
    # HOMER peaks: those come from the tag BED (make_tag_bed) built in
    # CLIPittyClip.sh / MAPittyMap.sh.
    update_status "Clink BED"
    local collapsed_bed="${out_dir}/${sample_name}_collapsed.bed"
    bedtools bamtobed -i "$dedup_bam" -split 2>/dev/null \
        | sort -k1,1 -k2,2n > "$collapsed_bed"
    if [[ -s "$collapsed_bed" ]]; then
        log_info "Clink collapsed BED: $collapsed_bed"
    else
        log_warning "Clink: bedtools bamtobed produced empty BED — peak calling may be affected"
    fi

    update_status_done
    log_info "Clink full pipeline complete for $sample_name"
    echo "$collapsed_bed"   # Return path for caller to use in peak calling
}

# ---------------------------------------------------------------------------
# run_group_clink_analysis — grouped Clink CITS/CIMS (--group-xlsite)
#
# Merges per-sample dedup BAMs by group, then runs pileup → CITS/CIMS on the
# merged BAM.  Mirrors run_group_ctk_analysis but for the Clink sub-pipeline.
#
# Args:
#   $1  groups_file         — same groups.txt used by CTK/bedgraph
#   $2  clink_output_root   — e.g. OUTPUT_ROOT/5_Clink  or  OUTPUT_ROOT/6_Clink
#                             (per-sample sub-dirs live here after aggregation)
#   $3  threads             (default 4)
#   $4  run_cits            "true"|"false"
#   $5  run_cims            "true"|"false"
#   $6  min_coverage        (default 5)
#   $7  min_fraction        (default 0.05)
#   $8  fdr                 (default 0.05)
# ---------------------------------------------------------------------------
run_group_clink_analysis() {
    local groups_file="$1"
    local clink_output_root="$2"
    local threads="${3:-4}"
    local run_cits="${4:-true}"
    local run_cims="${5:-true}"
    local min_cov="${6:-5}"
    local min_frac="${7:-0.05}"
    local fdr="${8:-0.05}"

    console_msg "\n[GROUP CLINK ANALYSIS]"

    # --- Parse groups file → sample→group map ---
    local groups_map
    groups_map=$(mktemp)
    parse_groups_file "$groups_file" "$groups_map"

    # --- Scan clink_output_root for per-sample dirs; skip GROUP_* dirs ---
    local group_samples_file
    group_samples_file=$(mktemp)

    for sample_dir in "$clink_output_root"/*/; do
        [[ ! -d "$sample_dir" ]] && continue
        local sample_name
        sample_name="$(basename "$sample_dir")"
        # Skip group output dirs from this (or a previous) run
        [[ "$sample_name" == GROUP_* ]] && continue   # unquoted RHS = glob pattern in [[ ]]

        local group
        group=$(grep -w "^${sample_name}" "$groups_map" 2>/dev/null | cut -f2)
        if [[ -z "$group" ]]; then
            group="$sample_name"
            log_info "Clink group: '$sample_name' not in groups file → treated as individual"
        fi
        printf "%s\t%s\n" "$group" "$sample_name" >> "$group_samples_file"
    done

    if [[ ! -s "$group_samples_file" ]]; then
        log_warning "Clink group analysis: no sample directories found in $clink_output_root"
        rm -f "$groups_map" "$group_samples_file"
        return 0
    fi

    local unique_groups
    unique_groups=$(cut -f1 "$group_samples_file" | sort -u)

    for group in $unique_groups; do
        local samples
        samples=$(grep -w "^${group}" "$group_samples_file" | cut -f2 | tr '\n' ' ')
        local sample_count
        sample_count=$(echo $samples | wc -w | tr -d ' ')

        printf "  > %s (%d sample%s): " \
            "$group" "$sample_count" "$([[ $sample_count -eq 1 ]] && echo '' || echo 's')"

        local group_dir="$clink_output_root/GROUP_${group}"
        mkdir -p "$group_dir"

        # --- Collect per-sample dedup BAMs ---
        local bam_inputs=()
        for sample in $samples; do
            local bam="$clink_output_root/${sample}/${sample}_dedup.bam"
            if [[ -f "$bam" ]]; then
                bam_inputs+=("$bam")
                log_info "  Clink group $group: adding $bam"
            else
                log_warning "  Clink group $group: dedup BAM not found for $sample ($bam)"
            fi
        done

        if [[ ${#bam_inputs[@]} -eq 0 ]]; then
            log_warning "Clink group $group: no dedup BAMs found — skipping"
            printf "SKIPPED (no BAMs)\n"
            continue
        fi

        # --- Merge BAMs (or symlink if only one sample) ---
        local merged_bam="$group_dir/${group}_merged_dedup.bam"
        if [[ ${#bam_inputs[@]} -eq 1 ]]; then
            cp "${bam_inputs[0]}" "$merged_bam"
        else
            update_status "Clink group $group merge"
            samtools merge -f -@ "$threads" "$merged_bam" "${bam_inputs[@]}" \
                2>>"${LOG_FILE:-/dev/null}"
        fi

        if [[ ! -s "$merged_bam" ]]; then
            log_error "Clink group $group: BAM merge failed → $merged_bam"
            printf "FAILED\n"
            continue
        fi

        # Index merged BAM (required by pileup.py)
        samtools index "$merged_bam" 2>>"${LOG_FILE:-/dev/null}"

        # --- Pileup ---
        local npz="$group_dir/${group}_pileup.npz"
        update_status "Clink group $group pileup"
        if ! run_clink_pileup "$merged_bam" "$npz" "$threads"; then
            log_error "Clink group $group: pileup failed"
            printf "FAILED\n"
            continue
        fi

        local prefix="$group_dir/${group}"

        # --- All crosslinks (unfiltered, for PEKA and similar tools) ---
        update_status "Clink group $group crosslinks"
        run_clink_extract_crosslinks "$npz" "$prefix" || true

        # --- CITS ---
        if [[ "$run_cits" == "true" ]]; then
            update_status "Clink group $group CITS"
            run_clink_cits "$npz" "$prefix" "$min_cov" "$min_frac" "$fdr" || true
        fi

        # --- CIMS ---
        if [[ "$run_cims" == "true" ]]; then
            update_status "Clink group $group CIMS"
            run_clink_cims "$npz" "$prefix" "$min_cov" "$min_frac" "$fdr" || true
        fi

        update_status_done
        log_info "Clink group $group complete → $group_dir"
    done

    rm -f "$groups_map" "$group_samples_file"
}

# =============================================================================
# --report-abundant-rna: opt-in, post-alignment, NON-DESTRUCTIVE reporting of
# what fraction of reads land on abundant ncRNA classes (rRNA, tRNA, snRNA,
# snoRNA, miRNA, vault RNA, Y RNA, other ncRNA) plus any user-defined custom
# regions (e.g. histone genes). Distinct from --filter-repeat, which removes
# reads pre-alignment for mapping-accuracy reasons (rDNA is poorly assembled
# in most reference genomes, so post-alignment unique-mapping filtering alone
# can't catch it) — this never removes anything from the pipeline's output,
# it only measures and reports, per sample and per group, leaving
# interpretation (real biology vs. nonspecific background) to the user.
#
# Categories are named "abundant ncRNA", not "repeat RNA" — snRNA/snoRNA/
# miRNA/vault RNA/Y RNA are mostly single/low-copy genes, not genomically
# repetitive; what makes them candidate sinks is cellular abundance, not
# copy number. Only rRNA/tRNA are genuinely repetitive (why --filter-repeat
# targets exactly those two, historically, plus TEs).
# =============================================================================

# Ensembl GTF chromosome names ("1", "MT") -> UCSC-style ("chr1", "chrM"),
# matching what the pipeline's own BAM/BED output already uses. Plain
# bash/awk equivalent of GenomicRanges::seqlevelsStyle<- used elsewhere.
_abundant_rna_to_ucsc_chr() {
    awk -F'\t' -v OFS='\t' '{
        c=$1
        if (c=="MT") c="chrM"
        else if (c !~ /^chr/) c="chr" c
        $1=c
        print
    }'
}

# Reads GTF lines from stdin, outputs: chr  start0  end  gene_id  gene_name  strand
_abundant_rna_extract_genes() {
    awk -F'\t' -v OFS='\t' '$3=="gene"{
        s=$9
        gid=s; sub(/^.*gene_id "/,"",gid); sub(/".*$/,"",gid)
        gn=gid
        if (s ~ /gene_name "/) { gn=s; sub(/^.*gene_name "/,"",gn); sub(/".*$/,"",gn) }
        print $1, $4-1, $5, gid, gn, $7
    }'
}

# _abundant_rna_build_sinks GTF RMSK CATEGORY_CSV CUSTOM_SPEC OUT_DIR [TRNA_BED]
# Builds one sink_<category>.bed per requested category (built-in + custom)
# into OUT_DIR. Cheap (~15s total for all 8 built-in categories) — safe to
# call once per run rather than caching across runs. If TRNA_BED is given
# (e.g. a GtRNAdb genomic-coordinate BED), it's used as-is for the tRNA
# category instead of extracting repClass==tRNA from RMSK.
_abundant_rna_build_sinks() {
    local gtf="$1" rmsk="$2" cat_csv="$3" custom_spec="$4" out_dir="$5" trna_bed="${6:-}"
    mkdir -p "$out_dir"
    [[ "$cat_csv" == "all" || -z "$cat_csv" ]] && cat_csv="rRNA,tRNA,snRNA,snoRNA,miRNA,vault_RNA,YRNA,other_ncRNA"

    local gtf_plain="$out_dir/_gtf_plain.gtf"
    if [[ ! -s "$gtf_plain" ]]; then
        gzcat "$gtf" > "$gtf_plain" 2>/dev/null || cat "$gtf" > "$gtf_plain"
    fi

    local gene_bed="$out_dir/_all_genes.bed"
    if [[ ! -s "$gene_bed" ]]; then
        _abundant_rna_extract_genes < "$gtf_plain" > "$gene_bed"
    fi

    IFS=',' read -ra cats <<< "$cat_csv"
    for cat in "${cats[@]}"; do
        case "$cat" in
            rRNA)
                { grep -F 'gene_biotype "rRNA";' "$gtf_plain"; grep -F 'gene_biotype "Mt_rRNA";' "$gtf_plain"; } \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_rRNA.bed"
                ;;
            tRNA)
                if [[ -n "$trna_bed" && -f "$trna_bed" ]]; then
                    sort -k1,1 -k2,2n "$trna_bed" > "$out_dir/sink_tRNA.bed"
                elif [[ -n "$rmsk" && -f "$rmsk" ]]; then
                    awk -F'\t' -v OFS='\t' 'NR>1 && $12=="tRNA" { s=$10; if(s=="C")s="-"; print $6,$7,$8,$11,".",s }' "$rmsk" \
                        | sort -k1,1 -k2,2n > "$out_dir/sink_tRNA.bed"
                fi
                grep -F 'gene_biotype "Mt_tRNA";' "$gtf_plain" \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr >> "$out_dir/sink_tRNA.bed"
                sort -k1,1 -k2,2n -o "$out_dir/sink_tRNA.bed" "$out_dir/sink_tRNA.bed"
                ;;
            snRNA)
                grep -F 'gene_biotype "snRNA";' "$gtf_plain" \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_snRNA.bed"
                ;;
            snoRNA)
                { grep -F 'gene_biotype "snoRNA";' "$gtf_plain"; grep -F 'gene_biotype "scaRNA";' "$gtf_plain"; } \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_snoRNA.bed"
                ;;
            miRNA)
                grep -F 'gene_biotype "miRNA";' "$gtf_plain" \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_miRNA.bed"
                ;;
            vault_RNA)
                grep -F 'gene_biotype "vault_RNA";' "$gtf_plain" \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_vault_RNA.bed"
                ;;
            YRNA)
                grep -F 'gene_biotype "misc_RNA";' "$gtf_plain" \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' '$5 ~ /^RNY[0-9P]/' \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_YRNA.bed"
                ;;
            other_ncRNA)
                { grep -F 'gene_biotype "misc_RNA";' "$gtf_plain"; grep -F 'gene_biotype "sRNA";' "$gtf_plain"; } \
                    | _abundant_rna_extract_genes \
                    | awk -F'\t' '$5 !~ /^RNY[0-9P]/' \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_other_ncRNA.bed"
                ;;
            *)
                log_warning "--report-abundant-rna: unknown category '$cat', skipping"
                ;;
        esac
    done

    # Custom regions: name:path[,name2:path2...], BED used as-is, GTF gene bodies extracted
    if [[ -n "$custom_spec" ]]; then
        IFS=',' read -ra pairs <<< "$custom_spec"
        for pair in "${pairs[@]}"; do
            local cname="${pair%%:*}" cpath="${pair#*:}"
            if [[ ! -f "$cpath" ]]; then
                log_warning "--report-abundant-rna-custom: file not found for '$cname': $cpath"
                continue
            fi
            if [[ "$cpath" == *.gtf.gz || "$cpath" == *.gtf ]]; then
                local cplain="$out_dir/_custom_${cname}.gtf"
                gzcat "$cpath" > "$cplain" 2>/dev/null || cat "$cpath" > "$cplain"
                _abundant_rna_extract_genes < "$cplain" \
                    | awk -F'\t' -v OFS='\t' '{print $1,$2,$3,$4,".",$6}' \
                    | _abundant_rna_to_ucsc_chr | sort -k1,1 -k2,2n > "$out_dir/sink_custom_${cname}.bed"
                rm -f "$cplain"
            else
                if ! awk -F'\t' '$2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ { bad=1 } END{ exit !bad }' "$cpath"; then
                    sort -k1,1 -k2,2n "$cpath" > "$out_dir/sink_custom_${cname}.bed"
                else
                    log_warning "--report-abundant-rna-custom: '$cname' ($cpath) doesn't look like a BED (columns 2/3 must be numeric start/end) — skipping. Pass a BED or GTF, not a gene list."
                fi
            fi
        done
    fi

    rm -f "$gtf_plain" "$gene_bed"
}

# _abundant_rna_measure INPUT_BED SINK_DIR OUT_TSV LABEL LEVEL
# Appends one row per sink_*.bed found in SINK_DIR. LEVEL = "sample" or "group".
# Raw-read counts are recovered from the #count# field CLIPittyClip's FASTQ-
# level collapse step writes into every read name (same convention the
# NormedTC recovery elsewhere in this project relies on) — this is what
# distinguishes "many unique molecules" from "one molecule PCR-amplified
# many times", which peak-level or even unique-molecule-level counts alone
# cannot see.
_abundant_rna_measure() {
    local input_bed="$1" sink_dir="$2" out_tsv="$3" label="$4" level="$5"
    [[ -s "$input_bed" ]] || return 0

    local sorted
    sorted=$(mktemp)
    sort -k1,1 -k2,2n "$input_bed" > "$sorted"

    local n_unique_total n_raw_total
    n_unique_total=$(wc -l < "$sorted" | tr -d ' ')
    n_raw_total=$(awk -F'#' '{n=split($0,a,"#"); print (n>=2)?a[2]:1}' "$sorted" | awk '{s+=$1} END{print s+0}')

    local sink_bed cat hit_bed n_unique_hit n_raw_hit pct_unique pct_raw
    for sink_bed in "$sink_dir"/sink_*.bed; do
        [[ -f "$sink_bed" ]] || continue
        cat=$(basename "$sink_bed" .bed); cat="${cat#sink_}"

        hit_bed=$(mktemp)
        bedtools intersect -a "$sorted" -b "$sink_bed" -u > "$hit_bed" 2>/dev/null

        n_unique_hit=$(wc -l < "$hit_bed" | tr -d ' ')
        n_raw_hit=$(awk -F'#' '{n=split($0,a,"#"); print (n>=2)?a[2]:1}' "$hit_bed" | awk '{s+=$1} END{print s+0}')
        pct_unique=$(awk -v h="$n_unique_hit" -v t="$n_unique_total" 'BEGIN{ if(t>0) printf "%.4f", 100*h/t; else print "NA" }')
        pct_raw=$(awk -v h="$n_raw_hit" -v t="$n_raw_total" 'BEGIN{ if(t>0) printf "%.4f", 100*h/t; else print "NA" }')

        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
            "$level" "$label" "$cat" "$n_unique_total" "$n_unique_hit" "$pct_unique" "$n_raw_total" "$n_raw_hit" "$pct_raw" >> "$out_tsv"
        rm -f "$hit_bed"
    done
    rm -f "$sorted"
}

# run_abundant_rna_sample_report COLLAPSED_BED SINK_DIR OUT_TSV SAMPLE_NAME
# Called once per sample, right after that sample's collapsed BED is
# produced (works identically in single-file and batch/child mode, since
# both paths go through the same per-sample code).
run_abundant_rna_sample_report() {
    local collapsed_bed="$1" sink_dir="$2" out_tsv="$3" sample_name="$4"
    if [[ ! -f "$out_tsv" ]]; then
        printf "level\tlabel\tcategory\tn_unique_total\tn_unique_hit\tpct_unique\tn_raw_total\tn_raw_hit\tpct_raw\n" > "$out_tsv"
    fi
    log_info "Abundant-RNA report: measuring sample $sample_name"
    _abundant_rna_measure "$collapsed_bed" "$sink_dir" "$out_tsv" "$sample_name" "sample"
}

# run_abundant_rna_group_report GROUPS_FILE BED_DIR SINK_DIR OUT_TSV
# Called once in the parent process after all samples are processed, pooling
# each group's per-sample collapsed BEDs (same group/sample matching pattern
# run_combined_bedgraph already uses) — this is what makes the SMI-vs-IP
# (or any other grouping) comparison possible, not just per-sample numbers.
run_abundant_rna_group_report() {
    local groups_file="$1" bed_dir="$2" sink_dir="$3" out_tsv="$4"
    [[ -n "$groups_file" && -f "$groups_file" ]] || return 0
    if [[ ! -f "$out_tsv" ]]; then
        printf "level\tlabel\tcategory\tn_unique_total\tn_unique_hit\tpct_unique\tn_raw_total\tn_raw_hit\tpct_raw\n" > "$out_tsv"
    fi

    local groups group samples pooled f
    groups=$(awk '{gsub(/^[ \t]+|[ \t]+$/,"",$2); print $2}' "$groups_file" | sort -u)
    for group in $groups; do
        log_info "Abundant-RNA report: pooling group $group"
        samples=$(awk -v g="$group" '{gsub(/^[ \t]+|[ \t]+$/,"",$1); gsub(/^[ \t]+|[ \t]+$/,"",$2)} $2==g {print $1}' "$groups_file")
        pooled=$(mktemp)
        for s in $samples; do
            f="$bed_dir/${s}.bed"
            [[ -f "$f" ]] || f="$bed_dir/${s}_collapsed.bed"
            [[ -f "$f" ]] && cat "$f" >> "$pooled"
        done
        if [[ -s "$pooled" ]]; then
            _abundant_rna_measure "$pooled" "$sink_dir" "$out_tsv" "$group" "group"
        else
            log_warning "Abundant-RNA report: no collapsed BED files found for group $group"
        fi
        rm -f "$pooled"
    done
}

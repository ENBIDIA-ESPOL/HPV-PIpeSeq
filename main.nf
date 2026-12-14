nextflow.enable.dsl=2

/*
========================================================================================
    HPV GENOMIC QUALITY CONTROL & GENOTYPING PIPELINE
========================================================================================
*/

/*
========================================================================================
    SAMPLE SHEET  (single parsing implementation the report receives the result)
========================================================================================
    Required columns (exact name, case-insensitive):
        barcode    -> barcode01, barcode1, BC01 ... (normalized by number)
        alias      -> sample / patient ID (any character allowed)
        type       -> sample | pos | neg
    Auto-detected separator: comma, semicolon, or tab.
*/

def normBarcode(String s) {
    def t = s.toString().trim().toLowerCase()
    def m = (t =~ /^\D*0*(\d+)$/)
    return m.matches() ? "bc" + (m.group(1) as Integer) : t
}

// ID safe for filenames, shell commands and sed: only [A-Za-z0-9._-]
// ("/" and "&" -> "_"). The original name is kept in the manifest for the report.
def safeId(String s) {
    def t = s.trim().replaceAll(/[^A-Za-z0-9._-]/, '_')
    return (t.startsWith('-') || t.startsWith('.')) ? ("_" + t) : t
}

// Barcode of a FASTQ: first its folder name, then the file name
def bcOf(f) {
    def m1 = (f.parent.name =~ /(?i)barcode\d+/)
    if( m1.find() ) return m1.group()
    def m2 = (f.name =~ /(?i)barcode\d+/)
    if( m2.find() ) return m2.group()
    return f.parent.name
}

// Strips whitespace and surrounding quotes from a CSV cell
def cleanCell(String s) {
    return s.trim().replaceAll('^"|"$', '').trim()
}

// Cell i of a row (empty if the row is shorter than the header)
def cellAt(List cols, int i) {
    return i < cols.size() ? cols[i] : ''
}

def loadSampleSheet(String sheet_path) {
    def f     = file(sheet_path, checkIfExists: true)
    def lines = f.text.replace('\uFEFF', '').readLines().findAll { it.trim() }
    if( lines.size() < 2 )
        error "Sample sheet '${sheet_path}' is empty or has no data rows."

    def sep    = lines[0].contains('\t') ? '\t' : (lines[0].contains(';') ? ';' : ',')
    def header = lines[0].split(sep, -1).collect { cleanCell(it).toLowerCase() }

    def idx = [:]
    ['barcode', 'alias', 'type'].each { col ->
        if( !header.contains(col) )
            error "The sample sheet must have the columns barcode, alias and type. Columns found: ${header.join(', ')}"
        idx[col] = header.indexOf(col)
    }

    def rows = []
    lines.drop(1).eachWithIndex { line, i ->
        def cols = line.split(sep, -1).collect { cleanCell(it) }
        def bc   = cellAt(cols, idx.barcode)
        def sid  = cellAt(cols, idx.alias).replaceAll(/[\t\r\n]+/, ' ')
        def typ  = cellAt(cols, idx.type).toLowerCase()
        if( !bc || !sid || !typ )
            error "Sample sheet, line ${i + 2}: barcode, alias and type are required."
        if( !(typ in ['sample', 'pos', 'neg']) )
            error "Sample sheet, line ${i + 2}: type='${typ}' is not valid. Allowed values: sample, pos, neg."
        rows << [barcode: bc, key: normBarcode(bc), alias: sid, safe_id: safeId(sid), type: typ]
    }

    def dupBarcodes = rows.groupBy { it.key }.findAll { k, v -> v.size() > 1 }
    if( dupBarcodes )
        error "Duplicate barcodes in the sample sheet: ${dupBarcodes.collect { k, v -> v*.barcode.join(' / ') }.join('; ')}"

    rows.groupBy { it.safe_id }.each { sid, grp ->
        if( grp*.alias.unique().size() > 1 )
            error "Aliases ${grp*.alias.unique()} produce the same safe name '${sid}'. Rename them so they can be told apart."
        if( grp*.type.unique().size() > 1 )
            error "Alias '${grp[0].alias}' appears with more than one type (${grp*.type.unique().join(', ')})."
        if( grp.size() > 1 )
            log.warn "Alias '${grp[0].alias}' is in ${grp.size()} barcodes (${grp*.barcode.join(', ')}); its reads will be merged."
    }
    return rows
}

/*
========================================================================================
    PROCESSES
========================================================================================
    Containers are assigned per process in nextflow.config (withName).
*/

process CONCAT_FASTQS {

    tag "Merging ${alias}"

    input:
    tuple val(alias), path(fastqs)

    output:
    tuple val(alias), path("${alias}_merged.fastq.gz"), emit: merged_fastq
    path "${alias}_stage_raw.count", emit: stage_raw

    script:
    """
    # A truncated/corrupt .gz must stop the run: otherwise it looks like "0 reads" and the
    # sample would be reported as negative. Zero-byte files are skipped (nothing to test).
    for f in ${fastqs}; do
        if [ -s "\$f" ]; then
            gzip -t "\$f" || { echo "[ERROR] ${alias}: corrupt or truncated gzip file: \$f" >&2; exit 1; }
        fi
    done

    cat ${fastqs} > "${alias}_merged.fastq.gz"
    N_RAW=\$(( \$( (gzip -dc "${alias}_merged.fastq.gz" 2>/dev/null || true) | wc -l ) / 4 ))
    printf "%s\\t%s\\n" "${alias}" "\$N_RAW" > "${alias}_stage_raw.count"
    """
}

process DETECT_MEDAKA_MODEL {

    tag "Detecting Medaka model"

    input:
    path any_fastq

    output:
    stdout emit: model_name
    path "medaka_model_detection.tsv", emit: detection_info

    script:
    """
    #!/bin/bash

    # 1. Extract the basecall_model_version_id string from the header
    RAW_MODEL=\$(gzip -dc ${any_fastq} | head -n 4 | \\
        grep -o 'basecall_model_version_id=[^ ]*' | \\
        cut -d'=' -f2 | \\
        head -n 1)

    # 2. Normalize syntax
    CLEAN_KEY=\$(echo "\$RAW_MODEL" | \\
        sed -E 's/^dna_//; s/@/_/; s/r10\\.4\\.1/r1041/; s/e8\\.2/e82/')

    # 3. Get available models
    medaka tools list_models | \\
        sed 's/Available: //' | \\
        tr ',' '\\n' | \\
        tr -d ' ' > available_models.txt

    # 4. Look for an exact match (or use --medaka_model if it was given)
    MATCH=\$(grep -w "\$CLEAN_KEY" available_models.txt | head -n 1)
    MATCH_TYPE="exact"
    if [ -n "${params.medaka_model ?: ''}" ]; then
        MATCH=\$(grep -x -- "${params.medaka_model ?: ''}" available_models.txt | head -n 1)
        MATCH_TYPE="user_override"
        if [ -z "\$MATCH" ]; then
            echo "[ERROR] --medaka_model '${params.medaka_model ?: ''}' is not an available Medaka model." >&2
            exit 1
        fi
    fi

    # 5. Look for a compatible model if there is no exact match
    if [ -z "\$MATCH" ] && [ "\$MATCH_TYPE" != "user_override" ]; then
        BASE_PREFIX=\$(echo "\$CLEAN_KEY" | \\
            sed -E 's/_v[0-9].*//')
        MATCH=\$(grep "^\${BASE_PREFIX}" available_models.txt | \\
            grep -v 'variant' | \\
            grep -v 'dwells' | \\
            tail -n 1)
        MATCH_TYPE="by_prefix"
    fi

    # 6. No silent fallback: a wrong Medaka model degrades the consensus without any error
    if [ -n "\$MATCH" ]; then
        FINAL_MODEL="\$MATCH"
    else
        echo "[ERROR] No Medaka model could be matched to the FASTQ header (raw='\${RAW_MODEL:-empty}', key='\${CLEAN_KEY:-empty}')." >&2
        echo "        Pass it explicitly with --medaka_model <name>. Available models are in available_models.txt." >&2
        exit 1
    fi

    # Full diagnostic info for the technical report (does not affect the 'model_name' output channel)
    printf "field\\tvalue\\nfinal_model\\t%s\\nmatch_type\\t%s\\nraw_header\\t%s\\nnormalized_key\\t%s\\n" \\
        "\$FINAL_MODEL" "\$MATCH_TYPE" "\${RAW_MODEL:-(empty)}" "\${CLEAN_KEY:-(empty)}" \\
        > medaka_model_detection.tsv

    echo -n "\$FINAL_MODEL"
    """
}

process INDEX_REFERENCE {

    tag "Indexing ${ref_fasta.name}"

    publishDir path: { "${params.outdir}/reference_used" }, mode: 'copy', pattern: 'ref_names.tsv'

    input:
    path ref_fasta, stageAs: 'orig_ref/*'       // staged in its own folder so that a user file
                                                // called "ref.fasta" can never be overwritten

    output:
    tuple path("ref.fasta"), path("ref.fasta.fai"), emit: indexed_ref
    path "ref_names.tsv", emit: names

    script:
    """
    set -euo pipefail

    # Contig names are reduced to [A-Za-z0-9_-] (unique, case-insensitive) so any naming
    # convention works downstream.
    python3 "${projectDir}/bin/sanitize_reference.py" \\
        --fasta ${ref_fasta} \\
        --out-fasta ref.fasta \\
        --out-map ref_names.tsv

    samtools faidx ref.fasta
    """
}

process RUN_METADATA {

    tag "Capturing versions and hashes for the technical report"

    input:
    path sample_sheet
    path ref_fasta
    path primers_fasta

    output:
    path "run_metadata.tsv", emit: metadata

    script:
    """
    set +e  # a tool without '--version' must not bring down this informational process

    {
        echo -e "field\\tvalue"
        echo -e "samtools\\t\$(samtools --version 2>&1 | head -n 1)"
        echo -e "minimap2\\t\$(minimap2 --version 2>&1 | head -n 1)"
        echo -e "chopper\\t\$(chopper --version 2>&1 | head -n 1)"
        echo -e "porechop_abi\\t\$(porechop_abi --version 2>&1 | head -n 1)"
        echo -e "NanoPlot\\t\$(NanoPlot --version 2>&1 | head -n 1)"
        echo -e "medaka\\t\$(medaka --version 2>&1 | head -n 1)"
        echo -e "cutadapt\\t\$(cutadapt --version 2>&1 | head -n 1)"
        echo -e "python3\\t\$(python3 --version 2>&1 | head -n 1)"
        echo -e "md5_sample_sheet\\t\$(md5sum ${sample_sheet} 2>&1 | cut -d' ' -f1)"
        echo -e "md5_referencias\\t\$(md5sum ${ref_fasta} 2>&1 | cut -d' ' -f1)"
        echo -e "primer_trim_mode\\tcutadapt (sequences, before mapping)"
        echo -e "medaka_edge_ignored\\t20 positions at each end of the reference"
        echo -e "md5_primers_fasta\\t\$(md5sum ${primers_fasta} 2>&1 | cut -d' ' -f1)"
        echo -e "nextflow_session_id\\t${workflow.sessionId}"
        echo -e "nextflow_run_name\\t${workflow.runName}"
        echo -e "nextflow_version\\t${workflow.nextflow.version}"
        echo -e "pipeline_revision\\t${workflow.revision ?: 'N/A'}"
    } > run_metadata.tsv
    """
}

/*
----------------------------------------------------------------------------------------
    QC in four steps (one tool per process -> one container per tool):
        NANOPLOT (raw data) -> PORECHOP_ABI -> TRIM_PRIMERS_SEQ -> CHOPPER -> NANOPLOT (filtered data)
    A sample with 0 reads (e.g. a negative control) does NOT abort the run:
    each step detects it, warns about it, and leaves a valid empty FASTQ for the next steps.
----------------------------------------------------------------------------------------
*/

process NANOPLOT {

    tag "NanoPlot ${stage} ${alias}"

    publishDir path: { "${params.outdir}/${alias}" }, mode: 'copy'

    input:
    tuple val(alias), val(stage), path(fastq)

    output:
    path "NanoPlot_${alias}_${stage}", optional: true
    path "${alias}_nanostats_${stage}.txt", optional: true, emit: stats

    script:
    """
    N_READS=\$(( \$( (gzip -dc ${fastq} 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_READS" -eq 0 ]; then
        echo "[WARN] ${alias} (${stage}): 0 reads, skipping NanoPlot." >&2
    else
        # NanoPlot is informational only: if it fails (e.g. too few reads) it must not stop the pipeline
        NanoPlot \\
            --fastq ${fastq} \\
            -t ${task.cpus} \\
            -o "NanoPlot_${alias}_${stage}" \\
        || echo "[WARN] ${alias} (${stage}): NanoPlot failed (too few reads?). Continuing without plots." >&2

        # Copy with a unique name (avoids collisions when collecting NanoStats.txt from all samples/stages)
        if [ -f "NanoPlot_${alias}_${stage}/NanoStats.txt" ]; then
            cp "NanoPlot_${alias}_${stage}/NanoStats.txt" "${alias}_nanostats_${stage}.txt"
        fi
    fi
    """
}

process PORECHOP_ABI {

    tag "Adapter trimming ${alias}"

    publishDir path: { "${params.outdir}/${alias}" }, mode: 'copy', pattern: '*.log'

    input:
    tuple val(alias), path(fastq)

    output:
    tuple val(alias), path("${alias}_trimmed.fastq.gz"), emit: fastq_trimmed
    path "${alias}_porechop_abi.log"
    path "${alias}_stage_adapters.count", emit: stage_adapters

    script:
    """
    set -euo pipefail

    N_READS=\$(( \$( (gzip -dc ${fastq} 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_READS" -eq 0 ]; then
        echo "[WARN] ${alias}: 0 reads, skipping porechop_abi." | tee "${alias}_porechop_abi.log" >&2
        : | gzip > "${alias}_trimmed.fastq.gz"
    else
        porechop_abi \\
            -i ${fastq} \\
            -o "${alias}_trimmed.fastq.gz" \\
            --threads ${task.cpus} \\
            ${params.porechop_abi_opts} \\
            > "${alias}_porechop_abi.log"
    fi

    N_ADAPTERS=\$(( \$( (gzip -dc "${alias}_trimmed.fastq.gz" 2>/dev/null || true) | wc -l ) / 4 ))
    printf "%s\\t%s\\n" "${alias}" "\$N_ADAPTERS" > "${alias}_stage_adapters.count"
    """
}

process CHOPPER {

    tag "Length/quality filter ${alias}"

    publishDir path: { "${params.outdir}/${alias}" }, mode: 'copy'

    input:
    tuple val(alias), path(fastq)

    output:
    tuple val(alias), path("${alias}_V2.fastq.gz"), emit: fastq_qc
    path "${alias}_stage_filtered.count", emit: stage_filtered

    script:
    """
    set -euo pipefail

    N_IN=\$(( \$( (gzip -dc ${fastq} 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_IN" -eq 0 ]; then
        : | gzip > "${alias}_V2.fastq.gz"
    else
        chopper \\
            -i ${fastq} \\
            -q ${params.min_qual} \\
            -l ${params.min_len} \\
            --maxlength ${params.max_len} \\
            -t ${task.cpus} \\
            | gzip > "${alias}_V2.fastq.gz"
    fi

    N_OUT=\$(( \$( (gzip -dc "${alias}_V2.fastq.gz" 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_OUT" -eq 0 ]; then
        echo "[WARN] ${alias}: 0 reads after filtering (Q>=${params.min_qual}, ${params.min_len}-${params.max_len} bp)." >&2
    fi

    printf "%s\\t%s\\n" "${alias}" "\$N_OUT" > "${alias}_stage_filtered.count"
    """
}

process TRIM_PRIMERS_SEQ {

    tag "Primer trimming (sequence) ${alias}"

    publishDir path: { "${params.outdir}/${alias}" }, mode: 'copy', pattern: '*.{log,json}'

    input:
    tuple val(alias), path(fastq)
    path primers_fasta

    output:
    tuple val(alias), path("${alias}_primertrimmed.fastq.gz"), emit: fastq_trimmed
    path "${alias}_cutadapt.log", optional: true
    path "${alias}_cutadapt.json", optional: true, emit: json

    script:
    def anchored  = params.primer_anchored ? "1" : "0"
    def discard   = params.primer_discard_untrimmed ? "--discard-untrimmed" : ""
    """
    set -euo pipefail

    # 1. Build the 5' set (every primer as written) and the 3' set (reverse complement of
    #    every primer). Reads come from both strands, so each end can carry any of the primers.
    #    IUPAC codes (R, Y, N, ...) are kept: cutadapt matches them as wildcards.
    python3 - <<'PY'
import re, sys
comp = str.maketrans("ACGTUMRWSYKVHDBNacgtumrwsykvhdbn", "TGCAAKYWSRMBDHVNtgcaakywsrmbdhvn")
seqs = []
name, buf = None, []
for line in open("${primers_fasta}"):
    line = line.strip()
    if not line:
        continue
    if line.startswith(">"):
        if name is not None:
            seqs.append((name, "".join(buf)))
        name, buf = re.sub(r"\\s+", "_", line[1:]) or "primer", []
    else:
        buf.append(line)
if name is not None:
    seqs.append((name, "".join(buf)))
bad = [n for n, s in seqs if not re.fullmatch(r"[ACGTUMRWSYKVHDBNacgtumrwsykvhdbn]+", s)]
if not seqs or bad:
    sys.exit("primers_fasta: no valid sequences (empty or invalid characters): " + ", ".join(bad or ["<none>"]))
anch = ${anchored}
with open("primers_5p.fa", "w") as f5, open("primers_3p.fa", "w") as f3:
    for n, s in seqs:
        s = s.upper().replace("U", "T")
        rc = s.translate(comp)[::-1]
        f5.write(f">{n}\\n{'^' if anch else ''}{s}\\n")
        f3.write(f">{n}_rc\\n{rc}{'\$' if anch else ''}\\n")
print(f"[INFO] {len(seqs)} primers loaded", file=sys.stderr)
PY

    N_IN=\$(( \$( (gzip -dc ${fastq} 2>/dev/null || true) | wc -l ) / 4 ))

    if [ "\$N_IN" -eq 0 ]; then
        echo "[WARN] ${alias}: 0 reads, skipping primer trimming." >&2
        : | gzip > "${alias}_primertrimmed.fastq.gz"
    else
        cutadapt \\
            -j ${task.cpus} \\
            -e ${params.primer_error_rate} \\
            -O ${params.primer_min_overlap} \\
            --times 2 \\
            -m ${params.primer_min_len} \\
            ${discard} \\
            -g file:primers_5p.fa \\
            -a file:primers_3p.fa \\
            --json "${alias}_cutadapt.json" \\
            -o "${alias}_primertrimmed.fastq.gz" \\
            ${fastq} \\
            > "${alias}_cutadapt.log"
    fi
    """
}

process MAPPING {

    tag "Mapping ${alias}"

    publishDir path: { "${params.outdir}/${alias}" }, mode: 'copy'

    input:
    tuple val(alias), path(fastq_qc)
    tuple path(ref_fasta), path(ref_fai)

    output:
    tuple val(alias),
          path("${alias}_v2_sorted.bam"),
          path("${alias}_v2_sorted.bam.bai"),
          emit: bam_bai
    path "${alias}_stage_mapped.count", emit: stage_mapped

    script:
    """
    set -euo pipefail

    # Primers were already removed from the reads with cutadapt (TRIM_PRIMERS_SEQ),
    # so the alignment goes straight to the final sorted BAM.

    # 1. Alignment
    minimap2 \\
        -ax map-ont \\
        -t ${task.cpus} \\
        ${ref_fasta} \\
        ${fastq_qc} \\
        | samtools view -b -F 2308 -q 20 - \\
        | samtools sort -@ ${task.cpus} -o "${alias}_v2_sorted.bam" -

    N_MAPPED=\$(samtools view -c "${alias}_v2_sorted.bam")
    printf "%s\\t%s\\n" "${alias}" "\$N_MAPPED" > "${alias}_stage_mapped.count"

    # 2. Index BAM
    samtools index "${alias}_v2_sorted.bam"
    """
}

process GET_COV_GENOTYPES {

    tag "Filtering Genotypes ${alias}"

    publishDir path: { "${params.outdir}/${alias}" }, mode: 'copy'

    input:
    tuple val(alias), path(bam), path(bai)

    output:
    tuple val(alias),
          path("${alias}_positive_genotypes.tsv"),
          emit: list_file
    tuple val(alias),
          path("${alias}_all_genotypes_coverage.tsv"),
          emit: all_genotypes

    script:
    """
    set -euo pipefail

    samtools coverage ${bam} > "${alias}_coverage_raw.tsv"

    # Positives (>= min_depth): go into Medaka, same as before.
    awk -v min_d=${params.min_depth} \\
        'NR > 1 && \$7 >= min_d {print \$1 "\\t" \$7}' \\
        "${alias}_coverage_raw.tsv" \\
        > "${alias}_positive_genotypes.tsv"

    # ALL genotypes with >= 1 read (positive and not), for the technical report:
    # genotype, reads, coverage(breadth %), mean_depth, mean_base_quality, mean_mapping_quality
    awk -v OFS='\\t' \\
        'NR > 1 && \$4 > 0 {print \$1, \$4, \$6, \$7, \$8, \$9}' \\
        "${alias}_coverage_raw.tsv" \\
        > "${alias}_all_genotypes_coverage.tsv"

    rm -f "${alias}_coverage_raw.tsv"
    """
}

process ALL_GENOTYPE_DEPTH {

    tag "Coverage profile ${alias} - ${genotype}"

    publishDir path: { "${params.outdir}/${alias}/coverage_profiles_all" }, mode: 'copy'

    input:
    tuple val(alias), val(genotype), path(bam), path(bai)
    tuple path(ref_fasta), path(ref_fai)

    output:
    path "${alias}_allgeno_depth_*.tsv", emit: depth_tsv

    script:
    def safe_name = genotype.replaceAll(/[^a-zA-Z0-9_-]/, "_")
    """
    set -euo pipefail

    # Internal region = reference WITHOUT its first and last 20 positions (no BED needed).
    # Primers are already removed from the reads by cutadapt; this keeps depth and consensus
    # away from the ends of the reference. Region is 1-based and inclusive.
    CONTIG_LEN=\$(awk -v c='${genotype}' '\$1 == c {print \$2}' ${ref_fai})
    EDGE=20

    if [ -n "\$CONTIG_LEN" ] && [ "\$CONTIG_LEN" -gt \$(( 2 * EDGE )) ]; then
        TARGET='${genotype}':\$(( EDGE + 1 ))-\$(( CONTIG_LEN - EDGE ))
    else
        echo "[WARN] ${genotype}: contig shorter than 2 x \$EDGE bp; using the full contig." >&2
        TARGET='${genotype}'
    fi

    samtools depth \\
        -a \\
        -r "\$TARGET" \\
        "${bam}" \\
        > "${alias}_allgeno_depth_${safe_name}.tsv"
    """
}

process MEDAKA_CONSENSUS {

    tag "Medaka ${alias} - ${genotype}"

    publishDir path: { "${params.outdir}/${alias}/medaka_results" }, mode: 'copy'

    input:
    tuple val(alias),
          val(genotype),
          path(bam),
          path(bai)
    tuple path(ref_fasta), path(ref_fai)
    val medaka_model

    output:
    path "${alias}_consensus_*.fasta", emit: fasta
    path "${alias}_depth_*.tsv", emit: depth_tsv
    path "${alias}_refregion_*.fasta", emit: ref_region

    script:
    def safe_name = genotype.replaceAll(/[^a-zA-Z0-9_-]/, "_")
    """
    set -euo pipefail


    # Internal region = reference WITHOUT its first and last 20 positions (no BED needed).
    # Primers are already removed from the reads by cutadapt; this keeps depth and consensus
    # away from the ends of the reference. Region is 1-based and inclusive.
    CONTIG_LEN=\$(awk -v c='${genotype}' '\$1 == c {print \$2}' ${ref_fai})
    EDGE=20

    if [ -n "\$CONTIG_LEN" ] && [ "\$CONTIG_LEN" -gt \$(( 2 * EDGE )) ]; then
        TARGET='${genotype}':\$(( EDGE + 1 ))-\$(( CONTIG_LEN - EDGE ))
    else
        echo "[WARN] ${genotype}: contig shorter than 2 x \$EDGE bp; using the full contig." >&2
        TARGET='${genotype}'
    fi


    # 1. Genotype reference (internal region). The contig is renamed to "target"
    #    to avoid ':' and '-' in the name, which Medaka would otherwise have to parse.
    samtools faidx \\
        "${ref_fasta}" \\
        "\$TARGET" \\
        | sed '1s/.*/>target/' \\
        > "target_ref.fasta"


    # 2. Genotype reads (already primer-free thanks to cutadapt before mapping)
    samtools view -b \\
        "${bam}" \\
        '${genotype}' \\
        | samtools fastq - \\
        > "target_reads.fastq"


    # 3. Consensus with Medaka (-r N: uncovered regions become N)
    medaka_consensus \\
        -i "target_reads.fastq" \\
        -d "target_ref.fasta" \\
        -o "medaka_out" \\
        -m "${medaka_model}" \\
        -r N \\
        -t ${task.cpus}

    # 4. Copy the consensus to the expected name
    cp \\
        medaka_out/consensus.fasta \\
        "${alias}_consensus_${safe_name}.fasta"

    # 5. Rename FASTA header
    sed -i.bak \\
        "s/^>.*/>${alias}_${safe_name}/" \\
        "${alias}_consensus_${safe_name}.fasta"


    # 6. Base-by-base coverage of the internal region (feeds the report's chart)
    samtools depth \\
        -a \\
        -r "\$TARGET" \\
        "${bam}" \\
        > "${alias}_depth_${safe_name}.tsv"

    # 7. Reference of that same region (to compare consensus vs. reference in the report)
    cp "target_ref.fasta" "${alias}_refregion_${safe_name}.fasta"
    sed -i.bak2 "s/^>.*/>${genotype}_region/" "${alias}_refregion_${safe_name}.fasta"


    rm -f *.bak*
    rm -f "target_reads.fastq"
    """
}

process GENERATE_REPORT {

    tag "Generating HPV HTML Reports"

    publishDir path: "${params.outdir}/global_report", mode: 'copy'

    input:
    path cov_files
    path all_genotypes_files
    path fasta_files
    path depth_files
    path refregion_files
    path all_genotype_depth_files
    path stage_raw_files
    path stage_adapters_files
    path stage_filtered_files
    path stage_mapped_files
    path cutadapt_json_files
    path nanostats_files
    path manifest
    path logo
    val medaka_model
    path medaka_detection_info
    path run_metadata

    output:
    path "hpv_pipeline_report.html", emit: global_report
    path "hpv_pipeline_report_technical.html", emit: technical_report
    path "report_*.html", emit: individual_reports, optional: true

    script:
    """
    set -euo pipefail

    python3 "${projectDir}/bin/generate_report.py" \\
        --cov-files ${cov_files} \\
        --all-genotypes-files ${all_genotypes_files} \\
        --fasta-files ${fasta_files} \\
        --depth-files ${depth_files} \\
        --ref-region-files ${refregion_files} \\
        --all-genotype-depth-files ${all_genotype_depth_files} \\
        --stage-raw-files ${stage_raw_files} \\
        --stage-adapters-files ${stage_adapters_files} \\
        --stage-filtered-files ${stage_filtered_files} \\
        --stage-mapped-files ${stage_mapped_files} \\
        --cutadapt-json-files ${cutadapt_json_files} \\
        --nanostats-files ${nanostats_files} \\
        --manifest "${manifest}" \\
        --logo-path "${logo}" \\
        --genotype-regex '${params.genotype_regex}' \\
        --min-qual "${params.min_qual}" \\
        --min-len "${params.min_len}" \\
        --max-len "${params.max_len}" \\
        --min-depth "${params.min_depth}" \\
        --medaka-model "${medaka_model}" \\
        --medaka-detection-info "${medaka_detection_info}" \\
        --run-metadata "${run_metadata}" \\
        --output-html hpv_pipeline_report.html \\
        --output-html-technical hpv_pipeline_report_technical.html
    """
}

/*
    WORKFLOW
*/

workflow {

    log.info """
    ========================================================================================
     H P V   G E N O T Y P I N G   P I P E L I N E
    ========================================================================================
     Input FASTQs         : ${params.fastqs}
     Reference FASTA      : ${params.ref_fasta}
     Sample Sheet         : ${params.sample_sheet}
     Output Directory     : ${params.outdir}
     Logo                 : ${params.logo_path}
     Min Quality Score    : Q${params.min_qual}
     Read Length Window   : ${params.min_len} - ${params.max_len} bp
     Adapter Trimming     : ${params.run_porechop ? 'porechop_abi (before filtering)' : 'disabled'}
     Primer Removal       : BEFORE mapping (cutadapt, sequences: ${params.primers_fasta})
     Medaka Region        : reference without its first and last 20 positions
     Min Consensus Depth  : ${params.min_depth}x
     Medaka Model         : Auto-detecting from FASTQ headers
    ========================================================================================
    """

    /*
    1. SAMPLE SHEET  ->  validation + normalized manifest for the report
    */
    def sheet_rows = loadSampleSheet(params.sample_sheet)
    def sample_map = sheet_rows.collectEntries { [(it.key): it.safe_id] }

    def manifest_rows = sheet_rows.groupBy { it.safe_id }.collect { sid, grp ->
        [sid, grp[0].alias, grp*.barcode.join(','), grp[0].type].join('\t')
    }
    def manifest_txt = (['safe_id\talias\tbarcode\ttype'] + manifest_rows).join('\n')

    manifest_ch = Channel
        .of(manifest_txt)
        .collectFile(name: 'samples_manifest.tsv', newLine: true)

    /*
    2. FASTQ INPUT
    */
    def fq_files   = files(params.fastqs, checkIfExists: true)
    def fq_keys    = fq_files.collect { normBarcode(bcOf(it)) }.unique()
    def unknown_bc = fq_keys.findAll { !sample_map.containsKey(it) }
    def missing_bc = sheet_rows.findAll { !(it.key in fq_keys) }

    unknown_bc.each { log.warn "There is a FASTQ for barcode '${it}' that is NOT in the sample sheet: skipping it." }
    missing_bc.each { log.warn "Barcode '${it.barcode}' (${it.alias}) is in the sample sheet but has no FASTQ." }

    def known_files = fq_files.findAll { sample_map.containsKey(normBarcode(bcOf(it))) }
    if( !known_files )
        error "No FASTQ from '${params.fastqs}' corresponds to a barcode in the sample sheet."

    raw_fastqs_ch = Channel
        .fromList(known_files)
        .map { f -> tuple(sample_map[normBarcode(bcOf(f))], f) }
        .groupTuple()

    /*
    3. CONCATENATE FASTQS
    */
    CONCAT_FASTQS(
        raw_fastqs_ch
    )

    /*
    4. REFERENCE
    */
    ref_fasta_file = file(params.ref_fasta, checkIfExists: true)

    // Every reference name (first word of the FASTA header) must contain the genotype number
    // (--genotype_regex, group 1 = the number): the report classifies oncogenic risk from it.
    // Any other character in the names is fine: they are normalized by INDEX_REFERENCE.
    if( params.genotype_regex.contains("'") )
        error "--genotype_regex must not contain single quotes."
    def geno_re  = java.util.regex.Pattern.compile(params.genotype_regex)
    def ref_names = ref_fasta_file.readLines().findAll { it.startsWith('>') }
        .collect { it.substring(1).trim().split(/\s+/)[0] }
    def bad_refs = ref_names.findAll { !geno_re.matcher(it).find() }
    if( bad_refs )
        error "${bad_refs.size()} reference(s) in '${params.ref_fasta}' do not match --genotype_regex '${params.genotype_regex}': ${bad_refs.take(10).join(', ')}"
    def multi_types = ref_names.groupBy { def mt = geno_re.matcher(it); mt.find(); mt.group(1) }.findAll { k, v -> v.size() > 1 }
    if( multi_types ) {
        def msg = "Several references share the same genotype number (${multi_types.keySet().take(10).join(', ')}). The report merges them by number and keeps only one: remove the duplicates, or use --allow_duplicate_types true if you accept this."
        if( params.allow_duplicate_types ) log.warn msg
        else error msg
    }
    primers_fasta_file = file(params.primers_fasta, checkIfExists: true)
    logo_file = file(params.logo_path, checkIfExists: true)

    INDEX_REFERENCE(
        ref_fasta_file
    )

    indexed_ref_ch =
        INDEX_REFERENCE.out.indexed_ref

    sample_sheet_file = file(params.sample_sheet, checkIfExists: true)

    RUN_METADATA(
        sample_sheet_file,
        ref_fasta_file,
        primers_fasta_file
    )

    /*
    5. DETECT MEDAKA MODEL
    */
    first_fastq =
        Channel
            .fromList(known_files)
            .first()

    DETECT_MEDAKA_MODEL(
        first_fastq
    )

    detected_model_ch =
        DETECT_MEDAKA_MODEL.out.model_name
            .map { model -> model.trim() }
            .view {
                model ->
                ">>> Medaka model successfully detected: ${model} <<<"
            }

    /*
    6. QC   (adapters -> primers -> quality/length)
    */
    def trimmed_ch
    def stage_adapters_ch
    if( params.run_porechop ) {
        PORECHOP_ABI(CONCAT_FASTQS.out.merged_fastq)
        trimmed_ch = PORECHOP_ABI.out.fastq_trimmed
        stage_adapters_ch = PORECHOP_ABI.out.stage_adapters
    }
    else {
        trimmed_ch = CONCAT_FASTQS.out.merged_fastq
        stage_adapters_ch = Channel.empty()
    }

    // Primers are removed BEFORE the quality/length filter, so min_len/max_len apply to the
    // amplicon WITHOUT primers.
    TRIM_PRIMERS_SEQ(trimmed_ch, primers_fasta_file)

    CHOPPER(TRIM_PRIMERS_SEQ.out.fastq_trimmed)

    NANOPLOT(
        CONCAT_FASTQS.out.merged_fastq.map { id, fq -> tuple(id, 'V0', fq) }
            .mix( CHOPPER.out.fastq_qc.map { id, fq -> tuple(id, 'V1', fq) } )
    )

    /*
    7. MAPPING
    */
    MAPPING(
        CHOPPER.out.fastq_qc,
        indexed_ref_ch
    )

    /*
    8. COVERAGE / GENOTYPES
    */
    GET_COV_GENOTYPES(
        MAPPING.out.bam_bai
    )

    /*
    9. FILTER POSITIVE GENOTYPES
    (only the genotype name is needed downstream; the depth column from
    "_positive_genotypes.tsv" already did its job as the >= min_depth filter
    in GET_COV_GENOTYPES and is dropped here)
    */
    positive_genotypes_ch =
        GET_COV_GENOTYPES.out.list_file
            .splitCsv(sep: "\t")
            .map {
                alias, row ->
                tuple(alias, row[0])
            }

    /*
    10. CROSS GENOTYPES WITH BAM
    */
    medaka_inputs_ch =
        positive_genotypes_ch
            .combine(
                MAPPING.out.bam_bai,
                by: 0
            )

    /*
    11. MEDAKA CONSENSUS
    */
    MEDAKA_CONSENSUS(
        medaka_inputs_ch,
        indexed_ref_ch,
        detected_model_ch
    )

    /*
    11b. COVERAGE PROFILE FOR ALL GENOTYPES (positive and non-positive)
    */
    all_genotype_assignments_ch =
        GET_COV_GENOTYPES.out.all_genotypes
            .splitCsv(sep: "\t")
            .map {
                alias, row ->
                tuple(alias, row[0])
            }
            .combine(
                MAPPING.out.bam_bai,
                by: 0
            )

    ALL_GENOTYPE_DEPTH(
        all_genotype_assignments_ch,
        indexed_ref_ch
    )

    /*
    12. COLLECT REPORT INPUTS
        (.ifEmpty([]) -> if no sample has positive genotypes, the report
         is still generated instead of waiting forever for inputs that will never arrive)
    */
    all_cov_ch =
        GET_COV_GENOTYPES.out.list_file
            .map { it[1] }
            .collect()

    all_genotypes_ch =
        GET_COV_GENOTYPES.out.all_genotypes
            .map { it[1] }
            .collect()

    all_genotype_depth_ch =
        ALL_GENOTYPE_DEPTH.out.depth_tsv
            .collect()
            .ifEmpty([])

    all_fastas_ch =
        MEDAKA_CONSENSUS.out.fasta
            .collect()
            .ifEmpty([])

    all_depth_ch =
        MEDAKA_CONSENSUS.out.depth_tsv
            .collect()
            .ifEmpty([])

    all_refregion_ch =
        MEDAKA_CONSENSUS.out.ref_region
            .collect()
            .ifEmpty([])

    // Informational files for the technical report: each one may be missing for
    // some sample (e.g. stage_adapters if run_porechop=false) without that
    // stopping the report; .ifEmpty([]) covers the edge case of 0 total samples.
    all_stage_raw_ch =
        CONCAT_FASTQS.out.stage_raw
            .collect()
            .ifEmpty([])

    all_stage_adapters_ch =
        stage_adapters_ch
            .collect()
            .ifEmpty([])

    all_stage_filtered_ch =
        CHOPPER.out.stage_filtered
            .collect()
            .ifEmpty([])

    all_stage_mapped_ch =
        MAPPING.out.stage_mapped
            .collect()
            .ifEmpty([])

    // cutadapt statistics (primer trimming before mapping)
    all_cutadapt_ch =
        TRIM_PRIMERS_SEQ.out.json
            .collect()
            .ifEmpty([])

    all_nanostats_ch =
        NANOPLOT.out.stats
            .collect()
            .ifEmpty([])

    /*
    13. GENERATE REPORT
    */
    GENERATE_REPORT(
        all_cov_ch,
        all_genotypes_ch,
        all_fastas_ch,
        all_depth_ch,
        all_refregion_ch,
        all_genotype_depth_ch,
        all_stage_raw_ch,
        all_stage_adapters_ch,
        all_stage_filtered_ch,
        all_stage_mapped_ch,
        all_cutadapt_ch,
        all_nanostats_ch,
        manifest_ch,
        logo_file,
        detected_model_ch,
        DETECT_MEDAKA_MODEL.out.detection_info,
        RUN_METADATA.out.metadata
    )
}

<p align="center">
<img width="150" height="150" alt="favicon" src="https://github.com/user-attachments/assets/72c04fb7-19c4-40a3-88a4-ef33fbd151d0" />
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 64" role="img" aria-label="HPV-PipeSeq">
  <rect width="64" height="64" rx="14" fill="#72b01d"/>
  <polygon points="32,8 52.8,20 52.8,44 32,56 11.2,44 11.2,20" fill="#fff"/>
  <g fill="#4d7a0f">
    <rect x="17" y="21" width="22" height="5" rx="2.5"/>
    <rect x="23" y="29.5" width="26" height="5" rx="2.5"/>
    <rect x="17" y="38" width="16" height="5" rx="2.5"/>
  </g>
  <circle cx="44" cy="40.5" r="3.2" fill="#72b01d"/>
</svg>


</p>

<h1 align="center">HPV-PipeSeq</h1>

<p align="center">
  eproducible Nextflow + Docker pipeline for HPV genotyping from Oxford Nanopore L1 amplicon reads. Trims adapters and primers (Cutadapt), filters by quality and length, maps reads to 224 reference genotypes, calls positives by mean depth, builds Medaka consensus sequences, and generates technical and clinical HTML reports.<br>
  <b>ENBIDIA</b> laboratory · Faculty of Life Sciences · ESPOL
</p>

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A521.04.0-23aa62.svg?labelColor=000000)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed.svg?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)



**HPV-PipeSeq** is a bioinformatics workflow for the quality control and genotyping of Human Papillomavirus (HPV) L1-gene amplicon sequencing data generated with **Oxford Nanopore Technologies (ONT)**.

The pipeline removes sequencing-specific noise (adapters, primer sequences, low-quality reads), maps reads against a curated multi-genotype reference panel, builds a polished consensus for every genotype detected above a configurable depth threshold, and compiles the results into interactive, lab-ready HTML reports — a clinician-facing overview report and a detailed technical report — plus one individual report per patient.

---

## Pipeline Architecture

The pipeline is written in **Nextflow (DSL2)**, giving it modularity and reproducibility across multi-core workstations and distributed **HPC/SLURM** environments. Each tool runs in its own well-defined process, and the entire toolchain (minimap2, samtools, cutadapt, chopper, porechop_abi, NanoPlot, medaka, python3) ships in a single container image, so no local environment setup is required beyond Docker/Apptainer.

<p align="center">
<img width="1944" height="1086" alt="diagrama_sin_fondo_negro_v3" src="https://github.com/user-attachments/assets/587b32c2-1edc-47e7-899b-969b75cdc80e" />
</p>

---

## Repository Structure

```
hpv-pipeseq/
├── main.nf                   # Pipeline definition
├── nextflow.config           # Profiles, container image, resource defaults
├── Dockerfile                # Container image with all tools
├── logo.png                  # Institutional logo embedded in the reports
├── bin/
│   ├── generate_report.py    # Report generator, invoked by GENERATE_REPORT
│   └── sanitize_reference.py # Normalizes reference names, invoked by INDEX_REFERENCE
└── references/
    ├── 224_references.fasta  # Multi-genotype HPV reference panel
    └── primers.fasta         # Primer sequences (5'→3', as written; IUPAC codes allowed)
```

`main.nf` resolves every one of these paths relative to `${projectDir}` (the folder where `main.nf` itself lives), so this layout is not optional — `generate_report.py` and `sanitize_reference.py` must sit inside `bin/`, and `logo.png` at the repository root, exactly as shown. `Input/` (FASTQs and sample sheet) and `results/` (pipeline output) are not part of the repository; they are supplied per run via `--fastqs`, `--sample_sheet` and `--outdir`.

---

## Environment Requirements

HPV-PipeSeq runs inside a single prebuilt container; you do not need to install the bioinformatics tools yourself.

- **Nextflow** `v21.04.0+` on the host (orchestrates the pipeline)
- **Docker** (default engine) *or* **Apptainer/Singularity** (for HPC nodes without Docker)
- Everything else — **minimap2**, **samtools**, **cutadapt**, **chopper**, **porechop_abi**, **NanoPlot**, **medaka**, **python3** — is bundled in the container image `johan1290/hpv-pipeseq:1.0.0`

The image is built from the `Dockerfile` in this repository:
```bash
docker build -t johan1290/hpv-pipeseq:1.0.0 .
```
or pulled directly if already published to a registry:
```bash
docker pull johan1290/hpv-pipeseq:1.0.0
```

### Running without a container (`-profile local`)

`-profile local` skips Docker/Apptainer and runs every tool from the host's own `PATH`. It is a valid option when neither Docker nor Apptainer/Singularity is available — for example, on an HPC login/compute node where you cannot install a container runtime. Create the environment with the exact versions used by the container image:

```bash
conda create -y -n hpv-pipeseq -c conda-forge -c bioconda --strict-channel-priority python=3.10 samtools=1.22 bcftools=1.22 minimap2=2.30 chopper=0.13.0 porechop_abi=0.5.1 cutadapt=5.1 nanoplot=1.48.0 biopython=1.86 pandas=2.3.2 plotly=6.3.0 python-kaleido=1.0.0 && conda run -n hpv-pipeseq pip install --no-cache-dir medaka==2.2.2
```

Then activate it before running the pipeline:
```bash
conda activate hpv-pipeseq
nextflow run main.nf -profile local ...
```

`medaka` is the one package in this list that can fail to build on an older or restricted system (it pulls in PyTorch, which needs a recent enough glibc, plus HDF5 and liblzma at build time). If its installation fails and you cannot resolve it in your environment, fall back to `-profile docker` or `-profile apptainer` instead — both ship `medaka` already built and tested inside the container image, with no native build step involved.

---

## Step-by-Step Workflow Description

0. **Reference indexing & run metadata (`INDEX_REFERENCE`, `RUN_METADATA`)**
   Reference names are first normalized by `bin/sanitize_reference.py` (see [Reference naming](#reference-naming)), and the FASTA is then indexed once with `samtools faidx`. In parallel, `RUN_METADATA` captures the exact tool versions (samtools, minimap2, chopper, porechop_abi, NanoPlot, medaka, cutadapt, python3), the Nextflow session ID/run name/version, and MD5 checksums of the sample sheet, reference FASTA and primers FASTA — all of it feeding the technical report's reproducibility appendix.

1. **FASTQ consolidation (`CONCAT_FASTQS`)**
   ONT basecalling (MinKNOW/Dorado) typically splits each barcode's output into several compressed files (`_0.fastq.gz`, `_1.fastq.gz`, …). Nextflow groups every part belonging to the same barcode/alias and concatenates them into a single raw-read file (`<alias>_merged.fastq.gz`), also recording the raw read count per sample. Every input file is checked with `gzip -t` first, so a corrupt or truncated file stops the run with a clear message instead of silently losing reads.

2. **Medaka model auto-detection (`DETECT_MEDAKA_MODEL`)**
   The pipeline inspects the FASTQ headers for the `basecall_model_version_id` tag (e.g. `dna_r10.4.1_e8.2_400bps_hac@v5.2.0`), normalizes it against the catalog returned by `medaka tools list_models`, and resolves the exact or closest compatible Medaka model automatically to avoid basecaller/polisher model mismatches. If no model matches, the run **stops with an error** (there is no silent fallback); set the model explicitly with `--medaka_model`. The match type (exact, by prefix or user override) is shown in the technical report.

3. **Quality control (`NANOPLOT`, raw stage)**
   NanoPlot/NanoStats run on the raw merged reads (stage **V0**) to characterize read length and quality distribution before any filtering.

4. **Adapter trimming (`PORECHOP_ABI`)**
   `porechop_abi` removes residual sequencing adapters before any primer removal or length/quality filtering, so adapter sequence does not bias the steps downstream.

5. **Primer removal (`TRIM_PRIMERS_SEQ`)**
   `cutadapt` removes the primers from the reads using only their sequences (`--primers_fasta`). Each primer is searched at the 5′ end as written and as its reverse complement at the 3′ end, tolerating up to 15 % errors (`--primer_error_rate`), with a minimum overlap of 12 nt (`--primer_min_overlap`) and up to two rounds per read; degenerate bases (IUPAC) are kept as wildcards. Reads shorter than 50 nt after trimming (`--primer_min_len`) are discarded. Cutadapt statistics are captured for the technical report. Primers are removed **before** filtering and mapping, so no primer-derived bases reach the coverage statistics or the consensus.

6. **Quality/length filtering (`CHOPPER`)**
   `chopper` filters the primer-free reads by minimum mean base quality (`params.min_qual`, default **Q10**) and keeps only reads within the amplicon length window (`params.min_len`–`params.max_len`, default **100–500 bp**). A sample that ends up with 0 reads after filtering does not abort the run — it is flagged with a `[WARN]` and carried forward as an empty FASTQ.

7. **Quality control (`NANOPLOT`, filtered stage)**
   NanoPlot/NanoStats run again after filtering (stage **V1**), so the report can show a clear before/after comparison.

8. **Mapping (`MAPPING`)**
   Filtered, primer-free reads are aligned against the multi-genotype HPV L1 reference panel with `minimap2 -ax map-ont`, keeping only primary, mapped, MAPQ≥20 alignments (`samtools view -F 2308 -q 20`). The result is sorted and indexed; no further clipping is needed because the primers were already removed from the reads.

9. **Genotype detection and coverage (`GET_COV_GENOTYPES`, `ALL_GENOTYPE_DEPTH`)**
   `samtools coverage` is computed on the BAM. Genotypes with mean depth ≥ `params.min_depth` (default **30×**) are classified as **positive detections** and sent to Medaka polishing; **every** genotype with at least one mapped read — positive or not — is recorded with its read count, breadth of coverage and mean depth for the technical report's full mapping ledger and heatmap. A base-by-base depth profile is also generated per genotype for the coverage charts.

10. **Consensus polishing with Medaka (`MEDAKA_CONSENSUS`)**
    For every genotype confirmed positive in a sample:
    - The **internal region** of the reference — the reference *without its first and last 20 positions* — is isolated with `samtools faidx`. No BED file is needed; the same region is used for the depth profiles.
    - Only the reads that mapped to that genotype are extracted (already primer-free, thanks to the Cutadapt step).
    - `medaka_consensus` is run with the detected (or user-specified) model and `-r N` (uncovered positions are reported as `N`, never silently dropped or guessed).
    - A base-by-base depth profile of the internal region is generated, and the FASTA header is renamed to `<alias>_<genotype>` for traceability.

11. **Report generation (`GENERATE_REPORT`)**
    `bin/generate_report.py` consolidates every coverage table, depth profile and consensus FASTA produced above into the following deliverables:
    - **Oncogenic risk classification**: each positive genotype is tagged **High Risk (HR)**, **Probable High Risk**, or **Low Risk / Non-oncogenic**, based on the epidemiological/IARC classification (configurable in `HIGH_RISK` / `PROB_HIGH_RISK`). The genotype number is taken from each reference name with `--genotype_regex`.
    - **Alignment view**: consensus-vs-reference alignment (Needleman-Wunsch, affine gap penalty) with insertions, deletions and no-coverage (`N`) positions visually distinguished — colors are applied only to the consensus row, never the reference row.
    - **Overview report** (`hpv_pipeline_report.html`): the clinician-facing report — summary KPIs, validation-control status (positive/negative controls), a per-sample results table, and quick-navigation links.
    - **Technical report** (`hpv_pipeline_report_technical.html`): QC funnel (raw → adapter-trimmed → primer-trimmed → filtered → mapped reads), a full depth-by-sample-and-genotype heatmap, mapping ledger for *all* detected genotypes (passed and not-passed), Cutadapt primer-trimming statistics, NanoPlot QC, run metadata/reproducibility appendix, and the alignment viewer.
    - **Individual reports** (`report_<alias>.html`): one lightweight, print/PDF-friendly report per patient, linked directly from both reports above.
---

## Usage

Run the pipeline with Docker (default):

```bash
nextflow run main.nf \
    -profile docker \
    --fastqs "path/to/fastq_pass/barcode*/*.fastq.gz" \
    --ref_fasta "./references/224_references.fasta" \
    --primers_fasta "./references/primers.fasta" \
    --sample_sheet "./data_test/sample_sheet.csv" \
    --outdir "./results"
```

Other execution profiles are available without changing anything else:

| Profile | Use case |
| :--- | :--- |
| `docker` (default) | Local Docker image `johan1290/hpv-pipeseq:1.0.0` |
| `local` | No containers — uses tools already installed on the machine (see [Environment Requirements](#environment-requirements)) |
| `apptainer` | Apptainer/Singularity instead of Docker (HPC) |
| `slurm` | SLURM executor; combine with `-profile slurm` (Docker) or `-profile apptainer,slurm` |

### Parameters

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `--fastqs` | `${projectDir}/Input/barcode*/*.fastq.gz` | Glob pattern for input reads |
| `--ref_fasta` | `${projectDir}/references/224_references.fasta` | Multi-FASTA with the curated HPV genotype reference panel |
| `--primers_fasta` | `${projectDir}/references/primers.fasta` | FASTA with the primer sequences (5'→3', as written; IUPAC codes allowed). Required. Cutadapt removes them from the reads |
| `--sample_sheet` | `${projectDir}/Input/sample_sheet.csv` | CSV/TSV mapping `barcode → alias → type` (`sample`, `pos`, or `neg`) |
| `--outdir` | `${projectDir}/results` | Output directory for reports, BAMs, consensus FASTAs and intermediate files |
| `--logo_path` | `${projectDir}/logo.png` | Institutional logo embedded in the reports (falls back to a text badge if absent) |
| `--min_qual` | `10` | Minimum mean base quality (Q-score) accepted by `chopper` |
| `--min_len` | `100` | Minimum read length in bp (applied to reads already free of primers) |
| `--max_len` | `500` | Maximum read length in bp |
| `--run_porechop` | `true` | Enable/disable adapter trimming with `porechop_abi` before filtering |
| `--porechop_abi_opts` | `--check_reads 1000 --extra_end_trim 2` | Extra options forwarded to `porechop_abi` |
| `--primer_error_rate` | `0.15` | Maximum error rate tolerated when matching a primer (Cutadapt `-e`) |
| `--primer_min_overlap` | `12` | Minimum number of primer bases that must match (Cutadapt `-O`) |
| `--primer_min_len` | `50` | Reads shorter than this after primer removal are discarded (Cutadapt `-m`) |
| `--primer_anchored` | `false` | If `true`, the primer must sit at the very end of the read |
| `--primer_discard_untrimmed` | `false` | If `true`, reads in which no primer was found are discarded |
| `--genotype_regex` | `(?i)HPV[-_]?(\d+)` | Regular expression that extracts the genotype number (group 1) from each reference name |
| `--allow_duplicate_types` | `false` | If `false`, the run stops when two references share the same genotype number; if `true`, it only warns |
| `--min_depth` | `30.0` | Minimum mean depth for a genotype to be called positive and sent to Medaka |
| `--medaka_model` | `null` | Medaka model. If not set, it is deduced from the FASTQ header and the run stops if no model matches |

### Sample sheet format

Required columns (case-insensitive, comma/semicolon/tab-separated — auto-detected):

| Column | Description |
| :--- | :--- |
| `barcode` | Barcode identifier (`barcode01`, `BC1`, `01`, …) |
| `alias` | Patient/sample ID shown in the report |
| `type` | One of `sample`, `pos` (positive control), `neg` (negative control) |

---

## Authors

* Johan Abad-Plaza - jaabad@espol.edu.ec 
* Eduardo M. Merejildo - edummere@espol.edu.ec
* Washinton B. Cárdenas - wbcarden@espol.edu.ec

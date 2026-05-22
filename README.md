[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A521.10.3-23aa62.svg?labelColor=000000)](https://www.nextflow.io/)

# Bcftools-based SNP Calling Workflow

A simple Nextflow workflow for calling SNPs using Bcftools.

1. Use fastp for QC and trimming.
2. Use bwa-mem2 for alignment, followed by samtools fixmate and markdup for post-alignment cleanup.
3. Use bcftools mpileup and call for first round variant calling for each sample, followed by merge to combine all variants and
   filter for quality.
4. Split the VCF with all variants into smaller chunks for parallel joint re-genotyping.
5. Concat all re-genotyped VCFs and perform final filtering.

```mermaid
flowchart TB
  subgraph " "
    subgraph params
      v9["meta"]
      v0["ref_fasta"]
      v4["cohort_id"]
    end
    v3{ }
    v7([BWAMEM2_INDEX])
    v11([FASTP])
    v12([BWAMEM2_MEM])
    v13([SAMTOOLS_FIXMATE])
    v14([SAMTOOLS_SORT])
    v15([SAMTOOLS_MARKDUP])
    v17([SNPCALLING])
    v19([BCFTOOLS_MERGE])
    v21([FILTER])
    v23([CHUNK_VCF])
    v27([JOINT_REGENOTYPE])
    v29([BCFTOOLS_CONCAT])
    v31([FILTER_FINAL])
    v33([BCFTOOLS_STATS])
    subgraph s1[" "]
      v4["cohort_id"]
      v5([SAMTOOLS_FAIDX])
    end
    v0 --> v3
    v0 --> v5
    v4 --> v5
    v0 --> v7
    v4 --> v7
    v9 --> v11
    v0 --> v12
    v7 --> v12
    v11 --> v12
    v12 --> v13
    v0 --> v14
    v4 --> v14
    v13 --> v14
    v0 --> v15
    v4 --> v15
    v14 --> v15
    v0 --> v17
    v4 --> v17
    v15 --> v17
    v0 --> v19
    v17 --> v19
    v4 --> v19
    v19 --> v21
    v21 --> v23
    v0 --> v27
    v4 --> v27
    v23 --> v27
    v15 --> v27
    v27 --> v29
    v29 --> v31
    v31 --> v33
    v3 --> s1
  end

```

### Installation

This workflow heavily relies on the nf-core modules to work. Please make sure you have them installed and properly configured. Use
the cmd below to install the required modules.

```bash
for m in `cat required_modules.txt`; do
      nextflow module install $m
done
```

### Usage

1. Modify the parameters and metadata in the nextflow.config.
2. Make the metadata following the metadata_test.csv (must have columns: sample, fastq_1, fastq_2)
3. Run the workflow
```bash
nextflow run main.nf -profile [profile name]
```
or use -resume to resume a workflow
```bash
nextflow run main.nf -profile [profile name] -resume
```

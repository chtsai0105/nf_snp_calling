// Import nf-core modules
include { FASTP } from './modules/nf-core/fastp/main.nf'
include { BWAMEM2_INDEX } from './modules/nf-core/bwamem2/index/main.nf'
include { BWAMEM2_MEM } from './modules/nf-core/bwamem2/mem/main.nf'

include { SAMTOOLS_FAIDX } from './modules/nf-core/samtools/faidx/main.nf'
include { SAMTOOLS_FIXMATE } from './modules/nf-core/samtools/fixmate/main.nf'
include { SAMTOOLS_SORT } from './modules/nf-core/samtools/sort/main.nf'
include { SAMTOOLS_MARKDUP } from './modules/nf-core/samtools/markdup/main.nf'

include { BCFTOOLS_MPILEUP as SNPCALLING } from './modules/nf-core/bcftools/mpileup/main.nf'
include { BCFTOOLS_MERGE } from './modules/nf-core/bcftools/merge/main.nf'
include { BCFTOOLS_VIEW as FILTER } from './modules/nf-core/bcftools/view/main.nf'
include { BCFTOOLS_CONCAT } from './modules/nf-core/bcftools/concat/main.nf'
include { BCFTOOLS_VIEW as FILTER_FINAL } from './modules/nf-core/bcftools/view/main.nf'
include { BCFTOOLS_STATS } from './modules/nf-core/bcftools/stats/main.nf'

include { CHUNK_VCF } from './modules/snp_calling/chunk_vcf/main.nf'
include { JOINT_REGENOTYPE } from './modules/snp_calling/joint_regenotype/main.nf'


workflow {
    ch_fasta = file(params.ref_fasta)
    existing_fai = file("${params.ref_fasta}.fai")

    // 1. Control process execution cleanly with standard if/else
    if (!existing_fai.exists()) {
        log.info("Index not found. Triggering SAMTOOLS_FAIDX...")

        // Pass [] so the process knows it needs to build it
        SAMTOOLS_FAIDX([[id: params.cohort_id], ch_fasta, []], false)
    }
    else {
        log.info("Index found on disk. Skipping SAMTOOLS_FAIDX execution entirely.")
    }

    ch_ref_for_sort = channel.value(
            [[id: params.cohort_id], ch_fasta, existing_fai]
        )
        .collect()

    // Build BWA-mem2 index
    BWAMEM2_INDEX([[id: params.cohort_id], ch_fasta])
    ch_bwa_index = BWAMEM2_INDEX.out.index.collect()

    // Setup Input Channels
    ch_inputs = channel.fromPath(params.meta) | splitCsv(header: true) | map { row ->
        def meta = [id: row.sample, single_end: false, population: params.cohort_id ?: 'all']
        return [meta, [file(row.fastq_1), file(row.fastq_2)], []]
    }

    // Preprocessing
    FASTP(ch_inputs, false, false, false)

    // Alignment
    BWAMEM2_MEM(FASTP.out.reads, ch_bwa_index, [[id: 'genome'], ch_fasta], false)

    // Keep only read pairs that both are properly aligned
    SAMTOOLS_FIXMATE(BWAMEM2_MEM.out.bam)

    // Sort before Markdup
    SAMTOOLS_SORT(SAMTOOLS_FIXMATE.out.bam, ch_ref_for_sort, "bai")

    // Mark Duplicates
    SAMTOOLS_MARKDUP(SAMTOOLS_SORT.out.bam, ch_ref_for_sort)

    ch_mpileup_input = SAMTOOLS_MARKDUP.out.bam.map { meta, bam ->
        return [meta, bam, [], []]
    }

    // SNP Calling per sample
    SNPCALLING(ch_mpileup_input, ch_ref_for_sort, false)

    ch_vcfs_for_merge = SNPCALLING.out.vcf
        .join(SNPCALLING.out.tbi)
        .map { meta, vcf, tbi ->
            // Swap the sample-specific meta for a population-level meta
            def new_meta = [id: meta.population ?: 'all']
            return [new_meta, vcf, tbi]
        }
        .groupTuple()
        .map { meta, vcfs, tbis ->
            // Add an empty list for the 'bed' input required by the module
            return [meta, vcfs, tbis, []]
        }

    // Merge SNPs from all samples into a single VCF file
    BCFTOOLS_MERGE(ch_vcfs_for_merge, ch_ref_for_sort)

    ch_filter_1st_input = BCFTOOLS_MERGE.out.vcf.join(BCFTOOLS_MERGE.out.index)

    // Filter SNPs based on quality and depth criteria
    FILTER(ch_filter_1st_input, [], [], [])

    ch_merge_vcf_and_index = FILTER.out.vcf.join(FILTER.out.tbi)

    // Chunk VCF into smaller files for parallel re-genotyping
    CHUNK_VCF(ch_merge_vcf_and_index)

    ch_vcf_chunks = CHUNK_VCF.out.chunks
        .transpose()
        .toSortedList { a, b -> a[1].toString() <=> b[1].toString() }
        .flatMap()

    // Gather all bams for re-genotyping against each chunk
    ch_all_bams = SAMTOOLS_MARKDUP.out.bam
        .map { _meta, bam -> bam }
        .collect()
        .sort { file -> file.name }

    ch_joint_input = ch_vcf_chunks
        .combine(ch_all_bams)
        .map { elements ->
            def meta = elements[0]
            def chunk_vcf = elements[1]
            def bams = elements[2..-1]

            return [meta, bams, chunk_vcf]
        }

    JOINT_REGENOTYPE(ch_joint_input, ch_ref_for_sort)

    ch_vcfs_to_concat = JOINT_REGENOTYPE.out.vcf
        .groupTuple()
        .map { meta, vcfs ->
            return [meta, vcfs, []]
        }

    // Concat SNPs called from each chunk
    BCFTOOLS_CONCAT(ch_vcfs_to_concat)

    ch_filter_final_input = BCFTOOLS_CONCAT.out.vcf.map { meta, vcf ->
        return [meta, vcf, []]
    }

    // Final filtering
    FILTER_FINAL(ch_filter_final_input, [], [], [])

    ch_final_vcf_and_index = FILTER_FINAL.out.vcf.join(FILTER_FINAL.out.tbi)

    // Stats
    BCFTOOLS_STATS(
        ch_final_vcf_and_index,
        [[:], []],
        [[:], []],
        [[:], []],
        [[:], []],
        [[:], []],
    )
}

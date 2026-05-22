/*
 * Module: snp_calling/chunk_vcf
 */

process CHUNK_VCF {
    tag "${meta.id}"
    label 'process_single'
    container 'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    // This creates a list of individual compressed target chunks
    tuple val(meta), path("${meta.id}_chunk_*.vcf.gz"), emit: chunks

    script:
    def chunk_size = task.ext.chunk_size ?: 10000
    """
    # Extract the header line count
    bcftools view -h ${vcf} > header.txt
    
    # Stream data records (minus header), split into 10,000 variants per chunk
    bcftools view -H ${vcf} | split -l ${chunk_size} - ${meta.id}_target_raw_
    
    # Re-attach headers and re-index each individual chunk file
    for f in ${meta.id}_target_raw_*; do
        new_f=\${f/target_raw_/chunk_}
        cat header.txt "\$f" | bcftools view -Oz -o "\$new_f".vcf.gz
    done
    rm -rf header.txt ${meta.id}_target_raw_*
    """
}

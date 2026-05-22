/*
 * Module: snp_calling/joint_regenotype
 */

process JOINT_REGENOTYPE {
    tag "${vcf.baseName}"
    label 'process_medium'
    container 'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a'

    input:
    tuple val(meta), path(bams), path(vcf)
    tuple val(meta2), path(fasta), path(fai)

    output:
    tuple val(meta), path("*.vcf.gz"), emit: vcf

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = "${vcf.baseName}_called"
    def create_input_index = "tabix -p vcf ${vcf}"
    def input = bams.sort { bam -> bam.toString() }.join(" ")
    """
    ${create_input_index}
    bcftools query -f '%CHROM\\t%POS\\t%REF,%ALT\\n' ${vcf} > call_targets.tsv

    bcftools mpileup \\
        --fasta-ref ${fasta} \\
        ${args} \\
        -T ${vcf} \\
        -Ou \\
        ${input} \\
        | bcftools call \\
            ${args2} \\
            -T call_targets.tsv \\
            -Ou \\
        | bcftools sort \\
            --max-mem 2G \\
            -Oz \\
            -o ${prefix}.vcf.gz
    rm -rf call_targets.tsv
    """
}

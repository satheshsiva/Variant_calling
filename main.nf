#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * PROCESS 1: Normalize indels, generate raw & PASS QC stats, and filter low-quality calls
 */
process NORM_AND_FILTER {
    publishDir "${params.outdir}/01_qc", mode: 'copy'

    input:
    path raw_vcf
    path raw_vcf_idx
    path ref_fasta
    path ref_fai

    output:
    tuple path("pass_variants.vcf.gz"), path("pass_variants.vcf.gz.csi"), emit: pass_vcf
    path "filtered_variants.vcf.gz", emit: filtered_vcf
    path "raw_stats.txt",            emit: raw_stats
    path "pass_stats.txt",           emit: pass_stats

    script:
    """
    # 1. Raw variant statistics
    bcftools stats ${raw_vcf} > raw_stats.txt

    # 2. Left-align indels and split multiallelic sites
    bcftools norm -f ${ref_fasta} -m -any ${raw_vcf} -Oz -o normalized_variants.vcf.gz
    bcftools index normalized_variants.vcf.gz

    # 3. Soft-filter low-confidence calls
    bcftools filter -s "LowQual" -e '${params.filter_expr}' normalized_variants.vcf.gz -Oz -o filtered_variants.vcf.gz
    bcftools index filtered_variants.vcf.gz

    # 4. Extract PASS variants and compute post-QC statistics
    bcftools view -f PASS filtered_variants.vcf.gz -Oz -o pass_variants.vcf.gz
    bcftools index pass_variants.vcf.gz
    bcftools stats pass_variants.vcf.gz > pass_stats.txt
    """
}

/*
 * PROCESS 2A: Functional Consequence Annotation via Ensembl VEP (Database Mode)
 */
process VEP_ANNOTATE {
    publishDir "${params.outdir}/02_annotated", mode: 'copy', pattern: "*.vcf.gz*"

    input:
    tuple path(pass_vcf), path(pass_idx)

    output:
    tuple path("func_annotated.vcf.gz"), path("func_annotated.vcf.gz.csi"), emit: func_vcf

    script:
    """
    vep \
      -i ${pass_vcf} \
      -o func_annotated.vcf.gz \
      --vcf \
      --compress_output bgzip \
      --database \
      --assembly ${params.vep_assembly} \
      --port ${params.vep_port} \
      --buffer_size 1000 \
      --symbol \
      --canonical \
      --check_existing \
      --sift b \
      --polyphen b \
      --force_overwrite

    bcftools index func_annotated.vcf.gz
    """
}

/*
 * PROCESS 2B: Offline Functional Annotation Fallback via SnpEff
 */
process SNPEFF_ANNOTATE {
    publishDir "${params.outdir}/02_annotated", mode: 'copy', pattern: "*.vcf.gz*"

    input:
    tuple path(pass_vcf), path(pass_idx)

    output:
    tuple path("func_annotated.vcf.gz"), path("func_annotated.vcf.gz.csi"), emit: func_vcf

    script:
    """
    snpEff -Xmx4g -v ${params.snpeff_db} ${pass_vcf} | bgzip > func_annotated.vcf.gz
    bcftools index func_annotated.vcf.gz
    """
}

/*
 * PROCESS 3: Layer gnomAD Population Frequencies & ClinVar Clinical Classifications
 */
process DATABASE_ANNOTATE {
    publishDir "${params.outdir}/02_annotated", mode: 'copy'

    input:
    tuple path(func_vcf), path(func_idx)
    path gnomad_vcf
    path gnomad_tbi
    path clinvar_vcf
    path clinvar_tbi

    output:
    tuple path("master_annotated.vcf.gz"), path("master_annotated.vcf.gz.csi"), emit: master_vcf

    script:
    """
    # 1. Layer gnomAD population allele frequencies (AF, AC, AN)
    bcftools annotate \
      -a ${gnomad_vcf} \
      -c INFO/AF,INFO/AC,INFO/AN \
      ${func_vcf} \
      -Oz -o func_gnomad.vcf.gz

    bcftools index func_gnomad.vcf.gz

    # 2. Layer ClinVar clinical significance, disease names, gene info, and dbSNP rsIDs
    bcftools annotate \
      -a ${clinvar_vcf} \
      -c INFO/CLNSIG,INFO/CLNDN,INFO/GENEINFO,INFO/RS,ID \
      func_gnomad.vcf.gz \
      -Oz -o master_annotated.vcf.gz

    bcftools index master_annotated.vcf.gz
    """
}

/*
 * PROCESS 4: Export Spreadsheet-Ready Master Tables (TSV/CSV) & Prioritize Candidate Variants
 */
process EXPORT_AND_PRIORITIZE {
    publishDir "${params.outdir}/03_tables", mode: 'copy'

    input:
    tuple path(master_vcf), path(master_idx)

    output:
    path "master_variants.tsv",              emit: master_tsv
    path "master_variants.csv",              emit: master_csv
    path "candidate_clinical_variants.tsv",  emit: candidate_tsv

    script:
    if (params.annotator == 'vep')
        """
        HEADER="CHROM\tPOS\tRS_ID\tCLINVAR_ID\tREF\tALT\tQUAL\tGENOTYPE\tALLELIC_DEPTH\tTOTAL_DEPTH\tGENE\tCONSEQUENCE\tIMPACT\tCANONICAL\tGNOMAD_AF\tSIFT\tPOLYPHEN\tCLINVAR_SIG\tCLINVAR_DISEASE\n"
        FMT='%CHROM\t%POS\trs%INFO/RS\t%ID\t%REF\t%ALT\t%QUAL\t[%GT]\t[%AD]\t[%DP]\t%SYMBOL\t%Consequence\t%IMPACT\t%CANONICAL\t%INFO/AF\t%SIFT\t%PolyPhen\t%INFO/CLNSIG\t%INFO/CLNDN\n'

        # 1. Export full annotated table
        printf "\$HEADER" > master_variants.tsv
        bcftools +split-vep -s worst -f "\$FMT" ${master_vcf} >> master_variants.tsv

        # 2. Convert TSV to CSV safely
        awk -F'\t' '{for(i=1;i<=NF;i++){gsub(/,/, ";", \$i)}; OFS=","; print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10,\$11,\$12,\$13,\$14,\$15,\$16,\$17,\$18,\$19}' master_variants.tsv > master_variants.csv

        # 3. Prioritize rare, damaging, or pathogenic clinical candidates
        printf "\$HEADER" > candidate_clinical_variants.tsv
        bcftools +split-vep \
          -s worst \
          -f "\$FMT" \
          -i '(INFO/AF<${params.max_af} || INFO/AF=".") && (INFO/CLNSIG~"Pathogenic" || INFO/CLNSIG~"Uncertain_significance" || IMPACT="HIGH" || (IMPACT="MODERATE" && (SIFT~"deleterious" || PolyPhen~"damaging")))' \
          ${master_vcf} >> candidate_clinical_variants.tsv
        """
    else
        """
        HEADER="CHROM\tPOS\tRS_ID\tCLINVAR_ID\tREF\tALT\tQUAL\tGENOTYPE\tALLELIC_DEPTH\tTOTAL_DEPTH\tGENE\tCONSEQUENCE\tIMPACT\tHGVS_P\tGNOMAD_AF\tCLINVAR_SIG\tCLINVAR_DISEASE\n"

        # 1. Export full SnpEff + gnomAD + ClinVar table
        printf "\$HEADER" > master_variants.tsv
        bcftools query \
          -f '%CHROM\t%POS\trs%INFO/RS\t%ID\t%REF\t%ALT\t%QUAL\t[%GT]\t[%AD]\t[%DP]\t%INFO/ANN\t%INFO/AF\t%INFO/CLNSIG\t%INFO/CLNDN\n' \
          ${master_vcf} | \
          awk -F'\t' 'BEGIN{OFS="\t"} {split(\$11, a, "|"); print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10,a[4],a[2],a[3],a[11],\$12,\$13,\$14}' >> master_variants.tsv

        # 2. Convert TSV to CSV safely
        awk -F'\t' '{for(i=1;i<=NF;i++){gsub(/,/, ";", \$i)}; OFS=","; print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10,\$11,\$12,\$13,\$14,\$15,\$16,\$17}' master_variants.tsv > master_variants.csv

        # 3. Prioritize rare, damaging, or pathogenic clinical candidates
        printf "\$HEADER" > candidate_clinical_variants.tsv
        bcftools query \
          -i '(INFO/AF<${params.max_af} || INFO/AF=".") && (INFO/CLNSIG~"Pathogenic" || INFO/CLNSIG~"Uncertain_significance" || INFO/ANN~"HIGH" || INFO/ANN~"MODERATE")' \
          -f '%CHROM\t%POS\trs%INFO/RS\t%ID\t%REF\t%ALT\t%QUAL\t[%GT]\t[%AD]\t[%DP]\t%INFO/ANN\t%INFO/AF\t%INFO/CLNSIG\t%INFO/CLNDN\n' \
          ${master_vcf} | \
          awk -F'\t' 'BEGIN{OFS="\t"} {split(\$11, a, "|"); print \$1,\$2,\$3,\$4,\$5,\$6,\$7,\$8,\$9,\$10,a[4],a[2],a[3],a[11],\$12,\$13,\$14}' >> candidate_clinical_variants.tsv
        """
}

/*
 * PROCESS 5 (OPTIONAL): Benchmark Accuracy Against NIST GIAB Truth Set
 */
process GIAB_BENCHMARK {
    publishDir "${params.outdir}/04_benchmark", mode: 'copy'

    input:
    tuple path(pass_vcf), path(pass_idx)
    path ref_fasta
    path ref_fai
    path giab_vcf
    path giab_tbi
    path giab_bed

    output:
    path "giab_benchmark_metrics.txt", emit: metrics

    script:
    """
    # 1. Extract target chromosome high-confidence regions
    awk '\$1=="${params.chrom}"' ${giab_bed} > giab_highconf.bed

    # 2. Normalize GIAB truth variants inside high-confidence regions
    bcftools view -R giab_highconf.bed ${giab_vcf} | \
      bcftools norm -f ${ref_fasta} -m -any -Oz -o giab_truth_norm.vcf.gz
    bcftools index giab_truth_norm.vcf.gz

    # 3. Restrict query PASS variants to the same high-confidence regions
    bcftools view -R giab_highconf.bed ${pass_vcf} -Oz -o query_highconf.vcf.gz
    bcftools index query_highconf.vcf.gz

    # 4. Intersect calls and compute Precision, Recall, and F1 Score
    bcftools isec -p isec_benchmark query_highconf.vcf.gz giab_truth_norm.vcf.gz

    FP=\$(bcftools view -H isec_benchmark/0000.vcf | wc -l)
    FN=\$(bcftools view -H isec_benchmark/0001.vcf | wc -l)
    TP=\$(bcftools view -H isec_benchmark/0002.vcf | wc -l)

    awk -v tp="\$TP" -v fp="\$FP" -v fn="\$FN" 'BEGIN {
      prec = (tp + fp > 0) ? tp / (tp + fp) : 0;
      rec  = (tp + fn > 0) ? tp / (tp + fn) : 0;
      f1   = (prec + rec > 0) ? 2 * (prec * rec) / (prec + rec) : 0;
      printf "True Positives (TP):  %d\\nFalse Positives (FP): %d\\nFalse Negatives (FN): %d\\nPrecision:            %.4f (%.2f%%)\\nRecall (Sensitivity): %.4f (%.2f%%)\\nF1 Score:             %.4f\\n", tp, fp, fn, prec, prec*100, rec, rec*100, f1
    }' > giab_benchmark_metrics.txt
    """
}

/*
 * WORKFLOW EXECUTION
 */
workflow {
    // Locate index file automatically (.csi or .tbi)
    def raw_idx = file("${params.raw_vcf}.csi").exists() ? file("${params.raw_vcf}.csi") : file("${params.raw_vcf}.tbi")

    raw_vcf_ch  = Channel.fromPath(params.raw_vcf, checkIfExists: true)
    raw_idx_ch  = Channel.fromPath(raw_idx, checkIfExists: true)
    ref_fa_ch   = Channel.fromPath(params.ref_fasta, checkIfExists: true)
    ref_fai_ch  = Channel.fromPath("${params.ref_fasta}.fai", checkIfExists: true)
    gnomad_ch   = Channel.fromPath(params.gnomad_vcf, checkIfExists: true)
    gnomad_tbi  = Channel.fromPath("${params.gnomad_vcf}.tbi", checkIfExists: true)
    clinvar_ch  = Channel.fromPath(params.clinvar_vcf, checkIfExists: true)
    clinvar_tbi = Channel.fromPath("${params.clinvar_vcf}.tbi", checkIfExists: true)

    // Step 1: Normalize & Filter
    NORM_AND_FILTER(raw_vcf_ch, raw_idx_ch, ref_fa_ch, ref_fai_ch)

    // Step 2: Functional Annotation (VEP or SnpEff)
    if (params.annotator == 'vep') {
        VEP_ANNOTATE(NORM_AND_FILTER.out.pass_vcf)
        func_out_ch = VEP_ANNOTATE.out.func_vcf
    } else if (params.annotator == 'snpeff') {
        SNPEFF_ANNOTATE(NORM_AND_FILTER.out.pass_vcf)
        func_out_ch = SNPEFF_ANNOTATE.out.func_vcf
    } else {
        error "Invalid params.annotator '${params.annotator}'. Choose 'vep' or 'snpeff'."
    }

    // Step 3: Layer gnomAD + ClinVar Databases
    DATABASE_ANNOTATE(func_out_ch, gnomad_ch, gnomad_tbi, clinvar_ch, clinvar_tbi)

    // Step 4: Export Tables & Prioritize Candidates
    EXPORT_AND_PRIORITIZE(DATABASE_ANNOTATE.out.master_vcf)

    // Step 5: Optional GIAB Benchmarking
    if (params.run_benchmark) {
        giab_vcf_ch = Channel.fromPath(params.giab_vcf, checkIfExists: true)
        giab_tbi_ch = Channel.fromPath("${params.giab_vcf}.tbi", checkIfExists: true)
        giab_bed_ch = Channel.fromPath(params.giab_bed, checkIfExists: true)

        GIAB_BENCHMARK(
            NORM_AND_FILTER.out.pass_vcf,
            ref_fa_ch,
            ref_fai_ch,
            giab_vcf_ch,
            giab_tbi_ch,
            giab_bed_ch
        )
    }
}
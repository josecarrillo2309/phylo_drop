#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * =============================================================================
 *  phylodrop — Nextflow DSL2 Pipeline for Potato Gene Population Genomics
 *  (Solanum sect. Petota + optional Solanum lycopersicum outgroup)
 *
 *  0. (Optional) Parallel Ortholog Extraction from Assemblies, Phased CDS & WGS
 *  1. Codon-Aware Multiple Sequence Alignment (MAFFT + Back-translation)
 *  2. Maximum-Likelihood Phylogeny (IQ-TREE2 ModelFinder + UFBoot2)
 *  3. Selective Pressure Analysis (ML GY+F3X4 omega, NG86-JC dN/dS & Domains)
 *  4. Canonical Minimum Spanning Haplotype Network (MSN tables)
 *  5. Phylogeographic Summary Table (reusing canonical haplotype IDs)
 *  6. Population Genetics Summary (pi, thetaW, Tajima's D, Fst, MK test) & R Data
 *  7. Publication-Ready R Figures (dynamic length, optional domains & synteny)
 *  8. (Optional) Extended Locus Analysis (-2 kb promoter + gene body + +1 kb 3')
 * =============================================================================
 */

process EXTRACT_ORTHOLOG_ASSEMBLY {
    tag "${sample_id}"
    publishDir "${params.outdir}/02_orthologs", mode: 'copy'

    input:
    tuple val(sample_id), path(genome_fasta)
    path query_cds

    output:
    path "${sample_id}_CDS.fasta",           optional: true, emit: cds
    path "${sample_id}_PEP.fasta",           optional: true, emit: pep
    path "${sample_id}_metrics.tsv",         optional: true, emit: metrics
    path "${sample_id}_locus.fasta",         optional: true, emit: locus_fasta
    path "${sample_id}_locus_regions.tsv",   optional: true, emit: locus_regions
    path "${sample_id}_qc_status.tsv",       emit: qc_status

    script:
    def motifs_arg = params.motifs ? "--motifs \"${params.motifs}\"" : ""
    def locus_arg  = params.analyze_locus ? "--save-locus --locus-upstream-bp ${params.locus_upstream_bp} --locus-downstream-bp ${params.locus_downstream_bp}" : ""
    """
    extract_ortholog.py \
        --sample-id "${sample_id}" \
        --genome "${genome_fasta}" \
        --query-cds "${query_cds}" \
        --mode "${params.extraction_mode}" \
        ${motifs_arg} \
        ${locus_arg} \
        --out-prefix "${sample_id}"
    """
}

process EXTRACT_ORTHOLOG_PHASED {
    tag "${sample_id}"
    publishDir "${params.outdir}/02_orthologs", mode: 'copy'

    input:
    tuple val(sample_id), path(cds_or_asm_fasta)
    path query_cds

    output:
    path "*_CDS.fasta",                optional: true, emit: cds
    path "*_PEP.fasta",                optional: true, emit: pep
    path "*_metrics.tsv",              optional: true, emit: metrics
    path "${sample_id}_qc_status.tsv", emit: qc_status

    script:
    def motifs_arg = params.motifs ? "--motifs \"${params.motifs}\"" : ""
    """
    extract_ortholog_multi_allele.py \
        --sample-id "${sample_id}" \
        --fasta "${cds_or_asm_fasta}" \
        --query-cds "${query_cds}" \
        --mode "${params.extraction_mode}" \
        ${motifs_arg}
    """
}

process EXTRACT_ORTHOLOG_SRA {
    tag "${sample_id}"
    publishDir "${params.outdir}/02_orthologs", mode: 'copy'

    input:
    tuple val(sample_id), val(sra_acc), val(sra_url)
    path ref_cluster_files
    path exons_bed

    output:
    path "${sample_id}_CDS.fasta",           optional: true, emit: cds
    path "${sample_id}_PEP.fasta",           optional: true, emit: pep
    path "${sample_id}_metrics.tsv",         optional: true, emit: metrics
    path "${sample_id}_locus.fasta",         optional: true, emit: locus_fasta
    path "${sample_id}_locus_regions.tsv",   optional: true, emit: locus_regions
    path "${sample_id}_qc_status.tsv",       emit: qc_status

    script:
    def ref_fa     = ref_cluster_files.find { it.name.endsWith('.fasta') || it.name.endsWith('.fa') || it.name.endsWith('.fna') }
    def bed_arg    = exons_bed.name.startsWith('NO_') ? '' : "--exons-bed \"${exons_bed}\""
    def region_arg = params.target_region ? "--target-region \"${params.target_region}\"" : ""
    def motifs_arg = params.motifs ? "--motifs \"${params.motifs}\"" : ""
    def locus_arg  = params.analyze_locus ? "--save-locus --locus-upstream-bp ${params.locus_upstream_bp} --locus-downstream-bp ${params.locus_downstream_bp}" : ""
    """
    extract_ortholog_sra.py \
        --sample-id "${sample_id}" \
        --sra-acc "${sra_acc}" \
        --sra-url "${sra_url}" \
        --ref-cluster "${ref_fa}" \
        ${region_arg} \
        ${bed_arg} \
        --strand "${params.gene_strand}" \
        ${motifs_arg} \
        ${locus_arg} \
        --threads ${task.cpus} \
        --out-prefix "${sample_id}"
    """
}

process CODON_ALIGNMENT {
    tag "${params.gene_name}_MAFFT_codon_MSA"
    publishDir "${params.outdir}/03_alignment", mode: 'copy'

    input:
    path sample_cds_list
    path ref_cds
    path outgroup_cds

    output:
    path "${params.gene_name}_all_unaligned_CDS.fasta", emit: all_cds
    path "${params.gene_name}_all_aligned_PEP.fasta",   emit: pep_aln
    path "${params.gene_name}_codon_aligned_CDS.fasta", emit: codon_aln

    script:
    def outgroup_in = outgroup_cds.name.startsWith('NO_') ? '' : "${outgroup_cds}"
    """
    cat ${ref_cds} ${sample_cds_list} ${outgroup_in} > ${params.gene_name}_all_unaligned_CDS.fasta

    python3 -c '
from Bio import SeqIO
seen = set()
with open("${params.gene_name}_all_unaligned_PEP.fasta", "w") as out_p, open("${params.gene_name}_dedup_id_CDS.fasta", "w") as out_c:
    for rec in SeqIO.parse("${params.gene_name}_all_unaligned_CDS.fasta", "fasta"):
        if rec.id in seen:
            continue
        seen.add(rec.id)
        aa = str(rec.seq.translate(to_stop=True))
        out_p.write(f">{rec.id}\\n{aa}\\n")
        out_c.write(f">{rec.id}\\n{str(rec.seq).upper()}\\n")
'
    mv ${params.gene_name}_dedup_id_CDS.fasta ${params.gene_name}_all_unaligned_CDS.fasta

    mafft --auto --thread ${task.cpus} \
        ${params.gene_name}_all_unaligned_PEP.fasta > ${params.gene_name}_all_aligned_PEP.fasta

    codon_backtranslate.py \
        --pep-aln ${params.gene_name}_all_aligned_PEP.fasta \
        --cds-fasta ${params.gene_name}_all_unaligned_CDS.fasta \
        --out-codon-aln ${params.gene_name}_codon_aligned_CDS.fasta
    """
}

process PHYLOGENY_IQTREE {
    tag "${params.gene_name}_IQTREE2_ML"
    publishDir "${params.outdir}/04_phylogeny", mode: 'copy'

    input:
    path codon_aln

    output:
    path "${params.gene_name}_ML.treefile", emit: treefile
    path "${params.gene_name}_ML.iqtree",   emit: iqtree_report
    path "${params.gene_name}_ML.log",      emit: log

    script:
    def outgroup_flag = (params.outgroup_cds && params.outgroup_id) ? "-o \"${params.outgroup_id}\"" : ""
    """
    iqtree2 \
        -s "${codon_aln}" \
        -m MFP \
        -B ${params.bootstrap} \
        ${outgroup_flag} \
        -T ${task.cpus} \
        --prefix ${params.gene_name}_ML \
        -redo
    """
}

process SELECTION_PRESSURE {
    tag "${params.gene_name}_dNdS_omega"
    publishDir "${params.outdir}/05_selection", mode: 'copy'

    input:
    path cohort_csv
    path codon_aln
    path domains_tsv

    output:
    path "${params.gene_name}_selection_ML_codon_summary.tsv", emit: ml_summary
    path "${params.gene_name}_selection_pairwise_dNdS.tsv",    emit: pairwise_tsv
    path "${params.gene_name}_selection_domain_summary.tsv",   emit: domain_tsv
    path "${params.gene_name}_selection_site_profile.tsv",     emit: site_tsv

    script:
    def domains_arg  = domains_tsv.name.startsWith('NO_') ? '' : "--domains-tsv \"${domains_tsv}\""
    def outgroup_arg = (params.outgroup_cds && params.outgroup_id) ? "--outgroup-id \"${params.outgroup_id}\"" : "--outgroup-id \"\""
    """
    selection_analysis.py \
        --cohort-csv "${cohort_csv}" \
        --codon-aln "${codon_aln}" \
        --gene-name "${params.gene_name}" \
        --ref-id "${params.ref_id}" \
        ${outgroup_arg} \
        ${domains_arg} \
        --window-codons ${params.window_codons} \
        --step-codons ${params.step_codons} \
        --threads ${task.cpus} \
        --out-prefix "${params.gene_name}_selection" \
        --skip-plots
    """
}

process HAPLOTYPE_NETWORK {
    tag "${params.gene_name}_MSN_Haplotypes"
    publishDir "${params.outdir}/06_haplotype_network", mode: 'copy'

    input:
    path cohort_csv
    path codon_aln

    output:
    path "${params.gene_name}_haplotype_network_haplotypes.tsv", emit: hap_tsv
    path "${params.gene_name}_haplotype_network_edges.tsv",      emit: edges_tsv

    script:
    def outgroup_arg = (params.outgroup_cds && params.outgroup_id) ? "--outgroup-id \"${params.outgroup_id}\"" : "--outgroup-id \"\""
    """
    haplotype_network.py \
        --cohort-csv "${cohort_csv}" \
        --codon-aln "${codon_aln}" \
        --gene-name "${params.gene_name}" \
        --ref-id "${params.ref_id}" \
        ${outgroup_arg} \
        --out-prefix "${params.gene_name}_haplotype_network" \
        --skip-plots
    """
}

process PHYLOGEO_REPORT {
    tag "${params.gene_name}_Phylogeography"
    publishDir "${params.outdir}/07_phylogeography", mode: 'copy'

    input:
    path cohort_csv
    path metrics_files
    path codon_aln
    path pep_aln
    path treefile
    path hap_tsv

    output:
    path "${params.gene_name}_phylogeo_summary.tsv", emit: summary_tsv

    script:
    def outgroup_arg = (params.outgroup_cds && params.outgroup_id) ? "--outgroup-id \"${params.outgroup_id}\"" : "--outgroup-id \"\""
    def metrics_arg  = metrics_files ? "--metrics ${metrics_files}" : ""
    """
    phylogeo_analysis.py \
        --cohort-csv "${cohort_csv}" \
        ${metrics_arg} \
        --codon-aln "${codon_aln}" \
        --pep-aln "${pep_aln}" \
        --treefile "${treefile}" \
        --haplotypes-tsv "${hap_tsv}" \
        --gene-name "${params.gene_name}" \
        --ref-id "${params.ref_id}" \
        --ref-accession "${params.ref_accession}" \
        ${outgroup_arg} \
        --out-prefix "${params.gene_name}_phylogeo" \
        --skip-plots
    """
}

process PREPARE_R_GRAPHICS_DATA {
    tag "${params.gene_name}_PopGen_and_R_Data"
    publishDir "${params.outdir}/08_graphics_R/data", mode: 'copy'

    input:
    path cohort_csv
    path codon_aln
    path pep_aln
    path phylogeo_tsv
    path domains_tsv

    output:
    path "${params.gene_name}_master_samples_metadata.csv",            emit: master_csv
    path "${params.gene_name.toLowerCase()}_sliding_window_popgen.tsv", emit: sliding_window_tsv
    path "${params.gene_name.toLowerCase()}_ploidy_geo.csv",           emit: ploidy_geo_csv
    path "${params.gene_name.toLowerCase()}_lollipop_variants.csv",    emit: lollipop_csv
    path "${params.gene_name.toLowerCase()}_domain_variants.csv",      emit: domain_variants_csv
    path "${params.gene_name}_popgen_summary.tsv",                     emit: popgen_summary_tsv

    script:
    def domains_arg  = domains_tsv.name.startsWith('NO_') ? '' : "--domains-tsv \"${domains_tsv}\""
    def outgroup_arg = (params.outgroup_cds && params.outgroup_id) ? "--outgroup-id \"${params.outgroup_id}\"" : "--outgroup-id \"\""
    """
    prepare_r_graphics_data.py \
        --cohort-csv "${cohort_csv}" \
        --codon-aln "${codon_aln}" \
        --pep-aln "${pep_aln}" \
        --phylogeo-tsv "${phylogeo_tsv}" \
        --gene-name "${params.gene_name}" \
        --ref-id "${params.ref_id}" \
        ${outgroup_arg} \
        ${domains_arg} \
        --window-codons ${params.window_codons} \
        --step-codons ${params.step_codons}
    """
}

process EXTRACT_SYNTENY {
    tag "${params.gene_name}_Synteny"
    publishDir "${params.outdir}/02_synteny", mode: 'copy'

    input:
    path synteny_manifest
    path query_cds

    output:
    path "${params.gene_name}_synteny.tsv", emit: synteny_tsv

    script:
    """
    extract_synteny.py \
        --manifest "${synteny_manifest}" \
        --query-cds "${query_cds}" \
        --window-kb ${params.synteny_window_kb} \
        --cache-dir "${projectDir}/data/synteny_cache" \
        --out-tsv "${params.gene_name}_synteny.tsv"
    """
}

process GENERATE_R_GRAPHICS {
    tag "${params.gene_name}_R_Figures"
    publishDir "${params.outdir}/08_graphics_R", mode: 'copy'

    input:
    path master_csv
    path treefile
    path hap_tsv
    path edges_tsv
    path sliding_window_tsv
    path domains_tsv
    path synteny_tsv
    path ploidy_geo_csv
    path lollipop_csv
    path domain_variants_csv
    path domain_summary_tsv

    output:
    path "Fig1_Sliding_Window_${params.gene_name}.{pdf,png}",         emit: fig1
    path "Fig2_Microsintenia_y_Red_${params.gene_name}.{pdf,png}",    emit: fig2
    path "Fig3_Filogenia_y_Red_${params.gene_name}.{pdf,png}",        emit: fig3
    path "Fig4_Mapa_Global_Ploidias_${params.gene_name}.{pdf,png}",   emit: fig4
    path "Fig4b_Mapa_Facetas_Ploidias_${params.gene_name}.{pdf,png}", emit: fig4b
    path "Fig5_Lollipop_y_Dominios_${params.gene_name}.{pdf,png}",    emit: fig5

    script:
    def domains_arg  = domains_tsv.name.startsWith('NO_') ? '' : "--domains \"${domains_tsv}\""
    def synteny_arg  = synteny_tsv.name.startsWith('NO_') ? '' : "--synteny \"${synteny_tsv}\""
    def outgroup_arg = (params.outgroup_cds && params.outgroup_id) ? "--outgroup-id \"${params.outgroup_id}\"" : "--outgroup-id \"\""
    """
    plot_phylodrop_graphics.R \
        --gene-name "${params.gene_name}" \
        --locus-label "${params.gene_locus_label}" \
        --ref-id "${params.ref_id}" \
        ${outgroup_arg} \
        --outgroup-label "${params.outgroup_label}" \
        --metadata "${master_csv}" \
        --tree "${treefile}" \
        --haplotypes "${hap_tsv}" \
        --edges "${edges_tsv}" \
        --sliding-window "${sliding_window_tsv}" \
        ${domains_arg} \
        ${synteny_arg} \
        --ploidy-geo "${ploidy_geo_csv}" \
        --lollipop "${lollipop_csv}" \
        --domain-variants "${domain_variants_csv}" \
        --domain-summary "${domain_summary_tsv}" \
        --outdir "."
    """
}

process LOCUS_ALIGNMENT {
    tag "${params.gene_name}_MAFFT_Locus"
    publishDir "${params.outdir}/09_locus_extendido", mode: 'copy'

    input:
    path locus_fastas
    path locus_regions_tsvs

    output:
    path "${params.gene_name}_all_unaligned_locus.fasta", emit: locus_unaligned
    path "${params.gene_name}_all_aligned_locus.fasta",   emit: locus_aln
    path "${params.gene_name}_all_locus_regions.tsv",     emit: merged_regions

    script:
    """
    python3 -c '
import glob
from Bio import SeqIO

seen = set()
with open("${params.gene_name}_all_unaligned_locus.fasta", "w") as out_f:
    for fa in sorted(glob.glob("*_locus.fasta")):
        for rec in SeqIO.parse(fa, "fasta"):
            if rec.id in seen:
                continue
            seen.add(rec.id)
            out_f.write(f">{rec.id}\\n{str(rec.seq).upper()}\\n")

hdr = None
with open("${params.gene_name}_all_locus_regions.tsv", "w") as out_r:
    for tsv in sorted(glob.glob("*_locus_regions.tsv")):
        lines = open(tsv).read().splitlines()
        if not lines:
            continue
        if hdr is None:
            hdr = lines[0]
            out_r.write(hdr + "\\n")
        for ln in lines[1:]:
            if ln.strip():
                out_r.write(ln + "\\n")
'
    mafft --auto --thread ${task.cpus} \
        "${params.gene_name}_all_unaligned_locus.fasta" > "${params.gene_name}_all_aligned_locus.fasta"
    """
}

process LOCUS_POPGEN {
    tag "${params.gene_name}_Locus_PopGen"
    publishDir "${params.outdir}/09_locus_extendido", mode: 'copy'

    input:
    path locus_aln
    path merged_regions
    path cohort_csv

    output:
    path "${params.gene_name}_locus_regions_ref.tsv",    emit: regions_ref
    path "${params.gene_name}_locus_popgen_summary.tsv", emit: summary_tsv
    path "${params.gene_name}_locus_sliding_window.tsv", emit: window_tsv

    script:
    def outgroup_arg = (params.outgroup_cds && params.outgroup_id) ? "--outgroup-id \"${params.outgroup_id}\"" : "--outgroup-id \"\""
    """
    locus_popgen_analysis.py \
        --gene "${params.gene_name}" \
        --locus-aln "${locus_aln}" \
        --regions-tsv "${merged_regions}" \
        --metadata "${cohort_csv}" \
        --ref-id "${params.ref_id}" \
        ${outgroup_arg} \
        --window-bp ${params.locus_window_bp} \
        --step-bp ${params.locus_step_bp} \
        --outdir "."
    """
}

process GENERATE_LOCUS_GRAPHICS {
    tag "${params.gene_name}_Locus_R"
    publishDir "${params.outdir}/08_graphics_R", mode: 'copy'

    input:
    path summary_tsv
    path window_tsv
    path regions_ref

    output:
    path "Fig6_Locus_Extendido_${params.gene_name}.{pdf,png}", emit: fig6

    script:
    """
    plot_locus_graphics.R \
        --gene-name "${params.gene_name}" \
        --locus-label "${params.gene_locus_label}" \
        --summary-tsv "${summary_tsv}" \
        --window-tsv "${window_tsv}" \
        --regions-tsv "${regions_ref}" \
        --outdir "."
    """
}

workflow {
    if (!file(params.query_cds).exists() || !file(params.cohort_combined_csv).exists()) {
        error """
        [phylodrop] No se encontraron los archivos de entrada requeridos:
          query_cds           : ${params.query_cds}
          cohort_combined_csv : ${params.cohort_combined_csv}
        Configura tu gen copiando 'configs/template_potato_gene.config' (-c configs/MI_GEN.config)
        o verifica la instalación ejecutando: nextflow run phylodrop.nf -profile test
        """.stripIndent().trim()
    }
    query_cds_ch       = Channel.value(file(params.query_cds, checkIfExists: true))
    outgroup_cds_ch    = params.outgroup_cds ? Channel.value(file(params.outgroup_cds, checkIfExists: true)) : Channel.value(file("${projectDir}/NO_OUTGROUP"))
    cohort_combined_ch = Channel.value(file(params.cohort_combined_csv, checkIfExists: true))
    domains_tsv_ch     = params.domains_tsv  ? Channel.value(file(params.domains_tsv, checkIfExists: true))  : Channel.value(file("${projectDir}/NO_DOMAINS"))
    if (params.synteny_tsv) {
        synteny_tsv_ch = Channel.value(file(params.synteny_tsv, checkIfExists: true))
    } else if (params.auto_synteny && params.synteny_manifest) {
        synteny_manifest_ch = Channel.value(file(params.synteny_manifest, checkIfExists: true))
        EXTRACT_SYNTENY(synteny_manifest_ch, query_cds_ch)
        synteny_tsv_ch = EXTRACT_SYNTENY.out.synteny_tsv
    } else {
        synteny_tsv_ch = Channel.value(file("${projectDir}/NO_SYNTENY"))
    }

    if (params.extraction_samplesheet) {
        samples_ch = Channel
            .fromPath(params.extraction_samplesheet, checkIfExists: true)
            .splitCsv(header: true)

        asm_ch = samples_ch
            .filter { row -> row.input_type == 'assembly' }
            .map { row -> tuple(row.sample_id.trim(), file(row.source_path.trim(), checkIfExists: true)) }

        phased_ch = samples_ch
            .filter { row -> row.input_type == 'cds_phased' }
            .map { row -> tuple(row.sample_id.trim(), file(row.source_path.trim(), checkIfExists: true)) }

        sra_ch = samples_ch
            .filter { row -> row.input_type == 'sra' }
            .map { row ->
                def acc = row.source_path.trim()
                def url = row.sra_url ? row.sra_url.trim() : "https://sra-pub-run-odp.s3.amazonaws.com/sra/${acc}/${acc}"
                tuple(row.sample_id.trim(), acc, url)
            }

        pre_cds_ch = samples_ch
            .filter { row -> row.input_type == 'preextracted_cds' }
            .map { row -> file(row.source_path.trim(), checkIfExists: true) }

        EXTRACT_ORTHOLOG_ASSEMBLY(asm_ch, query_cds_ch)
        EXTRACT_ORTHOLOG_PHASED(phased_ch, query_cds_ch)

        ref_cluster_ch = params.ref_cluster_fasta
            ? Channel.value(file("${params.ref_cluster_fasta}*"))
            : Channel.value(file("${projectDir}/NO_CLUSTER"))
        exons_bed_ch = params.exons_bed
            ? Channel.value(file(params.exons_bed, checkIfExists: true))
            : Channel.value(file("${projectDir}/NO_EXONS_BED"))

        EXTRACT_ORTHOLOG_SRA(sra_ch, ref_cluster_ch, exons_bed_ch)

        all_cds_ch = pre_cds_ch
            .mix(EXTRACT_ORTHOLOG_ASSEMBLY.out.cds.flatten())
            .mix(EXTRACT_ORTHOLOG_PHASED.out.cds.flatten())
            .mix(EXTRACT_ORTHOLOG_SRA.out.cds.flatten())
            .collect()

        all_metrics_ch = Channel.empty()
            .mix(EXTRACT_ORTHOLOG_ASSEMBLY.out.metrics.flatten())
            .mix(EXTRACT_ORTHOLOG_PHASED.out.metrics.flatten())
            .mix(EXTRACT_ORTHOLOG_SRA.out.metrics.flatten())
            .collect()
            .ifEmpty([])

        all_locus_fa_ch = Channel.empty()
            .mix(EXTRACT_ORTHOLOG_ASSEMBLY.out.locus_fasta.flatten())
            .mix(EXTRACT_ORTHOLOG_SRA.out.locus_fasta.flatten())
            .collect()
            .filter { it.size() >= 2 }

        all_locus_reg_ch = Channel.empty()
            .mix(EXTRACT_ORTHOLOG_ASSEMBLY.out.locus_regions.flatten())
            .mix(EXTRACT_ORTHOLOG_SRA.out.locus_regions.flatten())
            .collect()
            .ifEmpty([])
    } else {
        def locus_src  = params.preextracted_locus_dir ?: params.preextracted_dir
        all_cds_ch     = Channel.fromPath("${params.preextracted_dir}/*_CDS.fasta").collect()
        all_metrics_ch = Channel.fromPath("${params.preextracted_dir}/*_metrics.tsv").collect().ifEmpty([])
        all_locus_fa_ch  = Channel.fromPath("${locus_src}/*_locus.fasta").collect().filter { it.size() >= 2 }
        all_locus_reg_ch = Channel.fromPath("${locus_src}/*_locus_regions.tsv").collect().ifEmpty([])
    }

    CODON_ALIGNMENT(
        all_cds_ch,
        query_cds_ch,
        outgroup_cds_ch
    )

    PHYLOGENY_IQTREE(CODON_ALIGNMENT.out.codon_aln)

    SELECTION_PRESSURE(
        cohort_combined_ch,
        CODON_ALIGNMENT.out.codon_aln,
        domains_tsv_ch
    )

    HAPLOTYPE_NETWORK(
        cohort_combined_ch,
        CODON_ALIGNMENT.out.codon_aln
    )

    PHYLOGEO_REPORT(
        cohort_combined_ch,
        all_metrics_ch,
        CODON_ALIGNMENT.out.codon_aln,
        CODON_ALIGNMENT.out.pep_aln,
        PHYLOGENY_IQTREE.out.treefile,
        HAPLOTYPE_NETWORK.out.hap_tsv
    )

    PREPARE_R_GRAPHICS_DATA(
        cohort_combined_ch,
        CODON_ALIGNMENT.out.codon_aln,
        CODON_ALIGNMENT.out.pep_aln,
        PHYLOGEO_REPORT.out.summary_tsv,
        domains_tsv_ch
    )

    GENERATE_R_GRAPHICS(
        PREPARE_R_GRAPHICS_DATA.out.master_csv,
        PHYLOGENY_IQTREE.out.treefile,
        HAPLOTYPE_NETWORK.out.hap_tsv,
        HAPLOTYPE_NETWORK.out.edges_tsv,
        PREPARE_R_GRAPHICS_DATA.out.sliding_window_tsv,
        domains_tsv_ch,
        synteny_tsv_ch,
        PREPARE_R_GRAPHICS_DATA.out.ploidy_geo_csv,
        PREPARE_R_GRAPHICS_DATA.out.lollipop_csv,
        PREPARE_R_GRAPHICS_DATA.out.domain_variants_csv,
        SELECTION_PRESSURE.out.domain_tsv
    )

    if (params.analyze_locus) {
        if (file("${projectDir}/bin/locus_popgen_analysis.py").exists() && file("${projectDir}/bin/plot_locus_graphics.R").exists()) {
            LOCUS_ALIGNMENT(all_locus_fa_ch, all_locus_reg_ch)
            LOCUS_POPGEN(
                LOCUS_ALIGNMENT.out.locus_aln,
                LOCUS_ALIGNMENT.out.merged_regions,
                cohort_combined_ch
            )
            GENERATE_LOCUS_GRAPHICS(
                LOCUS_POPGEN.out.summary_tsv,
                LOCUS_POPGEN.out.window_tsv,
                LOCUS_POPGEN.out.regions_ref
            )
        } else {
            log.warn "Extended locus scripts not found in bin/; skipping LOCUS_* processes."
        }
    }
}

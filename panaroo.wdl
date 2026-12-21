version 1.0

workflow panaroo {
    input {
        Array[File] gffs
        String clean_mode = "strict"
        String? alignment_type
        String aligner = "mafft"
        Float core_threshold = 0.95
        Boolean remove_invalid_genes = true
        String panaroo_opts = ""
        String docker = "staphb/panaroo:latest"
        Int cpu = 8
        Int memory = 32
        Int? disk_size
    }

    call run_panaroo {
        input:
            gffs = gffs,
            clean_mode = clean_mode,
            alignment_type = alignment_type,
            aligner = aligner,
            core_threshold = core_threshold,
            remove_invalid_genes = remove_invalid_genes,
            panaroo_opts = panaroo_opts,
            docker = docker,
            cpu = cpu,
            memory = memory,
            disk_size = disk_size
    }

    output {
        String  panaroo_version = run_panaroo.version
        File    summary_statistics = run_panaroo.summary_statistics
        File    gene_presence_absence = run_panaroo.gene_presence_absence
        File    gene_presence_absence_roary = run_panaroo.gene_presence_absence_roary
        File    gene_presence_absence_rtab = run_panaroo.gene_presence_absence_rtab
        File    struct_presence_absence_rtab = run_panaroo.struct_presence_absence_rtab
        File    pan_genome_reference = run_panaroo.pan_genome_reference
        File    final_graph = run_panaroo.final_graph
        File    gene_data = run_panaroo.gene_data
        File    combined_dna_cds = run_panaroo.combined_dna_cds
        File    combined_protein_cds = run_panaroo.combined_protein_cds
        File?   core_gene_alignment = run_panaroo.core_gene_alignment
        File?   core_gene_alignment_filtered = run_panaroo.core_gene_alignment_filtered
        File?   core_alignment_header = run_panaroo.core_alignment_header
        File    output_archive = run_panaroo.output_archive
    }
}

task run_panaroo {
    input {
        Array[File] gffs
        String clean_mode = "strict"     # strict, moderate, or sensitive
        String? alignment_type           # core or pan; omit to skip alignment
        String aligner = "mafft"         # prank, clustal, or mafft
        Float core_threshold = 0.95
        Boolean remove_invalid_genes = true
        String panaroo_opts = ""
        String docker = "staphb/panaroo:latest"
        Int cpu = 8
        Int memory = 32
        Int? disk_size
    }
    Int computed_disk_size = select_first([disk_size, ceil(size(gffs, "GB") * 5) + 32])

    command <<<
        set -euo pipefail

        panaroo --version 2>&1 | tail -n1 | sed 's/^panaroo //' | tee VERSION

        # Panaroo accepts a file listing one GFF per line.
        cp ~{write_lines(gffs)} gff_list.txt

        panaroo \
            -i gff_list.txt \
            -o results \
            --clean-mode ~{clean_mode} \
            ~{'-a ' + alignment_type} \
            --aligner ~{aligner} \
            --core_threshold ~{core_threshold} \
            ~{if remove_invalid_genes then '--remove-invalid-genes' else ''} \
            -t ~{cpu} \
            ~{panaroo_opts}

        tar -czf panaroo_results.tar.gz results
    >>>

    output {
        String version = read_string("VERSION")
        File summary_statistics = "results/summary_statistics.txt"
        File gene_presence_absence = "results/gene_presence_absence.csv"
        File gene_presence_absence_roary = "results/gene_presence_absence_roary.csv"
        File gene_presence_absence_rtab = "results/gene_presence_absence.Rtab"
        File struct_presence_absence_rtab = "results/struct_presence_absence.Rtab"
        File pan_genome_reference = "results/pan_genome_reference.fa"
        File final_graph = "results/final_graph.gml"
        File gene_data = "results/gene_data.csv"
        File combined_dna_cds = "results/combined_DNA_CDS.fasta"
        File combined_protein_cds = "results/combined_protein_CDS.fasta"
        File? core_gene_alignment = "results/core_gene_alignment.aln"
        File? core_gene_alignment_filtered = "results/core_gene_alignment_filtered.aln"
        File? core_alignment_header = "results/core_alignment_header.embl"
        File output_archive = "panaroo_results.tar.gz"
    }
    runtime {
        docker: docker
        cpu: cpu
        memory: memory + " GB"
        disks: "local-disk " + computed_disk_size + " SSD"
        disk: computed_disk_size + " GB"
    }
}

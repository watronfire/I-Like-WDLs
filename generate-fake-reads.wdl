version 1.0

workflow ncbi_to_fake_reads {
    input {
        String sample_name
        File assembly
        Int read_length = 150
        Int required_coverage = 30
        Int disk_size = 16 # in GiB? Should check the size of the input.
        Int memory = 4
        Int cpu = 1
    }
    call bbmap_randomreads {
        input:
            sample_name = sample_name,
            assembly = assembly,
            read_length = read_length,
            required_coverage = required_coverage,
            disk_size = disk_size,
            memory = memory,
            cpu = cpu,
    }

    output {
        File    assembly_read1 = bbmap_randomreads.read1
        File    assembly_read2 = bbmap_randomreads.read2
    }
}

task bbmap_randomreads {
    input {
        String sample_name
        File assembly
        Int read_length = 150
        Int required_coverage = 30
        Int cpu = 1
        Int memory = 4
        String docker = "evolbioinfo/bbmap:v39.01"
        Int disk_size = 16
    }

    Int overlap = round( read_length / (0.5 * required_coverage ) )

    command <<<
    randomreads.sh \
        ref=~{assembly} \
        out1=~{sample_name}.R1.fastq.gz \
        out2=~{sample_name}.R2.fastq.gz \
        length=~{read_length} \
        coverage=~{required_coverage} \
        overlap=~{overlap} \
        illuminanames=t \
        paired=t
    >>>
    output {
        File read1 = "~{sample_name}.R1.fastq.gz"
        File read2 = "~{sample_name}.R2.fastq.gz"
    }
    runtime {
        memory: "~{memory} GB"
        cpu: cpu
        docker: docker
        disks:  "local-disk " + disk_size + " SSD"
        disk: disk_size + " GB"
    }
}

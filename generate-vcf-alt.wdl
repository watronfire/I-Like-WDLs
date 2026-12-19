version 1.0

workflow generate_vcf_alt {
    input {
        Array[File] consensus_sequences
        File reference = "gs://bacpage-resources/vc_reference.fasta"
        Array[String] sample_names
        Array[String] replacement_names

        Boolean perform_filtering = false
        Float max_fraction_missing = 0.10
        Int max_private_variants = 150
        Int max_total_variants = 1000

        Int disk_size = 16 # in GiB? Should check the size of the input.
        Int memory = 16
        Int cpu = 4
    }

    Boolean rename_samples = defined( replacement_names )

    call generate_vcf {
        input:
            consensus_sequences = consensus_sequences,
            reference = reference,
            cpu = cpu,
            memory = memory,
            disk_size = disk_size
    }

    if (rename_samples) {
        call rename_vcf {
            input:
                vcf = generate_vcf.vcf,
                original_names = sample_names,
                replacement_names = replacement_names
        }
    }

    # Filtering operates on the renamed VCF, so it is gated on renaming too.
    if (rename_samples && perform_filtering) {
        call filter_vcf {
            input:
                vcf = select_first( [rename_vcf.renamed_vcf] ),
                max_fraction_missing = max_fraction_missing,
                max_private_variants = max_private_variants,
                max_total_variants = max_total_variants
        }
    }


    output {
        File    vcf = generate_vcf.vcf
        File?   renamed_vcf = rename_vcf.renamed_vcf
        File?   cleaned_alignment = filter_vcf.cleaned_alignment
        File?   filtering_report = filter_vcf.filtering_report
    }
}

task generate_vcf {
    input {
        Array[File] consensus_sequences
        File reference
        Int cpu = 4
        Int memory = 16
        String docker = "quay.io/biocontainers/ucsc-fatovcf:482--hdc0a859_1"
        Int disk_size = 16
    }

    command <<<
        # concatenate reference
        echo "Concatenating reference"
        sed '1h;/>/d;H;$!d;x;s/\\n/@/;s/\\n//g;s/@/\\n/' ~{reference} | sed -e '$a\\' > concat_reference.fasta
        REFERENCE=$(head -n1 ~{reference} | cut -f2 -d \> | cut -f1 -d" ")

        # Generate fasta alignment
        echo "Generating fasta alignment"
        cat concat_reference.fasta ~{sep=" " consensus_sequences} > temp_alignment.fasta

        # Convert to VCF
        echo "Generating VCF alignment with snp-sites"
        faToVcf -ambiguousToN -vcfChrom=${REFERENCE} temp_alignment.fasta alignment.vcf
    >>>
    output {
        File vcf = "alignment.vcf"
    }
    runtime {
        memory: "~{memory} GB"
        cpu: cpu
        docker: docker
        disks:  "local-disk " + disk_size + " SSD"
        disk: disk_size + " GB"
    }
}

task rename_vcf {
    input {
        File vcf
        Array[String] original_names
        Array[String] replacement_names
        Int cpu = 1
        Int memory = 4
        String docker = "staphb/bcftools:1.22"
        Int disk_size = 4
    }

    Array[Array[String]] names = transpose( [original_names, replacement_names] )
    File names_f = write_tsv( names )

    command <<<
        cat << EOF > header.txt
        ##FILTER=<ID=PASS,Description="All filters passed">
        ##contig=<ID=AE003852,length=4033501>
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        ##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes">
        ##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">
        EOF

        bcftools annotate --header-lines header.txt ~{vcf} | bcftools reheader --samples ~{names_f} | bcftools view -Oz -o renamed_alignment.vcf.gz
    >>>
    output {
        File renamed_vcf = "renamed_alignment.vcf.gz"
    }
    runtime {
        memory: "~{memory} GB"
        cpu: cpu
        docker: docker
        disks:  "local-disk " + disk_size + " SSD"
        disk: disk_size + " GB"
    }
}


task filter_vcf {
    input {
        File vcf
        Float max_fraction_missing = 0.10
        Int max_private_variants = 150
        Int max_total_variants = 1000
        Int cpu = 1
        Int memory = 4
        String docker = "staphb/bcftools:1.22"
        Int disk_size = 16
    }

    command <<<
        set -euo pipefail

        bcftools query -l ~{vcf} > samples.txt
        N_SAMPLES=$(wc -l < samples.txt)
        N_RECORDS=$(bcftools view -H ~{vcf} | wc -l)
        echo "Samples in input: ${N_SAMPLES}; records: ${N_RECORDS}"

        # Per-sample missing/reference/variant counts. For haploid calls bcftools
        # reports these in nHapRef/nHapAlt/nMissing; the *Hom columns are added
        # so the same code also works if any call is written as a diploid homozygote.
        echo "Collecting per-sample counts"
        bcftools stats -s - ~{vcf} > stats.txt
        awk -F'\t' -v OFS='\t' '$1=="PSC"{
            ref=$4+$12; var=$5+$13; miss=$14
            print $3, miss, ref, var, miss+ref+var
        }' stats.txt > totals.tsv

        # Guard against PSC column drift between bcftools versions: every sample is
        # called at every record, so the three counts must sum to the record count.
        BAD_TOTALS=$(awk -F'\t' -v n="${N_RECORDS}" '$5!=n' totals.tsv | wc -l)
        if [ "${BAD_TOTALS}" -ne 0 ]; then
            echo "ERROR: ${BAD_TOTALS} samples have counts that do not sum to ${N_RECORDS}." >&2
            echo "The bcftools stats PSC columns are probably not where this task expects." >&2
            exit 1
        fi

        # Private (singleton) load: variants carried by exactly one sample.
        # --min-ac 1 --max-ac 1 selects those sites; within each such site the
        # single carrier is the one genotype that is neither reference nor missing,
        # so its position in the concatenated GT string identifies the sample.
        echo "Collecting per-sample singleton counts"
        bcftools view --min-ac 1 --max-ac 1 ~{vcf} \
            | bcftools query -f '[%GT]\n' \
            | awk -v OFS='\t' '
                NR==FNR { name[++n]=$0; next }
                {
                    # One character per sample: the haploid assumption this trick needs.
                    if (length($0) != n) {
                        printf("ERROR: genotype string is %d chars for %d samples; calls are not haploid.\n", length($0), n) > "/dev/stderr"
                        exit 1
                    }
                    i=match($0, /[^0.]/); if (i>0) priv[i]++
                }
                END { for (j=1; j<=n; j++) print name[j], priv[j]+0 }
              ' samples.txt - > private.tsv

        # Apply thresholds. Every sample sees the same number of records, so the
        # missing fraction is taken against that sample's own total.
        echo "Applying thresholds"
        : > pass.txt
        awk -F'\t' -v OFS='\t' \
            -v maxmiss=~{max_fraction_missing} \
            -v maxpriv=~{max_private_variants} \
            -v maxvar=~{max_total_variants} '
            BEGIN { print "sample","missing","reference","variants","total","frac_missing","private","keep" }
            NR==FNR { priv[$1]=$2; next }
            {
                total=$5
                if (total==0) { next }
                fm=$2/total; p=priv[$1]+0; v=$4
                keep=(fm<=maxmiss && p<=maxpriv && v<=maxvar)
                print $1, $2, $3, v, total, fm, p, (keep ? "pass" : "fail")
                if (keep) { print $1 > "pass.txt" }
            }' private.tsv totals.tsv > filtering_report.tsv

        N_PASS=$(wc -l < pass.txt)
        echo "Samples passing filters: ${N_PASS} of ${N_SAMPLES}"
        if [ "${N_PASS}" -eq 0 ]; then
            echo "ERROR: no samples passed the filters; thresholds are too strict." >&2
            exit 1
        fi

        # Subset to the passing samples and drop sites left invariant by their removal.
        echo "Writing cleaned alignment"
        bcftools view -S pass.txt --min-ac 1 -Oz -o cleaned_alignment.vcf.gz ~{vcf}
        bcftools index -t cleaned_alignment.vcf.gz
    >>>
    output {
        File cleaned_alignment = "cleaned_alignment.vcf.gz"
        File filtering_report = "filtering_report.tsv"
    }
    runtime {
        memory: "~{memory} GB"
        cpu: cpu
        docker: docker
        disks:  "local-disk " + disk_size + " SSD"
        disk: disk_size + " GB"
    }
}

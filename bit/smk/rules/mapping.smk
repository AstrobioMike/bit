# Mapping each sample's reads to an assembly, shared by the metagenomics and magrec workflows: bowtie2 for short reads
# (each assembly is indexed once, so with a co-assembly every sample's reads go to the one index), minimap2 for long
# reads; or, in magrec, BAM files given of the reads mapped already, which are taken in place of mapping here.
#
# Pulled in with `include:` after these are defined:
#   sample_ID_list, paired_end, mapping_dir, logs_dir, benchmarks_dir
#   asm_of(ID)        the name of the assembly sample ID's reads are mapped to (its own, or the co-assembly)
#   asm_path(name)    that assembly's fasta (the run's copy, its contig names starting with "<assembly name>_")
#   reads_of(ID)      the sample's read files ([R1, R2], or [reads] when single-end)
#   given_bams        {sample ID: BAM file} given in place of mapping here (empty when mapping here)
#   long_reads        None, or "ont" / "hifi" (minimap2's map-ont / map-hifi preset) for long reads
# and config holding: threads, mapping_mem
# Writes, per sample: <mapping_dir><ID>.bam (sorted and indexed), <ID>-mapping-info.txt (bowtie2's summary, or one in
# its form: "<N> reads; of these:" and the overall alignment rate) and <ID>-mapped-reads-per-contig.tsv (samtools
# idxstats).

import re

asm_names = sorted({asm_of(ID) for ID in sample_ID_list})

wildcard_constraints:
    asm = "|".join(re.escape(name) for name in asm_names) or "[^/]+"

MINIMAP2_PRESET = {"ont": "map-ont", "hifi": "map-hifi"}


if given_bams:

    rule import_bam:
        # a BAM file given: its reference names get the assembly's name in front (as the run's copy of the assembly
        # has them), it's sorted if it isn't already, and its reads are counted the way bowtie2's summary has them
        conda:
            env("mapping.yaml")
        input:
            bam = lambda wildcards: given_bams[wildcards.ID],
            assembly = lambda wildcards: asm_path(asm_of(wildcards.ID))
        params:
            asm = lambda wildcards: asm_of(wildcards.ID),
            header = mapping_dir + "{ID}-header.tmp",
            pairs = "2" if paired_end else "1"
        threads:
            config["threads"]
        resources:
            cpus = config["threads"],
            mem_mb = config["mapping_mem"]
        output:
            bam = mapping_dir + "{ID}.bam",
            mapping_info = mapping_dir + "{ID}-mapping-info.txt",
            contig_reads = mapping_dir + "{ID}-mapped-reads-per-contig.tsv"
        log:
            logs_dir + "{ID}-bam-import.log"
        benchmark:
            benchmarks_dir + "import_bam-{ID}-benchmarks.tsv"
        shell:
            r"""
            # every reference in the BAM file needs to be a contig of the assembly
            samtools view -H {input.bam} > {params.header} 2> {log}
            missing=$(awk -F '\t' -v p="{params.asm}_" ' NR == FNR {{ if ($0 ~ /^>/) {{ split(substr($0, 2), f, " "); n = f[1]; if (substr(n, 1, length(p)) == p) n = substr(n, length(p) + 1); asm[n] = 1 }} next }}
                                    $1 == "@SQ" {{ for (i = 2; i <= NF; i++) if ($i ~ /^SN:/ && !(substr($i, 4) in asm)) print substr($i, 4) }} ' \
                          {input.assembly} {params.header} | head -n 3 | tr '\n' ' ')
            if [ -n "${{missing}}" ]; then
                printf "\n    The BAM file '{input.bam}' has references that aren't contigs of its assembly (e.g., ${{missing}}).\n    Its reads need to have been mapped to the same assembly given with -a.\n\n" | tee -a {log}
                rm -f {params.header}
                exit 1
            fi

            # the assembly's name in front of each reference name; sorted unless it is already
            sed '/^@SQ/ s/\tSN:/\tSN:{params.asm}_/' {params.header} > {params.header}.new && mv {params.header}.new {params.header}
            if grep -q '^@HD.*SO:coordinate' {params.header}; then
                samtools reheader {params.header} {input.bam} > {output.bam} 2>> {log}
            else
                samtools reheader {params.header} {input.bam} 2>> {log} | samtools sort -@ {threads} -o {output.bam} - 2>> {log}
            fi
            rm -f {params.header}

            samtools index {output.bam} 2>> {log}
            samtools idxstats {output.bam} > {output.contig_reads} 2>> {log}

            # the reads' total is only known when the BAM file has the unmapped reads in it too (bowtie2's summary
            # counts pairs when paired, so the primary records are halved then)
            unmapped=$(samtools view -c -f 4 {output.bam})
            if [ "${{unmapped}}" -gt 0 ]; then
                primary=$(samtools view -c -F 0x900 {output.bam})
                mapped=$(samtools view -c -F 0x904 {output.bam})
                awk -v n="${{primary}}" -v m="${{mapped}}" -v p="{params.pairs}" ' BEGIN {{ printf "%d reads; of these:\n%.2f%% overall alignment rate\n", n / p, (n ? 100 * m / n : 0) }} ' > {output.mapping_info}
            else
                printf "The BAM file given has no unmapped reads in it, so the total number of reads isn't known.\n" > {output.mapping_info}
            fi
            """

elif long_reads:

    rule mapping:
        # long reads, with minimap2 (no index step needed)
        conda:
            env("mapping.yaml")
        input:
            assembly = lambda wildcards: asm_path(asm_of(wildcards.ID)),
            reads = lambda wildcards: reads_of(wildcards.ID)
        params:
            preset = MINIMAP2_PRESET[long_reads] if long_reads else "",
            all_bam = mapping_dir + "{ID}-all.tmp.bam"
        threads:
            config["threads"]
        resources:
            cpus = config["threads"],
            mem_mb = config["mapping_mem"]
        output:
            bam = mapping_dir + "{ID}.bam",
            mapping_info = mapping_dir + "{ID}-mapping-info.txt",
            contig_reads = mapping_dir + "{ID}-mapped-reads-per-contig.tsv"
        log:
            logs_dir + "{ID}-mapping.log"
        benchmark:
            benchmarks_dir + "run_mapping-{ID}-benchmarks.tsv"
        shell:
            r"""
            # only running if the assembly produced anything
            if [ -s {input.assembly} ]; then

                minimap2 -ax {params.preset} --secondary=no -t {threads} {input.assembly} {input.reads} 2> {log} | samtools sort -@ {threads} -o {params.all_bam} - 2>> {log}

                # a summary in bowtie2's form (the reads given, the share that mapped), then the mapped reads only
                total=$(samtools view -c -F 0x900 {params.all_bam})
                mapped=$(samtools view -c -F 0x904 {params.all_bam})
                awk -v n="${{total}}" -v m="${{mapped}}" ' BEGIN {{ printf "%d reads; of these:\n%.2f%% overall alignment rate\n", n, (n ? 100 * m / n : 0) }} ' > {output.mapping_info}
                samtools view -b -F 4 -o {output.bam} {params.all_bam} 2>> {log}
                rm -f {params.all_bam}

                # reads mapped to each contig (for the share of the reads the assembly, bins and MAGs account for)
                samtools index {output.bam} 2>> {log}
                samtools idxstats {output.bam} > {output.contig_reads} 2>> {log}

            else

                touch {output.bam} {output.mapping_info} {output.contig_reads}
                printf "Mapping not performed because the assembly didn't produce anything.\n" > {log}

            fi
            """

else:

    rule index_assembly:
        conda:
            env("mapping.yaml")
        input:
            lambda wildcards: asm_path(wildcards.asm)
        output:
            temp(directory(mapping_dir + "{asm}-index"))
        threads:
            config["threads"]
        resources:
            cpus = config["threads"],
            mem_mb = config["mapping_mem"]
        log:
            logs_dir + "{asm}-index.log"
        benchmark:
            benchmarks_dir + "index_assembly-{asm}-benchmarks.tsv"
        shell:
            r"""
            mkdir -p {output}
            # only if the assembly produced anything
            if [ -s {input} ]; then
                bowtie2-build --threads {threads} {input} {output}/index > {log} 2>&1
            else
                printf "Not indexed because the assembly didn't produce anything.\n" > {log}
            fi
            """


    rule mapping:
        conda:
            env("mapping.yaml")
        input:
            index = lambda wildcards: mapping_dir + asm_of(wildcards.ID) + "-index",
            assembly = lambda wildcards: asm_path(asm_of(wildcards.ID)),
            reads = lambda wildcards: reads_of(wildcards.ID)
        params:
            reads_args = lambda wildcards, input: "-1 " + input.reads[0] + " -2 " + input.reads[1] if paired_end else "-U " + input.reads[0]
        threads:
            config["threads"]
        resources:
            cpus = config["threads"],
            mem_mb = config["mapping_mem"]
        output:
            bam = mapping_dir + "{ID}.bam",
            mapping_info = mapping_dir + "{ID}-mapping-info.txt",
            contig_reads = mapping_dir + "{ID}-mapped-reads-per-contig.tsv"
        log:
            logs_dir + "{ID}-mapping.log"
        benchmark:
            benchmarks_dir + "run_mapping-{ID}-benchmarks.tsv"
        shell:
            r"""
            # only running if the assembly produced anything
            if [ -s {input.assembly} ]; then

                bowtie2 --mm -q --threads {threads} -x {input.index}/index {params.reads_args} --no-unal 2> {output.mapping_info} | samtools sort -@ {threads} -o {output.bam} - 2> {log}

                # reads mapped to each contig (for the share of the reads the assembly, bins and MAGs account for)
                samtools index {output.bam} 2>> {log}
                samtools idxstats {output.bam} > {output.contig_reads} 2>> {log}

            else

                touch {output.bam} {output.mapping_info} {output.contig_reads}
                printf "Mapping not performed because the assembly didn't produce anything.\n" > {log}

            fi
            """

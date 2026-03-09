sample_ids = [f"S{x}" for x in range(1,9)]
bias_modes = ["all_bias", "unbiased", "pos_3prime_bias_high"]

GTF_FILE = "/project/itmatlab/index/STAR-2.7.6a_indexes/GRCm38.ensemblv102/Mus_musculus.GRCm38.102.gtf"
SALMON_INDEX = "/project/itmatlab/index/SALMON-1.9.0_indexes/GRCm38.ensemblv102/salmon_index"
STAR_INDEX = "/project/itmatlab/index/STAR-2.7.10b_indexes/GRCm38.ensemblv102"
GTF_SQLITE = "/project/itmatlab/for_tom/sra_transcripts/data/Mus_musculus.GRCm38.102.gtf.sqlite"
R_GENOMES_CONTAINER = "/project/itmatlab/for_tom/sra_transcripts/images/R_genomes.sif"


rule all:
    localrule: True
    input:
        "data/all_bias.tar.gz",
        "data/unbiased.tar.gz",
        "data/beers.true_TPM.parquet",
        "data/beers.true_read_counts.parquet",
        expand("processed/{bias_mode}/samples/{sample_id}/quant.sf", bias_mode = bias_modes, sample_id = sample_ids),
        expand("processed/{bias_mode}/samples/{sample_id}/bam/Aligned.sortedByCoord.out.bam", bias_mode = bias_modes, sample_id = sample_ids),
        expand("processed/{bias_mode}/samples/{sample_id}/transcript_coverage.txt.gz", bias_mode = bias_modes, sample_id = sample_ids),
        expand("processed/{bias_mode}/samples/{sample_id}/transcript_coverage.beers_output.txt.gz", bias_mode = bias_modes, sample_id = sample_ids),
        expand("processed/{bias_mode}/samples/{sample_id}/global_valley_score.beers_output.txt", bias_mode=bias_modes, sample_id = sample_ids),
        expand("processed/{bias_mode}/samples/{sample_id}/global_valley_score.txt", bias_mode=bias_modes, sample_id = sample_ids),

rule download_true_tpm:
    output:
        "data/beers.true_TPM.parquet"
    shell:
        "wget https://s3.amazonaws.com/itmat.data/BEERS2/datasets/MouseLiver/beers.true_TPM.parquet -O {output}"

rule download_true_read_counts:
    output:
        "data/beers.true_read_counts.parquet"
    shell:
        "wget https://s3.amazonaws.com/itmat.data/BEERS2/datasets/MouseLiver/beers.true_read_counts.parquet -O {output}"

rule download_raw:
    output:
        "data/{bias_mode}.tar.gz",
    shell:
        "wget https://s3.amazonaws.com/itmat.data/BEERS2/datasets/MouseLiver/fastqs/{wildcards.bias_mode}.tar.gz -O {output}"

rule download_beers_bam:
    output:
        "data/bam/{bias_mode}/BEERS_output.{bias_mode}.sample{i}.bam"
    shell:
        "wget https://s3.amazonaws.com/itmat.data/BEERS2/datasets/MouseLiver/dataset/BEERS_output.{wildcards.bias_mode}.sample{wildcards.i}.bam -O {output}"

rule run_star:
    input:
        index = STAR_INDEX,
        gtf_file = GTF_FILE,
        data_dir = "data/data/{bias_mode}",
    output:
        bam = "processed/{bias_mode}/samples/{sample_id}/bam/Aligned.sortedByCoord.out.bam",
        quants = "processed/{bias_mode}/samples/{sample_id}/bam/ReadsPerGene.out.tab",
    params:
        outdir = "processed/{bias_mode}/samples/{sample_id}/bam/",
        R1_in = "data/data/{bias_mode}/beers/results/{sample_id}_L1_R1.fastq",
        R2_in = "data/data/{bias_mode}/beers/results/{sample_id}_L1_R2.fastq",
    threads: 6
    resources:
        mem_mb = 36_000,
    shell:
        "STAR --runThreadN {threads} --genomeDir {input.index} --readFilesIn {params.R1_in} {params.R2_in} --outFileNamePrefix {params.outdir} --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts"

rule extract_raw:
    input:
        "data/{bias_mode}.tar.gz"
    output:
        directory("data/data/{bias_mode}/")
    shell:
        "tar -xvf {input} -C data/"

rule count_aligned_reads:
    input:
        "processed/{bias_mode}/samples/{sample_id}/bam/Aligned.sortedByCoord.out.bam",
    output:
        "processed/{bias_mode}/samples/{sample_id}/aligned_read_counts.txt"
    shell:
        "samtools view -c -f 3 {input} > {output}"

rule downsample_reads:
    input:
        data_dir = "data/data/{bias_mode}",
        aligned_read_counts = "processed/{bias_mode}/samples/{sample_id}/aligned_read_counts.txt",
        desired_read_counts = "processed/all_bias/samples/{sample_id}/aligned_read_counts.txt", # we downsample to the same as in all_bias
    output:
        R1 = "processed/{bias_mode}/samples/{sample_id}/downsampled.R1.fastq.gz",
        R2 = "processed/{bias_mode}/samples/{sample_id}/downsampled.R2.fastq.gz",
    params:
        R1_in = "data/data/{bias_mode}/beers/results/{sample_id}_L1_R1.fastq",
        R2_in = "data/data/{bias_mode}/beers/results/{sample_id}_L1_R2.fastq",
    shell:
        "python scripts/downsample_fastqs.py {params.R1_in} {params.R2_in} {output.R1} {output.R2} --desired_read_count `cat {input.desired_read_counts}` --starting_read_count `cat {input.aligned_read_counts}`"

rule run_salmon:
    input:
        index = SALMON_INDEX,
        gtf_file = GTF_FILE,
        R1 = "processed/{bias_mode}/samples/{sample_id}/downsampled.R1.fastq.gz",
        R2 = "processed/{bias_mode}/samples/{sample_id}/downsampled.R2.fastq.gz",
    output:
        "processed/{bias_mode}/samples/{sample_id}/quant.sf"
    params:
        out_folder = "processed/{bias_mode}/samples/{sample_id}/"
    threads: 6
    resources:
        mem_mb=25000,
    run:
        args = "-l A --softclip --softclipOverhangs -p 6"
        #args += ' --gcBias'
        args += ' --posBias'
        #args += ' --seqBias'
        shell(f"salmon quant -i {input.index} -g {input.gtf_file} {args} -1 {input.R1} -2 {input.R2} -o {params.out_folder} --numBootstraps 30")

rule index_BAMS:
    input:
        bam = "{file}.sortedByCoord.out.bam"
    output:
        bam = "{file}.sortedByCoord.out.bam.bai"
    resources:
        mem_mb = 4_000
    shell:
        "samtools index {input}"


rule select_genes:
    input:
        quants = expand("processed/unbiased/samples/{sample_id}/bam/ReadsPerGene.out.tab", sample_id=sample_ids),
        ensdb = GTF_SQLITE,
    output:
        outfile = "data/high_expressed_single_isoform_genes.txt"
    script:
        "scripts/select_genes.py"

rule transcript_coverage:
    input:
        ensdb = GTF_SQLITE,
        bam = "processed/{bias_mode}/samples/{sample_id}/bam/Aligned.sortedByCoord.out.bam",
        bai = "processed/{bias_mode}/samples/{sample_id}/bam/Aligned.sortedByCoord.out.bam.bai",
        transcripts = "data/high_expressed_single_isoform_genes.txt",
    output:
        cov = "processed/{bias_mode}/samples/{sample_id}/transcript_coverage.txt.gz"
    resources:
        mem_mb = 12_000,
    params:
        paired = True, # Only handle paired data
        strandedness = 'forward',
        min_total_cov = 200,
    container:
        R_GENOMES_CONTAINER
    script:
        "scripts/transcript_coverage.R"

rule sort_beers_bam:
    input:
        "data/bam/{bias_mode}/BEERS_output.{bias_mode}.sample{i}.bam"
    output:
        "processed/{bias_mode}/samples/S{i}/beers_output.Aligned.sortedByCoord.out.bam"
    params:
        tempprefix = "processed/{bias_mode}/samples/S{i}/temp.beers_output.sort"
    resources:
        mem_mb = 6_000
    shell:
        "samtools sort -o {output} -T {params.tempprefix} {input}"

rule repair_beers_output:
    input:
        bam = "processed/{bias_mode}/samples/{sample_id}/beers_output.Aligned.sortedByCoord.out.bam",
    output:
        bam = "processed/{bias_mode}/samples/{sample_id}/beers_output.repaired.Aligned.sortedByCoord.out.bam",
    resources:
        mem_mb = 6_000
    shell:
        "samtools view -h {input} | uv run python repair_beers_output.py | samtools view -b - > {output}"

rule transcript_coverage_beers_output:
    input:
        ensdb = GTF_SQLITE,
        bam = "processed/{bias_mode}/samples/{sample_id}/beers_output.repaired.Aligned.sortedByCoord.out.bam",
        bai = "processed/{bias_mode}/samples/{sample_id}/beers_output.repaired.Aligned.sortedByCoord.out.bam.bai",
        transcripts = "data/high_expressed_single_isoform_genes.txt",
    output:
        cov = "processed/{bias_mode}/samples/{sample_id}/transcript_coverage.beers_output.txt.gz"
    resources:
        mem_mb = 12_000,
    params:
        paired = True, # Only handle paired data
        strandedness = 'forward',
        min_total_cov = 0, # use all genes
    container:
        R_GENOMES_CONTAINER
    script:
        "scripts/transcript_coverage.R"

rule compute_global_valley_score:
    input:
        cov = "processed/{bias_mode}/samples/{sample_id}/transcript_coverage.txt.gz"
    output:
        gvs = "processed/{bias_mode}/samples/{sample_id}/global_valley_score.txt"
    container:
        R_GENOMES_CONTAINER
    script:
        "scripts/compute_global_valley_score.R"

rule compute_global_valley_score_beers_output:
    input:
        cov = "processed/{bias_mode}/samples/{sample_id}/transcript_coverage.beers_output.txt.gz"
    output:
        gvs = "processed/{bias_mode}/samples/{sample_id}/global_valley_score.beers_output.txt"
    container:
        R_GENOMES_CONTAINER
    script:
        "scripts/compute_global_valley_score.R"

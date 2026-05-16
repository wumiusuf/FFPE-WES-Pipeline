configfile: "config.yaml"

project_dir = config["project_dir"]
ref = config["ref"]
THREADS = config["THREADS"]
vep_cache = config["vep_cache"]
normals = [config["samples"][s] + "_nomnp" for s in config["samples"] if s.startswith("normal")]
chromosomes = ["chr" + str(i) for i in range(1, 23)] + ["chrX", "chrY"]
samples = config["samples"]
sample = list(config["samples"].values())
pairs = config["pairs"]
TIMEPOINTS = list(config["pairs"].keys())
intervals = " ".join([f"-L {c}" for c in chromosomes])
known_sites_1 = config["known_sites_1"]
known_sites_2 = config["known_sites_2"]
known_sites_3 = config["known_sites_3"]
germline = config["germline"]
pon = config["pon"]
small_exac = config["small_exac"]

#sub directories
aligned = f"{project_dir}/aligned"
annotate_vcf = f"{project_dir}/annotate_vcf"
bqsr = f"{project_dir}/bqsr"
dedup = f"{project_dir}/dedup"
fastqc = f"{project_dir}/fastqc"
multiqc = f"{project_dir}/multiqc"
pon_dir = f"{project_dir}/pon_dir"
pileup = f"{project_dir}/pileup"
reads = f"{project_dir}/reads"
results = f"{project_dir}/results"
scripts = f"{project_dir}/scripts"
sorted_bam = f"{project_dir}/sorted_bam"
tmp = f"{project_dir}/tmp"
vcf = f"{project_dir}/vcf"

#rules

rule all:
    input:
        expand(f"{annotate_vcf}/{{timepoint}}_annotate.vcf.gz", timepoint=TIMEPOINTS)


rule fastqc:
    input:
        r1 = f"{reads}/{{sample}}_1.fastq.gz",
        r2 = f"{reads}/{{sample}}_2.fastq.gz"        
    output:
        r1 = f"{fastqc}/{{sample}}_1_fastqc.html",
        r2 = f"{fastqc}/{{sample}}_2_fastqc.html"
    shell:
        "fastqc {input.r1} {input.r2} -t {THREADS} -o {fastqc}"

rule multiqc:
    input:
        f"{fastqc}"
    output:
        f"{multiqc}/multiqc_report.html"
    shell:
        "multiqc {input} -o {multiqc}"

rule aligned:
    input:
        r1 = f"{reads}/{{sample}}_1.fastq.gz",
        r2 = f"{reads}/{{sample}}_2.fastq.gz"
    output:
        f"{aligned}/{{sample}}_unsorted.bam"
    shell:
        "bwa mem -t 3 -R '@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}\\tPL:ILLUMINA' {ref} {input.r1} {input.r2} | samtools view -bS - > {output}" 

rule sort:
    input:
        f"{aligned}/{{sample}}_unsorted.bam"
    output:
        f"{sorted_bam}/{{sample}}_sorted.bam"
    shell:
        "/usr/local/bin/samtools sort -@ {THREADS} -o {output} {input} && /usr/local/bin/samtools index -@ {THREADS} {output}"

rule dedup:
    input:
        f"{sorted_bam}/{{sample}}_sorted.bam"
    output:
        bam = f"{dedup}/{{sample}}_dedup.bam",
        metrics = f"{dedup}/{{sample}}_dedup_metrics.txt"
    shell:
        "picard MarkDuplicates -I {input} -M {output.metrics} -O {output.bam} --CREATE_INDEX true --TMP_DIR {tmp}"

rule bqsr:
    input:
        f"{dedup}/{{sample}}_dedup.bam"
    output:
        bqsr_table = f"{bqsr}/{{sample}}.table",
        bqsr_bam = f"{bqsr}/{{sample}}_bqsr.bam"
    shell:
        "gatk BaseRecalibrator -I {input} --known-sites {known_sites_1} --known-sites {known_sites_2} --known-sites {known_sites_3} -O {output.bqsr_table} -R {ref} --tmp-dir {tmp} && gatk ApplyBQSR --bqsr-recal-file {output.bqsr_table} -I {input} -O {output.bqsr_bam} -R {ref} --tmp-dir {tmp} --create-output-bam-index"

rule mutect2_pon:
    input:
        f"{bqsr}/{{normals}}_bqsr.bam"
    output:
        f"{pon_dir}/{{normals}}.vcf.gz"
    shell:
        "gatk Mutect2 --native-pair-hmm-threads {THREADS} -I {input} -O {output} -R {ref} --germline-resource {germline} --tmp-dir {tmp}"

rule genomicsdb_import:
    input:
        expand(f"{pon_dir}/{{normals}}.vcf.gz", normals=normals)
    output:
        directory(f"{pon_dir}/pon_db")
    params:
        vcf_flags = lambda wildcards, input: " ".join(f"-V {f}" for f in input)
    shell:
        "gatk GenomicsDBImport {params.vcf_flags} --genomicsdb-workspace-path {output} {intervals} --tmp-dir {tmp}"

rule create_pon:
    input:
        f"{pon_dir}/pon_db"
    output:
        f"{pon_dir}/normals_pon.vcf.gz"
    shell:
        "gatk CreateSomaticPanelOfNormals -V gendb://{input} -O {output} -R {ref} --germline-resource {germline} --tmp-dir {tmp}"

rule mutect2_vcf:
    input:
        tumor = lambda wc: f"{bqsr}/{samples[pairs[wc.timepoint]['tumor']]}_bqsr.bam",
        normal = lambda wc: f"{bqsr}/{samples[pairs[wc.timepoint]['normal']]}_bqsr.bam",
        custom_pon = f"{pon_dir}/normals_pon.vcf.gz"
    output:
        vcf = f"{vcf}/{{timepoint}}_unfiltered.vcf.gz",
        f1r2 = f"{vcf}/{{timepoint}}_f1r2.tar.gz"
    params:
        tumor_name = lambda wc: samples[pairs[wc.timepoint]['tumor']],
        normal_name = lambda wc: samples[pairs[wc.timepoint]['normal']]
    shell:
        "gatk Mutect2 --native-pair-hmm-threads {THREADS} -I {input.tumor} -I {input.normal} -tumor {params.tumor_name} -normal {params.normal_name} -R {ref} --germline-resource {germline} -pon {input.custom_pon} --f1r2-tar-gz {output.f1r2}  --tmp-dir {tmp} -O {output.vcf}" 

rule pileup_summaries:
    input:
       f"{bqsr}/{{sample}}_bqsr.bam"
    output:
        f"{pileup}/{{sample}}_pileups.table"
    shell:
        "gatk GetPileupSummaries -I {input} -L {small_exac} -V {small_exac} -O {output} -R {ref} --tmp-dir {tmp}"


rule contamination_table:
    input:
        tumor = lambda wc: f"{pileup}/{samples[pairs[wc.timepoint]['tumor']]}_pileups.table",
        normal = lambda wc: f"{pileup}/{samples[pairs[wc.timepoint]['normal']]}_pileups.table"
    output:
        f"{pileup}/{{timepoint}}_contamination.table"
    shell:
         "gatk CalculateContamination -I {input.tumor} -matched {input.normal} -O {output} --tmp-dir {tmp}"

rule learn_orientation:
    input:
        f"{vcf}/{{timepoint}}_f1r2.tar.gz"
    output:
        f"{vcf}/{{timepoint}}_orientation.tar.gz"
    shell:
        "gatk LearnReadOrientationModel -I {input} -O {output} --tmp-dir {tmp}"

rule filter_vcf:
    input:
        contaminant = f"{pileup}/{{timepoint}}_contamination.table",
        orientation = f"{vcf}/{{timepoint}}_orientation.tar.gz",
        unfiltered_vcf = f"{vcf}/{{timepoint}}_unfiltered.vcf.gz"
    output:
        f"{vcf}/{{timepoint}}_filtered.vcf.gz"
    shell:
        "gatk FilterMutectCalls -R {ref} --contamination-table {input.contaminant}  --orientation-bias-artifact-priors {input.orientation} -V {input.unfiltered_vcf} -O {output} --max-alt-allele-count 3 --f-score-beta 0.5 --tmp-dir {tmp}"

rule annotate:
    input:
        f"{vcf}/{{timepoint}}_filtered.vcf.gz"
    output:
        f"{annotate_vcf}/{{timepoint}}_annotate.vcf.gz"
    shell:
        "vep --dir_cache {vep_cache} -i {input} -o {output} --vcf --assembly GRCh38 --everything --fork {THREADS} --offline --force_overwrite --compress_output bgzip"
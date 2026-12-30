import csv
from pathlib import Path


configfile: "config/config.yaml"


SAMPLES_TSV = Path(config["samples_test"])
RAW_DATA_DIR = Path(config["raw_data_dir"])
LOGS_DIR = Path(config["logs_dir"])
RESULTS_DIR = Path(config["results_dir"])


def get_samples(tsv_path: str | Path) -> dict[str, dict[str, str]]:
    with open(tsv_path, "r", newline="") as f:
        return {
            row["sample"]: {"r1": row["fastq_1"], "r2": row["fastq_2"]}
            for row in csv.DictReader(f, delimiter="\t")
        }


SAMPLES = get_samples(SAMPLES_TSV)


rule all:
    input:
        expand(RESULTS_DIR / "amr" / "{sample}_amrfinder.tsv", sample=SAMPLES),
        expand(RESULTS_DIR / "amr" / "{sample}_amr_genes.fa", sample=SAMPLES),
        RESULTS_DIR / "multiqc" / "multiqc_report.html",
        expand(
            RESULTS_DIR
            / "kleborate"
            / "{sample}"
            / "klebsiella_pneumo_complex_output.txt",
            sample=SAMPLES,
        ),
        RESULTS_DIR / "mash" / "distances.phylip",


# ---------- Download FASTQ Files ----------
rule fastq_dl:
    output:
        r1=temp(RAW_DATA_DIR / "{sample}_1.fastq.gz"),
        r2=temp(RAW_DATA_DIR / "{sample}_2.fastq.gz"),
    log:
        LOGS_DIR / "fastq_dl" / "{sample}.log",
    threads: 4
    params:
        outdir=RAW_DATA_DIR,
    shell:
        """
        (
            fastq-dl \
                --accession {wildcards.sample} \
                --prefix {wildcards.sample} \
                --outdir {params.outdir} \
                --cpus {threads} \
                --connections 12 >{log} 2>&1

            meta={params.outdir}/{wildcards.sample}-run-info.tsv
            run=$(tail -n +2 "$meta" | cut -f1 | head -n1)
            mv {params.outdir}/"$run"_1.fastq.gz {output.r1}
            mv {params.outdir}/"$run"_2.fastq.gz {output.r2}
        )
        """


# ---------- Pre-assembly QC ----------
rule fastp:
    input:
        r1=RAW_DATA_DIR / "{sample}_1.fastq.gz",
        r2=RAW_DATA_DIR / "{sample}_2.fastq.gz",
    output:
        r1=temp(RESULTS_DIR / "fastp" / "{sample}_1.trim.fastq.gz"),
        r2=temp(RESULTS_DIR / "fastp" / "{sample}_2.trim.fastq.gz"),
        html=RESULTS_DIR / "fastp" / "{sample}_fastp.html",
        json=RESULTS_DIR / "fastp" / "{sample}_fastp.json",
    log:
        LOGS_DIR / "fastp" / "{sample}.log",
    threads: 4
    shell:
        """
        (
            fastp \
                -i {input.r1} \
                -I {input.r2} \
                -o {output.r1} \
                -O {output.r2} \
                --detect_adapter_for_pe \
                --cut_right \
                --cut_window_size 4 \
                --cut_mean_quality 20 \
                --trim_poly_g \
                -l 50 \
                --thread {threads} \
                --html {output.html} \
                --json {output.json}
        ) >{log} 2>&1
        """


# ---------- Assembly ----------
rule shovill:
    input:
        r1=RESULTS_DIR / "fastp" / "{sample}_1.trim.fastq.gz",
        r2=RESULTS_DIR / "fastp" / "{sample}_2.trim.fastq.gz",
    output:
        a=RESULTS_DIR / "shovill" / "{sample}/contigs.fa",
    log:
        LOGS_DIR / "shovill" / "{sample}.log",
    threads: 4
    params:
        outdir=lambda wc: RESULTS_DIR / "shovill" / wc.sample,
    shell:
        """
        (
            shovill \
                --outdir {params.outdir} \
                --R1 {input.r1} \
                --R2 {input.r2} \
                --gsize 5.5M \
                --cpus {threads} \
                --ram 12 \
                --depth 100 \
                --force
        ) >{log} 2>&1
        """


# ---------- Post-assembly QC ----------
rule quast:
    input:
        a=RESULTS_DIR / "shovill" / "{sample}/contigs.fa",
    output:
        o=RESULTS_DIR / "quast" / "{sample}" / "report.tsv",
    log:
        LOGS_DIR / "quast" / "{sample}.log",
    threads: 4
    params:
        outdir=lambda wc: RESULTS_DIR / "quast" / wc.sample,
    shell:
        """
        (
            quast.py \
                {input.a} \
                --threads {threads} \
                --output-dir {params.outdir}
        ) >{log} 2>&1
        """


# ---------- AMR ----------
rule amrfinderplus:
    input:
        a=RESULTS_DIR / "shovill" / "{sample}/contigs.fa",
    output:
        amr=RESULTS_DIR / "amr" / "{sample}_amrfinder.tsv",
        genes=RESULTS_DIR / "amr" / "{sample}_amr_genes.fa",
    log:
        LOGS_DIR / "amrfinderplus" / "{sample}.log",
    threads: 4
    shell:
        """
        (
            amrfinder \
                --nucleotide {input.a} \
                --organism Klebsiella_pneumoniae \
                --plus \
                -o {output.amr} \
                --nucleotide_output {output.genes} \
                --threads {threads}
        ) >{log} 2>&1
        """


# ---------- QC Aggregation ----------
rule multiqc:
    input:
        fastp=expand(RESULTS_DIR / "fastp" / "{sample}_fastp.json", sample=SAMPLES),
        quast=expand(RESULTS_DIR / "quast" / "{sample}" / "report.tsv", sample=SAMPLES),
    output:
        RESULTS_DIR / "multiqc" / "multiqc_report.html",
    log:
        LOGS_DIR / "multiqc" / "multiqc.log",
    threads: 4
    params:
        fastp_dir=RESULTS_DIR / "fastp",
        quast_dir=RESULTS_DIR / "quast",
        outdir=RESULTS_DIR / "multiqc",
        filename="multiqc_report.html",
    shell:
        """
        (
            multiqc \
                {params.fastp_dir} {params.quast_dir} \
                --outdir {params.outdir} \
                --filename {params.filename} \
                --force
        ) >{log} 2>&1
        """


# ---------- Kleborate ----------
rule kleborate:
    input:
        a=RESULTS_DIR / "shovill" / "{sample}/contigs.fa",
    output:
        txt=RESULTS_DIR
        / "kleborate"
        / "{sample}"
        / "klebsiella_pneumo_complex_output.txt",
    log:
        LOGS_DIR / "kleborate" / "{sample}.log",
    threads: 4
    params:
        outdir=lambda wc: RESULTS_DIR / "kleborate" / wc.sample,
    shell:
        """
        (
            kleborate \
                --assemblies {input.a} \
                --outdir {params.outdir} \
                --preset kpsc \
                --trim_headers \
                --no_hamronization \
                --no_genotype_spec \
                --threads {threads}
        ) >{log} 2>&1
        """


# ---------- Mash ----------
rule mash_sketch:
    input:
        RESULTS_DIR / "shovill" / "{sample}" / "contigs.fa",
    output:
        RESULTS_DIR / "mash" / "sketches" / "{sample}.msh",
    log:
        LOGS_DIR / "mash" / "{sample}_sketch.log",
    params:
        prefix=lambda wc: RESULTS_DIR / "mash" / "sketches" / wc.sample,
        k=config["mash_k"],
        s=config["mash_s"],
    shell:
        """
        (
            mash sketch \
                -k {params.k} \
                -s {params.s} \
                -o {params.prefix} {input}
        ) >{log} 2>&1
        """


rule mash_paste:
    input:
        expand(
            RESULTS_DIR / "mash" / "sketches" / "{sample}.msh", sample=sorted(SAMPLES)
        ),
    output:
        msh=RESULTS_DIR / "mash" / "all.msh",
        lst=RESULTS_DIR / "mash" / "sketch_list.txt",
    log:
        LOGS_DIR / "mash" / "paste.log",
    run:
        Path(output.lst).write_text("\n".join(map(str, input)) + "\n")
        prefix = str(output.msh).removesuffix(".msh")
        shell("mash paste -l {prefix} {output.lst} >{log} 2>&1")


rule mash_triangle:
    input:
        RESULTS_DIR / "mash" / "all.msh",
    output:
        RESULTS_DIR / "mash" / "distances.phylip",
    log:
        LOGS_DIR / "mash" / "triangle.log",
    threads: 8
    shell:
        """
        (
            mash triangle \
                -p {threads} \
                {input} >{output}
        ) >{log} 2>&1
        """


# ---------- Lineage-aware splits ----------
# rule make_splits:
#     pass

# rule prepare_xgboost_data:
#     pass

# rule train_xgboost:
#     pass

# rule prepare_dnabert_data:
#     pass

# rule tune_dnabert2:
#     pass

# rule baseline:
#     pass

# rule evaluate:
#     pass

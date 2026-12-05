rule Genotype_cohort:
    input:
        rep_tsv="00.buildref/02.panclusters/panclusters_rep.tsv",
        rep_fasta="00.buildref/02.panclusters/panclusters.fasta",
        db=f"00.buildref/02.panclusters/panclusters.k{PAN_K}.s{SKIP_K}.bin",
        cov_files=expand(
            "01.genotype/{label}/02.kmercoverage/{sample}.kmer_coverage.tsv",
            label=LABEL,
            sample=SAMPLE_IDS,
        ),
    output:
        matrix="01.genotype/{label}/03.cohort/cohort.pan_matrix.tsv.gz",
    params:
        k=PAN_K,
        skip=SKIP_K,
        outprefix=lambda wc: f"01.genotype/{wc.label}/03.cohort/cohort",
    threads:
        THREADS
    resources:
        memory = MEM_GB,
        mem_mb = MEM_MB,
        xmx_gb = XMX_GB,
    conda:
        "../../envs/utils.yaml"
    log:
        "logs/01.genotype/{label}/03.cohort/cohort.log",
    benchmark:
        "benchmarks/01.genotype/{label}/03.cohort/cohort.txt",
    shell:
        """
        mkdir -p $(dirname {output.matrix}) $(dirname {log})
        java -Xmx{resources.xmx_gb}G -jar {PANG2P_JAR:q} \
            cohort \
            --rep {input.rep_tsv:q} \
            --fasta {input.rep_fasta:q} \
            --db {input.db:q} \
            --outprefix {params.outprefix:q} \
            --threads {threads} \
            --force \
            --input {input.cov_files:q} \
            > {log:q} 2>&1
        """

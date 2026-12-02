rule Genotype_kmer_coverage:
    input:
        ref="00.buildref/02.panclusters/panclusters.fasta",
        kmc_pre=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_pre",
        kmc_suf=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_suf",
    output:
        cov="01.genotype/{label}/02.kmercoverage/{sample}.kmer_coverage.tsv",
    params:
        k=PAN_K,
        min_count=1,
        skip=SKIP_K,
    threads:
        THREADS
    resources:
        memory = MEM_GB,
        mem_mb = MEM_MB,
        xmx_gb = XMX_GB,
    conda:
        "../../envs/utils.yaml"
    log:
        "logs/01.genotype/{label}/02.kmercoverage/kmer_coverage.{sample}.log",
    benchmark:
        "benchmarks/01.genotype/{label}/02.kmercoverage/kmer_coverage.{sample}.txt",
    shell:
        """
        mkdir -p $(dirname {output.cov}) $(dirname {log})
        java -Xmx{resources.xmx_gb}G -jar {PANG2P_JAR:q} \
            kmer-coverage \
            --reference {input.ref:q} \
            --sample {wildcards.sample:q} \
            --output {output.cov:q} \
            --input {input.kmc_suf:q} \
            -k {params.k} \
            --threads {threads} \
            --min_count {params.min_count} \
            --skip {params.skip} \
            --memory \
            > {log:q} 2>&1
        """

rule Genotype_Pancluster_countkmer:
    input:
        ref = "00.buildref/02.panclusters/panclusters.fasta",
    output:
        db = f"00.buildref/02.panclusters/panclusters.k{PAN_K}.s{SKIP_K}.bin",
    params:
        k = PAN_K,
        skip = SKIP_K,
    threads:
        THREADS
    resources:
        memory = MEM_GB,
        mem_mb = MEM_MB,
        xmx_gb = XMX_GB,
    conda:
        "../../envs/utils.yaml"
    log:
        f"logs/00.buildref/02.panclusters/panclusters.k{PAN_K}.s{SKIP_K}.countkmer.log",
    benchmark:
        f"benchmarks/00.buildref/02.panclusters/panclusters.k{PAN_K}.s{SKIP_K}.countkmer.txt",
    shell:
        """
        mkdir -p $(dirname {output.db}) $(dirname {log})
        java -Xmx{resources.xmx_gb}G -jar {PANG2P_JAR:q} \
            count \
            --input {input.ref:q} \
            --output {output.db:q} \
            --kmer {params.k} \
            --skip {params.skip} \
            --threads {threads} \
            > {log:q} 2>&1
        """

rule Genotype_kmer_coverage:
    input:
        ref="00.buildref/02.panclusters/panclusters.fasta",
        db=f"00.buildref/02.panclusters/panclusters.k{PAN_K}.s{SKIP_K}.bin",
        fofn="01.genotype/{label}/01.kmc/{sample}.fofn",
        # kmc_pre=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_pre",
        # kmc_suf=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_suf",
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
            count-reads \
            --reference {input.ref:q} \
            --db {input.db:q} \
            --samplename {wildcards.sample:q} \
            --output {output.cov:q} \
            --input {input.fofn:q} \
            --threads {threads} \
            > {log:q} 2>&1
        """

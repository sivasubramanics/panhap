from socketserver import ThreadingUnixDatagramServer

rule BuildRef_extract_single_copies:
    input:
        renamed_fa = "00.buildref/01.prepare/renamed/{genome}.fa",
    output:
        anchors = "00.buildref/02.panclusters/{genome}.fa",
    threads:
        THREADS
    resources:
        mem_mb = MEM_MB,
        memory = MEM_GB,
        xmx_gb = XMX_GB,
    log:
        "logs/00.buildref/02.panclusters/anchors.{genome}.log",
    benchmark:
        "benchmarks/00.buildref/02.panclusters/anchors.{genome}.txt",
    conda:
        "../../envs/utils.yaml"
    params:
        k = K,
        min_len = MIN_LEN,
        max_gap = MAX_GAP,
        strict_flag = "--strict" if STRICT else "",
    shell:
        """
        mkdir -p $(dirname {output.anchors}) $(dirname {log})
        java -Xmx{resources.xmx_gb}G -jar {PANG2P_JAR:q} \
            anchors \
            --input {input.renamed_fa:q} \
            --kmer {params.k} \
            --min-length {params.min_len} \
            --max-gap {params.max_gap} \
            --threads {threads} \
            --output {output.anchors:q} \
            {params.strict_flag} \
            > {log:q} 2>&1
        """

rule BuildRef_concat_single_copies:
    input:
        anchors = expand("00.buildref/02.panclusters/{genome}.fa", genome=GENOME_IDS),
    output:
        merged = "00.buildref/02.panclusters/merged_anchors.fa",
    threads:
        1
    log:
        "logs/00.buildref/02.panclusters/concat_anchors.log",
    benchmark:
        "benchmarks/00.buildref/02.panclusters/concat_anchors.txt",
    localrule: True
    shell:
        """
        mkdir -p $(dirname {output.merged}) $(dirname {log})
        cat {input.anchors:q} > {output.merged:q} 2>&1 | tee {log:q}
        """

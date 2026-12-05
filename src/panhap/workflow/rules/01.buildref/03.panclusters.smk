rule BuildRef_cluster_single_copies:
    input:
        "00.buildref/02.panclusters/merged_anchors.fa",
    output:
        cls_tsv="00.buildref/02.panclusters/clusters.tsv",
    params:
        seq_db="00.buildref/02.panclusters/mmseqs/sequences.db",
        cls_db="00.buildref/02.panclusters/mmseqs/cls_db",
        tmp_dir="00.buildref/02.panclusters/mmseqs/tmp",
        work_dir="00.buildref/02.panclusters/mmseqs",
        min_seq_id=MIN_SEQ_ID,
        min_cov=MIN_COV,
        cov_mode=COV_MODE,
    threads:
        THREADS
    resources:
        memory = MEM_GB,
        mem_mb = MEM_MB,
        xmx_gb = XMX_GB,
    conda:
        "../../envs/utils.yaml",
    log:
        "logs/00.buildref/02.panclusters/mmseqs_cluster.log",
    benchmark:
        "benchmarks/00.buildref/02.panclusters/mmseqs_cluster.txt",
    shell:
        """
        mkdir -p $(dirname {output.cls_tsv}) {params.tmp_dir:q} $(dirname {log})
        mmseqs createdb {input:q} {params.seq_db:q} --threads {threads} > {log:q} 2>&1
        mmseqs cluster {params.seq_db:q} {params.cls_db:q} {params.tmp_dir:q} \
            --threads {threads} \
            --min-seq-id {params.min_seq_id} \
            -c {params.min_cov} \
            --cov-mode {params.cov_mode} >> {log:q} 2>&1
        mmseqs createtsv {params.seq_db:q} {params.seq_db:q} {params.cls_db:q} {output.cls_tsv:q} \
            --threads {threads} >> {log:q} 2>&1
        rm -rf {params.work_dir:q}
        """


rule BuildRef_panclusters:
    input:
        cls_tsv="00.buildref/02.panclusters/clusters.tsv",
        merged_anchors="00.buildref/02.panclusters/merged_anchors.fa",
        genome_map="00.buildref/01.prepare/genomesMap.csv",
    output:
        panclusters_fa="00.buildref/02.panclusters/panclusters.fasta",
    params:
        prefix="00.buildref/02.panclusters/panclusters",
    threads:
        THREADS
    resources:
        memory = MEM_GB,
        mem_mb = MEM_MB,
        xmx_gb = XMX_GB,
    conda:
        "../../envs/utils.yaml"
    log:
        "logs/00.buildref/02.panclusters/panclusters.log",
    benchmark:
        "benchmarks/00.buildref/02.panclusters/panclusters.txt",
    shell:
        """
        mkdir -p $(dirname {output.panclusters_fa}) $(dirname {log})
        java -Xmx{resources.xmx_gb}G -jar {PANG2P_JAR:q} pan-clusters \
            --clusters {input.cls_tsv:q} \
            --single-copy-fasta {input.merged_anchors:q} \
            --genome-map {input.genome_map:q} \
            --outprefix {params.prefix:q} \
            --force \
            > {log:q} 2>&1
        """

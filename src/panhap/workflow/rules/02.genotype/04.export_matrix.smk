rule Genotype_export_matrix:
    input:
        panmatrix="01.genotype/{label}/03.cohort/cohort.pan_matrix.tsv.gz",
    output:
        matrix="01.genotype/{label}/03.cohort/genotype.GT.tsv",
        gapit="01.genotype/{label}/03.cohort/genotype.GT.GAPIT.RData",
        map="01.genotype/{label}/03.cohort/genotype.map.tsv",
    params:
        outprefix=lambda wc: f"01.genotype/{wc.label}/03.cohort/genotype",
    threads:
        THREADS
    resources:
        memory = MEM_GB,
        mem_mb = MEM_MB,
        xmx_gb = XMX_GB,
    conda:
        "../../envs/utils.yaml"
    log:
        "logs/01.genotype/{label}/03.cohort/export_matrix.log",
    benchmark:
        "benchmarks/01.genotype/{label}/03.cohort/export_matrix.txt",
    shell:
        """
        mkdir -p $(dirname {output.matrix}) $(dirname {log})
        java -Xmx{resources.xmx_gb}G -jar {PANG2P_JAR:q} \
            export-matrix \
            --panmatrix {input.panmatrix:q} \
            --outprefix {params.outprefix:q} \
            --gapit \
            > {log:q} 2>&1
        """
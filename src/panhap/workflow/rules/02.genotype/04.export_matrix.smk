rule Genotype_export_matrix:
    input:
        panmatrix="01.genotype/{label}/03.cohort/cohort.pan_matrix.tsv.gz",
    output:
        matrix="01.genotype/{label}/03.cohort/genotype.GT.tsv",
        gapit="01.genotype/{label}/03.cohort/genotype.GT.gapit.RData",
        map="01.genotype/{label}/03.cohort/genotype.map.tsv",
    params:
        outprefix=lambda wc: f"01.genotype/{wc.label}/03.cohort/genotype",
    threads: 4
    resources:
        mem_mb=8 * 1024,
    conda:
        "../../envs/utils.yaml"
    log:
        "logs/01.genotype/{label}/03.cohort/export_matrix.log",
    benchmark:
        "benchmarks/01.genotype/{label}/03.cohort/export_matrix.txt",
    shell:
        """
        mkdir -p $(dirname {output.matrix}) $(dirname {log})
        java -Xmx{resources.mem_mb}M -jar {PANG2P_JAR:q} \
            export-matrix \
            --panmatrix {input.panmatrix:q} \
            --outprefix {params.outprefix:q} \
            --gapit \
            > {log:q} 2>&1
        """
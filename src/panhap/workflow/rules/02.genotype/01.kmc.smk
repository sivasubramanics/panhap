FASTQ_EXTS = {".fq", ".fastq"}
FASTA_EXTS = {".fa", ".fasta", ".fna"}

def _base_ext(filepath: str) -> str:
    p = Path(filepath)
    if p.suffix.lower() == ".gz":
        return Path(p.stem).suffix.lower()
    return p.suffix.lower()

def kmc_fmt_flag(files: list[str]) -> str:
    if not files:
        raise ValueError("No input files found for sample.")
    flags = set()
    for f in files:
        ext = _base_ext(f)
        if ext in FASTQ_EXTS:
            flags.add("-fq")
        elif ext in FASTA_EXTS:
            flags.add("-fm")
        else:
            raise ValueError(f"Unsupported sequence file extension in '{f}'.")
    if len(flags) > 1:
        raise ValueError(f"Mixed FASTQ and FASTA files in one sample: {files}")
    return next(iter(flags))

rule Genotype_KMC_FOFN:
    output:
        fofn=temp("01.genotype/{label}/01.kmc/{sample}.files.txt"),
    params:
        files=lambda wc: SAMPLES[wc.sample],
    localrule: True
    run:
        out_path = Path(output.fofn)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text("\n".join(params.files) + "\n", encoding="utf-8")


rule Genotype_KMC:
    input:
        fofn="01.genotype/{label}/01.kmc/{sample}.files.txt",
        reads=lambda wc: SAMPLES[wc.sample],
    output:
        pre=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{K}.kmc_pre",
        suf=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{K}.kmc_suf",
    params:
        fmt=lambda wc: kmc_fmt_flag(SAMPLES[wc.sample]),
        k=K,
        prefix=lambda wc: f"01.genotype/{wc.label}/01.kmc/{wc.sample}.k{K}",
        tmp_dir=lambda wc: f"01.genotype/{wc.label}/01.kmc/tmp_{wc.sample}",
    threads:
        lambda wc: workflow.cores
    resources:
        mem_gb=lambda wildcards, attempt: config.get("mem_gb", 4)
    conda:
        "../../envs/utils.yaml"
    log:
        "logs/01.genotype/{label}/01.kmc/kmc.{sample}.log",
    benchmark:
        "benchmarks/01.genotype/{label}/01.kmc/kmc.{sample}.txt",
    shell:
        """
        mkdir -p $(dirname {output.pre}) {params.tmp_dir:q} $(dirname {log})
        kmc \
            -k{params.k} \
            -t{threads} \
            -m{resources.mem_gb} \
            -p9 \
            -ci0 \
            -cs10000000 \
            {params.fmt} \
            @{input.fofn:q} \
            {params.prefix:q} \
            {params.tmp_dir:q} \
            > {log:q} 2>&1
        rm -rf {params.tmp_dir:q}
        """


from pathlib import Path

FASTQ_EXTS = {".fq", ".fastq"}
FASTA_EXTS = {".fa", ".fasta", ".fna", ".fas"}
KMC_EXTS = {".kmc_pre", ".kmc_suf"}


def _base_ext(filepath: str) -> str:
    p = Path(filepath)
    lower_name = p.name.lower()
    if lower_name.endswith(".kmc_pre"):
        return ".kmc_pre"
    if lower_name.endswith(".kmc_suf"):
        return ".kmc_suf"
    if p.suffix.lower() == ".gz":
        return Path(p.stem).suffix.lower()
    return p.suffix.lower()


def _companion_kmc_path(path: Path) -> Path:
    lower_name = path.name.lower()
    if lower_name.endswith(".kmc_pre"):
        return path.with_name(path.name[:-8] + ".kmc_suf")
    if lower_name.endswith(".kmc_suf"):
        return path.with_name(path.name[:-8] + ".kmc_pre")
    raise ValueError(f"Not a KMC file: {path}")


def is_kmc_sample(sample: str) -> bool:
    files = SAMPLES[sample]
    if not files:
        raise ValueError(f"No input files found for sample '{sample}'.")
    exts = {_base_ext(str(f)) for f in files}
    has_kmc = bool(exts & KMC_EXTS)
    has_seq = bool(exts & (FASTQ_EXTS | FASTA_EXTS))
    if has_kmc and has_seq:
        raise ValueError(f"Mixed sequence and KMC files in sample '{sample}': {files}")
    return has_kmc


def kmc_fmt_flag(files: list[str]) -> str:
    if not files:
        raise ValueError("No input files found for sample.")
    flags = set()
    for f in files:
        ext = _base_ext(str(f))
        if ext in FASTQ_EXTS:
            flags.add("-fq")
        elif ext in FASTA_EXTS:
            flags.add("-fm")
        else:
            raise ValueError(f"Unsupported sequence file extension in '{f}'.")
    if len(flags) > 1:
        raise ValueError(f"Mixed FASTQ and FASTA files in one sample: {files}")
    return next(iter(flags))


def kmc_db_files(wildcards) -> list[str]:
    """Return expected KMC database files in 01.kmc for a sample."""
    prefix = f"01.genotype/{wildcards.label}/01.kmc/{wildcards.sample}.k{PAN_K}"
    return [f"{prefix}.kmc_pre", f"{prefix}.kmc_suf"]


KMC_SAMPLES = {
    s: files for s, files in SAMPLES.items() if is_kmc_sample(s)
}
SEQ_SAMPLES = {
    s: files for s, files in SAMPLES.items() if not is_kmc_sample(s)
}


def _kmc_link_inputs(wildcards) -> dict[str, str]:
    files = [Path(f) for f in KMC_SAMPLES[wildcards.sample]]
    by_ext = {_base_ext(str(f)): f for f in files}

    if ".kmc_pre" in by_ext and ".kmc_suf" not in by_ext:
        by_ext[".kmc_suf"] = _companion_kmc_path(by_ext[".kmc_pre"])
    elif ".kmc_suf" in by_ext and ".kmc_pre" not in by_ext:
        by_ext[".kmc_pre"] = _companion_kmc_path(by_ext[".kmc_suf"])

    missing = [str(p) for p in by_ext.values() if not p.is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing KMC database file(s) for sample '{wildcards.sample}': {missing}"
        )

    return {
        "pre": str(by_ext[".kmc_pre"]),
        "suf": str(by_ext[".kmc_suf"]),
    }


rule Genotype_KMC_Link:
    """Symlink user-supplied .kmc_pre and .kmc_suf files into 01.kmc."""
    input:
        unpack(_kmc_link_inputs),
    output:
        pre=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_pre",
        suf=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_suf",
    wildcard_constraints:
        sample="|".join(KMC_SAMPLES) if KMC_SAMPLES else "^$",
    localrule: True
    run:
        out_dir = Path(output.pre).parent
        out_dir.mkdir(parents=True, exist_ok=True)

        for src_str, dst_str in [(input.pre, output.pre), (input.suf, output.suf)]:
            src = Path(src_str).resolve()
            dst = Path(dst_str)
            if src == dst.resolve():
                raise ValueError(
                    f"KMC input '{src}' is identical to output path '{dst}'. "
                    "Use a different sample ID, label, or source path."
                )
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            dst.symlink_to(src)


rule Genotype_KMC_FOFN:
    output:
        fofn=temp("01.genotype/{label}/01.kmc/{sample}.files.txt"),
    params:
        files=lambda wc: SEQ_SAMPLES[wc.sample],
    wildcard_constraints:
        sample="|".join(SEQ_SAMPLES) if SEQ_SAMPLES else "^$",
    localrule: True
    run:
        out_path = Path(output.fofn)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text("\n".join(str(f) for f in params.files) + "\n", encoding="utf-8")


rule Genotype_KMC:
    input:
        fofn="01.genotype/{label}/01.kmc/{sample}.files.txt",
        reads=lambda wc: SEQ_SAMPLES[wc.sample],
    output:
        pre=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_pre",
        suf=f"01.genotype/{{label}}/01.kmc/{{sample}}.k{PAN_K}.kmc_suf",
    params:
        fmt=lambda wc: kmc_fmt_flag(SEQ_SAMPLES[wc.sample]),
        k=PAN_K,
        prefix=lambda wc: f"01.genotype/{wc.label}/01.kmc/{wc.sample}.k{PAN_K}",
        tmp_dir=lambda wc: f"01.genotype/{wc.label}/01.kmc/tmp_{wc.sample}",
    wildcard_constraints:
        sample="|".join(SEQ_SAMPLES) if SEQ_SAMPLES else "^$",
    threads:
        THREADS
    resources:
        memory = MEM_GB,
        mem_mb = MEM_MB,
        xmx_gb = XMX_GB,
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
            -m{resources.xmx_gb} \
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

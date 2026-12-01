import csv
import re
from pathlib import Path

def _encode_repeated_pair(idx: int) -> str:
    """0 -> 'aa', 1 -> 'bb', 2 -> 'cc', ..."""
    if 0 <= idx < 26:
        ch = chr(ord("a") + idx)
        return ch + ch
    chars: list[str] = []
    n = idx
    for _ in range(2):
        chars.append(chr(ord("a") + (n % 26)))
        n //= 26
    if n > 0:
        raise ValueError(f"Index {idx} exceeds 2-letter base-26 capacity")
    return "".join(reversed(chars))


def _encode_base26(idx: int, width: int = 2) -> str:
    """0 -> 'aa', 1 -> 'ab', 2 -> 'ac', ..."""
    chars: list[str] = []
    n = idx
    for _ in range(width):
        chars.append(chr(ord("a") + (n % 26)))
        n //= 26
    if n > 0:
        raise ValueError(f"Index {idx} exceeds width {width} in base-26 encoding")
    return "".join(reversed(chars))


def _chrom_sort_key(chrom_name: str) -> tuple[int, str]:
    """Normalize 'chr1', '1', 'chr01' so matching chromosomes order together."""
    cleaned = re.sub(r"^(?:chr|chromosome)[_-]?", "", chrom_name.strip(), flags=re.IGNORECASE)
    m = re.match(r"^0*(\d+)(.*)$", cleaned)
    if m:
        return (int(m.group(1)), m.group(2).lower())
    return (10**9, cleaned.lower())


def _read_fai_chroms(fai_path: Path) -> list[str]:
    """Return ordered chromosome names (column 1) from a .fai file."""
    chroms: list[str] = []
    with fai_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            chroms.append(line.split("\t", 1)[0])
    if not chroms:
        raise ValueError(f"No sequences found in FAI file: {fai_path}")
    return chroms


rule BuildRed_symlink_genome:
    input:
        fasta=lambda wc: GENOMES[wc.genome],
    output:
        fa="00.buildref/01.prepare/input/{genome}.fa",
    threads: 1
    log:
        "logs/00.buildref/01.prepare/symlink.{genome}.log",
    benchmark:
        "benchmarks/00.buildref/01.prepare/symlink.{genome}.txt"
    localrule: True
    shell:
        """
        mkdir -p $(dirname {output.fa}) $(dirname {log})
        ln -sf {input.fasta:q} {output.fa:q} 2>&1 | tee {log:q}
        """


rule BuildRef_faidx_genome:
    input:
        fa="00.buildref/01.prepare/input/{genome}.fa",
    output:
        fai="00.buildref/01.prepare/input/{genome}.fa.fai",
    threads: 1
    conda:
        "../../envs/utils.yaml",
    log:
        "logs/00.buildref/01.prepare/faidx.{genome}.log",
    benchmark:
        "benchmarks/00.buildref/01.prepare/faidx.{genome}.txt",
    localrule: True,
    shell:
        """
        mkdir -p $(dirname {log})
        samtools faidx {input.fa:q} > {log:q} 2>&1
        """


rule BuildRef_genome_map:
    input:
        fais=expand("00.buildref/01.prepare/input/{genome}.fa.fai", genome=GENOME_IDS),
    output:
        maps=expand("00.buildref/01.prepare/maps/{genome}.tsv", genome=GENOME_IDS),
        genomes_map="00.buildref/01.prepare/genomesMap.csv",
    threads: 1
    log:
        "logs/00.buildref/01.prepare/genome_map.log",
    benchmark:
        "benchmarks/00.buildref/01.prepare/genome_map.txt",
    localrule: True,
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        fai_by_genome = {
            gid: Path(f"00.buildref/01.prepare/input/{gid}.fa.fai")
            for gid in GENOME_IDS
        }

        ordered_chroms_by_genome: dict[str, list[str]] = {}
        expected_count: int | None = None

        for gid in GENOME_IDS:
            chroms = _read_fai_chroms(fai_by_genome[gid])
            count = len(chroms)
            if expected_count is None:
                expected_count = count
            elif count != expected_count:
                raise ValueError(
                    f"Chromosome count mismatch in '{gid}': found {count}, "
                    f"expected {expected_count} (from {GENOME_IDS[0]})."
                )
            ordered_chroms_by_genome[gid] = sorted(chroms, key=_chrom_sort_key)

        map_rows: list[tuple[str, str, str]] = []
        for g_idx, gid in enumerate(GENOME_IDS):
            genome_code = _encode_base26(g_idx, width=2)
            map_path = Path(f"00.buildref/01.prepare/maps/{gid}.tsv")
            map_path.parent.mkdir(parents=True, exist_ok=True)

            with map_path.open("w", newline="", encoding="utf-8") as fh:
                writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
                for c_idx, orig_chrom in enumerate(ordered_chroms_by_genome[gid]):
                    chrom_code = _encode_base26(c_idx, width=2)
                    new_id = f"{genome_code}{chrom_code}"
                    writer.writerow([orig_chrom, new_id])
                    map_rows.append((new_id, gid, orig_chrom))

        with Path(output.genomes_map).open("w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh, delimiter=",", lineterminator="\n")
            writer.writerows(map_rows)

        log_path = Path(str(log))
        log_path.parent.mkdir(parents=True,exist_ok=True)

        with log_path.open("w",encoding="utf-8") as lfh:
            lfh.write(
                f"Validated {len(GENOME_IDS)} genomes with {expected_count} chromosomes each.\n"
                f"Wrote {len(output.maps)} per-genome map files and {output.genomes_map}.\n"
            )


rule BuildRef_rename_chroms:
    input:
        fa="00.buildref/01.prepare/input/{genome}.fa",
        fai="00.buildref/01.prepare/input/{genome}.fa.fai",
        map_file="00.buildref/01.prepare/maps/{genome}.tsv",
    output:
        renamed_fa="00.buildref/01.prepare/renamed/{genome}.fa",
    threads: 1
    log:
        "logs/00.buildref/01.prepare/rename.{genome}.log",
    benchmark:
        "benchmarks/00.buildref/01.prepare/rename.{genome}.txt",
    localrule: True,
    shell:
        """
        mkdir -p $(dirname {output.renamed_fa}) $(dirname {log})
        {MYRS_BIN:q} fa-rename \
            -f {input.fa:q} \
            -m {input.map_file:q} \
            -o {output.renamed_fa:q} \
            --keep-old-id > {log:q} 2>&1
        """
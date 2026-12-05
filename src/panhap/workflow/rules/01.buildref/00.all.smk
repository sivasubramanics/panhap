import csv
from pathlib import Path

BUILDREF_CFG = config.get("buildref", {})
NCHROMS = BUILDREF_CFG.get("n_chroms", 1)
G_SIZE = BUILDREF_CFG.get("g_size", 1)
K = BUILDREF_CFG.get("k", 31)
MIN_LEN = BUILDREF_CFG.get("min_len", 100)
MAX_GAP = BUILDREF_CFG.get("max_gap", 50)
STRICT = BUILDREF_CFG.get("strict", False)
MIN_SEQ_ID = BUILDREF_CFG.get("min_seq_id", 0.9)
MIN_COV = BUILDREF_CFG.get("min_cov", 0.8)
COV_MODE = BUILDREF_CFG.get("cov_mode", 1)

PANG2P_JAR = Path(workflow.basedir) / "bins" / "kmers-0.0.1.jar"
MYRS_BIN = Path(workflow.basedir) / "bins" / "myrs"

THREADS = int(config.get("threads", 4))
MEM_GB = int(config.get("mem_gb", 4))
MEM_MB = int(config.get("mem_mb", MEM_GB * 1024))
XMX_GB = max(1, MEM_GB - 1) if MEM_GB > 1 else 1

def load_genomes_map(csv_path: str | Path) -> dict[str, str]:
    genome_to_fasta: dict[str, str] = {}
    with Path(csv_path).open(newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            gid = (row.get("id") or "").strip()
            gpath = (row.get("path") or "").strip()
            if gid and gpath:
                genome_to_fasta[gid] = gpath
    if not genome_to_fasta:
        raise ValueError(f"No genomes found in {csv_path}")
    return genome_to_fasta


GENOMES = load_genomes_map(config["genomes"])
GENOME_IDS = list(GENOMES.keys())

include: "01.prepare.smk"
include: "02.anchors.smk"
include: "03.panclusters.smk"

localrules:
    BuildRef_complete,
    BuildRef_symlink_genome,
    BuildRef_faidx_genome,
    BuildRef_genome_map,
    BuildRef_rename_chroms,
    BuildRef_concat_single_copies,

rule BuildRef_complete:
    input:
        "00.buildref/02.panclusters/panclusters.fasta"
    output:
        touch("00.buildref/.done"),

import csv
from pathlib import Path

def load_samples_map(csv_path: str | Path | None) -> dict[str, list[str]]:
    if not csv_path:
        return {}
    sample_to_files: dict[str, list[str]] = {}
    with Path(csv_path).open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            sid = (row.get("id") or "").strip()
            spath = (row.get("path") or "").strip()
            if sid and spath:
                sample_to_files.setdefault(sid, []).append(spath)
    return sample_to_files



GENOTYPE_CFG = config.get("genotype", {})
LABEL = config.get("label") or GENOTYPE_CFG.get("label") or "default"
PAN_K = GENOTYPE_CFG.get("pan_k", 51)
SKIP_K = GENOTYPE_CFG.get("skip_k", 5)
MEM_GB = GENOTYPE_CFG.get("mem_gb", 4)
K = config.get("buildref", {}).get("k", PAN_K)

SAMPLES = load_samples_map(config.get("samples") or GENOTYPE_CFG.get("samples"))
SAMPLE_IDS = list(SAMPLES.keys())

include: "01.kmc.smk"
include: "02.kmercoverage.smk"
include: "03.cohort.smk"
include: "04.export_matrix.smk"


rule Genotype_complete:
    input:
        "00.buildref/.done",
        expand(
            "01.genotype/{label}/03.cohort/genotype.GT.tsv",
            label=LABEL,
        ),
        expand(
            "01.genotype/{label}/03.cohort/genotype.GT.gapit.RData",
            label=LABEL,
        ),
        expand(
            "01.genotype/{label}/03.cohort/genotype.map.tsv",
            label=LABEL,
        )
    output:
        touch("01.genotype/.done"),
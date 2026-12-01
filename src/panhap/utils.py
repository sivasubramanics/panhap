from pathlib import Path

import typer
import yaml
import importlib.util
import subprocess
import shutil
from rich.markup import escape
from rich.table import Table

from panhap.logger import console, log

MAX_ROWS = 50  # don't flood the terminal on a badly broken file
RESOURCE_KEYS = {"threads", "mem_gb"}
FASTQ_SUFFIXES = {".fq", ".fastq"}
FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".fas"}
ALLOWED_SEQ_SUFFIXES = FASTQ_SUFFIXES | FASTA_SUFFIXES
KMC_SUFFIXES = {".kmc_pre", ".kmc_suf"}
REQUIRED_CLI_TOOLS = ["mmseqs", "kmc", "java", "samtools", "Rscript"]
REQUIRED_R_PACKAGES = []


def check_slurm_available(logger, timeout: float = 5.0) -> bool:
    """Verify Slurm CLI tools, daemon reachability, and Snakemake Slurm plugin."""
    missing_bins = [cmd for cmd in ("sbatch", "sinfo") if shutil.which(cmd) is None]
    if missing_bins:
        logger.error(
            f"--slurm requested, but required Slurm command(s) not found in PATH: {', '.join(missing_bins)}"
        )
        return False

    if importlib.util.find_spec("snakemake_executor_plugin_slurm") is None:
        logger.error(
            "--slurm requested, but 'snakemake-executor-plugin-slurm' is not installed in the Python environment."
        )
        return False

    try:
        proc = subprocess.run(
            ["sinfo", "-h"],
            capture_output=True,
            text=True,
            timeout=timeout,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        logger.error(f"--slurm requested, but could not query Slurm controller ('sinfo'): {exc}")
        return False

    if proc.returncode != 0:
        detail = (proc.stderr or proc.stdout or "").strip()
        msg = f"--slurm requested, but 'sinfo' failed (exit {proc.returncode})"
        if detail:
            msg += f": {detail}"
        logger.error(msg)
        return False

    logger.info("Slurm environment verified (--slurm).")
    return True

def check_dependencies(logger, check_r_packages: bool = True) -> bool:
    """Verify required CLI tools in PATH (and R packages if Rscript is present)."""
    missing_cli = [tool for tool in REQUIRED_CLI_TOOLS if shutil.which(tool) is None]

    missing_r: list[str] = []
    if check_r_packages and shutil.which("Rscript") is not None:
        pkgs_expr = ", ".join(f'"{pkg}"' for pkg in REQUIRED_R_PACKAGES)
        r_code = (
            f"pkgs <- c({pkgs_expr}); "
            "missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; "
            "if (length(missing) > 0) { cat(paste(missing, collapse = ',')); quit(status = 1) }"
        )
        proc = subprocess.run(
            ["Rscript", "-e", r_code],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if proc.returncode != 0:
            out = proc.stdout.strip()
            missing_r = [p.strip() for p in out.split(",") if p.strip()] if out else REQUIRED_R_PACKAGES

    if not missing_cli and not missing_r:
        logger.info("All required dependencies found in PATH (--noconda).")
        return True

    if missing_cli:
        logger.error(f"Missing CLI tools in PATH: {', '.join(missing_cli)}")
    if missing_r:
        logger.error(f"Missing R packages: {', '.join(missing_r)}")
    return False

def validate_genomesfile(genomes: Path) -> dict[str, Path] | None:
    """Validate an id,path genomes CSV.

    Returns {genome_id: absolute_path} on success, or None after logging
    every problem found.
    """
    genomes = Path(genomes)

    if not genomes.exists():
        log.error(f"Genomes file not found: [bold]{escape(str(genomes))}[/]")
        return None
    if not genomes.is_file():
        log.error(f"Expected a file but got a directory: [bold]{escape(str(genomes))}[/]")
        return None

    issues: list[tuple[int, str, str]] = []  # (line number, content, problem)
    entries: dict[str, Path] = {}
    seen: dict[str, int] = {}

    with genomes.open() as f:
        header = f.readline().strip().lstrip("\ufeff")  # tolerate Excel's BOM
        if header != "id,path":
            log.error(
                f"Genomes file must start with the header [bold]id,path[/], "
                f"found: [yellow]{escape(header) or '(empty line)'}[/]"
            )
            return None

        for lineno, raw in enumerate(f, start=2):
            line = raw.strip()
            if not line:
                continue  # ignore blank lines

            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 2:
                issues.append((lineno, line, f"expected 2 columns, found {len(parts)}"))
                continue

            gid, gpath = parts
            if not gid:
                issues.append((lineno, line, "empty genome id"))
                continue
            if not gpath:
                issues.append((lineno, line, "empty path"))
                continue

            if gid in seen:
                issues.append((lineno, line, f"duplicate id '{gid}' (first on line {seen[gid]})"))
                continue
            seen[gid] = lineno

            path = Path(gpath).expanduser().resolve()
            if not path.exists():
                issues.append((lineno, line, "file not found"))
            elif not path.is_file():
                issues.append((lineno, line, "path is a directory"))
            else:
                entries[gid] = path

    if issues:
        table = Table(
            title=f"Problems in {genomes.name}",
            title_style="bold red",
            header_style="bold",
            border_style="red",
        )
        table.add_column("Line", justify="right", style="dim")
        table.add_column("Content", overflow="fold")
        table.add_column("Problem", style="red")
        for lineno, content, problem in issues[:MAX_ROWS]:
            table.add_row(str(lineno), escape(content), escape(problem))
        if len(issues) > MAX_ROWS:
            table.add_row("…", f"and {len(issues) - MAX_ROWS} more", "")

        console.print(table)
        log.error(f"Found {len(issues)} problem(s) in [bold]{escape(str(genomes))}[/]")
        return None

    if not entries:
        log.error(f"No genomes listed in [bold]{escape(str(genomes))}[/]")
        return None

    log.info(f"Validated [bold]{len(entries)}[/] genomes from {escape(str(genomes))}")
    return entries


def seq_stat(genome_file: Path) -> tuple[int, int]:
    """Return the number of chromosomes and genome size from a genome FASTA file."""
    n_chroms = 0
    g_size = 0
    log.info(f"Counting chromosomes in {escape(str(genome_file))}")
    with open(genome_file, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                n_chroms += 1
            else:
                g_size += len(line.strip())
        g_size = int((g_size / (1000 * 1000 * 1000)) + 1)  # into gb
    return (n_chroms, g_size)


def _strip_gz(name: str) -> str:
    return name[:-3] if name.endswith(".gz") else name


def _classify_input_file(path: Path) -> str | None:
    """Classify input file into 'fastq', 'fasta', or 'kmc', or None if unsupported."""
    lower_name = path.name.lower()
    if lower_name.endswith((".kmc_pre", ".kmc_suf")):
        return "kmc"

    base_name = _strip_gz(lower_name)
    if any(base_name.endswith(ext) for ext in FASTQ_SUFFIXES):
        return "fastq"
    if any(base_name.endswith(ext) for ext in FASTA_SUFFIXES):
        return "fasta"
    return None


def _is_valid_seq_file(path: Path) -> bool:
    """Return True if path is a supported FASTA, FASTQ, or KMC database file."""
    return _classify_input_file(path) is not None


def _companion_kmc_path(path: Path) -> Path:
    """Return the paired .kmc_suf for a .kmc_pre file, or vice versa."""
    lower_name = path.name.lower()
    if lower_name.endswith(".kmc_pre"):
        return path.with_name(path.name[:-8] + ".kmc_suf")
    if lower_name.endswith(".kmc_suf"):
        return path.with_name(path.name[:-8] + ".kmc_pre")
    raise ValueError(f"Not a KMC file: {path}")


def _validate_sample_groups(
    entries: dict[str, list[tuple[int, str, Path]]],
) -> tuple[list[tuple[int, str, str]], dict[str, list[Path]]]:
    """Validate per-sample input type consistency and resolve companion KMC files."""
    issues: list[tuple[int, str, str]] = []
    resolved_entries: dict[str, list[Path]] = {}

    for sid, items in entries.items():
        kinds = {_classify_input_file(p) for _, _, p in items}
        kinds.discard(None)

        if len(kinds) > 1:
            kind_str = ", ".join(sorted(kinds))
            last_lineno, last_line, _ = items[-1]
            issues.append(
                (
                    last_lineno,
                    last_line,
                    f"sample '{sid}' mixes incompatible input types ({kind_str})",
                )
            )
            continue

        kind = next(iter(kinds))
        if kind != "kmc":
            resolved_entries[sid] = [p for _, _, p in items]
            continue

        pre_items = [(ln, raw, p) for ln, raw, p in items if p.name.lower().endswith(".kmc_pre")]
        suf_items = [(ln, raw, p) for ln, raw, p in items if p.name.lower().endswith(".kmc_suf")]

        if len(pre_items) > 1:
            for ln, raw, _ in pre_items[1:]:
                issues.append(
                    (ln, raw, f"sample '{sid}' has multiple .kmc_pre files (expected at most 1)")
                )
            continue
        if len(suf_items) > 1:
            for ln, raw, _ in suf_items[1:]:
                issues.append(
                    (ln, raw, f"sample '{sid}' has multiple .kmc_suf files (expected at most 1)")
                )
            continue

        pre_path = pre_items[0][2] if pre_items else None
        suf_path = suf_items[0][2] if suf_items else None

        if pre_path and not suf_path:
            ln, raw, _ = pre_items[0]
            candidate = _companion_kmc_path(pre_path).resolve()
            if not candidate.is_file():
                issues.append(
                    (
                        ln,
                        raw,
                        f"sample '{sid}' missing companion .kmc_suf file: '{candidate.name}'",
                    )
                )
                continue
            suf_path = candidate

        elif suf_path and not pre_path:
            ln, raw, _ = suf_items[0]
            candidate = _companion_kmc_path(suf_path).resolve()
            if not candidate.is_file():
                issues.append(
                    (
                        ln,
                        raw,
                        f"sample '{sid}' missing companion .kmc_pre file: '{candidate.name}'",
                    )
                )
                continue
            pre_path = candidate

        if pre_path and suf_path:
            if pre_path.parent != suf_path.parent or pre_path.name[:-8] != suf_path.name[:-8]:
                ln, raw, _ = items[-1]
                issues.append(
                    (
                        ln,
                        raw,
                        f"sample '{sid}' .kmc_pre and .kmc_suf prefixes do not match",
                    )
                )
                continue
            resolved_entries[sid] = [pre_path, suf_path]

    return issues, resolved_entries


def validate_samplesfile(samples: Path) -> dict[str, list[Path]] | None:
    """Validate an id,path samples CSV allowing FASTQ, FASTA, or KMC files per sample."""
    samples = Path(samples)

    if not samples.exists():
        log.error(f"Samples file not found: [bold]{escape(str(samples))}[/]")
        return None
    if not samples.is_file():
        log.error(f"Expected a file but got a directory: [bold]{escape(str(samples))}[/]")
        return None

    issues: list[tuple[int, str, str]] = []
    raw_entries: dict[str, list[tuple[int, str, Path]]] = {}
    seen_filenames: dict[str, tuple[int, str]] = {}

    with samples.open() as f:
        header = f.readline().strip().lstrip("\ufeff")
        if header != "id,path":
            log.error(
                f"Samples file must start with the header [bold]id,path[/], "
                f"found: [yellow]{escape(header) or '(empty line)'}[/]"
            )
            return None

        for lineno, raw in enumerate(f, start=2):
            line = raw.strip()
            if not line:
                continue

            parts = [p.strip() for p in line.split(",")]
            if len(parts) != 2:
                issues.append((lineno, line, f"expected 2 columns, found {len(parts)}"))
                continue

            sid, spath = parts
            if not sid:
                issues.append((lineno, line, "empty sample id"))
                continue
            if not spath:
                issues.append((lineno, line, "empty path"))
                continue

            path = Path(spath).expanduser().resolve()
            if not path.exists():
                issues.append((lineno, line, "file not found"))
                continue
            if not path.is_file():
                issues.append((lineno, line, "path is a directory"))
                continue
            if not _is_valid_seq_file(path):
                issues.append(
                    (
                        lineno,
                        line,
                        "unsupported file type (expected FASTA/FASTQ, optionally .gz, or .kmc_pre/.kmc_suf)",
                    )
                )
                continue

            fname_key = path.name.lower()
            if fname_key in seen_filenames:
                prev_line, prev_sid = seen_filenames[fname_key]
                issues.append(
                    (
                        lineno,
                        line,
                        f"duplicate filename '{path.name}' (first on line {prev_line} for '{prev_sid}')",
                    )
                )
                continue
            seen_filenames[fname_key] = (lineno, sid)

            raw_entries.setdefault(sid, []).append((lineno, line, path))

    if not raw_entries:
        log.error(f"No samples listed in [bold]{escape(str(samples))}[/]")
        return None

    group_issues, entries = _validate_sample_groups(raw_entries)
    issues.extend(group_issues)

    if issues:
        table = Table(
            title=f"Problems in {samples.name}",
            title_style="bold red",
            header_style="bold",
            border_style="red",
        )
        table.add_column("Line", justify="right", style="dim")
        table.add_column("Content", overflow="fold")
        table.add_column("Problem", style="red")
        for lineno, content, problem in issues[:MAX_ROWS]:
            table.add_row(str(lineno), escape(content), escape(problem))
        if len(issues) > MAX_ROWS:
            table.add_row("…", f"and {len(issues) - MAX_ROWS} more", "")

        console.print(table)
        log.error(f"Found {len(issues)} problem(s) in [bold]{escape(str(samples))}[/]")
        return None

    total_files = sum(len(v) for v in entries.values())
    log.info(
        f"Validated [bold]{len(entries)}[/] samples ([bold]{total_files}[/] files) "
        f"from {escape(str(samples))}"
    )
    return entries


def _load_yaml_dict(path: Path) -> dict[str, object]:
    if not path.exists():
        return {}
    loaded = yaml.safe_load(path.read_text())
    return loaded if isinstance(loaded, dict) else {}


def _dump_pretty_yaml(data: dict[str, object]) -> str:
    """Serialize config dict into clean block-style YAML."""
    return yaml.safe_dump(
        data,
        sort_keys=False,
        indent=2,
        default_flow_style=False,
        allow_unicode=True,
    )


def write_config(configfile: Path, updates: dict[str, object]) -> Path:
    """Load existing YAML config if present, merge updates, and write pretty YAML."""
    config: dict[str, object] = _load_yaml_dict(configfile)

    for key, value in updates.items():
        if isinstance(value, dict) and isinstance(config.get(key), dict):
            config[key] = {**config[key], **value}
        else:
            config[key] = value

    configfile.parent.mkdir(parents=True, exist_ok=True)
    configfile.write_text(_dump_pretty_yaml(config))
    return configfile


def build_buildref_config(
    basedir: Path,
    genomes_abs: Path,
    threads: int,
    mem_gb: int,
    params: dict[str, object] | None = None,
) -> Path:
    """Create or update buildref.yaml with shared inputs, resources, and buildref params."""
    ref_cfg_path = basedir / "buildref.yaml"
    existing = _load_yaml_dict(ref_cfg_path)
    existing_params = existing.get("buildref") if isinstance(existing.get("buildref"), dict) else {}

    merged: dict[str, object] = {
        **existing,
        "genomes": str(genomes_abs),
        "threads": threads,
        "mem_gb": mem_gb,
        "buildref": {
            **existing_params,
            **(params or {}),
        },
    }
    return write_config(ref_cfg_path, merged)


def build_genotype_config(
    basedir: Path,
    label: str,
    samples_abs: Path,
    threads: int,
    mem_gb: int,
    params: dict[str, object] | None = None,
) -> Path:
    """Create <label>.yaml inheriting buildref.yaml settings except resources."""
    ref_cfg_path = basedir / "buildref.yaml"
    if not ref_cfg_path.exists():
        log.error(
            f"Reference config not found at [bold]{escape(str(ref_cfg_path))}[/]. "
            "Run [bold]panhap build-ref[/] first."
        )
        raise typer.Exit(1)

    inherited = {
        k: v for k, v in _load_yaml_dict(ref_cfg_path).items() if k not in RESOURCE_KEYS
    }
    label_cfg_path = basedir / f"{label}.yaml"
    existing = _load_yaml_dict(label_cfg_path)
    existing_params = existing.get("genotype") if isinstance(existing.get("genotype"), dict) else {}

    merged: dict[str, object] = {
        **inherited,
        **existing,
        "label": label,
        "samples": str(samples_abs),
        "threads": threads,
        "mem_gb": mem_gb,
        "genotype": {
            **existing_params,
            **(params or {}),
        },
    }
    return write_config(label_cfg_path, merged)
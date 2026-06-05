#!/usr/bin/env python3
"""Run OmiGA her_est, cis, cis_mt and cis_independent analyses for one tissue.

This script follows the directory layout already used in this project:

- genotype:   {base_dir}/{tissue}/{tissue}.{bed,bim,fam}
- phenotype:  {base_dir}/{tissue}/cov/bed/{tissue}.expr_tmm_inv.bed.gz
- covariates: {base_dir}/{tissue}/cov/covar/{tissue}.covariates.txt

Examples
--------
python omiga_allinone.py --tissue M_phalon --dry-run

python omiga_allinone.py \
    --tissue M_phalon \
    --steps her_est cis cis_mt cis_independent \
    --h2-model Ac \
    --qtl-map-model a+A
"""

from __future__ import annotations

import argparse
import csv
import gzip
import shlex
import shutil
import subprocess
from datetime import datetime
from pathlib import Path
from typing import Iterable, Sequence


DEFAULT_BASE_DIR = Path("/disk213/yangtao/eQTL/NEW/1_raw_results")
DEFAULT_OUTPUT_ROOT = DEFAULT_BASE_DIR / "OmiGA2" / "1_output"
DEFAULT_STOREY_LAMBDAS = [0.05, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="OmiGA pipeline for her_est, cis, cis_mt and cis_independent analyses."
    )
    parser.add_argument("--tissue", required=True, help="Tissue name, e.g. M_phalon")
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=DEFAULT_BASE_DIR,
        help=f"Base directory containing per-tissue inputs (default: {DEFAULT_BASE_DIR})",
    )
    parser.add_argument(
        "--output-root",
        type=Path,
        default=DEFAULT_OUTPUT_ROOT,
        help=f"Root directory for OmiGA outputs (default: {DEFAULT_OUTPUT_ROOT})",
    )
    parser.add_argument(
        "--omiga-bin",
        default="/disk213/yangtao/software/OmiGA-build-v1.8.14/bin/omiga",
        help="Path to the OmiGA executable or command name in PATH",
    )
    parser.add_argument(
        "--auto-init",
        action="store_true",
        default=True,
        help="Automatically run `omiga --init` if OmiGA is uninitialized (default: enabled)",
    )
    parser.add_argument(
        "--no-auto-init",
        dest="auto_init",
        action="store_false",
        help="Disable automatically running `omiga --init`",
    )
    parser.add_argument(
        "--prefix",
        default=None,
        help="Output prefix used by OmiGA (default: same as --tissue)",
    )
    parser.add_argument(
        "--steps",
        nargs="+",
        choices=["her_est", "cis", "cis_mt", "cis_independent"],
        default=["her_est", "cis", "cis_mt", "cis_independent"],
        help="Steps to run (default: her_est cis cis_mt cis_independent)",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-run steps even if outputs already exist (disable auto-skip)",
    )

    parser.add_argument(
        "--genotype-prefix",
        type=Path,
        default=None,
        help="PLINK prefix without extension; overrides the default {base_dir}/{tissue}/{tissue}",
    )
    parser.add_argument(
        "--phenotype",
        type=Path,
        default=None,
        help="Phenotype BED.GZ file; overrides the default tissue path",
    )
    parser.add_argument(
        "--covariates",
        type=Path,
        default=None,
        help="Covariate file; overrides the default tissue path",
    )
    parser.add_argument(
        "--cis-file",
        type=Path,
        default=None,
        help="Existing *.cis_qtl.txt.gz file used by cis_mt or cis_independent",
    )

    parser.add_argument(
        "--h2-model",
        default="Ac",
        help="OmiGA heritability model for her_est, e.g. Ag, Ac, At, Ag+Ac, At+Ac, Ag+Dg",
    )
    parser.add_argument(
        "--export-random-eff",
        action="store_true",
        help="Export individual's random effects in her_est mode",
    )
    parser.add_argument(
        "--low-rank-approx",
        action="store_true",
        help="Use low-rank approximation in her_est mode when supported by OmiGA",
    )
    parser.add_argument(
        "--approx-rank",
        type=float,
        default=None,
        help="Approximate rank used with --low-rank-approx",
    )
    parser.add_argument(
        "--qtl-map-model",
        default="a+A",
        help="OmiGA qtl mapping model for cis, e.g. a, a+A, d+A, d+D, d+A+D",
    )
    parser.add_argument("--cis-window", type=int, default=1_000_000, help="Cis window size in bp")
    parser.add_argument(
        "--window-type",
        choices=["tss", "body"],
        default="tss",
        help="Window type used by OmiGA",
    )
    parser.add_argument("--fdr", type=float, default=0.05, help="FDR threshold")
    parser.add_argument(
        "--output-format",
        default=None,
        help="Optional OmiGA output format, e.g. arrow, jld2, jld2_compress",
    )
    parser.add_argument(
        "--cis-multiple-testing",
        choices=["acat", "clipper"],
        default="acat",
        help="Multiple-testing method used in --mode cis",
    )
    parser.add_argument(
        "--permutations",
        type=int,
        default=None,
        help="Optional number of permutations for OmiGA",
    )
    parser.add_argument("--nominal-only", action="store_true", help="Run nominal-only cis mapping")
    parser.add_argument("--write-top", action="store_true", help="Write top results only")
    parser.add_argument(
        "--calcu-variant-threshold",
        action="store_true",
        help="Ask OmiGA to calculate variant-level thresholds in cis mode",
    )
    parser.add_argument(
        "--her-file",
        type=Path,
        default=None,
        help="Required when using qtl-map-model such as d+A+D",
    )
    parser.add_argument(
        "--paed-file",
        type=Path,
        default=None,
        help="Optional PAED file used by some OmiGA mixed models",
    )

    parser.add_argument(
        "--mt-methods",
        nargs="+",
        choices=["bh", "bonf", "by", "storey"],
        default=["bh", "bonf", "by", "storey"],
        help="Methods to run in cis_mt (default: bh bonf by storey)",
    )
    parser.add_argument(
        "--storey-lambdas",
        nargs="+",
        type=float,
        default=DEFAULT_STOREY_LAMBDAS,
        help="Lambda values used when mt method includes storey",
    )
    parser.add_argument(
        "--extract-significant-qtls",
        action="store_true",
        default=False,
        help="Run OmiGA cis_mt --extract-significant-qtls after multiple-testing correction",
    )
    parser.add_argument(
        "--no-extract-significant-qtls",
        dest="extract_significant_qtls",
        action="store_false",
        help="Disable OmiGA cis_mt --extract-significant-qtls",
    )
    parser.add_argument(
        "--postprocess-qtls",
        action="store_true",
        default=True,
        help="Run local post-processing to export eGenes and significant eQTLs (default: enabled)",
    )
    parser.add_argument(
        "--no-postprocess-qtls",
        dest="postprocess_qtls",
        action="store_false",
        help="Disable local post-processing",
    )
    parser.add_argument(
        "--postprocess-script",
        type=Path,
        default=Path("/disk213/yangtao/eQTL/NEW/1_raw_results/OmiGA2/extract_significant_omiga_eqtls.py"),
        help="Path to the post-processing script used to extract eGenes and eQTLs",
    )
    parser.add_argument(
        "--egene-metric-col",
        default="pval_g1",
        help="Column used to define eGenes in cis_mt/bh file (default: pval_g1)",
    )
    parser.add_argument(
        "--egene-metric-threshold",
        type=float,
        default=0.05,
        help="Threshold for --egene-metric-col (default: 0.05)",
    )
    parser.add_argument(
        "--missing-threshold-policy",
        choices=["error", "top_pval", "skip"],
        default="top_pval",
        help="How to handle eGenes with missing pval_g1_threshold (default: top_pval)",
    )
    parser.add_argument(
        "--export-egene",
        action="store_true",
        default=True,
        help="Export BH eGenes list after cis_mt (default: enabled)",
    )
    parser.add_argument(
        "--no-export-egene",
        dest="export_egene",
        action="store_false",
        help="Disable exporting BH eGenes list",
    )

    parser.add_argument(
        "--ind-r2",
        type=float,
        default=0.5,
        help="r2 threshold for cis_independent",
    )
    parser.add_argument(
        "--skip-sample-check",
        action="store_true",
        help="Skip checking sample consistency across fam, phenotype and covariates",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print commands and resolved paths without running OmiGA",
    )
    return parser.parse_args()


def fail(message: str) -> None:
    raise SystemExit(f"[ERROR] {message}")


def ensure_file(path: Path, label: str) -> None:
    if not path.is_file():
        fail(f"{label} not found: {path}")


def resolve_omiga_binary(command: str) -> str:
    if "/" in command:
        if not Path(command).exists():
            fail(f"OmiGA executable not found: {command}")
        return command

    resolved = shutil.which(command)
    if resolved is None:
        fail(
            "Cannot find OmiGA executable in PATH. "
            "Please install OmiGA first or pass --omiga-bin /absolute/path/to/omiga"
        )
    return resolved


def get_omiga_help_text(command: str) -> str:
    try:
        process = subprocess.run(
            [command, "--help"],
            capture_output=True,
            text=True,
            check=False,
        )
    except FileNotFoundError as exc:
        fail(f"Failed to inspect OmiGA help output: {exc}")
    return (process.stdout or "") + "\n" + (process.stderr or "")


def is_omiga_uninitialized(text: str) -> bool:
    return "Uninitialized OmiGA" in text or "omiga init" in text or "omiga --init" in text


def get_omiga_help_text_with_init(command: str, auto_init: bool, dry_run: bool) -> str:
    help_text = get_omiga_help_text(command)
    if not is_omiga_uninitialized(help_text):
        return help_text

    if dry_run:
        return help_text

    if not auto_init:
        fail(
            "OmiGA is uninitialized. Please run initialization once using "
            f"'{command} --init' (or '{command} init'), then rerun."
        )

    init_process = subprocess.run(
        [command, "--init"],
        capture_output=True,
        text=True,
        check=False,
    )
    if init_process.returncode != 0:
        combined = (init_process.stdout or "") + "\n" + (init_process.stderr or "")
        fail(
            "Failed to initialize OmiGA using '--init'. "
            f"Exit code: {init_process.returncode}\n{combined}"
        )
    return get_omiga_help_text(command)


def option_supported(help_text: str, option_name: str) -> bool:
    return option_name in help_text


def first_line(path: Path, compressed: bool = False) -> str:
    opener = gzip.open if compressed else open
    with opener(path, "rt") as handle:
        return handle.readline().rstrip("\n")


def first_pairs_header(cis_dir: Path, prefix: str) -> list[str] | None:
    candidates = sorted(cis_dir.glob(f"{prefix}.cis_qtl_pairs.*.txt.gz"))
    if not candidates:
        candidates = sorted(cis_dir.glob(f"{prefix}.cis_qtl_pairs.*.txt"))
    if not candidates:
        return None
    path = candidates[0]
    header_line = first_line(path, compressed=path.suffix == ".gz")
    return header_line.split("\t")


def open_text_auto(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return open(path, "rt", encoding="utf-8")


def find_existing_file(candidates: Sequence[Path]) -> Path | None:
    for path in candidates:
        if path.exists():
            return path
    return None


def export_bh_egenes(
    bh_file: Path,
    out_file: Path,
    metric_col: str,
    metric_threshold: float,
    force: bool,
) -> int:
    if out_file.exists() and not force:
        print(f"[SKIP] export_egene: result already exists: {out_file}")
        return 0

    out_file.parent.mkdir(parents=True, exist_ok=True)
    written = 0
    with open_text_auto(bh_file) as in_handle, gzip.open(out_file, "wt") as out_handle:
        reader = csv.reader(in_handle, delimiter="\t")
        writer = csv.writer(out_handle, delimiter="\t", lineterminator="\n")
        header = next(reader)
        if metric_col not in header or "pheno_id" not in header:
            fail(f"BH cis_mt file header missing required columns: {bh_file}. Header={header}")
        metric_idx = header.index(metric_col)
        writer.writerow(header)
        for row in reader:
            if not row:
                continue
            if float(row[metric_idx]) <= metric_threshold:
                writer.writerow(row)
                written += 1
    return written


def read_fam_iids(path: Path) -> list[str]:
    sample_ids: list[str] = []
    with open(path, "rt") as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) < 2:
                fail(f"Malformed FAM line in {path}: {line.rstrip()}")
            sample_ids.append(fields[1])
    return sample_ids


def read_covariate_samples(path: Path) -> list[str]:
    header = first_line(path, compressed=False).split("\t")
    if len(header) < 2:
        fail(f"Covariate header seems malformed: {path}")
    return header[1:]


def read_phenotype_samples(path: Path) -> list[str]:
    header = first_line(path, compressed=True).split("\t")
    if len(header) < 5:
        fail(f"Phenotype BED header seems malformed: {path}")
    return header[4:]


def preview_paths(genotype_prefix: Path, phenotype: Path, covariates: Path, output_dir: Path) -> None:
    print("[INFO] Resolved paths")
    print(f"  tissue      : {output_dir.name}")
    print(f"  genotype    : {genotype_prefix}")
    print(f"  phenotype   : {phenotype}")
    print(f"  covariates  : {covariates}")
    print(f"  output_root : {output_dir}")


def validate_samples(genotype_prefix: Path, phenotype: Path, covariates: Path) -> None:
    fam_file = Path(f"{genotype_prefix}.fam")
    fam_iids = read_fam_iids(fam_file)
    cov_samples = read_covariate_samples(covariates)
    phenotype_samples = read_phenotype_samples(phenotype)

    if cov_samples != phenotype_samples:
        fail(
            "Covariate sample order does not match phenotype sample order. "
            "Please reorder the covariate columns before running OmiGA."
        )

    fam_set = set(fam_iids)
    phenotype_set = set(phenotype_samples)
    if not phenotype_set.issubset(fam_set):
        missing = sorted(phenotype_set - fam_set)[:10]
        fail(
            "Some phenotype samples are missing in the genotype FAM file. "
            f"Examples: {', '.join(missing)}"
        )

    print("[INFO] Sample check passed")
    print(f"  genotype samples : {len(fam_iids)}")
    print(f"  phenotype samples: {len(phenotype_samples)}")
    print(f"  covariate samples: {len(cov_samples)}")
    if fam_iids != phenotype_samples:
        print(
            "[WARN] FAM order differs from phenotype order. "
            "This is often acceptable if OmiGA aligns by sample ID, but please verify in logs."
        )


def write_log_header(log_file: Path, command: Sequence[str]) -> None:
    with open(log_file, "a", encoding="utf-8") as handle:
        handle.write(f"\n[{datetime.now().isoformat(timespec='seconds')}] {shlex.join(command)}\n")


def run_command(command: Sequence[str], log_file: Path, dry_run: bool) -> None:
    print(f"[RUN] {shlex.join(command)}")
    if dry_run:
        return

    log_file.parent.mkdir(parents=True, exist_ok=True)
    write_log_header(log_file, command)
    try:
        process = subprocess.Popen(
            list(command),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        )
    except FileNotFoundError as exc:
        fail(f"Failed to start command: {exc}")

    assert process.stdout is not None
    with open(log_file, "a", encoding="utf-8") as handle:
        for line in process.stdout:
            print(line, end="")
            handle.write(line)

    returncode = process.wait()
    if returncode != 0:
        fail(f"Command failed with exit code {returncode}. See log: {log_file}")


def add_optional_args(command: list[str], options: Iterable[tuple[bool, list[str]]]) -> list[str]:
    for enabled, args in options:
        if enabled:
            command.extend(args)
    return command


def format_lambda(value: float) -> str:
    return str(value).replace(".", "p")


def qtl_model_requires_heritability(qtl_map_model: str) -> bool:
    return qtl_map_model in {"d+A+D", "a+d+A+D"}


def directory_has_outputs(directory: Path) -> bool:
    return directory.exists() and any(directory.iterdir())


def maybe_skip_step(
    step_name: str,
    output_path: Path | None = None,
    output_dir: Path | None = None,
    force: bool = False,
) -> bool:
    if force:
        return False
    if output_path is not None and output_path.exists():
        print(f"[SKIP] {step_name}: result already exists: {output_path}")
        return True
    if output_dir is not None and directory_has_outputs(output_dir):
        print(f"[SKIP] {step_name}: output directory already contains files: {output_dir}")
        return True
    return False


def build_her_est_command(
    omiga_bin: str,
    genotype_prefix: Path,
    phenotype: Path,
    covariates: Path,
    output_dir: Path,
    prefix: str,
    args: argparse.Namespace,
) -> list[str]:
    command = [
        omiga_bin,
        "--mode",
        "her_est",
        "--genotype",
        str(genotype_prefix),
        "--phenotype",
        str(phenotype),
        "--covariates",
        str(covariates),
        "--prefix",
        prefix,
        "--output-dir",
        str(output_dir),
        "--h2-model",
        args.h2_model,
    ]
    add_optional_args(
        command,
        [
            (args.output_format is not None, ["--output-format", str(args.output_format)]),
            (args.export_random_eff, ["--export-random-eff"]),
            (args.low_rank_approx, ["--low-rank-approx"]),
            (args.approx_rank is not None, ["--approx-rank", str(args.approx_rank)]),
        ],
    )
    return command


def build_cis_command(
    omiga_bin: str,
    omiga_help_text: str,
    genotype_prefix: Path,
    phenotype: Path,
    covariates: Path,
    output_dir: Path,
    prefix: str,
    args: argparse.Namespace,
) -> list[str]:
    command = [
        omiga_bin,
        "--mode",
        "cis",
        "--genotype",
        str(genotype_prefix),
        "--phenotype",
        str(phenotype),
        "--covariates",
        str(covariates),
        "--prefix",
        prefix,
        "--output-dir",
        str(output_dir),
        "--qtl-map-model",
        args.qtl_map_model,
        "--cis-window",
        str(args.cis_window),
        "--fdr",
        str(args.fdr),
        "--multiple-testing",
        args.cis_multiple_testing,
    ]
    if option_supported(omiga_help_text, "--window-type"):
        command.extend(["--window-type", args.window_type])
    if args.calcu_variant_threshold and not option_supported(omiga_help_text, "--calcu-variant-threshold"):
        print("[WARN] OmiGA does not support --calcu-variant-threshold in this version; skipping this option.")
    add_optional_args(
        command,
        [
            (args.output_format is not None, ["--output-format", str(args.output_format)]),
            (args.permutations is not None, ["--permutations", str(args.permutations)]),
            (args.nominal_only, ["--nominal-only"]),
            (args.write_top, ["--write-top"]),
            (
                args.calcu_variant_threshold and option_supported(omiga_help_text, "--calcu-variant-threshold"),
                ["--calcu-variant-threshold"],
            ),
            (args.her_file is not None, ["--her-file", str(args.her_file)]),
            (args.paed_file is not None, ["--paed-file", str(args.paed_file)]),
        ],
    )
    return command


def build_cis_mt_command(
    omiga_bin: str,
    cis_file: Path,
    output_dir: Path,
    prefix: str,
    method: str,
    storey_lambda: float | None = None,
) -> list[str]:
    command = [
        omiga_bin,
        "--mode",
        "cis_mt",
        "--prefix",
        prefix,
        "--output-dir",
        str(output_dir),
        "--cis-file",
        str(cis_file),
        "--multiple-testing",
        method,
    ]
    if storey_lambda is not None:
        command.extend(["--storey-lambda", str(storey_lambda)])
    return command


def build_extract_command(omiga_bin: str, cis_file: Path, output_dir: Path, prefix: str) -> list[str]:
    return [
        omiga_bin,
        "--mode",
        "cis_mt",
        "--extract-significant-qtls",
        "--cis-file",
        str(cis_file),
        "--prefix",
        prefix,
        "--output-dir",
        str(output_dir),
    ]


def build_cis_independent_command(
    omiga_bin: str,
    genotype_prefix: Path,
    phenotype: Path,
    covariates: Path,
    cis_file: Path,
    output_dir: Path,
    prefix: str,
    ind_r2: float,
) -> list[str]:
    return [
        omiga_bin,
        "--mode",
        "cis_independent",
        "--genotype",
        str(genotype_prefix),
        "--phenotype",
        str(phenotype),
        "--covariates",
        str(covariates),
        "--cis-file",
        str(cis_file),
        "--ind-r2",
        str(ind_r2),
        "--prefix",
        prefix,
        "--output-dir",
        str(output_dir),
    ]


def main() -> None:
    args = parse_args()
    prefix = args.prefix or args.tissue
    tissue_dir = args.base_dir / args.tissue

    genotype_prefix = args.genotype_prefix or (tissue_dir / args.tissue)
    phenotype = args.phenotype or (tissue_dir / "cov" / "bed" / f"{args.tissue}.expr_tmm_inv.bed.gz")
    covariates = args.covariates or (tissue_dir / "cov" / "covar" / f"{args.tissue}.covariates.txt")
    tissue_output_dir = args.output_root / args.tissue
    logs_dir = tissue_output_dir / "logs"
    her_est_dir = tissue_output_dir / "her_est"
    default_her_file = her_est_dir / f"{prefix}.her_est.txt.gz"
    default_paed_file = her_est_dir / f"{prefix}.paed.jld2"
    cis_dir = tissue_output_dir / "cis"
    cis_file = args.cis_file or (cis_dir / f"{prefix}.cis_qtl.txt.gz")
    cis_mt_dir = tissue_output_dir / "cis_mt"
    cis_independent_dir = tissue_output_dir / "cis_independent"
    cis_independent_file = cis_independent_dir / f"{prefix}.cis_independent.txt.gz"
    her_file = args.her_file or default_her_file
    paed_file = args.paed_file or default_paed_file

    ensure_file(Path(f"{genotype_prefix}.bed"), "Genotype BED")
    ensure_file(Path(f"{genotype_prefix}.bim"), "Genotype BIM")
    ensure_file(Path(f"{genotype_prefix}.fam"), "Genotype FAM")
    ensure_file(phenotype, "Phenotype file")
    ensure_file(covariates, "Covariates file")

    if not args.skip_sample_check:
        validate_samples(genotype_prefix, phenotype, covariates)
    preview_paths(genotype_prefix, phenotype, covariates, tissue_output_dir)

    omiga_bin = args.omiga_bin if args.dry_run else resolve_omiga_binary(args.omiga_bin)
    omiga_help_text = get_omiga_help_text_with_init(omiga_bin, auto_init=args.auto_init, dry_run=args.dry_run)
    if args.dry_run and is_omiga_uninitialized(omiga_help_text):
        print(f"[WARN] OmiGA is uninitialized; run '{omiga_bin} --init' before a real run.")

    if not option_supported(omiga_help_text, "--window-type"):
        print("[WARN] OmiGA does not support --window-type in this version; skipping this option.")

    if not args.dry_run:
        tissue_output_dir.mkdir(parents=True, exist_ok=True)
        logs_dir.mkdir(parents=True, exist_ok=True)

    if "her_est" in args.steps:
        if maybe_skip_step("her_est", output_path=her_file, force=args.force):
            pass
        else:
            if not args.dry_run:
                her_est_dir.mkdir(parents=True, exist_ok=True)
            her_est_command = build_her_est_command(
                omiga_bin=omiga_bin,
                genotype_prefix=genotype_prefix,
                phenotype=phenotype,
                covariates=covariates,
                output_dir=her_est_dir,
                prefix=prefix,
                args=args,
            )
            run_command(her_est_command, logs_dir / f"{prefix}.her_est.log", args.dry_run)

    if qtl_model_requires_heritability(args.qtl_map_model):
        if not args.dry_run:
            ensure_file(her_file, "Heritability file")
            ensure_file(paed_file, "PAED file")
        else:
            print(f"[INFO] heritability file expected at: {her_file}")
            print(f"[INFO] PAED file expected at: {paed_file}")

    if "cis" in args.steps:
        if (
            (args.extract_significant_qtls and option_supported(omiga_help_text, "--extract-significant-qtls"))
            or args.postprocess_qtls
        ):
            if not args.calcu_variant_threshold:
                if option_supported(omiga_help_text, "--calcu-variant-threshold"):
                    args.calcu_variant_threshold = True
                    print("[INFO] Enabling --calcu-variant-threshold because QTL extraction is enabled.")
                else:
                    print(
                        "[WARN] QTL extraction is enabled but OmiGA does not support "
                        "--calcu-variant-threshold; extraction may fail."
                    )
        if maybe_skip_step("cis", output_path=cis_file, force=args.force):
            pass
        else:
            if not args.dry_run:
                cis_dir.mkdir(parents=True, exist_ok=True)
            original_her_file = args.her_file
            original_paed_file = args.paed_file
            args.her_file = her_file if qtl_model_requires_heritability(args.qtl_map_model) else args.her_file
            args.paed_file = paed_file if qtl_model_requires_heritability(args.qtl_map_model) else args.paed_file
            cis_command = build_cis_command(
                omiga_bin=omiga_bin,
                omiga_help_text=omiga_help_text,
                genotype_prefix=genotype_prefix,
                phenotype=phenotype,
                covariates=covariates,
                output_dir=cis_dir,
                prefix=prefix,
                args=args,
            )
            run_command(cis_command, logs_dir / f"{prefix}.cis.log", args.dry_run)
            args.her_file = original_her_file
            args.paed_file = original_paed_file

    if ("cis_mt" in args.steps) or ("cis_independent" in args.steps):
        if not args.dry_run:
            ensure_file(cis_file, "cis result file")
        else:
            print(f"[INFO] cis file expected at: {cis_file}")

    if "cis_mt" in args.steps:
        for method in args.mt_methods:
            if method == "storey":
                for lam in args.storey_lambdas:
                    method_dir = cis_mt_dir / f"storey_lambda_{format_lambda(lam)}"
                    if maybe_skip_step(
                        f"cis_mt storey lambda {lam}",
                        output_dir=method_dir,
                        force=args.force,
                    ):
                        continue
                    if not args.dry_run:
                        method_dir.mkdir(parents=True, exist_ok=True)
                    command = build_cis_mt_command(
                        omiga_bin=omiga_bin,
                        cis_file=cis_file,
                        output_dir=method_dir,
                        prefix=prefix,
                        method="storey",
                        storey_lambda=lam,
                    )
                    run_command(
                        command,
                        logs_dir / f"{prefix}.cis_mt.storey_lambda_{format_lambda(lam)}.log",
                        args.dry_run,
                    )
            else:
                method_dir = cis_mt_dir / method
                if maybe_skip_step(f"cis_mt {method}", output_dir=method_dir, force=args.force):
                    continue
                if not args.dry_run:
                    method_dir.mkdir(parents=True, exist_ok=True)
                command = build_cis_mt_command(
                    omiga_bin=omiga_bin,
                    cis_file=cis_file,
                    output_dir=method_dir,
                    prefix=prefix,
                    method=method,
                )
                run_command(command, logs_dir / f"{prefix}.cis_mt.{method}.log", args.dry_run)

        if args.export_egene and ("bh" in args.mt_methods):
            bh_dir = cis_mt_dir / "bh"
            bh_file = find_existing_file(
                [
                    bh_dir / f"{prefix}.cis_mt.txt.gz",
                    bh_dir / f"{prefix}.cis_mt.txt",
                    bh_dir / f"{prefix}.bh.cis_mt.txt.gz",
                    bh_dir / f"{prefix}.bh.cis_mt.txt",
                ]
            )
            egene_out = bh_dir / f"{prefix}.bh.eGenes.txt.gz"
            if args.dry_run:
                print(f"[INFO] BH cis_mt file expected at: {bh_file or (bh_dir / f'{prefix}.bh.cis_mt.txt.gz')}")
                print(f"[INFO] BH eGenes will be written to: {egene_out}")
            else:
                if bh_file is None:
                    fail(f"BH cis_mt result file not found under {bh_dir} for prefix={prefix}")
                written = export_bh_egenes(
                    bh_file=bh_file,
                    out_file=egene_out,
                    metric_col=args.egene_metric_col,
                    metric_threshold=args.egene_metric_threshold,
                    force=args.force,
                )
                if written > 0:
                    print(
                        f"[OK] Exported BH eGenes ({args.egene_metric_col} <= {args.egene_metric_threshold}): "
                        f"{egene_out} (rows={written})"
                    )

        if args.extract_significant_qtls:
            extract_dir = cis_mt_dir / "extract_significant_qtls"
            if not option_supported(omiga_help_text, "--extract-significant-qtls"):
                print(
                    "[WARN] OmiGA does not support --extract-significant-qtls in this version; "
                    "skipping significant QTL extraction."
                )
            elif maybe_skip_step(
                "cis_mt extract_significant_qtls",
                output_dir=extract_dir,
                force=args.force,
            ):
                pass
            else:
                if not args.dry_run:
                    extract_dir.mkdir(parents=True, exist_ok=True)
                command = build_extract_command(
                    omiga_bin=omiga_bin,
                    cis_file=cis_file,
                    output_dir=extract_dir,
                    prefix=prefix,
                )
                run_command(command, logs_dir / f"{prefix}.cis_mt.extract.log", args.dry_run)

        if args.postprocess_qtls:
            bh_dir = cis_mt_dir / "bh"
            bh_file = find_existing_file(
                [
                    bh_dir / f"{prefix}.cis_mt.txt.gz",
                    bh_dir / f"{prefix}.cis_mt.txt",
                    bh_dir / f"{prefix}.bh.cis_mt.txt.gz",
                    bh_dir / f"{prefix}.bh.cis_mt.txt",
                ]
            )
            post_dir = cis_mt_dir / "significant"
            if args.dry_run:
                print(f"[INFO] Postprocess script: {args.postprocess_script}")
                print(f"[INFO] cis_mt/bh file expected at: {bh_file or (bh_dir / f'{prefix}.cis_mt.txt.gz')}")
                print(f"[INFO] Postprocess output dir: {post_dir}")
            else:
                ensure_file(args.postprocess_script, "Postprocess script")
                if bh_file is None:
                    fail(f"BH cis_mt result file not found under {bh_dir} for prefix={prefix}")
                post_dir.mkdir(parents=True, exist_ok=True)
                command = [
                    "python",
                    str(args.postprocess_script),
                    "-e",
                    str(bh_file),
                    "-t",
                    str(cis_file),
                    "-n",
                    str(cis_dir),
                    "-o",
                    str(post_dir),
                    "-s",
                    prefix,
                    "--egene-metric-col",
                    args.egene_metric_col,
                    "--egene-metric-threshold",
                    str(args.egene_metric_threshold),
                    "--missing-threshold-policy",
                    args.missing_threshold_policy,
                ]
                run_command(command, logs_dir / f"{prefix}.postprocess.significant.log", args.dry_run)

    if "cis_independent" in args.steps:
        if maybe_skip_step("cis_independent", output_path=cis_independent_file, force=args.force):
            pass
        else:
            if not args.dry_run:
                cis_independent_dir.mkdir(parents=True, exist_ok=True)
            command = build_cis_independent_command(
                omiga_bin=omiga_bin,
                genotype_prefix=genotype_prefix,
                phenotype=phenotype,
                covariates=covariates,
                cis_file=cis_file,
                output_dir=cis_independent_dir,
                prefix=prefix,
                ind_r2=args.ind_r2,
            )
            run_command(command, logs_dir / f"{prefix}.cis_independent.log", args.dry_run)

    print("[DONE] OmiGA pipeline finished")


if __name__ == "__main__":
    main()

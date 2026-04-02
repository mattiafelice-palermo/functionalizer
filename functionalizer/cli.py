"""CLI entrypoint."""

from __future__ import annotations

import argparse
from dataclasses import replace
import json
from pathlib import Path
from time import perf_counter
from datetime import datetime, timezone

from .config import (
    ALLOWED_FILE_SCAFFOLD_FORMATS,
    ConfigError,
    ScaffoldSource,
    load_config,
    write_template_config,
)
from .depiction import write_numbered_scaffold_svg
from .engine import enumerate_functionalizations, summarize_enumeration
from .io import ensure_scaffold_readable, estimate_unique_after_dedupe, write_records


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="functionalizer",
        description="Generate functionalization combinations from a scaffold config.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    init_cmd = subparsers.add_parser(
        "init-config",
        help="Write a template TOML config file.",
    )
    init_cmd.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("functionalizer.toml"),
        help="Where to write the template config (default: functionalizer.toml)",
    )
    init_cmd.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite output if it exists",
    )

    run_cmd = subparsers.add_parser(
        "run",
        help="Run enumeration from a TOML config.",
    )
    run_cmd.add_argument(
        "-c",
        "--config",
        type=Path,
        required=True,
        help="Path to TOML config",
    )
    run_cmd.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Print a full run configuration recap before execution.",
    )
    run_cmd.add_argument(
        "--single-core",
        action="store_true",
        help="Force serial execution (total_cores=1, cores_per_job=1) for benchmarking.",
    )
    run_cmd.add_argument(
        "--no-tqdm",
        action="store_true",
        help="Disable tqdm progress bars.",
    )
    run_cmd.add_argument(
        "--print-calculations",
        action="store_true",
        help="Print one line per molecule calculation (disables tqdm automatically).",
    )
    run_cmd.add_argument(
        "--summary-toml",
        type=Path,
        help="Optional path for run summary TOML (default: beside output).",
    )
    run_cmd.add_argument(
        "--summary-json",
        type=Path,
        help="Optional path for run summary JSON.",
    )
    run_cmd.add_argument(
        "--dedupe-report",
        type=Path,
        help="Optional path for a plain-text dedupe report (dropped -> kept mapping).",
    )

    dry_run_cmd = subparsers.add_parser(
        "dry-run",
        help="Compute output size without generating records.",
    )
    dry_run_cmd.add_argument(
        "-c",
        "--config",
        type=Path,
        required=True,
        help="Path to TOML config",
    )
    dry_run_cmd.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Print a full run configuration recap before estimation.",
    )
    dry_run_cmd.add_argument(
        "--single-core",
        action="store_true",
        help="Force serial execution plan (total_cores=1, cores_per_job=1) for benchmarking.",
    )

    pick_cmd = subparsers.add_parser(
        "pick-sites",
        help="Render a numbered scaffold SVG to identify attachment atom indices.",
    )
    pick_cmd.add_argument(
        "-c",
        "--config",
        type=Path,
        help="Optional TOML config path. Uses [scaffold] from config.",
    )
    pick_cmd.add_argument(
        "--mode",
        choices=("smiles", "inchi", "file"),
        help="Scaffold mode when not using --config.",
    )
    pick_cmd.add_argument(
        "--value",
        help="Scaffold string for modes smiles/inchi.",
    )
    pick_cmd.add_argument(
        "--path",
        type=Path,
        help="Scaffold path for mode=file.",
    )
    pick_cmd.add_argument(
        "--file-format",
        choices=tuple(sorted(ALLOWED_FILE_SCAFFOLD_FORMATS)),
        help="Optional file format for mode=file (auto-detected from extension if omitted).",
    )
    pick_cmd.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path("scaffold_numbered.svg"),
        help="Output SVG path (default: scaffold_numbered.svg)",
    )
    pick_cmd.add_argument(
        "--width",
        type=int,
        default=900,
        help="SVG width in px (default: 900)",
    )
    pick_cmd.add_argument(
        "--height",
        type=int,
        default=700,
        help="SVG height in px (default: 700)",
    )

    list_cmd = subparsers.add_parser(
        "list-substituents",
        help="List available substituents from the config-resolved pool.",
    )
    list_cmd.add_argument(
        "-c",
        "--config",
        type=Path,
        required=True,
        help="Config path used to resolve the effective pool (source files/dir + aliases/custom).",
    )
    list_cmd.add_argument(
        "--format",
        choices=("table", "json", "toml"),
        default="table",
        help="Output format (default: table).",
    )

    return parser


def _cmd_init_config(args: argparse.Namespace) -> int:
    write_template_config(args.output, overwrite=args.overwrite)
    print(f"Template written to: {args.output}")
    return 0


def _cmd_run(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    if args.single_core:
        config = _force_single_core(config)
    _print_run_preamble(config, verbose=args.verbose, single_core=args.single_core)
    ensure_scaffold_readable(config)
    records = enumerate_functionalizations(config)
    use_tqdm = not args.no_tqdm and not args.print_calculations
    report = write_records(
        records,
        config,
        verbose=args.verbose,
        use_tqdm=use_tqdm,
        print_calculations=args.print_calculations,
        dedupe_report_path=args.dedupe_report,
    )

    if records and records[0].site_atom_indices:
        indices = ", ".join(str(x) for x in records[0].site_atom_indices)
        print(f"Detected attachment sites (atom indices): {indices}")

    print(f"Generated {len(records)} functionalizations")
    print(f"Output: {report.output_path}")
    _print_run_summary(report)
    summary_payload = _build_summary_payload(config, report)
    summary_toml_path = args.summary_toml or _default_summary_toml_path(config.output_path)
    _write_toml(summary_toml_path, summary_payload)
    print(f"Run summary (TOML): {summary_toml_path}")
    if args.summary_json:
        args.summary_json.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")
        print(f"Run summary (JSON): {args.summary_json}")
    if args.dedupe_report:
        print(f"Dedupe report (TXT): {args.dedupe_report}")
    return 0


def _print_run_preamble(config, *, verbose: bool, single_core: bool) -> None:
    from .optimization import optimization_parallel_plan

    plan = optimization_parallel_plan(config.optimization)
    if single_core:
        print("Execution mode: single-core override enabled")
    print(
        "Optimization plan: "
        f"engine={config.optimization.engine}, "
        f"total_cores={plan['total_cores']}, "
        f"cores_per_job={plan['cores_per_job']}, "
        f"concurrent_jobs={plan['concurrent_jobs']}"
    )

    if not verbose:
        return

    print("Run settings:")
    print(
        f"  scaffold: mode={config.scaffold.mode}, format={config.scaffold.format}, "
        f"charge={config.scaffold.charge}, multiplicity={config.scaffold.multiplicity}"
    )
    if config.site_mode == "explicit":
        print(
            f"  sites.mode: {config.site_mode}, "
            f"atom_indices={list(config.explicit_site_atom_indices or [])}"
        )
    else:
        print(f"  sites.mode: {config.site_mode}")
    print(
        f"  substituents: source_files={list(config.substituent_source_files)}, "
        f"items={len(config.functionalization_items)}"
    )
    for i, item in enumerate(config.functionalization_items, start=1):
        print(
            f"    item[{i}]: functionalizations={list(item.functionalizations)}, "
            f"count={item.count}, max_substitutions_per_site={item.max_substitutions_per_site}"
        )
    print(f"  max_combinations: {config.max_combinations}")
    print(f"  dedupe_mode: {config.dedupe_mode}")
    print(
        f"  optimization: rdkit_forcefield={config.optimization.rdkit_forcefield}, "
        f"rdkit_preopt_before_xtb={config.optimization.rdkit_preopt_before_xtb}, "
        f"xtb_method={config.optimization.xtb_method}, "
        f"xtb_binary={config.optimization.xtb_binary}, "
        f"continue_on_failure={config.optimization.continue_on_failure}, "
        f"keep_xtb_workdirs={config.optimization.keep_xtb_workdirs}, "
        f"xtb_workdir={config.optimization.xtb_workdir}"
    )
    print(
        f"  output: path={config.output_path}, format={config.output_format}, "
        f"structure_mode={config.output_structure_mode}"
    )


def _force_single_core(config):
    return replace(
        config,
        optimization=replace(
            config.optimization,
            total_cores=1,
            cores_per_job=1,
        ),
    )


def _cmd_dry_run(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    if args.single_core:
        config = _force_single_core(config)
    _print_run_preamble(config, verbose=args.verbose, single_core=args.single_core)
    ensure_scaffold_readable(config)
    summary = summarize_enumeration(config)
    print(f"Mode: {summary.mode}")
    print(f"Attachment sites: {summary.sites_total}")
    print(f"Potential molecules (before max_combinations): {summary.total_possible}")
    print(f"Molecules to be generated: {summary.total_after_limit}")
    t_dedupe_start = perf_counter()
    try:
        unique_after_dedupe = estimate_unique_after_dedupe(config, verbose=args.verbose)
        print(f"Estimated unique molecules after dedupe: {unique_after_dedupe}")
    except ValueError as exc:
        print(f"Estimated unique molecules after dedupe: unavailable ({exc})")
    t_dedupe_end = perf_counter()
    if args.verbose:
        print(f"Dedupe wall time (dry-run): {t_dedupe_end - t_dedupe_start:.3f}s")
    return 0


def _cmd_pick_sites(args: argparse.Namespace) -> int:
    scaffold = _resolve_scaffold_for_pick_sites(args)
    out = write_numbered_scaffold_svg(
        scaffold=scaffold,
        output_path=args.output,
        width=args.width,
        height=args.height,
    )
    print(f"Numbered scaffold SVG written to: {out}")
    print("Use atom index labels in the image to choose attachment sites.")
    return 0


def _cmd_list_substituents(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    from .engine import resolve_substituent_pool

    pool = resolve_substituent_pool(config)
    source = f"config-resolved pool from {args.config}"

    rows = []
    for name in sorted(pool):
        definition = pool[name]
        rows.append(
            {
                "name": name,
                "smiles": definition.smiles,
                "charge_delta": definition.charge_delta,
                "multiplicity_delta": definition.multiplicity_delta,
            }
        )

    print(f"Substituents ({source}): {len(rows)}")
    if args.format == "json":
        print(json.dumps(rows, indent=2))
        return 0
    if args.format == "toml":
        _print_toml_rows(rows)
        return 0

    _print_substituent_table(rows)
    return 0


def _resolve_scaffold_for_pick_sites(args: argparse.Namespace) -> ScaffoldSource:
    if args.config:
        config = load_config(args.config)
        return config.scaffold

    if not args.mode:
        raise ConfigError("pick-sites requires either --config or --mode")

    if args.mode in {"smiles", "inchi"}:
        if not args.value or not args.value.strip():
            raise ConfigError(f"pick-sites requires --value when --mode={args.mode}")
        return ScaffoldSource(
            mode=args.mode,
            format=args.mode,
            value=args.value.strip(),
            attachment_sites=1,
            charge=0,
            multiplicity=1,
        )

    if not args.path:
        raise ConfigError("pick-sites requires --path when --mode=file")
    if not args.path.exists():
        raise ConfigError(f"Scaffold file not found: {args.path}")

    file_format = args.file_format
    if file_format is None:
        file_format = args.path.suffix.lower().lstrip(".")
    if file_format not in ALLOWED_FILE_SCAFFOLD_FORMATS:
        allowed = ", ".join(sorted(ALLOWED_FILE_SCAFFOLD_FORMATS))
        raise ConfigError(f"pick-sites --file-format must be one of: {allowed}")

    return ScaffoldSource(
        mode="file",
        format=file_format,
        value=str(args.path),
        attachment_sites=1,
        charge=0,
        multiplicity=1,
    )


def _print_substituent_table(rows: list[dict]) -> None:
    if not rows:
        print("(empty)")
        return
    name_w = max(len("name"), max(len(r["name"]) for r in rows))
    smiles_w = max(len("smiles"), max(len(r["smiles"]) for r in rows))
    print(
        f"{'name'.ljust(name_w)}  {'smiles'.ljust(smiles_w)}  charge_delta  multiplicity_delta"
    )
    print(f"{'-' * name_w}  {'-' * smiles_w}  ------------  ------------------")
    for row in rows:
        print(
            f"{row['name'].ljust(name_w)}  "
            f"{row['smiles'].ljust(smiles_w)}  "
            f"{str(row['charge_delta']).rjust(12)}  "
            f"{str(row['multiplicity_delta']).rjust(18)}"
        )


def _print_toml_rows(rows: list[dict]) -> None:
    print("items = [")
    for row in rows:
        print("  {")
        print(f'    name = "{_toml_escape(row["name"])}",')
        print(f'    smiles = "{_toml_escape(row["smiles"])}",')
        print(f'    charge_delta = {row["charge_delta"]},')
        print(f'    multiplicity_delta = {row["multiplicity_delta"]},')
        print("  },")
    print("]")


def _print_run_summary(report) -> None:
    print("Run summary:")
    print(f"  generated_records: {report.generated_records}")
    print(f"  output_records: {report.output_records}")
    if report.dedupe_input is not None:
        print(f"  dedupe: kept {report.dedupe_kept} / {report.dedupe_input}")
    if report.optimization_attempted is not None:
        print(
            "  optimization: "
            f"attempted={report.optimization_attempted}, "
            f"success={report.optimization_success}, "
            f"failed={report.optimization_failed}"
        )
    if report.build_dedupe_time_s is not None:
        print(f"  timing.build_and_dedupe_s: {report.build_dedupe_time_s:.3f}")
    if report.optimize_time_s is not None:
        print(f"  timing.optimize_s: {report.optimize_time_s:.3f}")
    if report.write_time_s is not None:
        print(f"  timing.write_output_s: {report.write_time_s:.3f}")
    if report.failure_report is not None:
        print(f"  failure_report: {report.failure_report}")


def _default_summary_toml_path(output_path: Path) -> Path:
    if output_path.suffix:
        return output_path.with_suffix(".summary.toml")
    return output_path.parent / f"{output_path.name}.summary.toml"


def _build_summary_payload(config, report) -> dict:
    return {
        "run": {
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "output_path": str(report.output_path),
            "output_format": config.output_format,
            "output_structure_mode": config.output_structure_mode,
            "dedupe_mode": config.dedupe_mode,
            "optimization_engine": config.optimization.engine,
        },
        "counts": {
            "generated_records": report.generated_records,
            "output_records": report.output_records,
            "dedupe_input": report.dedupe_input,
            "dedupe_kept": report.dedupe_kept,
            "optimization_attempted": report.optimization_attempted,
            "optimization_success": report.optimization_success,
            "optimization_failed": report.optimization_failed,
        },
        "timings": {
            "build_and_dedupe_s": report.build_dedupe_time_s,
            "optimize_s": report.optimize_time_s,
            "write_output_s": report.write_time_s,
        },
        "paths": {
            "failure_report": str(report.failure_report) if report.failure_report else None,
        },
    }


def _write_toml(path: Path, payload: dict) -> None:
    lines: list[str] = []
    for section, values in payload.items():
        lines.append(f"[{section}]")
        for key, value in values.items():
            if value is None:
                continue
            lines.append(f"{key} = {_toml_value(value)}")
        lines.append("")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")


def _toml_value(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)):
        return str(value)
    return f'"{_toml_escape(str(value))}"'


def _toml_escape(value: str) -> str:
    return value.replace("\\", "\\\\").replace('"', '\\"')


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    try:
        if args.command == "init-config":
            return _cmd_init_config(args)
        if args.command == "run":
            return _cmd_run(args)
        if args.command == "dry-run":
            return _cmd_dry_run(args)
        if args.command == "pick-sites":
            return _cmd_pick_sites(args)
        if args.command == "list-substituents":
            return _cmd_list_substituents(args)
        parser.error("Unknown command")
    except (ConfigError, ValueError) as exc:
        print(f"Error: {exc}")
        return 2

    return 1


if __name__ == "__main__":
    raise SystemExit(main())

"""Input/Output helpers."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
from time import perf_counter

from .config import RunConfig
from .chem import normalized_scaffold_mol
from .engine import (
    FunctionalizationRecord,
    assignment_charge_multiplicity,
    enumerate_functionalizations,
    resolve_substituent_pool,
)
from .optimization import optimization_parallel_plan, optimize_molecules


@dataclass(frozen=True)
class WriteReport:
    output_path: Path
    generated_records: int
    output_records: int
    dedupe_input: int | None
    dedupe_kept: int | None
    optimization_attempted: int | None
    optimization_success: int | None
    optimization_failed: int | None
    failure_report: Path | None
    build_dedupe_time_s: float | None
    optimize_time_s: float | None
    write_time_s: float | None


@dataclass(frozen=True)
class DedupeDetails:
    kept_source_indices: list[int]
    dropped_source_indices: list[int]
    dropped_to_kept_source_index: dict[int, int]
    dropped_keys: dict[int, str]
    source_full_smiles: dict[int, str]


def ensure_scaffold_readable(config: RunConfig) -> None:
    if config.scaffold.mode != "file":
        return
    path = Path(config.scaffold.value)
    if not path.exists():
        raise ValueError(f"Scaffold file does not exist: {path}")
    _ = path.read_text(encoding="utf-8", errors="ignore")


def write_records(
    records: list[FunctionalizationRecord],
    config: RunConfig,
    *,
    verbose: bool = False,
    use_tqdm: bool = True,
    print_calculations: bool = False,
    dedupe_report_path: Path | None = None,
) -> WriteReport:
    out = config.output_path
    out.parent.mkdir(parents=True, exist_ok=True)

    if config.output_format == "csv":
        _write_csv(records, out)
        return WriteReport(
            output_path=out,
            generated_records=len(records),
            output_records=len(records),
            dedupe_input=len(records),
            dedupe_kept=len(records),
            optimization_attempted=None,
            optimization_success=None,
            optimization_failed=None,
            failure_report=None,
            build_dedupe_time_s=None,
            optimize_time_s=None,
            write_time_s=None,
        )
    elif config.output_format == "json":
        _write_json(records, out)
        return WriteReport(
            output_path=out,
            generated_records=len(records),
            output_records=len(records),
            dedupe_input=len(records),
            dedupe_kept=len(records),
            optimization_attempted=None,
            optimization_success=None,
            optimization_failed=None,
            failure_report=None,
            build_dedupe_time_s=None,
            optimize_time_s=None,
            write_time_s=None,
        )
    elif config.output_format in {"sdf", "mol", "xyz", "pdb", "smiles", "inchi"}:
        return _write_chemical_outputs(
            records,
            config,
            out,
            verbose=verbose,
            use_tqdm=use_tqdm,
            print_calculations=print_calculations,
            dedupe_report_path=dedupe_report_path,
        )
    else:
        raise ValueError(f"Unsupported output format: {config.output_format}")


def estimate_unique_after_dedupe(config: RunConfig, *, verbose: bool = False) -> int:
    """Estimate unique molecule count after dedupe (same logic as run path)."""
    t_total_start = perf_counter()

    t_enum_start = perf_counter()
    records = enumerate_functionalizations(config)
    t_enum_end = perf_counter()
    if not records:
        if verbose:
            print(
                "Dry-run estimate timing: "
                f"enumerate_records={t_enum_end - t_enum_start:.3f}s, "
                "scaffold_and_pool=0.000s, "
                "build_and_dedupe=0.000s, "
                f"total={perf_counter() - t_total_start:.3f}s"
            )
        return 0

    if config.dedupe_mode == "none":
        if verbose:
            print(
                "Dry-run estimate timing: "
                f"enumerate_records={t_enum_end - t_enum_start:.3f}s, "
                "scaffold_and_pool=0.000s, "
                "build_and_dedupe=0.000s, "
                f"total={perf_counter() - t_total_start:.3f}s"
            )
        return len(records)

    site_atom_indices = records[0].site_atom_indices
    if not site_atom_indices:
        raise ValueError(
            "Post-dedupe estimation requires explicit atom indices. "
            "Use [sites].mode = 'explicit', 'aromatic_c_h_all', or 'all_c_h_all'."
        )

    t_scaffold_start = perf_counter()
    scaffold_mol = normalized_scaffold_mol(config.scaffold)
    if scaffold_mol is None:
        raise ValueError("Could not parse scaffold into an RDKit molecule")

    substituent_pool = resolve_substituent_pool(config)
    t_scaffold_end = perf_counter()

    unique_indices, _, dedupe_timing, _ = _build_and_dedupe_candidates(
        records,
        scaffold_mol,
        site_atom_indices,
        substituent_pool,
        dedupe_mode=config.dedupe_mode,
        n_workers=optimization_parallel_plan(config.optimization)["concurrent_jobs"],
        keep_molecules=False,
        use_tqdm=verbose,
    )
    unique_after_dedupe = len(unique_indices)

    if verbose:
        print(
            "Dedupe timing: "
            f"stage1_prepare={dedupe_timing['prepare_s']:.3f}s, "
            f"stage2_keygen={dedupe_timing['keygen_s']:.3f}s, "
            f"stage3_filter={dedupe_timing['filter_s']:.3f}s, "
            f"total={dedupe_timing['total_s']:.3f}s"
        )
        print(
            f"Dedupe ({config.dedupe_mode}): kept {unique_after_dedupe} / {len(records)} "
            "unique candidates before optimization"
        )
        print(
            "Dry-run estimate timing: "
            f"enumerate_records={t_enum_end - t_enum_start:.3f}s, "
            f"scaffold_and_pool={t_scaffold_end - t_scaffold_start:.3f}s, "
            f"build_and_dedupe={dedupe_timing['total_s']:.3f}s, "
            f"total={perf_counter() - t_total_start:.3f}s"
        )
    return unique_after_dedupe


def _write_csv(records: list[FunctionalizationRecord], path: Path) -> None:
    max_slots = max((len(r.site_substituents) for r in records), default=0)
    max_site_slots = max(
        (len(r.site_atom_indices or ()) for r in records),
        default=0,
    )
    fieldnames = [
        "index",
        "scaffold_id",
        "scaffold_format",
        *[f"site_atom_index_{i + 1}" for i in range(max_site_slots)],
        *[f"R{i + 1}" for i in range(max_slots)],
        "pseudo_structure",
    ]

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()

        for rec in records:
            row = {
                "index": rec.index,
                "scaffold_id": rec.scaffold_id,
                "scaffold_format": rec.scaffold_format,
                "pseudo_structure": rec.pseudo_structure,
            }
            for i, atom_idx in enumerate(rec.site_atom_indices or ()):
                row[f"site_atom_index_{i + 1}"] = atom_idx
            for i, names in enumerate(rec.site_substituents):
                row[f"R{i + 1}"] = "H" if not names else "|".join(names)
            writer.writerow(row)


def _write_json(records: list[FunctionalizationRecord], path: Path) -> None:
    payload = [
        {
            "index": rec.index,
            "scaffold_id": rec.scaffold_id,
            "scaffold_format": rec.scaffold_format,
            "site_atom_indices": list(rec.site_atom_indices or []),
            "site_substituents": [list(x) for x in rec.site_substituents],
            "pseudo_structure": rec.pseudo_structure,
        }
        for rec in records
    ]
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def _write_chemical_outputs(
    records: list[FunctionalizationRecord],
    config: RunConfig,
    path: Path,
    *,
    verbose: bool,
    use_tqdm: bool,
    print_calculations: bool,
    dedupe_report_path: Path | None,
) -> WriteReport:
    if not records:
        path.write_text("", encoding="utf-8")
        return WriteReport(
            output_path=path,
            generated_records=0,
            output_records=0,
            dedupe_input=0,
            dedupe_kept=0,
            optimization_attempted=0,
            optimization_success=0,
            optimization_failed=0,
            failure_report=None,
            build_dedupe_time_s=0.0,
            optimize_time_s=0.0,
            write_time_s=0.0,
        )

    site_atom_indices = records[0].site_atom_indices
    if not site_atom_indices:
        raise ValueError(
            "Chemical outputs require explicit atom indices. "
            "Use [sites].mode = 'explicit', 'aromatic_c_h_all', or 'all_c_h_all'."
        )

    scaffold_mol = normalized_scaffold_mol(config.scaffold)
    if scaffold_mol is None:
        raise ValueError("Could not parse scaffold into an RDKit molecule")

    substituent_pool = resolve_substituent_pool(config)
    source_records = records
    t_build_start = perf_counter()
    unique_indices, unique_mol_blobs, dedupe_timing, dedupe_details = _build_and_dedupe_candidates(
        source_records,
        scaffold_mol,
        site_atom_indices,
        substituent_pool,
        dedupe_mode=config.dedupe_mode,
        n_workers=optimization_parallel_plan(config.optimization)["concurrent_jobs"],
        keep_molecules=True,
        use_tqdm=use_tqdm,
        collect_dedupe_details=dedupe_report_path is not None,
    )
    t_build_end = perf_counter()
    if verbose and config.dedupe_mode != "none":
        print(
            "Dedupe timing: "
            f"stage1_prepare={dedupe_timing['prepare_s']:.3f}s, "
            f"stage2_keygen={dedupe_timing['keygen_s']:.3f}s, "
            f"stage3_filter={dedupe_timing['filter_s']:.3f}s, "
            f"total={dedupe_timing['total_s']:.3f}s"
        )
        print(
            f"Dedupe ({config.dedupe_mode}): kept {len(unique_indices)} / {len(source_records)} "
            "unique candidates before optimization"
        )
    if dedupe_report_path is not None and dedupe_details is not None:
        _write_dedupe_report(
            dedupe_report_path,
            source_records,
            substituent_pool,
            dedupe_mode=config.dedupe_mode,
            dedupe_timing=dedupe_timing,
            details=dedupe_details,
        )
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for chemical deduplication.") from exc
    raw_products = [Chem.Mol(blob) for blob in unique_mol_blobs]
    records = [source_records[idx] for idx in unique_indices]
    substituent_pool = resolve_substituent_pool(config)
    charge_multiplicity = [
        assignment_charge_multiplicity(config, source_records[idx].site_substituents)
        for idx in unique_indices
    ]

    calculation_labels: list[str] | None = None
    if print_calculations:
        calculation_labels = []
        for rec in records:
            details = []
            for site_i, names in enumerate(rec.site_substituents, start=1):
                if not names:
                    continue
                for name in names:
                    pattern = substituent_pool[name].smiles if name in substituent_pool else "<?>"
                    details.append(f"site{site_i}:{name}={pattern}")
            rendered = ", ".join(details) if details else "no_substituent"
            calculation_labels.append(f"record={rec.index} pseudo={rec.pseudo_structure} {rendered}")

    t_opt_start = perf_counter()
    product_mols, failures = optimize_molecules(
        raw_products,
        config.optimization,
        charge_multiplicity,
        use_tqdm=use_tqdm,
        calculation_labels=calculation_labels,
    )
    t_opt_end = perf_counter()
    failure_report: Path | None = None
    if failures:
        failure_report = _write_failures_report(records, config, path, failures)

    kept_records: list[FunctionalizationRecord] = []
    kept_mols: list = []
    for idx, (rec, mol) in enumerate(zip(records, product_mols, strict=True)):
        if mol is None:
            continue
        kept_records.append(rec)
        kept_mols.append(mol)
    if not kept_mols:
        raise ValueError("All molecule optimizations failed; see failure report for details")

    fmt = config.output_format
    t_write_start = perf_counter()
    if fmt == "sdf":
        _write_sdf(kept_mols, kept_records, config, path)
    elif fmt == "smiles":
        _write_smiles(kept_mols, path)
    elif fmt == "inchi":
        _write_inchi(kept_mols, path)
    elif fmt in {"mol", "pdb", "xyz"}:
        _write_structure_blocks(
            kept_mols,
            kept_records,
            path,
            fmt,
            structure_mode=config.output_structure_mode,
        )
    else:
        raise ValueError(f"Unsupported chemical output format: {fmt}")
    t_write_end = perf_counter()
    return WriteReport(
        output_path=path,
        generated_records=len(source_records),
        output_records=len(kept_records),
        dedupe_input=len(source_records),
        dedupe_kept=len(records),
        optimization_attempted=len(records),
        optimization_success=len(kept_records),
        optimization_failed=len(records) - len(kept_records),
        failure_report=failure_report,
        build_dedupe_time_s=t_build_end - t_build_start,
        optimize_time_s=t_opt_end - t_opt_start,
        write_time_s=t_write_end - t_write_start,
    )


def _write_failures_report(
    records: list[FunctionalizationRecord],
    config: RunConfig,
    output_path: Path,
    failures: dict[int, str],
) -> Path:
    report_path = _failure_report_path(output_path, config.output_format)
    payload = []
    for idx, message in sorted(failures.items()):
        rec = records[idx]
        payload.append(
            {
                "record_index": rec.index,
                "failure_message": message,
                "pseudo_structure": rec.pseudo_structure,
            }
        )
    report_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return report_path


def _failure_report_path(output_path: Path, output_format: str) -> Path:
    if output_format in {"mol", "pdb", "xyz"}:
        if output_path.suffix:
            base = output_path.with_suffix("")
        else:
            base = output_path
        return base.parent / f"{base.name}_failed.json"
    if output_path.suffix:
        return output_path.with_suffix(".failed.json")
    return output_path.parent / f"{output_path.name}_failed.json"


def _build_and_dedupe_candidates(
    records: list[FunctionalizationRecord],
    scaffold_mol,
    site_atom_indices,
    substituent_pool,
    *,
    dedupe_mode: str,
    n_workers: int,
    keep_molecules: bool,
    use_tqdm: bool,
    collect_dedupe_details: bool = False,
) -> tuple[list[int], list[bytes], dict[str, float], DedupeDetails | None]:
    assignments: list[tuple[int, tuple[tuple[str, ...], ...]]] = []
    t0 = perf_counter()
    t_prepare_start = perf_counter()
    for idx, rec in enumerate(records):
        assignments.append(
            (
                idx,
                tuple(tuple(names) for names in rec.site_substituents),
            )
        )
    substituent_smiles = {
        name: definition.smiles for name, definition in substituent_pool.items()
    }
    scaffold_blob = scaffold_mol.ToBinary()
    site_atom_indices = tuple(site_atom_indices)
    t_prepare_end = perf_counter()

    if n_workers <= 1 or len(assignments) <= 1:
        t_keygen_start = perf_counter()
        chunk_outputs = [
            _build_and_key_chunk_worker(
                (
                    assignments,
                    scaffold_blob,
                    site_atom_indices,
                    substituent_smiles,
                    dedupe_mode,
                    keep_molecules,
                    collect_dedupe_details,
                )
            )
        ]
        t_keygen_end = perf_counter()
    else:
        chunk_size = max(1, math.ceil(len(assignments) / n_workers))
        chunks = [
            assignments[i : i + chunk_size]
            for i in range(0, len(assignments), chunk_size)
        ]
        worker_count = min(n_workers, len(chunks))
        t_keygen_start = perf_counter()
        chunk_outputs = [None] * len(chunks)
        with ProcessPoolExecutor(max_workers=worker_count) as pool:
            futures = {
                pool.submit(
                    _build_and_key_chunk_worker,
                    (
                        chunk,
                        scaffold_blob,
                        site_atom_indices,
                        substituent_smiles,
                        dedupe_mode,
                        keep_molecules,
                        collect_dedupe_details,
                    ),
                ): idx
                for idx, chunk in enumerate(chunks)
            }
            if use_tqdm:
                try:
                    from tqdm import tqdm

                    with tqdm(total=len(assignments), desc="Build+dedupe") as pbar:
                        for fut in as_completed(futures):
                            idx = futures[fut]
                            chunk_outputs[idx] = fut.result()
                            pbar.update(len(chunks[idx]))
                except Exception:
                    for fut in as_completed(futures):
                        idx = futures[fut]
                        chunk_outputs[idx] = fut.result()
            else:
                for fut in as_completed(futures):
                    idx = futures[fut]
                    chunk_outputs[idx] = fut.result()
        chunk_outputs = [x for x in chunk_outputs if x is not None]
        t_keygen_end = perf_counter()

    t_filter_start = perf_counter()
    unique_indices: list[int] = []
    unique_mol_blobs: list[bytes] = []
    seen: set[str] = set()
    first_source_idx_for_key: dict[str, int] = {}
    dropped_source_indices: list[int] = []
    dropped_to_kept_source_index: dict[int, int] = {}
    dropped_keys: dict[int, str] = {}
    source_full_smiles: dict[int, str] = {}
    for chunk in chunk_outputs:
        for idx, key, maybe_blob, full_smiles in chunk:
            if collect_dedupe_details and full_smiles is not None:
                source_full_smiles[idx] = full_smiles
            if key in seen:
                if collect_dedupe_details:
                    dropped_source_indices.append(idx)
                    dropped_to_kept_source_index[idx] = first_source_idx_for_key[key]
                    dropped_keys[idx] = key
                continue
            seen.add(key)
            first_source_idx_for_key[key] = idx
            unique_indices.append(idx)
            if keep_molecules and maybe_blob is not None:
                unique_mol_blobs.append(maybe_blob)
    t_filter_end = perf_counter()

    timing = {
        "prepare_s": t_prepare_end - t_prepare_start,
        "keygen_s": t_keygen_end - t_keygen_start,
        "filter_s": t_filter_end - t_filter_start,
        "total_s": perf_counter() - t0,
    }
    details: DedupeDetails | None = None
    if collect_dedupe_details:
        details = DedupeDetails(
            kept_source_indices=list(unique_indices),
            dropped_source_indices=dropped_source_indices,
            dropped_to_kept_source_index=dropped_to_kept_source_index,
            dropped_keys=dropped_keys,
            source_full_smiles=source_full_smiles,
        )
    return unique_indices, unique_mol_blobs, timing, details


def _write_dedupe_report(
    path: Path,
    source_records: list[FunctionalizationRecord],
    substituent_pool,
    *,
    dedupe_mode: str,
    dedupe_timing: dict[str, float],
    details: DedupeDetails,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    lines.append("Dedupe Report")
    lines.append(f"mode: {dedupe_mode}")
    lines.append(
        f"counts: input={len(source_records)} kept={len(details.kept_source_indices)} "
        f"dropped={len(details.dropped_source_indices)}"
    )
    lines.append(
        "timings_s: "
        f"prepare={dedupe_timing['prepare_s']:.6f} "
        f"keygen={dedupe_timing['keygen_s']:.6f} "
        f"filter={dedupe_timing['filter_s']:.6f} "
        f"total={dedupe_timing['total_s']:.6f}"
    )
    lines.append("")
    lines.append("Kept Molecule -> Removed Equivalents")
    lines.append("------------------------------------")

    if not details.dropped_source_indices:
        lines.append("None")
    else:
        grouped: dict[int, list[int]] = {}
        for dropped_src_idx in details.dropped_source_indices:
            kept_src_idx = details.dropped_to_kept_source_index[dropped_src_idx]
            grouped.setdefault(kept_src_idx, []).append(dropped_src_idx)

        kept_with_drops = sorted(grouped.keys(), key=lambda i: source_records[i].index)
        for cluster_idx, kept_src_idx in enumerate(kept_with_drops, start=1):
            kept_rec = source_records[kept_src_idx]
            kept_names = [list(names) for names in kept_rec.site_substituents]
            kept_patterns = _site_substituent_patterns(kept_rec, substituent_pool)
            dropped_group = sorted(grouped[kept_src_idx], key=lambda i: source_records[i].index)

            key_values = sorted({details.dropped_keys[i] for i in dropped_group})
            lines.append(
                f"{cluster_idx}. kept_record={kept_rec.index} removed_count={len(dropped_group)}"
            )
            if len(key_values) == 1:
                lines.append(f"   dedupe_key: {key_values[0]}")
            else:
                lines.append(f"   dedupe_keys: {json.dumps(key_values)}")
            lines.append(f"   kept_pseudo: {kept_rec.pseudo_structure}")
            lines.append(f"   kept_names: {json.dumps(kept_names)}")
            lines.append(f"   kept_patterns: {json.dumps(kept_patterns)}")
            lines.append(
                "   kept_full_smiles: "
                f"{details.source_full_smiles.get(kept_src_idx, '<unavailable>')}"
            )
            lines.append("   removed_equivalents:")
            for removed_idx, dropped_src_idx in enumerate(dropped_group, start=1):
                dropped_rec = source_records[dropped_src_idx]
                dropped_names = [list(names) for names in dropped_rec.site_substituents]
                dropped_patterns = _site_substituent_patterns(dropped_rec, substituent_pool)
                lines.append(
                    f"     {removed_idx}. removed_record={dropped_rec.index}"
                )
                lines.append(f"        removed_pseudo: {dropped_rec.pseudo_structure}")
                lines.append(f"        removed_names: {json.dumps(dropped_names)}")
                lines.append(f"        removed_patterns: {json.dumps(dropped_patterns)}")
                lines.append(
                    "        removed_full_smiles: "
                    f"{details.source_full_smiles.get(dropped_src_idx, '<unavailable>')}"
                )
            lines.append("")

    path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")


def _site_substituent_patterns(rec: FunctionalizationRecord, substituent_pool) -> list[list[str]]:
    out: list[list[str]] = []
    for names in rec.site_substituents:
        out.append(
            [substituent_pool[name].smiles if name in substituent_pool else "<?>" for name in names]
        )
    return out


def _build_and_key_chunk_worker(
    payload: tuple[
        list[tuple[int, tuple[tuple[str, ...], ...]]],
        bytes,
        tuple[int, ...],
        dict[str, str],
        str,
        bool,
        bool,
    ]
) -> list[tuple[int, str, bytes | None, str | None]]:
    (
        assignments,
        scaffold_blob,
        site_atom_indices,
        substituent_smiles,
        dedupe_mode,
        keep_molecules,
        collect_dedupe_details,
    ) = payload
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for chemical deduplication.") from exc

    frag_cache: dict[str, tuple[object, int | None, int, object]] = {}
    out: list[tuple[int, str, bytes | None, str | None]] = []
    for idx, site_substituents in assignments:
        current = Chem.Mol(scaffold_blob)
        for site_pos, (atom_idx, names) in enumerate(
            zip(site_atom_indices, site_substituents, strict=True),
            start=1,
        ):
            for sub_pos, name in enumerate(names, start=1):
                smiles = substituent_smiles.get(name)
                if smiles is None:
                    raise ValueError(
                        f"Missing substituent definition for '{name}' "
                        f"(record={idx + 1}, site_position={site_pos}, atom_index={atom_idx})"
                    )
                try:
                    current = _attach_substituent_cached(
                        current,
                        atom_idx,
                        smiles,
                        frag_cache,
                        Chem,
                    )
                except Exception as exc:
                    raise ValueError(
                        "Functionalization attachment failed: "
                        f"record={idx + 1}, site_position={site_pos}, "
                        f"atom_index={atom_idx}, substituent_position={sub_pos}, "
                        f"substituent='{name}', pattern='{smiles}'. "
                        f"Cause: {exc}. "
                        "Define an attachable alias like '[*]...' in "
                        "[substituents.aliases] if this is a query-only SMARTS."
                    ) from exc
        current = Chem.AddHs(current, addCoords=True)
        Chem.SanitizeMol(current)
        if dedupe_mode == "none":
            key = str(idx)
        else:
            key = _dedupe_key_from_mol(current, dedupe_mode, Chem)
        full_smiles: str | None = None
        if collect_dedupe_details:
            full_smiles = Chem.MolToSmiles(
                current,
                canonical=True,
                isomericSmiles=True,
                allHsExplicit=True,
            )
        out.append((idx, key, current.ToBinary() if keep_molecules else None, full_smiles))

    return out


def _attach_substituent_cached(base_mol, atom_idx: int, substituent_smiles: str, cache, Chem):
    info = cache.get(substituent_smiles)
    if info is None:
        frag = _fragment_from_pattern(substituent_smiles, Chem)
        if frag is None:
            raise ValueError(
                "Pattern could not be converted to an attachable fragment "
                f"(SMILES/SMARTS): {substituent_smiles}"
            )

        dummy_idx = None
        attach_idx_in_frag = None
        attach_bond_type = Chem.BondType.SINGLE
        for atom in frag.GetAtoms():
            if atom.GetAtomicNum() == 0:
                if atom.GetDegree() != 1:
                    raise ValueError(
                        "Substituent attachment dummy atom must have exactly one neighbor"
                    )
                dummy_idx = atom.GetIdx()
                attach_idx_in_frag = atom.GetNeighbors()[0].GetIdx()
                bond = frag.GetBondBetweenAtoms(dummy_idx, attach_idx_in_frag)
                if bond is not None:
                    attach_bond_type = bond.GetBondType()
                    if attach_bond_type == Chem.BondType.UNSPECIFIED:
                        attach_bond_type = Chem.BondType.SINGLE
                break

        if attach_idx_in_frag is None:
            raise ValueError(
                "Substituent pattern must contain exactly one dummy attachment atom "
                "('*' or '[*]') with one neighbor"
            )

        info = (frag, dummy_idx, attach_idx_in_frag, attach_bond_type)
        cache[substituent_smiles] = info

    frag, dummy_idx, attach_idx_in_frag, attach_bond_type = info
    combo = Chem.CombineMols(base_mol, frag)
    rw = Chem.RWMol(combo)
    base_n = base_mol.GetNumAtoms()
    attach_idx = base_n + attach_idx_in_frag
    rw.AddBond(atom_idx, attach_idx, attach_bond_type)
    if dummy_idx is not None:
        rw.RemoveAtom(base_n + dummy_idx)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    return mol


def _fragment_from_pattern(pattern: str, Chem):
    # Patterns coming from data/functional_groups.txt are SMARTS.
    # Avoid attempting SMILES first for obvious SMARTS query syntax to prevent noisy parser errors.
    looks_like_smarts = any(ch in pattern for ch in (";", ",", "$", "!", "&"))
    if looks_like_smarts:
        query = Chem.MolFromSmarts(pattern)
        if query is None:
            return None
        return _query_mol_to_fragment(query, Chem)

    frag = Chem.MolFromSmiles(pattern)
    if frag is not None:
        return frag

    query = Chem.MolFromSmarts(pattern)
    if query is None:
        return None
    return _query_mol_to_fragment(query, Chem)


def _query_mol_to_fragment(query, Chem):
    """Convert a SMARTS query molecule to a concrete fragment when possible."""
    rw = Chem.RWMol()
    idx_map: dict[int, int] = {}

    for atom in query.GetAtoms():
        q_idx = atom.GetIdx()
        anum = atom.GetAtomicNum()

        # Keep dummy attachment atom(s) as dummies.
        if anum == 0:
            new_atom = Chem.Atom(0)
        else:
            new_atom = Chem.Atom(anum)
            new_atom.SetFormalCharge(atom.GetFormalCharge())
            if atom.GetIsAromatic():
                new_atom.SetIsAromatic(True)

        idx_map[q_idx] = rw.AddAtom(new_atom)

    for bond in query.GetBonds():
        b0 = idx_map[bond.GetBeginAtomIdx()]
        b1 = idx_map[bond.GetEndAtomIdx()]
        bt = bond.GetBondType()
        if bt == Chem.BondType.UNSPECIFIED:
            bt = Chem.BondType.SINGLE
        rw.AddBond(b0, b1, bt)
        if bond.GetIsAromatic():
            rw.GetBondBetweenAtoms(b0, b1).SetIsAromatic(True)

    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        # Not all SMARTS queries can become concrete substituent fragments.
        return None
    return mol


def _dedupe_key_from_mol(mol, dedupe_mode: str, Chem) -> str:
    work = Chem.RemoveHs(Chem.Mol(mol), sanitize=True)
    if dedupe_mode == "constitutional":
        return Chem.MolToSmiles(work, canonical=True, isomericSmiles=False)
    if dedupe_mode == "stereo":
        return Chem.MolToSmiles(work, canonical=True, isomericSmiles=True)
    if dedupe_mode == "none":
        return ""
    raise ValueError(f"Unsupported dedupe mode: {dedupe_mode}")


def _write_sdf(
    product_mols: list,
    records: list[FunctionalizationRecord],
    config: RunConfig,
    path: Path,
) -> None:
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for chemical outputs. Install it, then rerun.") from exc

    writer = Chem.SDWriter(str(path))
    for rec, mol in zip(records, product_mols, strict=True):
        charge, multiplicity = assignment_charge_multiplicity(
            config,
            rec.site_substituents,
        )
        m = Chem.Mol(mol)
        m.SetProp("index", str(rec.index))
        m.SetProp("pseudo_structure", rec.pseudo_structure)
        m.SetProp("charge", str(charge))
        m.SetProp("multiplicity", str(multiplicity))
        writer.write(m)
    writer.close()


def _write_smiles(product_mols: list, path: Path) -> None:
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for chemical outputs. Install it, then rerun.") from exc

    lines = [Chem.MolToSmiles(mol, canonical=True, allHsExplicit=True) for mol in product_mols]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_inchi(product_mols: list, path: Path) -> None:
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for chemical outputs. Install it, then rerun.") from exc

    lines = [Chem.MolToInchi(mol) for mol in product_mols]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_structure_blocks(
    product_mols: list,
    records: list[FunctionalizationRecord],
    path: Path,
    fmt: str,
    *,
    structure_mode: str,
) -> None:
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
    except ImportError as exc:
        raise ValueError("RDKit is required for chemical outputs. Install it, then rerun.") from exc

    if structure_mode == "single_file":
        _write_structure_blocks_single_file(product_mols, records, path, fmt, Chem, rdDepictor)
        return
    if structure_mode != "separate":
        raise ValueError(f"Unsupported output.structure_mode: {structure_mode}")

    output_dir = _resolve_output_directory(path)
    output_dir.mkdir(parents=True, exist_ok=True)

    for rec, mol in zip(records, product_mols, strict=True):
        out_path = output_dir / f"{rec.index:06d}.{fmt}"
        block = _mol_block_for_format(mol, fmt, Chem, rdDepictor)
        out_path.write_text(block, encoding="utf-8")


def _write_structure_blocks_single_file(
    product_mols: list,
    records: list[FunctionalizationRecord],
    path: Path,
    fmt: str,
    Chem,
    rdDepictor,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)

    if fmt == "mol":
        raise ValueError(
            "output.structure_mode = 'single_file' is not supported for format='mol'. "
            "Use format='sdf' for multi-molecule single-file output, "
            "or set structure_mode='separate'."
        )

    if fmt == "xyz":
        atom_counts = [mol.GetNumAtoms() for mol in product_mols]
        unique_counts = sorted(set(atom_counts))
        if len(unique_counts) > 1:
            print(
                "Warning: output.format='xyz' with output.structure_mode='single_file' "
                f"contains variable atom counts ({unique_counts}). "
                "Trajectory-style viewers (e.g. VMD XYZ) may show only a subset of frames. "
                "Use structure_mode='separate' for full compatibility."
            )
        chunks: list[str] = []
        for rec, mol in zip(records, product_mols, strict=True):
            block = _mol_block_for_format(mol, fmt, Chem, rdDepictor).rstrip("\n")
            lines = block.splitlines()
            if len(lines) >= 2:
                lines[1] = (
                    f"record={rec.index} pseudo={rec.pseudo_structure}"
                )
            # Add a blank separator between XYZ frames for compatibility with
            # readers that expect explicit frame boundaries.
            chunks.append("\n".join(lines) + "\n\n")
        path.write_text("".join(chunks), encoding="utf-8")
        return

    if fmt == "pdb":
        chunks = []
        for model_idx, mol in enumerate(product_mols, start=1):
            block = _mol_block_for_format(mol, fmt, Chem, rdDepictor)
            block_lines = [ln for ln in block.splitlines() if ln.strip() != "END"]
            chunks.append(f"MODEL     {model_idx}\n")
            chunks.extend(f"{ln}\n" for ln in block_lines)
            chunks.append("ENDMDL\n")
        chunks.append("END\n")
        path.write_text("".join(chunks), encoding="utf-8")
        return

    raise ValueError(f"Unsupported single-file structure format: {fmt}")


def _resolve_output_directory(path: Path) -> Path:
    if path.suffix:
        return path.with_suffix("")
    return path


def _mol_block_for_format(mol, fmt: str, Chem, rdDepictor) -> str:
    work = Chem.Mol(mol)
    if work.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(work)
    if fmt == "mol":
        return Chem.MolToMolBlock(work)
    if fmt == "pdb":
        return Chem.MolToPDBBlock(work)
    if fmt == "xyz":
        return Chem.MolToXYZBlock(work)
    raise ValueError(f"Unsupported structure block format: {fmt}")

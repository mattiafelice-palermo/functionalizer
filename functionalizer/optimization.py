"""Geometry optimization helpers (RDKit and XTB)."""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from .config import OptimizationConfig


def optimize_molecules(
    molecules: list,
    optimization: OptimizationConfig,
    charge_multiplicity: list[tuple[int, int]],
    *,
    use_tqdm: bool = True,
    calculation_labels: list[str] | None = None,
) -> tuple[list, dict[int, str]]:
    """Optimize a batch of molecules with optional progress reporting."""
    if len(molecules) != len(charge_multiplicity):
        raise ValueError("molecules and charge_multiplicity must have same length")
    if calculation_labels is not None and len(calculation_labels) != len(molecules):
        raise ValueError("calculation_labels must have same length as molecules")

    if optimization.engine == "none":
        return [m for m in molecules], {}

    if optimization.engine == "rdkit":
        return _optimize_rdkit_parallel(molecules, optimization, use_tqdm=use_tqdm)

    if optimization.engine == "xtb":
        return _optimize_xtb_parallel(
            molecules,
            optimization,
            charge_multiplicity,
            use_tqdm=use_tqdm,
            calculation_labels=calculation_labels,
        )

    raise ValueError(f"Unsupported optimization.engine: {optimization.engine}")


def optimization_parallel_plan(optimization: OptimizationConfig) -> dict[str, int]:
    """Return resolved core/job plan for optimizer backends."""
    total_cores, cores_per_job = _resolve_core_settings(optimization)
    concurrent_jobs = max(1, total_cores // cores_per_job)
    return {
        "total_cores": total_cores,
        "cores_per_job": cores_per_job,
        "concurrent_jobs": concurrent_jobs,
    }


def _optimize_rdkit_parallel(
    molecules: list,
    optimization: OptimizationConfig,
    *,
    use_tqdm: bool,
) -> tuple[list, dict[int, str]]:
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for geometry optimization.") from exc

    total_cores, cores_per_job = _resolve_core_settings(optimization)
    n_jobs = max(1, total_cores // cores_per_job)
    n_jobs = min(n_jobs, len(molecules))

    payloads = []
    for idx, mol in enumerate(molecules):
        payloads.append((idx, Chem.MolToMolBlock(Chem.Mol(mol)), optimization.rdkit_forcefield))

    results: list[str | None] = [None] * len(molecules)
    failures: dict[int, str] = {}
    if n_jobs == 1:
        for payload in payloads:
            idx_hint = payload[0]
            try:
                idx, optimized_block = _rdkit_worker(payload)
            except Exception as exc:
                if not optimization.continue_on_failure:
                    raise ValueError(
                        f"RDKit optimization failed for molecule index {idx_hint + 1}: {exc}"
                    ) from exc
                failures[idx_hint] = str(exc)
                continue
            results[idx] = optimized_block
    else:
        with ProcessPoolExecutor(max_workers=n_jobs) as pool:
            futures = {pool.submit(_rdkit_worker, payload): payload[0] for payload in payloads}
            for fut in _progress(
                as_completed(futures),
                total=len(futures),
                desc="RDKit optimize",
                use_tqdm=use_tqdm,
            ):
                idx_hint = futures[fut]
                try:
                    idx, optimized_block = fut.result()
                except Exception as exc:
                    if not optimization.continue_on_failure:
                        raise ValueError(
                            f"RDKit optimization failed for molecule index {idx_hint + 1}: {exc}"
                        ) from exc
                    failures[idx_hint] = str(exc)
                    continue
                results[idx] = optimized_block

    optimized_mols = []
    for idx, block in enumerate(results):
        if block is None:
            optimized_mols.append(None)
            if idx not in failures:
                failures[idx] = "Missing RDKit result"
            continue
        mol = Chem.MolFromMolBlock(block, sanitize=True, removeHs=False)
        if mol is None:
            if not optimization.continue_on_failure:
                raise ValueError(f"Failed to parse RDKit optimized mol block for index {idx}")
            optimized_mols.append(None)
            failures[idx] = "Failed to parse RDKit optimized mol block"
            continue
        optimized_mols.append(mol)
    return optimized_mols, failures


def _optimize_xtb_parallel(
    molecules: list,
    optimization: OptimizationConfig,
    charge_multiplicity: list[tuple[int, int]],
    *,
    use_tqdm: bool,
    calculation_labels: list[str] | None,
) -> tuple[list, dict[int, str]]:
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for XTB optimization.") from exc

    if shutil.which(optimization.xtb_binary) is None:
        raise ValueError(
            f"XTB binary '{optimization.xtb_binary}' not found in PATH"
        )

    total_cores, cores_per_job = _resolve_core_settings(optimization)
    n_jobs = max(1, total_cores // cores_per_job)
    n_jobs = min(n_jobs, len(molecules))

    payloads = []
    run_root: Path | None = None
    if optimization.keep_xtb_workdirs:
        stamp = time.strftime("%Y%m%d_%H%M%S")
        run_root = Path(optimization.xtb_workdir) / f"run_{stamp}_{os.getpid()}"
        run_root.mkdir(parents=True, exist_ok=True)

    for idx, (mol, (charge, multiplicity)) in enumerate(
        zip(molecules, charge_multiplicity, strict=True)
    ):
        mol_block = Chem.MolToMolBlock(Chem.Mol(mol))
        calc_label = calculation_labels[idx] if calculation_labels is not None else ""
        payloads.append(
            (
                idx,
                mol_block,
                optimization.xtb_binary,
                optimization.xtb_method,
                charge,
                multiplicity,
                cores_per_job,
                (str(run_root / f"mol_{idx + 1:06d}") if run_root else None),
                calc_label,
                optimization.rdkit_forcefield,
                optimization.rdkit_preopt_before_xtb,
            )
        )

    results: list[str | None] = [None] * len(molecules)
    failures: dict[int, str] = {}
    if n_jobs == 1:
        for payload in payloads:
            idx_hint = payload[0]
            try:
                idx, optimized_block = _xtb_worker(payload)
            except Exception as exc:
                if not optimization.continue_on_failure:
                    raise ValueError(
                        f"XTB optimization failed for molecule index {idx_hint + 1}: {exc}"
                    ) from exc
                failures[idx_hint] = str(exc)
                continue
            results[idx] = optimized_block
    else:
        with ProcessPoolExecutor(max_workers=n_jobs) as pool:
            futures = {pool.submit(_xtb_worker, payload): payload[0] for payload in payloads}
            for fut in _progress(
                as_completed(futures),
                total=len(futures),
                desc="XTB optimize",
                use_tqdm=use_tqdm,
            ):
                idx_hint = futures[fut]
                try:
                    idx, optimized_block = fut.result()
                except Exception as exc:
                    if not optimization.continue_on_failure:
                        raise ValueError(
                            f"XTB optimization failed for molecule index {idx_hint + 1}: {exc}"
                        ) from exc
                    failures[idx_hint] = str(exc)
                    continue
                results[idx] = optimized_block

    optimized_mols = []
    for idx, block in enumerate(results):
        if block is None:
            optimized_mols.append(None)
            if idx not in failures:
                failures[idx] = "Missing XTB result"
            continue
        mol = Chem.MolFromMolBlock(block, sanitize=True, removeHs=False)
        if mol is None:
            if not optimization.continue_on_failure:
                raise ValueError(f"Failed to parse optimized mol block for index {idx}")
            optimized_mols.append(None)
            failures[idx] = "Failed to parse optimized mol block"
            continue
        optimized_mols.append(mol)
    return optimized_mols, failures


def _xtb_worker(
    payload: tuple[int, str, str, str, int, int, int, str | None, str, str, bool]
) -> tuple[int, str]:
    (
        idx,
        mol_block,
        xtb_binary,
        xtb_method,
        charge,
        multiplicity,
        cores_per_job,
        workdir,
        calc_label,
        rdkit_forcefield,
        rdkit_preopt_before_xtb,
    ) = payload

    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise ValueError("RDKit is required for XTB optimization.") from exc

    mol = Chem.MolFromMolBlock(mol_block, sanitize=True, removeHs=False)
    if mol is None:
        raise ValueError(f"Failed to parse input mol block for index {idx}")

    if calc_label:
        print(
            f"Calc[{idx + 1}] start: {calc_label} "
            f"charge={charge} multiplicity={multiplicity}"
        )

    rdkit_log_path: Path | None = None
    if workdir:
        rdkit_log_path = Path(workdir) / "rdkit.stderr.log"
        rdkit_log_path.parent.mkdir(parents=True, exist_ok=True)

    with _redirect_stderr(rdkit_log_path):
        _ensure_reasonable_3d_start(
            mol,
            allchem=AllChem,
            molecule_index=idx + 1,
            phase="before_xtb",
            run_rdkit_preopt=rdkit_preopt_before_xtb,
            preopt_forcefield=rdkit_forcefield,
        )

    try:
        optimized = _optimize_xtb(
            mol,
            xtb_binary=xtb_binary,
            xtb_method=xtb_method,
            charge=charge,
            multiplicity=multiplicity,
            cores_per_job=cores_per_job,
            workdir=workdir,
            run_rdkit_preopt=rdkit_preopt_before_xtb,
            preopt_forcefield=rdkit_forcefield,
        )
    except Exception as exc:
        raise ValueError(
            f"idx={idx + 1}, charge={charge}, multiplicity={multiplicity}: {exc}"
        ) from exc
    return idx, Chem.MolToMolBlock(optimized)


def _rdkit_worker(payload: tuple[int, str, str]) -> tuple[int, str]:
    idx, mol_block, forcefield = payload
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for geometry optimization.") from exc

    mol = Chem.MolFromMolBlock(mol_block, sanitize=True, removeHs=False)
    if mol is None:
        raise ValueError(f"Failed to parse input mol block for index {idx}")
    optimized = _optimize_rdkit(mol, forcefield)
    return idx, Chem.MolToMolBlock(optimized)


def _resolve_core_settings(optimization: OptimizationConfig) -> tuple[int, int]:
    available = os.cpu_count() or 1
    total_cores = optimization.total_cores or available
    cores_per_job = optimization.cores_per_job or 1

    if total_cores < 1:
        raise ValueError("total_cores must be >= 1")
    if cores_per_job < 1:
        raise ValueError("cores_per_job must be >= 1")

    total_cores = min(total_cores, available)
    return total_cores, cores_per_job


def _optimize_rdkit(mol, forcefield: str):
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise ValueError("RDKit is required for geometry optimization.") from exc

    work = Chem.Mol(mol)
    # Always generate a fresh 3D conformer for RDKit engine runs.
    # This avoids inheriting flat/placeholder conformers from intermediate
    # molblock serialization steps.
    work.RemoveAllConformers()
    status = _embed_3d_etkdg(work, AllChem)
    if status != 0:
        raise ValueError("RDKit embedding failed before optimization")

    if forcefield == "none":
        return work

    if forcefield == "mmff":
        if AllChem.MMFFHasAllMoleculeParams(work):
            AllChem.MMFFOptimizeMolecule(work)
        else:
            AllChem.UFFOptimizeMolecule(work)
    else:
        AllChem.UFFOptimizeMolecule(work)

    return work


def _optimize_xtb(
    mol,
    *,
    xtb_binary: str,
    xtb_method: str,
    charge: int,
    multiplicity: int,
    cores_per_job: int,
    workdir: str | None,
    run_rdkit_preopt: bool,
    preopt_forcefield: str,
):
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise ValueError("RDKit is required for XTB optimization.") from exc

    if shutil.which(xtb_binary) is None:
        raise ValueError(
            f"XTB binary '{xtb_binary}' not found in PATH"
        )

    work = Chem.Mol(mol)
    _ensure_reasonable_3d_start(
        work,
        allchem=AllChem,
        molecule_index=None,
        phase="xtb_local",
        run_rdkit_preopt=run_rdkit_preopt,
        preopt_forcefield=preopt_forcefield,
    )

    xyz_block = Chem.MolToXYZBlock(work)
    if workdir:
        tmp_path = Path(workdir)
        tmp_path.mkdir(parents=True, exist_ok=True)
        _run_xtb_in_dir(
            tmp_path,
            xyz_block=xyz_block,
            xtb_binary=xtb_binary,
            xtb_method=xtb_method,
            charge=charge,
            multiplicity=multiplicity,
            cores_per_job=cores_per_job,
        )
        out_xyz = tmp_path / "xtbopt.xyz"
        if not out_xyz.exists():
            raise ValueError("XTB did not produce xtbopt.xyz")
        coords = _read_xyz_coordinates(out_xyz)
        _set_conformer_coordinates(work, coords)
    else:
        with tempfile.TemporaryDirectory(prefix="functionalizer_xtb_") as tmpdir:
            tmp_path = Path(tmpdir)
            _run_xtb_in_dir(
                tmp_path,
                xyz_block=xyz_block,
                xtb_binary=xtb_binary,
                xtb_method=xtb_method,
                charge=charge,
                multiplicity=multiplicity,
                cores_per_job=cores_per_job,
            )
            out_xyz = tmp_path / "xtbopt.xyz"
            if not out_xyz.exists():
                raise ValueError("XTB did not produce xtbopt.xyz")
            coords = _read_xyz_coordinates(out_xyz)
            _set_conformer_coordinates(work, coords)

    return work


def _run_xtb_in_dir(
    workdir: Path,
    *,
    xyz_block: str,
    xtb_binary: str,
    xtb_method: str,
    charge: int,
    multiplicity: int,
    cores_per_job: int,
) -> None:
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / "STATUS_RUNNING").write_text("running\n", encoding="utf-8")
    in_xyz = workdir / "input.xyz"
    in_xyz.write_text(xyz_block, encoding="utf-8")

    uhf = max(0, multiplicity - 1)
    method_args = _xtb_method_args(xtb_method)
    cmd = [
        xtb_binary,
        in_xyz.name,
        "--opt",
        *method_args,
        "--parallel",
        str(cores_per_job),
        "--chrg",
        str(charge),
        "--uhf",
        str(uhf),
    ]
    env = os.environ.copy()
    thread_str = str(cores_per_job)
    env["OMP_NUM_THREADS"] = thread_str
    env["MKL_NUM_THREADS"] = thread_str
    env["OPENBLAS_NUM_THREADS"] = thread_str
    env["VECLIB_MAXIMUM_THREADS"] = thread_str
    env["NUMEXPR_NUM_THREADS"] = thread_str

    (workdir / "xtb_command.txt").write_text(" ".join(cmd) + "\n", encoding="utf-8")
    proc = subprocess.run(
        cmd,
        cwd=workdir,
        capture_output=True,
        text=True,
        env=env,
    )
    (workdir / "xtb.stdout.log").write_text(proc.stdout or "", encoding="utf-8")
    (workdir / "xtb.stderr.log").write_text(proc.stderr or "", encoding="utf-8")
    if proc.returncode != 0:
        err = proc.stderr.strip() or proc.stdout.strip()
        (workdir / "STATUS_FAILED").write_text("failed\n", encoding="utf-8")
        (workdir / "error.txt").write_text((err or "unknown error") + "\n", encoding="utf-8")
        try:
            (workdir / "STATUS_RUNNING").unlink()
        except FileNotFoundError:
            pass
        raise ValueError(f"XTB optimization failed: {err}")
    (workdir / "STATUS_OK").write_text("ok\n", encoding="utf-8")
    try:
        (workdir / "STATUS_RUNNING").unlink()
    except FileNotFoundError:
        pass


def _ensure_reasonable_3d_start(
    mol,
    *,
    allchem,
    molecule_index: int | None,
    phase: str,
    run_rdkit_preopt: bool,
    preopt_forcefield: str,
) -> None:
    """Ensure molecule has a meaningful 3D conformer before XTB."""
    needs_embed = False
    if mol.GetNumConformers() == 0:
        needs_embed = True
    else:
        conf = mol.GetConformer()
        zs = [conf.GetAtomPosition(i).z for i in range(mol.GetNumAtoms())]
        z_span = (max(zs) - min(zs)) if zs else 0.0
        if (not conf.Is3D()) or z_span < 0.01:
            needs_embed = True

    if needs_embed:
        status = _embed_3d_etkdg(mol, allchem)
        if status != 0:
            if molecule_index is not None:
                raise ValueError(
                    f"RDKit embedding failed ({phase}, molecule index {molecule_index})"
                )
            raise ValueError(f"RDKit embedding failed ({phase})")

    if not run_rdkit_preopt:
        return
    if preopt_forcefield == "none":
        return

    # Skip FF pre-relaxation for formally charged molecules: force-field typing
    # can be noisy/unreliable there, while XTB can optimize from ETKDG geometry.
    has_formal_charge = any(atom.GetFormalCharge() != 0 for atom in mol.GetAtoms())
    if has_formal_charge:
        if molecule_index is not None:
            print(
                f"RDKit pre-optimization skipped ({phase}): "
                f"molecule index {molecule_index} has formal charges"
            )
        return

    if preopt_forcefield == "mmff":
        try:
            has_mmff = allchem.MMFFHasAllMoleculeParams(mol)
        except Exception:
            has_mmff = False
        if has_mmff:
            try:
                mmff_status = allchem.MMFFOptimizeMolecule(mol, maxIters=200)
                if molecule_index is not None and mmff_status != 0:
                    print(
                        f"RDKit pre-optimization warning ({phase}): "
                        f"molecule index {molecule_index}, MMFF status={mmff_status}"
                    )
            except Exception as exc:
                if molecule_index is not None:
                    print(
                        f"RDKit pre-optimization failed ({phase}): "
                        f"molecule index {molecule_index}, cause: {exc}"
                    )
            return

    # UFF path (explicitly requested or MMFF fallback).
    try:
        has_uff = allchem.UFFHasAllMoleculeParams(mol)
    except Exception:
        has_uff = False

    if not has_uff:
        if molecule_index is not None:
            print(
                f"RDKit pre-optimization skipped ({phase}): "
                f"molecule index {molecule_index} has incomplete UFF parameters"
            )
        return

    try:
        uff_status = allchem.UFFOptimizeMolecule(mol, maxIters=200)
        if molecule_index is not None and uff_status != 0:
            print(
                f"RDKit pre-optimization warning ({phase}): "
                f"molecule index {molecule_index}, UFF status={uff_status}"
            )
    except Exception as exc:
        if molecule_index is not None:
            print(
                f"RDKit pre-optimization failed ({phase}): "
                f"molecule index {molecule_index}, cause: {exc}"
            )


def _embed_3d_etkdg(mol, allchem) -> int:
    """Embed a 3D conformer with ETKDGv3 and deterministic seed."""
    try:
        params = allchem.ETKDGv3()
        params.randomSeed = 0xF00D
        params.useRandomCoords = True
        return allchem.EmbedMolecule(mol, params)
    except Exception:
        return allchem.EmbedMolecule(mol, randomSeed=0xF00D)


@contextmanager
def _redirect_stderr(path: Path | None):
    """Temporarily redirect process stderr to file.

    This captures noisy RDKit C++ logs emitted on stderr inside worker processes.
    """
    if path is None:
        yield
        return

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as handle:
        old_fd = os.dup(2)
        try:
            os.dup2(handle.fileno(), 2)
            yield
        finally:
            os.dup2(old_fd, 2)
            os.close(old_fd)




def _normalize_xtb_method(method: str) -> str:
    m = method.strip().lower()
    if m.startswith("gfn"):
        return m.replace("gfn", "")
    return m


def _xtb_method_args(method: str) -> list[str]:
    normalized = method.strip().lower()
    if normalized in {"gfnff", "ff"}:
        return ["--gfnff"]
    gfn = _normalize_xtb_method(normalized)
    return ["--gfn", gfn]


def _read_xyz_coordinates(path: Path) -> list[tuple[float, float, float]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        raise ValueError("Invalid XYZ output from XTB")
    try:
        n_atoms = int(lines[0].strip())
    except ValueError as exc:
        raise ValueError("Invalid XYZ atom count from XTB") from exc

    coord_lines = lines[2 : 2 + n_atoms]
    coords: list[tuple[float, float, float]] = []
    for line in coord_lines:
        parts = line.split()
        if len(parts) < 4:
            raise ValueError("Invalid XYZ coordinate line from XTB")
        coords.append((float(parts[1]), float(parts[2]), float(parts[3])))
    return coords


def _set_conformer_coordinates(mol, coords: list[tuple[float, float, float]]) -> None:
    try:
        from rdkit import Chem
        from rdkit.Geometry import Point3D
    except ImportError as exc:
        raise ValueError("RDKit is required for setting optimized coordinates.") from exc

    if len(coords) != mol.GetNumAtoms():
        raise ValueError("XTB output atom count does not match molecule atom count")

    if mol.GetNumConformers() == 0:
        conf = Chem.Conformer(mol.GetNumAtoms())
        mol.AddConformer(conf, assignId=True)
    conf = mol.GetConformer()
    for i, (x, y, z) in enumerate(coords):
        conf.SetAtomPosition(i, Point3D(x, y, z))


def _progress(iterable, *, total: int, desc: str, use_tqdm: bool):
    if not use_tqdm:
        return iterable
    try:
        from tqdm import tqdm

        return tqdm(iterable, total=total, desc=desc)
    except Exception:
        return iterable

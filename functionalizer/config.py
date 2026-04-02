"""Configuration loading and validation."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import tomllib


ALLOWED_TEXT_SCAFFOLD_FORMATS = {"smiles", "inchi"}
ALLOWED_FILE_SCAFFOLD_FORMATS = {"mol", "xyz", "pdb", "sdf"}
ALLOWED_SITE_MODES = {"explicit", "aromatic_c_h_all", "all_c_h_all"}


@dataclass(frozen=True)
class ScaffoldSource:
    mode: str
    format: str
    value: str
    attachment_sites: int
    charge: int
    multiplicity: int


@dataclass(frozen=True)
class SubstituentSpec:
    name: str
    smiles: str
    charge_delta: int
    multiplicity_delta: int


@dataclass(frozen=True)
class FunctionalizationItemSpec:
    functionalizations: tuple[str, ...]
    count: int
    max_substitutions_per_site: int


@dataclass(frozen=True)
class OptimizationConfig:
    engine: str
    rdkit_forcefield: str
    rdkit_preopt_before_xtb: bool
    xtb_method: str
    xtb_binary: str
    total_cores: int | None
    cores_per_job: int | None
    keep_xtb_workdirs: bool
    xtb_workdir: str
    continue_on_failure: bool


@dataclass(frozen=True)
class RunConfig:
    scaffold: ScaffoldSource
    site_mode: str
    explicit_site_atom_indices: tuple[int, ...] | None
    substituent_source_files: tuple[str, ...]
    custom_substituents: tuple[SubstituentSpec, ...]
    functionalization_items: tuple[FunctionalizationItemSpec, ...]
    max_combinations: int
    dedupe_mode: str
    optimization: OptimizationConfig
    output_path: Path
    output_format: str
    output_structure_mode: str


class ConfigError(ValueError):
    """Raised when config is malformed or inconsistent."""


TEMPLATE = """# Functionalizer config template
# Save as e.g. functionalizer.toml and run:
#   functionalizer run --config functionalizer.toml
#   functionalizer dry-run --config functionalizer.toml
# To visualize atom indices for site-picking:
#   functionalizer pick-sites --config functionalizer.toml -o scaffold_numbered.svg

[scaffold]
# Supported modes: "smiles", "inchi", "file"
mode = "smiles"

# For mode = "smiles" or "inchi"
value = "c1ccccc1"

# For mode = "file"
# path = "./scaffold.sdf"
# Optional (auto-detected from extension if omitted): mol | xyz | pdb | sdf
# file_format = "sdf"

charge = 0
multiplicity = 1

[sites]
# "explicit": use exactly the atom indices in atom_indices
# atom_indices = [0, 5]
# "aromatic_c_h_all": detect all aromatic carbons bearing at least one hydrogen
#                    (requires RDKit)
# "all_c_h_all": detect all carbons bearing at least one hydrogen (requires RDKit)
mode = "aromatic_c_h_all"

[substituents]
# Choose exactly one source mode:
# 1) Explicit file list
source_files = ["./data/functional_groups.txt"]
# 2) Or a directory containing *.txt files
# source_dir = "./data"
# Optional with source_dir only (mutually exclusive):
# file_whitelist = ["functional_groups.txt", "ionic_functional_groups.txt"]
# file_blacklist = ["experimental.txt"]

# Optional aliases: name = attachable SMILES/SMARTS with one external "*"
# [substituents.aliases]
# ciccio = "[*]C"

# Optional custom substituents merged into the library
# [[substituents.custom]]
# name = "bromo"
# smiles = "Br"
# charge_delta = 0
# multiplicity_delta = 0
#
# Functionalization-first mode (recommended):
# one section per group with an exact count per molecule.
[[substituents.item]]
functionalizations = ["-OMe"]
count = 1
max_substitutions_per_site = 1

[enumeration]
max_combinations = 1000
# none, constitutional, stereo
dedupe_mode = "constitutional"

[optimization]
# none, rdkit, xtb
engine = "none"
# Used for RDKit engine and optional XTB pre-optimization: none, uff, mmff
rdkit_forcefield = "none"
# Optional pre-optimization before XTB (after ETKDG embedding).
# Default is false (recommended): ETKDG-only 3D initialization before XTB.
rdkit_preopt_before_xtb = false
# Used when engine = "xtb": gfn0, gfn1, gfn2, gfnff
xtb_method = "gfn2"
xtb_binary = "xtb"
# Optional parallel controls for XTB:
# total_cores: default = all available cores
# cores_per_job: default = 1
# total_cores = 8
# cores_per_job = 2
keep_xtb_workdirs = false
xtb_workdir = "./xtb_runs"
continue_on_failure = true

[output]
path = "./functionalizations.sdf"
# sdf, mol, xyz, pdb, smiles, inchi, csv, json
# For mol/xyz/pdb:
# - structure_mode = "separate"   -> write one file per molecule (current default)
# - structure_mode = "single_file"-> write all structures into one file (xyz/pdb)
#                                 (mol remains separate-only)
# For xyz + single_file, some viewers (e.g. VMD) may show fewer frames when
# molecules have different atom counts. Use structure_mode = "separate" there.
format = "sdf"
structure_mode = "separate"
"""


def write_template_config(path: Path, overwrite: bool = False) -> None:
    if path.exists() and not overwrite:
        raise ConfigError(
            f"Template path already exists: {path}. Pass --overwrite to replace it."
        )
    path.write_text(TEMPLATE, encoding="utf-8")


def load_config(path: Path) -> RunConfig:
    if not path.exists():
        raise ConfigError(f"Config file not found: {path}")

    with path.open("rb") as handle:
        payload = tomllib.load(handle)

    scaffold = _parse_scaffold(payload.get("scaffold", {}))
    sites = _parse_sites(payload.get("sites", {}))
    subs = _parse_substituents(payload.get("substituents", {}))
    enum = _parse_enumeration(payload.get("enumeration", {}))
    optimization = _parse_optimization(payload.get("optimization", {}))
    output_path, output_format, output_structure_mode = _parse_output(payload.get("output", {}))

    return RunConfig(
        scaffold=scaffold,
        site_mode=sites["mode"],
        explicit_site_atom_indices=sites["atom_indices"],
        substituent_source_files=tuple(subs["source_files"]),
        custom_substituents=tuple(subs["custom"]),
        functionalization_items=tuple(subs["items"]),
        max_combinations=enum["max_combinations"],
        dedupe_mode=enum["dedupe_mode"],
        optimization=optimization,
        output_path=output_path,
        output_format=output_format,
        output_structure_mode=output_structure_mode,
    )


def _parse_scaffold(block: dict) -> ScaffoldSource:
    mode = block.get("mode")
    if mode not in {"smiles", "inchi", "file"}:
        raise ConfigError("[scaffold].mode must be one of: smiles, inchi, file")

    attachment_sites = block.get("attachment_sites", 1)
    charge = block.get("charge", 0)
    multiplicity = block.get("multiplicity", 1)
    if not isinstance(attachment_sites, int) or attachment_sites < 1:
        raise ConfigError("[scaffold].attachment_sites must be an integer >= 1")
    if not isinstance(charge, int):
        raise ConfigError("[scaffold].charge must be an integer")
    if not isinstance(multiplicity, int) or multiplicity < 1:
        raise ConfigError("[scaffold].multiplicity must be an integer >= 1")

    if mode == "file":
        raw_path = block.get("path")
        if not raw_path:
            raise ConfigError("[scaffold].path is required when mode = 'file'")
        file_path = Path(raw_path)
        if not file_path.exists():
            raise ConfigError(f"Scaffold file not found: {file_path}")

        file_format = block.get("file_format")
        if file_format is None:
            suffix = file_path.suffix.lower().lstrip(".")
            file_format = suffix
        if file_format not in ALLOWED_FILE_SCAFFOLD_FORMATS:
            allowed = ", ".join(sorted(ALLOWED_FILE_SCAFFOLD_FORMATS))
            raise ConfigError(
                f"[scaffold].file_format must be one of: {allowed}"
            )

        return ScaffoldSource(
            mode="file",
            format=file_format,
            value=str(file_path),
            attachment_sites=attachment_sites,
            charge=charge,
            multiplicity=multiplicity,
        )

    value = block.get("value")
    if not isinstance(value, str) or not value.strip():
        raise ConfigError("[scaffold].value is required for mode smiles/inchi")

    if mode not in ALLOWED_TEXT_SCAFFOLD_FORMATS:
        allowed = ", ".join(sorted(ALLOWED_TEXT_SCAFFOLD_FORMATS))
        raise ConfigError(f"[scaffold].mode must be one of: {allowed}")

    return ScaffoldSource(
        mode=mode,
        format=mode,
        value=value.strip(),
        attachment_sites=attachment_sites,
        charge=charge,
        multiplicity=multiplicity,
    )


def _parse_substituents(block: dict) -> dict:
    legacy_keys = [k for k in ("library", "data_file", "include", "exclude") if k in block]
    if legacy_keys:
        raise ConfigError(
            "Legacy [substituents] keys are no longer supported: "
            + ", ".join(legacy_keys)
            + ". Use source_files/source_dir (+ optional file_whitelist/file_blacklist)."
        )

    source_files_raw = block.get("source_files")
    source_dir_raw = block.get("source_dir")
    file_whitelist = block.get("file_whitelist", [])
    file_blacklist = block.get("file_blacklist", [])

    if source_files_raw is not None and source_dir_raw is not None:
        raise ConfigError(
            "[substituents] use either source_files or source_dir, not both"
        )
    if file_whitelist and file_blacklist:
        raise ConfigError(
            "[substituents].file_whitelist and file_blacklist are mutually exclusive"
        )
    if source_files_raw is not None and (file_whitelist or file_blacklist):
        raise ConfigError(
            "[substituents].file_whitelist/file_blacklist are supported only with source_dir"
        )

    source_files: list[Path]
    if source_files_raw is None and source_dir_raw is None:
        source_files = [Path("./data/functional_groups.txt")]
    elif source_files_raw is not None:
        if (
            not isinstance(source_files_raw, list)
            or not source_files_raw
            or any(not isinstance(x, str) or not x.strip() for x in source_files_raw)
        ):
            raise ConfigError(
                "[substituents].source_files must be a non-empty list of file paths"
            )
        source_files = [Path(x.strip()) for x in source_files_raw]
    else:
        if not isinstance(source_dir_raw, str) or not source_dir_raw.strip():
            raise ConfigError("[substituents].source_dir must be a non-empty directory path")
        source_dir = Path(source_dir_raw.strip())
        if not source_dir.exists() or not source_dir.is_dir():
            raise ConfigError(f"Substituent source directory not found: {source_dir}")
        files = sorted(source_dir.glob("*.txt"))
        if not files:
            raise ConfigError(f"No .txt files found in substituent source_dir: {source_dir}")

        if file_whitelist:
            if not isinstance(file_whitelist, list) or any(
                not isinstance(x, str) or not x.strip() for x in file_whitelist
            ):
                raise ConfigError(
                    "[substituents].file_whitelist must be a non-empty list of filenames"
                )
            wanted = {x.strip() for x in file_whitelist}
            available = {p.name for p in files}
            missing = sorted(wanted - available)
            if missing:
                raise ConfigError(
                    "Unknown filename(s) in [substituents].file_whitelist: "
                    + ", ".join(missing)
                )
            files = [p for p in files if p.name in wanted]
        elif file_blacklist:
            if not isinstance(file_blacklist, list) or any(
                not isinstance(x, str) or not x.strip() for x in file_blacklist
            ):
                raise ConfigError(
                    "[substituents].file_blacklist must be a non-empty list of filenames"
                )
            blocked = {x.strip() for x in file_blacklist}
            files = [p for p in files if p.name not in blocked]

        if not files:
            raise ConfigError("No source files selected after applying whitelist/blacklist")
        source_files = files

    deduped_source_files: list[Path] = []
    seen_paths: set[str] = set()
    for p in source_files:
        key = str(p)
        if key in seen_paths:
            continue
        seen_paths.add(key)
        if not p.exists() or not p.is_file():
            raise ConfigError(f"Substituent source file not found: {p}")
        deduped_source_files.append(p)

    custom_payload = block.get("custom", [])
    if not isinstance(custom_payload, list):
        raise ConfigError("[substituents].custom must be an array of tables")

    custom: list[SubstituentSpec] = []
    aliases_payload = block.get("aliases", {})
    if not isinstance(aliases_payload, dict):
        raise ConfigError("[substituents].aliases must be a table of name = pattern")
    for name, pattern in aliases_payload.items():
        if not isinstance(name, str) or not name.strip():
            raise ConfigError("[substituents].aliases keys must be non-empty names")
        if not isinstance(pattern, str) or not pattern.strip():
            raise ConfigError(
                f"[substituents].aliases.{name} must be a non-empty SMILES/SMARTS string"
            )
        custom.append(
            SubstituentSpec(
                name=name.strip(),
                smiles=pattern.strip(),
                charge_delta=0,
                multiplicity_delta=0,
            )
        )

    for idx, entry in enumerate(custom_payload):
        if not isinstance(entry, dict):
            raise ConfigError(f"[substituents].custom[{idx}] must be a table")
        name = entry.get("name")
        smiles = entry.get("smiles")
        charge_delta = entry.get("charge_delta", 0)
        multiplicity_delta = entry.get("multiplicity_delta", 0)
        if not isinstance(name, str) or not name.strip():
            raise ConfigError(f"[substituents].custom[{idx}].name must be non-empty")
        if not isinstance(smiles, str) or not smiles.strip():
            raise ConfigError(
                f"[substituents].custom[{idx}].smiles must be non-empty"
            )
        if not isinstance(charge_delta, int):
            raise ConfigError(f"[substituents].custom[{idx}].charge_delta must be an integer")
        if not isinstance(multiplicity_delta, int):
            raise ConfigError(
                f"[substituents].custom[{idx}].multiplicity_delta must be an integer"
            )
        custom.append(
            SubstituentSpec(
                name=name.strip(),
                smiles=smiles.strip(),
                charge_delta=charge_delta,
                multiplicity_delta=multiplicity_delta,
            )
        )

    items_payload = block.get("item", [])
    if not isinstance(items_payload, list):
        raise ConfigError("[substituents].item must be an array of tables")

    items: list[FunctionalizationItemSpec] = []
    for idx, entry in enumerate(items_payload):
        if not isinstance(entry, dict):
            raise ConfigError(f"[substituents].item[{idx}] must be a table")
        functionalization = entry.get("functionalization")
        functionalizations = entry.get("functionalizations")
        count = entry.get("count", 1)
        max_substitutions_per_site = entry.get("max_substitutions_per_site", 1)
        names: list[str]
        if functionalization is not None and functionalizations is not None:
            raise ConfigError(
                f"[substituents].item[{idx}] use either 'functionalization' or "
                "'functionalizations', not both"
            )
        if functionalizations is not None:
            if (
                not isinstance(functionalizations, list)
                or not functionalizations
                or any(not isinstance(x, str) or not x.strip() for x in functionalizations)
            ):
                raise ConfigError(
                    f"[substituents].item[{idx}].functionalizations must be a non-empty list of names"
                )
            names = [x.strip() for x in functionalizations]
        elif isinstance(functionalization, str) and functionalization.strip():
            names = [functionalization.strip()]
        else:
            raise ConfigError(
                f"[substituents].item[{idx}] needs 'functionalization' or 'functionalizations'"
            )
        for name in names:
            if name.startswith("file:") or name.endswith(".txt"):
                raise ConfigError(
                    f"[substituents].item[{idx}] file selectors inside "
                    "'functionalizations' are no longer supported. "
                    "Choose files via [substituents].source_files/source_dir and "
                    "use labels or 'all' here."
                )
        if not isinstance(count, int) or count < 1:
            raise ConfigError(f"[substituents].item[{idx}].count must be an integer >= 1")
        if (
            not isinstance(max_substitutions_per_site, int)
            or max_substitutions_per_site < 1
        ):
            raise ConfigError(
                f"[substituents].item[{idx}].max_substitutions_per_site must be an integer >= 1"
            )
        items.append(
            FunctionalizationItemSpec(
                functionalizations=tuple(names),
                count=count,
                max_substitutions_per_site=max_substitutions_per_site,
            )
        )
    if not items:
        raise ConfigError("[substituents].item must contain at least one entry")

    return {
        "source_files": [str(p) for p in deduped_source_files],
        "custom": custom,
        "items": items,
    }


def _parse_sites(block: dict) -> dict:
    site_mode = block.get("mode", "all_c_h_all")
    if site_mode not in ALLOWED_SITE_MODES:
        allowed = ", ".join(sorted(ALLOWED_SITE_MODES))
        raise ConfigError(f"[sites].mode must be one of: {allowed}")
    atom_indices = block.get("atom_indices")
    if site_mode == "explicit":
        if (
            not isinstance(atom_indices, list)
            or not atom_indices
            or any(not isinstance(i, int) or i < 0 for i in atom_indices)
        ):
            raise ConfigError(
                "[sites].atom_indices must be a non-empty list of non-negative integers "
                "when [sites].mode = 'explicit'"
            )
        return {"mode": site_mode, "atom_indices": tuple(atom_indices)}
    return {"mode": site_mode, "atom_indices": None}


def _parse_enumeration(block: dict) -> dict:
    max_combinations = block.get("max_combinations", 1000)
    dedupe_mode = block.get("dedupe_mode", "constitutional")

    if not isinstance(max_combinations, int) or max_combinations < 1:
        raise ConfigError("[enumeration].max_combinations must be an integer >= 1")
    if dedupe_mode not in {"none", "constitutional", "stereo"}:
        raise ConfigError(
            "[enumeration].dedupe_mode must be one of: none, constitutional, stereo"
        )

    return {
        "max_combinations": max_combinations,
        "dedupe_mode": dedupe_mode,
    }


def _parse_optimization(block: dict) -> OptimizationConfig:
    engine = block.get("engine", "none")
    rdkit_forcefield = block.get("rdkit_forcefield", "none")
    rdkit_preopt_before_xtb = block.get("rdkit_preopt_before_xtb", False)
    xtb_method = block.get("xtb_method", "gfn2")
    xtb_binary = block.get("xtb_binary", "xtb")
    total_cores = block.get("total_cores")
    cores_per_job = block.get("cores_per_job")
    keep_xtb_workdirs = block.get("keep_xtb_workdirs", False)
    xtb_workdir = block.get("xtb_workdir", "./xtb_runs")
    continue_on_failure = block.get("continue_on_failure", True)

    if engine not in {"none", "rdkit", "xtb"}:
        raise ConfigError("[optimization].engine must be one of: none, rdkit, xtb")
    if rdkit_forcefield not in {"none", "uff", "mmff"}:
        raise ConfigError("[optimization].rdkit_forcefield must be none, uff, or mmff")
    if not isinstance(rdkit_preopt_before_xtb, bool):
        raise ConfigError("[optimization].rdkit_preopt_before_xtb must be true/false")
    if not isinstance(xtb_method, str) or not xtb_method.strip():
        raise ConfigError("[optimization].xtb_method must be a non-empty string")
    allowed_xtb_methods = {"gfn0", "gfn1", "gfn2", "gfnff", "0", "1", "2", "ff"}
    if xtb_method.strip().lower() not in allowed_xtb_methods:
        allowed = ", ".join(sorted(allowed_xtb_methods))
        raise ConfigError(f"[optimization].xtb_method must be one of: {allowed}")
    if not isinstance(xtb_binary, str) or not xtb_binary.strip():
        raise ConfigError("[optimization].xtb_binary must be a non-empty string")
    if total_cores is not None and (not isinstance(total_cores, int) or total_cores < 1):
        raise ConfigError("[optimization].total_cores must be an integer >= 1")
    if cores_per_job is not None and (
        not isinstance(cores_per_job, int) or cores_per_job < 1
    ):
        raise ConfigError("[optimization].cores_per_job must be an integer >= 1")
    if not isinstance(keep_xtb_workdirs, bool):
        raise ConfigError("[optimization].keep_xtb_workdirs must be true/false")
    if not isinstance(xtb_workdir, str) or not xtb_workdir.strip():
        raise ConfigError("[optimization].xtb_workdir must be a non-empty string")
    if not isinstance(continue_on_failure, bool):
        raise ConfigError("[optimization].continue_on_failure must be true/false")

    return OptimizationConfig(
        engine=engine,
        rdkit_forcefield=rdkit_forcefield,
        rdkit_preopt_before_xtb=rdkit_preopt_before_xtb,
        xtb_method=xtb_method.strip().lower(),
        xtb_binary=xtb_binary.strip(),
        total_cores=total_cores,
        cores_per_job=cores_per_job,
        keep_xtb_workdirs=keep_xtb_workdirs,
        xtb_workdir=xtb_workdir.strip(),
        continue_on_failure=continue_on_failure,
    )


def _parse_output(block: dict) -> tuple[Path, str, str]:
    raw_path = block.get("path", "./functionalizations.sdf")
    output_format = block.get("format", "sdf")
    structure_mode = block.get("structure_mode", "separate")

    if not isinstance(raw_path, str) or not raw_path.strip():
        raise ConfigError("[output].path must be a non-empty string")

    allowed_formats = {"csv", "json", "sdf", "mol", "xyz", "pdb", "smiles", "inchi"}
    if output_format not in allowed_formats:
        allowed = ", ".join(sorted(allowed_formats))
        raise ConfigError(f"[output].format must be one of: {allowed}")

    if structure_mode not in {"separate", "single_file"}:
        raise ConfigError("[output].structure_mode must be one of: separate, single_file")
    if structure_mode == "single_file" and output_format not in {"xyz", "pdb"}:
        raise ConfigError(
            "[output].structure_mode='single_file' is only valid for format=xyz|pdb "
            "(for multi-molecule single-file output otherwise use sdf/smiles/inchi)"
        )

    return Path(raw_path), output_format, structure_mode

# functionalizer

CLI tool to enumerate scaffold functionalizations from a TOML config, with optional RDKit or XTB geometry optimization.

## Features

- Scaffold input from `smiles`, `inchi`, or file (`mol`, `sdf`, `pdb`, `xyz`)
- Site selection modes:
  - `explicit`
  - `aromatic_c_h_all`
  - `all_c_h_all`
- Functionalization-first config (`[[substituents.item]]`)
- Deduplication modes: `none`, `constitutional`, `stereo`
- Geometry optimization:
  - `engine = "none" | "rdkit" | "xtb"`
  - XTB method: `gfn0`, `gfn1`, `gfn2`, `gfnff`
- Parallel execution controls:
  - `total_cores`
  - `cores_per_job`
- Output formats:
  - multi-molecule: `sdf`, `smiles`, `inchi`
  - structure blocks: `mol`, `pdb`, `xyz`
    - `structure_mode = "separate"`: one file per molecule (default)
    - `structure_mode = "single_file"`: one combined file (`xyz`/`pdb`)
    - for viewers like VMD, `separate` is usually more robust for `xyz` when molecules have different atom counts
  - debug: `csv`, `json`

## Installation

### Conda (recommended)

```bash
conda env create -f environment.yml
conda activate functionalizer-dev
```

### Pip (minimal)

```bash
python -m pip install -e .
```

Note: full chemical workflows need RDKit installed in your environment. Conda is recommended for that.

## CLI

```bash
functionalizer init-config -o functionalizer.toml
functionalizer dry-run --config functionalizer.toml --verbose
functionalizer run --config functionalizer.toml --verbose
functionalizer run --config functionalizer.toml --no-tqdm --print-calculations
functionalizer pick-sites --config functionalizer.toml -o scaffold_numbered.svg
functionalizer list-substituents --config functionalizer.toml
```

## Quick Demo

Use the demo configs in `examples/`:

```bash
functionalizer dry-run --config examples/naphthalene_basic.toml --verbose
functionalizer run --config examples/naphthalene_basic.toml --verbose
```

```bash
functionalizer dry-run --config examples/cyclohexane_sulf_tmam_gfnff.toml --verbose
functionalizer run --config examples/cyclohexane_sulf_tmam_gfnff.toml --verbose
```

## Config Model

Top-level sections:

- `[scaffold]`
- `[sites]`
- `[substituents]`
- `[enumeration]`
- `[optimization]`
- `[output]`

Complete working example (all sections):

```toml
[scaffold]
mode = "smiles"
value = "C1CCCCC1"
charge = 0
multiplicity = 1

[sites]
mode = "explicit"
atom_indices = [3]

[substituents]
source_dir = "./data"
# optional with source_dir only:
# file_whitelist = ["functional_groups.txt", "ionic_functional_groups.txt"]
# file_blacklist = ["experimental.txt"]

[substituents.aliases]
my_methyl = "[*]C"

[[substituents.custom]]
name = "my_cation"
smiles = "[*][N+]([CH3])([CH3])[CH3]"
charge_delta = 1
multiplicity_delta = 0

[[substituents.item]]
functionalizations = ["all", "my_methyl", "my_cation"]
count = 1
max_substitutions_per_site = 2

[enumeration]
max_combinations = 20000
dedupe_mode = "constitutional"

[optimization]
engine = "xtb"
rdkit_forcefield = "none"
rdkit_preopt_before_xtb = false
xtb_method = "gfnff"
xtb_binary = "xtb"
total_cores = 16
cores_per_job = 1
keep_xtb_workdirs = true
xtb_workdir = "./xtb_runs"
continue_on_failure = true

[output]
path = "./out/cyclohexane"
format = "xyz"
structure_mode = "separate"
```

### `[scaffold]`

Defines the input scaffold molecule and its baseline electronic state.

Keys:
- `mode` (required): `smiles` | `inchi` | `file`
- `value` (required for `mode = "smiles"` or `mode = "inchi"`): scaffold string
- `path` (required for `mode = "file"`): path to scaffold file
- `file_format` (optional for `mode = "file"`): `mol` | `sdf` | `pdb` | `xyz`
  - if omitted, inferred from file extension
- `charge` (optional, default `0`): integer scaffold charge
- `multiplicity` (optional, default `1`): integer spin multiplicity

### `[sites]`

Controls where substituents may be attached.

Keys:
- `mode` (optional, default `all_c_h_all`): `explicit` | `aromatic_c_h_all` | `all_c_h_all`
- `atom_indices` (required when `mode = "explicit"`): non-empty list of non-negative atom indices

Modes:
- `explicit`: use exactly `atom_indices`
- `aromatic_c_h_all`: all aromatic carbons with at least one H
- `all_c_h_all`: all carbons with at least one H

### `[substituents]`

Defines substituent sources and functionalization requests.

Source selection (choose one):
- `source_files = ["file1.txt", "file2.txt"]`
- `source_dir = "./data"`

Optional file filtering (only with `source_dir`):
- `file_whitelist = ["a.txt", "b.txt"]`
- `file_blacklist = ["experimental.txt"]`

Constraints:
- `source_files` and `source_dir` are mutually exclusive
- `file_whitelist` and `file_blacklist` are mutually exclusive
- whitelist/blacklist cannot be used with `source_files`

Optional aliases:
- `[substituents.aliases]`
- format: `name = "SMARTS_or_SMILES_with_[*]_attachment"`

Optional custom entries:
- `[[substituents.custom]]`
- keys: `name`, `smiles`, optional `charge_delta` (default `0`), optional `multiplicity_delta` (default `0`)

Functionalization requests (one or more):
- `[[substituents.item]]`
- use either:
  - `functionalization = "name"`
  - `functionalizations = ["name1", "name2", "all"]`
- `count` (optional, default `1`): how many picks from this item
- `max_substitutions_per_site` (optional, default `1`): cap for this item on one atom

Special token:
- `"all"` inside `functionalizations` expands to all labels from the effective source pool.

### `[enumeration]`

Controls combinatorics and deduplication.

Keys:
- `max_combinations` (optional, default `1000`): integer `>= 1`
- `dedupe_mode` (optional, default `constitutional`): `none` | `constitutional` | `stereo`

Meaning:
- `none`: keep every generated candidate
- `constitutional`: merge by connectivity, keep stereoisomers separate
- `stereo`: merge stereoisomers too

### `[optimization]`

Controls geometry optimization.

Keys:
- `engine` (optional, default `none`): `none` | `rdkit` | `xtb`
- `rdkit_forcefield` (optional, default `none`): `none` | `uff` | `mmff`
- `rdkit_preopt_before_xtb` (optional, default `false`): run RDKit FF pre-optimization before xTB
  - if `false`, xTB starts from ETKDG 3D conformer directly
  - if `true`, uses `rdkit_forcefield` (`mmff` falls back to `uff` if MMFF params are missing)
- `xtb_method` (optional, default `gfn2`): `gfn0` | `gfn1` | `gfn2` | `gfnff` (also accepts `0`, `1`, `2`, `ff`)
- `xtb_binary` (optional, default `xtb`)
- `total_cores` (optional): integer `>= 1` (default = all available)
- `cores_per_job` (optional): integer `>= 1` (default = `1`)
- `keep_xtb_workdirs` (optional, default `false`)
- `xtb_workdir` (optional, default `./xtb_runs`)
- `continue_on_failure` (optional, default `true`)

### `[output]`

Controls output format and layout.

Keys:
- `path` (optional, default `./functionalizations.sdf`)
- `format` (optional, default `sdf`): `sdf` | `mol` | `xyz` | `pdb` | `smiles` | `inchi` | `csv` | `json`
- `structure_mode` (optional, default `separate`): `separate` | `single_file`

Notes:
- `structure_mode = "single_file"` is valid only for `format = "xyz"` or `format = "pdb"`.
- For `format = "mol"`/`xyz`/`pdb` with `structure_mode = "separate"`, `path` is treated as a base directory.
- For `sdf`/`smiles`/`inchi`, output is naturally single-file multi-molecule.

Common validation errors:
- defining both `source_files` and `source_dir` in `[substituents]`
- using both `file_whitelist` and `file_blacklist`
- forgetting `atom_indices` when `sites.mode = "explicit"`
- using `output.structure_mode = "single_file"` with `format` other than `xyz` or `pdb`
- using legacy keys `library`, `data_file`, `include`, `exclude` in `[substituents]`

Example output section:

```toml
[output]
path = "./out/cyclohexane.xyz"
format = "xyz"
# separate | single_file
structure_mode = "single_file"
```

Recommended output patterns:

```toml
# Robust for visualization tools (recommended default)
[output]
path = "./out/cyclohexane"
format = "xyz"
structure_mode = "separate"
```

```toml
# Single combined file (works best when all molecules share atom count)
[output]
path = "./out/cyclohexane_all.xyz"
format = "xyz"
structure_mode = "single_file"
```

Example `[substituents]` block:

```toml
[substituents]
source_files = ["./data/functional_groups.txt"]
# or:
# source_dir = "./data"
# file_whitelist = ["functional_groups.txt"]
# file_blacklist = ["experimental.txt"]

[substituents.aliases]
methyl = "[*]C"
fluoro = "[*]F"

[[substituents.item]]
functionalizations = ["methyl", "fluoro"]
count = 2
max_substitutions_per_site = 1
```

## Hydrogens and Chemistry Rules

- Input scaffolds may have implicit or explicit H.
- Functionalization handles either representation.
- Chemical outputs are written with explicit hydrogens.
- Per-atom substitution is capped by chemical feasibility; user limits are upper bounds.

## VMD Usage

If you use `format = "xyz"`:

- `structure_mode = "single_file"` writes one multi-frame XYZ file.
- Some VMD workflows treat XYZ as a trajectory and may not show all frames if atom counts vary across molecules.
- If that happens, use `structure_mode = "separate"` and load all `.xyz` files as separate molecules.

Quick VMD loader script for a folder of separate XYZ files:

```bash
cat > out/load_all_xyz.tcl <<'TCL'
set files [lsort [glob -nocomplain out/cyclohexane/*.xyz]]
if {[llength $files] == 0} {
    puts "No XYZ files found."
    exit
}
foreach f $files {
    mol new $f type xyz waitfor all
}
puts "Loaded [llength $files] molecules."
TCL
```

```bash
vmd -e out/load_all_xyz.tcl
```

## XTB Notes

- `xtb` binary must be available in `PATH` (or set via `xtb_binary`).
- Optional run-directory retention:
  - `keep_xtb_workdirs = true`
  - `xtb_workdir = "./xtb_runs"`
- On failures, the run can continue (`continue_on_failure = true`) and writes `*.failed.json`.

## Run Summary

`functionalizer run` prints a human-readable summary to terminal and writes a TOML summary file by default:

- default path: `<output>.summary.toml`
- override path: `--summary-toml PATH`
- optional machine-oriented JSON: `--summary-json PATH`
- optional dedupe trace plain-text report (dropped/kept mapping): `--dedupe-report PATH`

Example:

```bash
functionalizer run --config examples/naphthalene_basic.toml --summary-toml out/run_summary.toml
```

## Progress Bars

- Build + dedupe stage shows progress with `tqdm` when available.
- RDKit/XTB optimization stages also show progress with `tqdm`.
- To disable progress bars: `--no-tqdm`.
- To print one line per calculation (record + substituent patterns): `--print-calculations` (also disables tqdm).

## Listing Substituents

Use your config as the single source of truth:

```bash
functionalizer list-substituents --config functionalizer.toml
```

This prints the effective substituent pool after applying:
- `source_files` or `source_dir` (+ whitelist/blacklist)
- `[substituents.aliases]`
- `[[substituents.custom]]`

## Development

Install dev dependencies:

```bash
python -m pip install -r requirements-dev.txt
```

Run tests:

```bash
pytest
```

Build package artifacts:

```bash
python -m build
```

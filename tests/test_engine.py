from pathlib import Path

from functionalizer.config import (
    FunctionalizationItemSpec,
    OptimizationConfig,
    RunConfig,
    ScaffoldSource,
    SubstituentSpec,
)
from functionalizer.engine import enumerate_functionalizations, summarize_enumeration


def _base_config(**kwargs):
    base = RunConfig(
        scaffold=ScaffoldSource(
            mode="smiles",
            format="smiles",
            value="c1ccccc1",
            attachment_sites=2,
            charge=0,
            multiplicity=1,
        ),
        site_mode="explicit",
        explicit_site_atom_indices=(0, 1),
        library_name="data",
        substituent_data_file="./data/functional_groups.txt",
        include=tuple(),
        exclude=tuple(),
        custom_substituents=(
            SubstituentSpec(name="methyl", smiles="[*]C", charge_delta=0, multiplicity_delta=0),
            SubstituentSpec(name="fluoro", smiles="[*]F", charge_delta=0, multiplicity_delta=0),
            SubstituentSpec(name="chloro", smiles="[*]Cl", charge_delta=0, multiplicity_delta=0),
        ),
        functionalization_items=(
            FunctionalizationItemSpec(
                functionalizations=("methyl",),
                count=1,
                max_substitutions_per_site=1,
            ),
        ),
        max_combinations=50,
        dedupe_mode="constitutional",
        optimization=OptimizationConfig(
            engine="none",
            rdkit_forcefield="uff",
            rdkit_preopt_before_xtb=False,
            xtb_method="gfn2",
            xtb_binary="xtb",
            total_cores=None,
            cores_per_job=None,
            keep_xtb_workdirs=False,
            xtb_workdir="./xtb_runs",
            continue_on_failure=True,
        ),
        output_path=Path("out.csv"),
        output_format="csv",
    )
    return RunConfig(**{**base.__dict__, **kwargs})


def test_enumeration_is_bounded():
    cfg = _base_config(
        scaffold=ScaffoldSource(
            mode="smiles",
            format="smiles",
            value="c1ccccc1",
            attachment_sites=4,
            charge=0,
            multiplicity=1,
        ),
        explicit_site_atom_indices=(0, 1, 2, 3),
        functionalization_items=(
            FunctionalizationItemSpec(
                functionalizations=("methyl",),
                count=3,
                max_substitutions_per_site=1,
            ),
        ),
        max_combinations=2,
    )
    records = enumerate_functionalizations(cfg)
    assert len(records) == 2


def test_functionalization_items_mode():
    cfg = _base_config(
        scaffold=ScaffoldSource(
            mode="smiles",
            format="smiles",
            value="c1ccccc1",
            attachment_sites=3,
            charge=0,
            multiplicity=1,
        ),
        explicit_site_atom_indices=(0, 1, 2),
        functionalization_items=(
            FunctionalizationItemSpec(
                functionalizations=("methyl",),
                count=1,
                max_substitutions_per_site=1,
            ),
            FunctionalizationItemSpec(
                functionalizations=("fluoro",),
                count=1,
                max_substitutions_per_site=1,
            ),
        ),
        max_combinations=1000,
    )
    summary = summarize_enumeration(cfg)
    assert summary.total_possible == 6
    records = enumerate_functionalizations(cfg)
    assert len(records) == 6


def test_explicit_mode_enforces_site_capacity():
    cfg = _base_config(
        scaffold=ScaffoldSource(
            mode="smiles",
            format="smiles",
            value="C",
            attachment_sites=1,
            charge=0,
            multiplicity=1,
        ),
        explicit_site_atom_indices=(0,),
        functionalization_items=(
            FunctionalizationItemSpec(
                functionalizations=("methyl",),
                count=2,
                max_substitutions_per_site=10,
            ),
        ),
        max_combinations=100,
    )
    try:
        _ = summarize_enumeration(cfg)
    except ValueError as exc:
        assert "chemically available substitutions" in str(exc)
    else:
        raise AssertionError("Expected summary to fail when requested substitutions exceed site capacity")


def test_functionalizations_all_token_expands_data_directory(tmp_path: Path):
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    (data_dir / "a.txt").write_text(
        "-A\t*-[O;D1]\tnote\n-B\t*-[N;D1]\tnote\n",
        encoding="utf-8",
    )
    cfg = _base_config(
        substituent_data_file=str(data_dir / "a.txt"),
        custom_substituents=tuple(),
        functionalization_items=(
            FunctionalizationItemSpec(
                functionalizations=("all",),
                count=1,
                max_substitutions_per_site=1,
            ),
        ),
        scaffold=ScaffoldSource(
            mode="smiles",
            format="smiles",
            value="c1ccccc1",
            attachment_sites=1,
            charge=0,
            multiplicity=1,
        ),
        explicit_site_atom_indices=(0,),
    )
    summary = summarize_enumeration(cfg)
    assert summary.total_possible == 2


def test_functionalizations_filename_token_expands_specific_file(tmp_path: Path):
    data_dir = tmp_path / "data"
    data_dir.mkdir()
    (data_dir / "a.txt").write_text("-A\t*-[O;D1]\tnote\n", encoding="utf-8")
    (data_dir / "b.txt").write_text("-B\t*-[N;D1]\tnote\n-C\t*-[C;D1;H3]\tnote\n", encoding="utf-8")
    cfg = _base_config(
        substituent_data_file=str(data_dir / "a.txt"),
        custom_substituents=tuple(),
        functionalization_items=(
            FunctionalizationItemSpec(
                functionalizations=("b.txt",),
                count=1,
                max_substitutions_per_site=1,
            ),
        ),
        scaffold=ScaffoldSource(
            mode="smiles",
            format="smiles",
            value="c1ccccc1",
            attachment_sites=1,
            charge=0,
            multiplicity=1,
        ),
        explicit_site_atom_indices=(0,),
    )
    summary = summarize_enumeration(cfg)
    assert summary.total_possible == 2

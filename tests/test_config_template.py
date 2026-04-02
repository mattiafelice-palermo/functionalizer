from pathlib import Path

from functionalizer.config import load_config, write_template_config


def test_template_roundtrip(tmp_path: Path):
    config_path = tmp_path / "functionalizer.toml"
    write_template_config(config_path)

    cfg = load_config(config_path)
    assert cfg.scaffold.mode == "smiles"
    assert cfg.scaffold.charge == 0
    assert cfg.scaffold.multiplicity == 1
    assert cfg.site_mode == "aromatic_c_h_all"
    assert cfg.library_name == "data"
    assert cfg.substituent_data_file == "./data/functional_groups.txt"
    assert len(cfg.functionalization_items) == 1
    assert cfg.functionalization_items[0].functionalizations == ("-OMe",)
    assert cfg.functionalization_items[0].max_substitutions_per_site == 1
    assert cfg.dedupe_mode == "constitutional"
    assert cfg.optimization.engine == "none"
    assert cfg.optimization.total_cores is None
    assert cfg.optimization.cores_per_job is None
    assert cfg.optimization.keep_xtb_workdirs is False
    assert cfg.optimization.xtb_workdir == "./xtb_runs"
    assert cfg.optimization.continue_on_failure is True
    assert cfg.output_format == "sdf"

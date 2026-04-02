from pathlib import Path

from functionalizer.config import load_config


def test_aromatic_ch_all_mode_is_parsed(tmp_path: Path):
    config_path = tmp_path / "cfg.toml"
    config_path.write_text(
        """
[scaffold]
mode = "smiles"
value = "c1ccccc1"
attachment_sites = 1

[sites]
mode = "aromatic_c_h_all"

[substituents]
library = "data"

[[substituents.item]]
functionalization = "methyl"
count = 1

[enumeration]
max_combinations = 10

[output]
path = "out.csv"
format = "csv"
""".strip()
    )

    cfg = load_config(config_path)
    assert cfg.site_mode == "aromatic_c_h_all"

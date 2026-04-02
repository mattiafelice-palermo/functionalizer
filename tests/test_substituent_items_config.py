from pathlib import Path

import pytest

from functionalizer.config import ConfigError, load_config


def test_functionalization_items_are_parsed(tmp_path: Path):
    config_path = tmp_path / "cfg.toml"
    config_path.write_text(
        """
[scaffold]
mode = "smiles"
value = "c1ccccc1"
attachment_sites = 3

[sites]
mode = "explicit"
atom_indices = [0, 1, 2]

[substituents]
library = "data"

[[substituents.item]]
functionalization = "methyl"
count = 1

[[substituents.item]]
functionalizations = ["fluoro", "chloro"]
count = 2

[enumeration]
max_combinations = 100

[output]
path = "out.csv"
format = "csv"
""".strip(),
        encoding="utf-8",
    )

    cfg = load_config(config_path)
    assert len(cfg.functionalization_items) == 2
    assert cfg.functionalization_items[0].functionalizations == ("methyl",)
    assert cfg.functionalization_items[0].max_substitutions_per_site == 1
    assert cfg.functionalization_items[1].count == 2
    assert cfg.functionalization_items[1].functionalizations == ("fluoro", "chloro")


def test_substituent_items_are_required(tmp_path: Path):
    config_path = tmp_path / "cfg_missing_items.toml"
    config_path.write_text(
        """
[scaffold]
mode = "smiles"
value = "c1ccccc1"
attachment_sites = 3

[sites]
mode = "explicit"
atom_indices = [0, 1, 2]

[substituents]
library = "data"

[enumeration]
max_combinations = 100

[output]
path = "out.csv"
format = "csv"
""".strip(),
        encoding="utf-8",
    )

    with pytest.raises(ConfigError, match=r"\[substituents\]\.item must contain at least one entry"):
        load_config(config_path)

# Examples

This folder contains ready-to-run TOML configs.

## 1) Naphthalene quick test

```bash
functionalizer dry-run --config examples/naphthalene_basic.toml --verbose
functionalizer run --config examples/naphthalene_basic.toml --verbose
```

## 2) Cyclohexane charged substitutions + XTB GFN-FF

```bash
functionalizer dry-run --config examples/cyclohexane_sulf_tmam_gfnff.toml --verbose
functionalizer run --config examples/cyclohexane_sulf_tmam_gfnff.toml --verbose
```

## 3) Custom substituent definitions

```bash
functionalizer dry-run --config examples/custom_substituents.toml --verbose
functionalizer run --config examples/custom_substituents.toml --verbose
```

"""Core enumeration engine for functionalization assignments."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .config import FunctionalizationItemSpec, RunConfig
from .chem import aromatic_c_h_site_indices, all_c_h_site_indices, site_h_capacities
from .substituents import (
    SubstituentDefinition,
    attachment_bond_order,
    load_functional_groups_file,
)


@dataclass(frozen=True)
class FunctionalizationRecord:
    index: int
    scaffold_id: str
    scaffold_format: str
    site_atom_indices: tuple[int, ...] | None
    site_substituents: tuple[tuple[str, ...], ...]
    pseudo_structure: str


@dataclass(frozen=True)
class EnumerationSummary:
    sites_total: int
    total_possible: int
    total_after_limit: int
    mode: str


def enumerate_functionalizations(config: RunConfig) -> list[FunctionalizationRecord]:
    scaffold_id = _scaffold_identifier(config)
    site_atom_indices, site_capacities = _resolve_sites_and_capacities(config)
    site_labels = _site_labels(config, site_atom_indices)

    records: list[FunctionalizationRecord] = []
    for idx, assignment in enumerate(
        _iter_item_mode_assignments(config, site_capacities),
        start=1,
    ):
        pseudo = _build_pseudo_structure(scaffold_id, assignment, site_labels)
        records.append(
            FunctionalizationRecord(
                index=idx,
                scaffold_id=scaffold_id,
                scaffold_format=config.scaffold.format,
                site_atom_indices=site_atom_indices,
                site_substituents=assignment,
                pseudo_structure=pseudo,
            )
        )
        if len(records) >= config.max_combinations:
            break

    return records


def summarize_enumeration(config: RunConfig) -> EnumerationSummary:
    site_atom_indices, site_capacities = _resolve_sites_and_capacities(config)
    total_possible = sum(1 for _ in _iter_item_mode_assignments(config, site_capacities))
    return EnumerationSummary(
        sites_total=(len(site_atom_indices) if site_atom_indices else len(site_capacities)),
        total_possible=total_possible,
        total_after_limit=min(total_possible, config.max_combinations),
        mode="functionalization_items",
    )


def resolve_substituent_pool(config: RunConfig) -> dict[str, SubstituentDefinition]:
    """Public wrapper for substituent pool resolution."""
    return _resolve_substituent_pool(config)


def _scaffold_identifier(config: RunConfig) -> str:
    src = config.scaffold
    if src.mode == "file":
        return Path(src.value).stem
    return src.value


def _resolve_substituent_pool(config: RunConfig) -> dict[str, SubstituentDefinition]:
    pool: dict[str, SubstituentDefinition] = {}
    source_of_label: dict[str, str] = {}

    for source_file in config.substituent_source_files:
        file_path = Path(source_file)
        defs = load_functional_groups_file(file_path)
        _merge_group_defs(pool, defs, source_of_label, str(file_path))

    for custom in config.custom_substituents:
        pool[custom.name] = SubstituentDefinition(
            smiles=custom.smiles,
            charge_delta=custom.charge_delta,
            multiplicity_delta=custom.multiplicity_delta,
        )

    return pool


def _resolve_sites_and_capacities(
    config: RunConfig,
) -> tuple[tuple[int, ...] | None, tuple[int, ...]]:
    if config.site_mode == "explicit":
        site_indices = config.explicit_site_atom_indices
        if not site_indices:
            raise ValueError("sites.mode=explicit requires at least one atom index")
        caps = site_h_capacities(config.scaffold, site_indices)
        missing = [idx for idx in site_indices if idx not in caps]
        if missing:
            raise ValueError(
                "Some explicit atom indices are invalid or not substitutable: "
                + ", ".join(str(x) for x in missing)
            )
        return site_indices, tuple(caps[idx] for idx in site_indices)

    if config.site_mode == "aromatic_c_h_all":
        site_indices = aromatic_c_h_site_indices(config.scaffold)
        if not site_indices:
            raise ValueError(
                "No aromatic C-H sites found on scaffold for sites.mode=aromatic_c_h_all"
            )
        caps = site_h_capacities(config.scaffold, site_indices)
        return site_indices, tuple(caps[idx] for idx in site_indices)

    if config.site_mode == "all_c_h_all":
        site_indices = all_c_h_site_indices(config.scaffold)
        if not site_indices:
            raise ValueError(
                "No carbon-H sites found on scaffold for sites.mode=all_c_h_all"
            )
        caps = site_h_capacities(config.scaffold, site_indices)
        return site_indices, tuple(caps[idx] for idx in site_indices)

    raise ValueError(f"Unsupported sites.mode: {config.site_mode}")


def _iter_item_mode_assignments(
    config: RunConfig,
    site_capacities: tuple[int, ...],
):
    pool = _resolve_substituent_pool(config)
    items = _normalized_items(config.functionalization_items)
    items = _expand_item_functionalization_tokens(items, pool)

    for item in items:
        unknown = [name for name in item.functionalizations if name not in pool]
        if unknown:
            raise ValueError(
                "Unknown functionalization(s) in [substituents].item: " + ", ".join(unknown)
            )

    attach_order_by_name: dict[str, int] = {}
    for name, definition in pool.items():
        attach_order_by_name[name] = attachment_bond_order(definition.smiles)

    # Conservative early feasibility check: each item's picks consume at least the
    # minimum attachment order among that item's options.
    min_required_capacity = 0
    for item in items:
        if not item.functionalizations:
            continue
        min_order = min(attach_order_by_name[n] for n in item.functionalizations)
        min_required_capacity += item.count * min_order
    if min_required_capacity > sum(site_capacities):
        raise ValueError(
            "Total requested functionalizations exceed chemically available substitutions "
            f"(minimum required capacity={min_required_capacity}, available={sum(site_capacities)})"
        )

    remaining_caps = list(site_capacities)
    site_subs: list[list[str]] = [[] for _ in range(len(site_capacities))]
    n_sites = len(site_capacities)

    def rec(item_idx: int):
        if item_idx == len(items):
            yield tuple(tuple(vals) for vals in site_subs)
            return

        item = items[item_idx]
        options = sorted(set(item.functionalizations))
        item_site_counts = [0] * n_sites

        def rec_item_pick(picks_done: int, min_key: tuple[int, int]) -> None:
            if picks_done == item.count:
                yield from rec(item_idx + 1)
                return

            for site_i in range(n_sites):
                if remaining_caps[site_i] <= 0:
                    continue
                if item_site_counts[site_i] >= item.max_substitutions_per_site:
                    continue
                for opt_i, name in enumerate(options):
                    key = (site_i, opt_i)
                    if key < min_key:
                        continue
                    consume = attach_order_by_name[name]
                    if remaining_caps[site_i] < consume:
                        continue

                    remaining_caps[site_i] -= consume
                    item_site_counts[site_i] += 1
                    site_subs[site_i].append(name)

                    yield from rec_item_pick(picks_done + 1, key)

                    site_subs[site_i].pop()
                    item_site_counts[site_i] -= 1
                    remaining_caps[site_i] += consume

        yield from rec_item_pick(0, (0, 0))

    yield from rec(0)


def _normalized_items(
    items: tuple[FunctionalizationItemSpec, ...],
) -> tuple[FunctionalizationItemSpec, ...]:
    # Keep declaration order deterministic.
    return items


def _expand_item_functionalization_tokens(
    items: tuple[FunctionalizationItemSpec, ...],
    pool: dict[str, SubstituentDefinition],
) -> tuple[FunctionalizationItemSpec, ...]:
    out: list[FunctionalizationItemSpec] = []
    for item in items:
        expanded_names: list[str] = []
        for token in item.functionalizations:
            token_value = token.strip()
            if token_value == "all":
                expanded_names.extend(sorted(pool))
                continue

            expanded_names.append(token_value)

        deduped: list[str] = []
        seen: set[str] = set()
        for name in expanded_names:
            if name in seen:
                continue
            seen.add(name)
            deduped.append(name)

        out.append(
            FunctionalizationItemSpec(
                functionalizations=tuple(deduped),
                count=item.count,
                max_substitutions_per_site=item.max_substitutions_per_site,
            )
        )

    return tuple(out)


def _merge_group_defs(
    pool: dict[str, SubstituentDefinition],
    defs: dict[str, SubstituentDefinition],
    source_of_label: dict[str, str],
    source_name: str,
) -> None:
    for label, definition in defs.items():
        existing = pool.get(label)
        if existing is None:
            pool[label] = definition
            source_of_label[label] = source_name
            continue
        if (
            existing.smiles != definition.smiles
            or existing.charge_delta != definition.charge_delta
            or existing.multiplicity_delta != definition.multiplicity_delta
        ):
            prev = source_of_label.get(label, "unknown")
            raise ValueError(
                f"Conflicting label '{label}' between sources '{prev}' and '{source_name}'"
            )


def assignment_charge_multiplicity(
    config: RunConfig,
    site_substituents: tuple[tuple[str, ...], ...],
) -> tuple[int, int]:
    """Compute total charge and multiplicity for one enumerated assignment."""
    pool = _resolve_substituent_pool(config)
    charge = config.scaffold.charge
    multiplicity = config.scaffold.multiplicity

    for names in site_substituents:
        for name in names:
            definition = pool.get(name)
            if definition is None:
                raise ValueError(f"Missing substituent definition for '{name}'")
            charge += definition.charge_delta
            multiplicity += definition.multiplicity_delta

    if multiplicity < 1:
        raise ValueError("Computed multiplicity is < 1; check substituent multiplicity deltas")
    return charge, multiplicity


def _site_labels(config: RunConfig, site_atom_indices: tuple[int, ...] | None) -> tuple[str, ...]:
    if not site_atom_indices:
        raise ValueError("site_atom_indices are required for enumeration")
    return tuple(f"atom{idx}" for idx in site_atom_indices)


def _build_pseudo_structure(
    scaffold_id: str,
    site_substituents: tuple[tuple[str, ...], ...],
    site_labels: tuple[str, ...],
) -> str:
    tokens: list[str] = []
    for site_label, subs in zip(site_labels, site_substituents, strict=True):
        rendered = "H" if not subs else "|".join(subs)
        tokens.append(f"{site_label}={rendered}")
    return f"{scaffold_id}[{';'.join(tokens)}]"

"""Data classes, JSON loading and format errors for mechanism files."""

from __future__ import annotations

import json
from dataclasses import dataclass, field

from rdkit import Chem, rdBase

STEP_TYPES = ("forward", "equilibrium", "resonance")
LONE_PAIR_OPTIONS = ("arrows", "all")
LONE_PAIR_STYLES = ("lines", "dots", "none")
SOURCE_KINDS = {"lone_pair": 1, "bond": 2, "radical": 1}
TARGET_KINDS = {"atom": 1, "bond": 2, "new_bond": 2}


class FormatError(Exception):
    """The file is not a well-formed mechanism. `errors` lists every problem."""

    def __init__(self, errors):
        self.errors = [errors] if isinstance(errors, str) else list(errors)
        super().__init__("\n".join(self.errors))


@dataclass(frozen=True)
class Arrow:
    source_kind: str  # lone_pair | bond | radical
    source: tuple[int, ...]
    target_kind: str  # atom | bond | new_bond
    target: tuple[int, ...]
    electrons: int = 2


@dataclass
class Step:
    reactants: list[str]
    products: list[str]
    arrows: list[Arrow]
    type: str = "forward"
    label: str = ""
    above: str = ""
    below: str = ""
    new_part: bool = False  # start again with another molecule on the line


@dataclass
class Mechanism:
    steps: list[Step] = field(default_factory=list)
    title: str = ""
    show_lone_pairs: str = "arrows"
    lone_pair_style: str = "none"
    show_title: bool = False
    show_step_names: bool = False
    compounds: dict[str, str] = field(default_factory=dict)  # number -> plain SMILES


# --------------------------------------------------------------------------
# JSON -> data classes


def load(path) -> Mechanism:
    try:
        with open(path, encoding="utf-8-sig") as handle:
            data = json.load(handle)
    except OSError as exc:
        raise FormatError(f"Cannot read {path}: {exc.strerror}") from exc
    except json.JSONDecodeError as exc:
        raise FormatError(
            f"Invalid JSON at line {exc.lineno}, column {exc.colno}: {exc.msg}"
        ) from exc
    except UnicodeDecodeError as exc:
        raise FormatError(f"{path} is not UTF-8 text") from exc
    return from_dict(data)


def from_dict(data) -> Mechanism:
    errors: list[str] = []
    if not isinstance(data, dict):
        raise FormatError("The top level must be a JSON object with a 'steps' list")
    allowed = {"title", "steps", "show_lone_pairs", "lone_pair_style", "compounds"}
    _unknown_keys(data, allowed | {"show_title", "show_step_names"}, "Top level", errors)
    title = _text(data, "title", "Top level", errors)
    pairs = data.get("show_lone_pairs", "arrows")
    if pairs not in LONE_PAIR_OPTIONS:
        errors.append(
            f"Top level: 'show_lone_pairs' must be one of {', '.join(LONE_PAIR_OPTIONS)}, "
            f"got {pairs!r}"
        )
    # Asking for all lone pairs is asking to see them.
    style = data.get("lone_pair_style", "lines" if pairs == "all" else "none")
    if style not in LONE_PAIR_STYLES:
        errors.append(
            f"Top level: 'lone_pair_style' must be one of {', '.join(LONE_PAIR_STYLES)}, got {style!r}"
        )
    shown = {}
    for key in ("show_title", "show_step_names"):
        shown[key] = data.get(key, False)
        if not isinstance(shown[key], bool):
            errors.append(f"Top level: '{key}' must be true or false, got {shown[key]!r}")
    compounds = data.get("compounds", {})
    if not isinstance(compounds, dict) or not all(
        number.strip() and isinstance(smiles, str) and smiles.strip()
        for number, smiles in compounds.items()
    ):
        errors.append(
            "Top level: 'compounds' must map each number to a SMILES, e.g. {\"1\": \"CC=O\"}"
        )
    raw_steps = data.get("steps")
    steps = []
    if not isinstance(raw_steps, list) or not raw_steps:
        errors.append("Top level: 'steps' must be a non-empty list")
    else:
        for number, raw in enumerate(raw_steps, 1):
            steps.append(_step(raw, f"Step {number}", errors))
    if errors:
        raise FormatError(errors)
    return Mechanism(steps, title, pairs, style, compounds=compounds, **shown)


def _step(raw, where, errors):
    if not isinstance(raw, dict):
        errors.append(f"{where}: must be an object")
        return None
    _unknown_keys(
        raw, {"label", "type", "reactants", "arrows", "products", "conditions", "new_part"}, where, errors
    )
    kind = raw.get("type", "forward")
    if kind not in STEP_TYPES:
        errors.append(f"{where}: 'type' must be one of {', '.join(STEP_TYPES)}, got {kind!r}")
    sides = {}
    for side in ("reactants", "products"):
        value = raw.get(side)
        if (
            not isinstance(value, list)
            or not value
            or not all(isinstance(s, str) and s.strip() for s in value)
        ):
            errors.append(f"{where}: '{side}' must be a non-empty list of SMILES strings")
            value = []
        sides[side] = value
    arrows = []
    raw_arrows = raw.get("arrows")
    if not isinstance(raw_arrows, list) or not raw_arrows:
        errors.append(f"{where}: 'arrows' must be a non-empty list")
    else:
        for number, item in enumerate(raw_arrows, 1):
            arrow = _arrow(item, f"{where}, arrow {number}", errors)
            if arrow:
                arrows.append(arrow)
    new_part = raw.get("new_part", False)
    if not isinstance(new_part, bool):
        errors.append(f"{where}: 'new_part' must be true or false, got {new_part!r}")
    conditions = raw.get("conditions", {})
    if not isinstance(conditions, dict):
        errors.append(f"{where}: 'conditions' must be an object with 'above' and/or 'below'")
        conditions = {}
    _unknown_keys(conditions, {"above", "below"}, f"{where}, conditions", errors)
    return Step(
        sides["reactants"],
        sides["products"],
        arrows,
        kind,
        _text(raw, "label", where, errors),
        _text(conditions, "above", f"{where}, conditions", errors),
        _text(conditions, "below", f"{where}, conditions", errors),
        new_part,
    )


def _arrow(raw, where, errors):
    if not isinstance(raw, dict):
        errors.append(f"{where}: must be an object with 'from' and 'to'")
        return None
    before = len(errors)
    _unknown_keys(raw, {"from", "to", "electrons"}, where, errors)
    source = _endpoint(raw.get("from"), "from", SOURCE_KINDS, where, errors)
    target = _endpoint(raw.get("to"), "to", TARGET_KINDS, where, errors)
    electrons = raw.get("electrons", 2)
    if isinstance(electrons, bool) or electrons not in (1, 2):
        errors.append(f"{where}: 'electrons' must be 1 or 2, got {electrons!r}")
    elif source and source[0] == "radical" and electrons != 1:
        errors.append(f"{where}: a 'radical' source needs \"electrons\": 1")
    if len(errors) > before:
        return None
    return Arrow(*source, *target, int(electrons))


def _endpoint(raw, name, kinds, where, errors):
    if not isinstance(raw, dict) or len(raw) != 1 or next(iter(raw)) not in kinds:
        errors.append(
            f"{where}: '{name}' must be an object with exactly one of {', '.join(kinds)}; "
            f"got {json.dumps(raw)}"
        )
        return None
    kind, value = next(iter(raw.items()))
    atoms = [value] if kinds[kind] == 1 else value
    if (
        not isinstance(atoms, list)
        or len(atoms) != kinds[kind]
        or not all(type(a) is int and a > 0 for a in atoms)
        or len(set(atoms)) != len(atoms)
    ):
        wanted = "one map number" if kinds[kind] == 1 else "a list of two different map numbers"
        errors.append(f"{where}: '{kind}' needs {wanted}, got {json.dumps(value)}")
        return None
    return kind, tuple(atoms)


def _text(raw, key, where, errors):
    value = raw.get(key, "")
    if not isinstance(value, str):
        errors.append(f"{where}: '{key}' must be text, got {value!r}")
        return ""
    return value


def _unknown_keys(raw, allowed, where, errors):
    for key in raw:
        if key not in allowed:
            errors.append(
                f"{where}: unknown field {key!r} (allowed: {', '.join(sorted(allowed))})"
            )


# --------------------------------------------------------------------------
# SMILES -> molecules


def parse_species(smiles: str) -> Chem.Mol:
    """Parse one species, keeping mapped hydrogens and the bonds as written.

    RDKit is not allowed to sanitize fully here: that would re-perceive
    aromaticity and could move the double bonds of a Kekulé ring to positions
    the arrows do not refer to. Only lowercase input is kekulized.
    """
    params = Chem.SmilesParserParams()
    params.removeHs = False
    params.sanitize = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles, params)
        if mol is None:
            raise FormatError(f"invalid SMILES {smiles!r}")
        if mol.GetNumAtoms() == 0:
            raise FormatError("empty SMILES")
        problems = []
        maps = [a.GetAtomMapNum() for a in mol.GetAtoms()]
        for atom in mol.GetAtoms():
            if not atom.GetAtomMapNum():
                problems.append(
                    f"{atom.GetSymbol()} atom at position {atom.GetIdx() + 1} of {smiles!r} "
                    f"has no map number"
                )
            if atom.GetAtomicNum() == 0:
                problems.append(f"placeholder atom in {smiles!r}: use a real group such as CH3")
        for number in sorted({m for m in maps if m and maps.count(m) > 1}):
            problems.append(f"map number {number} is used more than once in {smiles!r}")
        if len(Chem.GetMolFrags(mol)) > 1:
            problems.append(f"{smiles!r} contains several molecules; use one list entry for each")
        try:
            Chem.SanitizeMol(
                mol,
                Chem.SanitizeFlags.SANITIZE_SYMMRINGS | Chem.SanitizeFlags.SANITIZE_KEKULIZE,
            )
        except Exception:
            problems.append(f"{smiles!r} has an aromatic ring without a Kekulé form")
        else:
            for bond in mol.GetBonds():
                if bond.GetBondTypeAsDouble() not in (1.0, 2.0, 3.0) or bond.GetBondType() in (
                    Chem.BondType.DATIVE,
                ):
                    problems.append(f"unsupported bond type {bond.GetBondType()} in {smiles!r}")
        if problems:
            raise FormatError(problems)
        mol.UpdatePropertyCache(strict=False)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return mol

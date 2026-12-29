"""Electron bookkeeping: apply the arrows and compare with the stated products."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field

from rdkit import Chem, rdBase

from model import Arrow, FormatError, Mechanism, Step, parse_species

PT = Chem.GetPeriodicTable()


@dataclass
class Report:
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def ok(self):
        return not self.errors


# --------------------------------------------------------------------------
# Electron state


@dataclass
class State:
    """Atoms and bonds of one side of a step, keyed by map number."""

    element: dict[int, int]
    hydrogens: dict[int, int]
    nonbonding: dict[int, float]
    bonds: dict[frozenset, float]

    @classmethod
    def from_mols(cls, mols):
        state = cls({}, {}, {}, {})
        for mol in mols:
            for bond in mol.GetBonds():
                key = frozenset((bond.GetBeginAtom().GetAtomMapNum(), bond.GetEndAtom().GetAtomMapNum()))
                state.bonds[key] = bond.GetBondTypeAsDouble()
            for atom in mol.GetAtoms():
                a = atom.GetAtomMapNum()
                state.element[a] = atom.GetAtomicNum()
                state.hydrogens[a] = atom.GetNumExplicitHs()
                orders = sum(b.GetBondTypeAsDouble() for b in atom.GetBonds())
                state.nonbonding[a] = (
                    PT.GetNOuterElecs(atom.GetAtomicNum())
                    - atom.GetFormalCharge()
                    - orders
                    - atom.GetNumExplicitHs()
                )
        return state

    def copy(self):
        return State(
            dict(self.element), dict(self.hydrogens), dict(self.nonbonding), dict(self.bonds)
        )

    def name(self, a):
        return f"{PT.GetElementSymbol(self.element[a])}{a}" if a in self.element else f"atom {a}"

    def bond_name(self, pair):
        a, b = sorted(pair)
        return f"{self.name(a)}-{self.name(b)}"

    def orders(self, a):
        return sum(order for key, order in self.bonds.items() if a in key)

    def charge(self, a):
        return (
            PT.GetNOuterElecs(self.element[a])
            - self.nonbonding[a]
            - self.orders(a)
            - self.hydrogens[a]
        )

    def electrons(self, a):
        """Electrons in the valence shell, bonding pairs counted fully."""
        return self.nonbonding[a] + 2 * (self.orders(a) + self.hydrogens[a])

    def maximum(self, a):
        z = self.element[a]
        return 2 if z <= 2 else 8 if z <= 10 else None

    def total_charge(self):
        return sum(self.charge(a) for a in self.element)

    def smiles(self):
        """Sorted canonical SMILES of the molecules, without stereochemistry."""
        return sorted(Chem.MolToSmiles(self.build(), isomericSmiles=True).split("."))

    def build(self):
        mol = Chem.RWMol()
        index = {}
        for a in self.element:
            atom = Chem.Atom(self.element[a])
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(self.hydrogens[a])
            atom.SetFormalCharge(int(self.charge(a)))
            atom.SetNumRadicalElectrons(int(self.nonbonding[a]) % 2)
            atom.SetAtomMapNum(a)
            index[a] = mol.AddAtom(atom)
        types = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
        for key, order in self.bonds.items():
            a, b = key
            mol.AddBond(index[a], index[b], types[int(order)])
        with rdBase.BlockLogs():
            Chem.SanitizeMol(
                mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_CLEANUP
            )
        return mol.GetMol()


def _number(value):
    return str(int(value)) if value == int(value) else str(value)


def _signed(value):
    return "0" if value == 0 else f"{int(value):+d}"


# --------------------------------------------------------------------------
# Public entry point


def validate(mechanism: Mechanism) -> Report:
    report = Report()
    memory = _Memory()
    deficient = set()  # atoms already warned about, until they recover
    for number, step in enumerate(mechanism.steps, 1):
        where = f"Step {number}"
        reactants = _parse_side(step.reactants, "reactant", where, report)
        products = _parse_side(step.products, "product", where, report)
        if reactants is not None:
            memory.check(reactants, where, report)
        if reactants is not None and products is not None:
            _check_step(step, reactants, products, deficient, where, report)
            _check_stereo(reactants, products, where, report)
        for mols in (reactants, products):
            if mols is not None:
                memory.remember(mols, number)
    report.errors += match_compounds(mechanism)[1]
    return report


def _parse_side(smiles_list, role, where, report):
    mols, owner, ok = [], {}, True
    for number, smiles in enumerate(smiles_list, 1):
        try:
            mol = parse_species(smiles)
        except FormatError as exc:
            report.errors += [f"{where}, {role} {number}: {e}" for e in exc.errors]
            ok = False
            continue
        for atom in mol.GetAtoms():
            a = atom.GetAtomMapNum()
            if a in owner:
                report.errors.append(
                    f"{where}, {role} {number}: map number {a} is already used in "
                    f"{role} {owner[a]}; map numbers must be unique within a step"
                )
                ok = False
        for atom in mol.GetAtoms():
            owner.setdefault(atom.GetAtomMapNum(), number)
        mols.append(mol)
    return mols if ok else None


# --------------------------------------------------------------------------
# Compound numbers


def _plain(mol, stereo):
    """Canonical SMILES without map numbers; drawn hydrogens become counts."""
    mol = Chem.Mol(mol)
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    try:
        with rdBase.BlockLogs():
            if not stereo:
                Chem.RemoveStereochemistry(mol)
            flags = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_CLEANUP
            Chem.SanitizeMol(mol, flags)
            return Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=stereo)
    except Exception:
        return None


def match_compounds(mechanism):
    """Return ({species as written: compound number}, errors)."""
    if not mechanism.compounds:
        return {}, []
    species, names, errors, used = {}, {}, [], {}
    for step in mechanism.steps:
        for smiles in step.reactants + step.products:
            try:
                species[smiles] = parse_species(smiles)
            except FormatError:
                pass  # reported with its step
    for number, smiles in mechanism.compounds.items():
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            errors.append(f"Compound {number}: invalid SMILES {smiles!r}")
            continue
        # Stereochemistry only counts if the number's SMILES states it.
        stereo = Chem.MolToSmiles(mol) != Chem.MolToSmiles(mol, isomericSmiles=False)
        wanted = _plain(mol, stereo)
        found = [text for text, m in species.items() if _plain(m, stereo) == wanted]
        if not found:
            errors.append(
                f"Compound {number}: {smiles!r} does not occur in any step.\n"
                f"  Write it without map numbers, with the same charges as in the step."
            )
        for text in found:
            if used.setdefault(text, number) != number:
                errors.append(f"Compounds {used[text]} and {number} are the same molecule {smiles!r}")
                break
            names[text] = number
    return names, errors


# --------------------------------------------------------------------------
# One step


def _check_step(step: Step, reactants, products, deficient, where, report):
    start = State.from_mols(reactants)
    stated = State.from_mols(products)
    sound = _check_shells(start, deficient, f"{where}, reactants", report)
    sound &= _check_shells(stated, deficient, f"{where}, products", report)
    balanced = _check_balance(start, stated, where, report)

    before = len(report.errors)
    for number, arrow in enumerate(step.arrows, 1):
        _check_arrow(arrow, start, f"{where}, arrow {number}", report)
    if len(report.errors) > before:
        return
    if not _check_supply(step.arrows, start, where, report):
        return
    result = apply_arrows(start, step.arrows)
    if not _check_result(step, start, result, where, report):
        return
    if step.type == "resonance" and set(start.bonds) != set(result.bonds):
        changed = set(start.bonds) ^ set(result.bonds)
        report.errors.append(
            f"{where}: a resonance step must not make or break sigma bonds, but the arrows "
            f"change {', '.join(sorted(map(start.bond_name, changed)))}.\n"
            f"  Use type 'forward' or 'equilibrium' if this is a reaction."
        )
    if sound:
        _compare(result, stated, balanced, where, report)


def _check_shells(state, deficient, where, report):
    ok = True
    for a in state.element:
        electrons, maximum = state.electrons(a), state.maximum(a)
        if state.nonbonding[a] < 0:
            ok = False
            report.errors.append(
                f"{where}: {state.name(a)} has more bonds than its electrons and charge "
                f"{_signed(state.charge(a))} allow"
            )
        elif maximum and electrons > maximum:
            ok = False
            report.errors.append(
                f"{where}: {state.name(a)} has {_number(electrons)} electrons (maximum {maximum}).\n"
                f"  Check the bonds, hydrogen count and charge written for this atom."
            )
        elif 5 <= state.element[a] <= 9 and electrons < 6:
            if a not in deficient:
                deficient.add(a)
                report.warnings.append(
                    f"{where}: {state.name(a)} has only {_number(electrons)} valence electrons"
                )
            continue
        deficient.discard(a)
    return ok


def _check_balance(start, stated, where, report):
    before = len(report.errors)
    missing = sorted(set(start.element) - set(stated.element))
    extra = sorted(set(stated.element) - set(start.element))
    if missing:
        report.errors.append(
            f"{where}: {', '.join(map(start.name, missing))} in the reactants but not in the "
            f"products.\n  Every reactant atom must appear in the products, including by-products."
        )
    if extra:
        report.errors.append(
            f"{where}: {', '.join(map(stated.name, extra))} in the products but not in the reactants"
        )
    for a in sorted(set(start.element) & set(stated.element)):
        if start.element[a] != stated.element[a]:
            report.errors.append(
                f"{where}: map number {a} is {start.name(a)} in the reactants but "
                f"{stated.name(a)} in the products"
            )
        elif start.hydrogens[a] != stated.hydrogens[a]:
            report.errors.append(
                f"{where}: {start.name(a)} has {start.hydrogens[a]} attached H in the reactants "
                f"but {stated.hydrogens[a]} in the products.\n"
                f"  A hydrogen that moves must be its own mapped atom, e.g. [H:9], on both sides."
            )
    if start.total_charge() != stated.total_charge():
        report.errors.append(
            f"{where}: total charge is {_signed(start.total_charge())} in the reactants but "
            f"{_signed(stated.total_charge())} in the products"
        )
    return len(report.errors) == before


def _check_arrow(arrow: Arrow, state: State, where, report):
    unknown = [a for a in dict.fromkeys(arrow.source + arrow.target) if a not in state.element]
    if unknown:
        report.errors.append(
            f"{where}: atom{'s' if len(unknown) > 1 else ''} "
            f"{', '.join(map(str, unknown))} not found in the reactants of this step"
        )
        return
    source, target = frozenset(arrow.source), frozenset(arrow.target)
    errors = []
    if arrow.source_kind == "bond" and source not in state.bonds:
        errors.append(f"there is no bond {state.bond_name(source)} to take electrons from")
    if arrow.target_kind == "bond" and target not in state.bonds:
        errors.append(
            f"'bond' target {state.bond_name(target)} does not exist; "
            f"use 'new_bond' to form a bond"
        )
    if arrow.target_kind == "new_bond" and target in state.bonds:
        errors.append(
            f"'new_bond' target {state.bond_name(target)} already exists "
            f"(order {_number(state.bonds[target])}); use 'bond' to raise its order"
        )
    if arrow.source_kind in ("lone_pair", "radical"):
        a = arrow.source[0]
        what = arrow.source_kind.replace("_", " ")
        if arrow.target_kind == "atom":
            errors.append(
                f"a {what} cannot move to an atom; the target must be a bond or new_bond "
                f"that contains {state.name(a)}"
            )
        elif a not in target:
            errors.append(
                f"the {what} is on {state.name(a)}, which is not part of the target bond "
                f"{state.bond_name(target)}"
            )
        available = state.nonbonding[a]
        if arrow.source_kind == "lone_pair" and available < 2:
            errors.append(
                f"{state.name(a)} has no lone pair ({_number(available)} nonbonding electrons, "
                f"needs 2)"
            )
        if arrow.source_kind == "radical" and (
            available < 1 or (available % 2 == 0 and state.electrons(a) >= (state.maximum(a) or 8))
        ):
            errors.append(
                f"{state.name(a)} has no unpaired electron "
                f"({_number(available)} nonbonding electrons)"
            )
    elif arrow.target_kind == "atom":
        if arrow.target[0] not in source:
            errors.append(
                f"the source bond {state.bond_name(source)} does not contain the target atom "
                f"{state.name(arrow.target[0])}"
            )
    elif source == target:
        errors.append(f"source and target are the same bond {state.bond_name(source)}")
    elif not source & target:
        errors.append(
            f"source bond {state.bond_name(source)} and target bond {state.bond_name(target)} "
            f"share no atom"
        )
    report.errors += [f"{where}: {e}" for e in errors]


def _check_supply(arrows, state, where, report):
    """Several arrows may leave the same place; together they need enough electrons."""
    demand, users = Counter(), {}
    for number, arrow in enumerate(arrows, 1):
        key = frozenset(arrow.source)
        demand[key] += arrow.electrons
        users.setdefault(key, []).append(str(number))
    ok = True
    for key, needed in demand.items():
        if len(key) == 1:
            (a,) = key
            available, what = state.nonbonding[a], f"{state.name(a)} has"
            kind = "nonbonding electrons"
        else:
            available, what = 2 * state.bonds[key], f"bond {state.bond_name(key)} has"
            kind = "electrons"
        if needed > available:
            ok = False
            report.errors.append(
                f"{where}, arrow {' and '.join(users[key])}: {needed} electrons are taken, but "
                f"{what} only {_number(available)} {kind}"
            )
    return ok


def apply_arrows(start: State, arrows) -> State:
    state = start.copy()
    for arrow in arrows:
        n = arrow.electrons
        if arrow.source_kind == "bond":
            state.bonds[frozenset(arrow.source)] -= n / 2
        else:
            state.nonbonding[arrow.source[0]] -= n
        if arrow.target_kind == "atom":
            state.nonbonding[arrow.target[0]] += n
        else:
            key = frozenset(arrow.target)
            state.bonds[key] = state.bonds.get(key, 0) + n / 2
    state.bonds = {key: order for key, order in state.bonds.items() if order != 0}
    return state


def _check_result(step, start, result, where, report):
    before = len(report.errors)

    def blame(test):
        numbers = [str(i) for i, arrow in enumerate(step.arrows, 1) if test(arrow)]
        return f"{where}, arrow {' and '.join(numbers)}" if numbers else where

    for key, order in result.bonds.items():
        if order != int(order):
            label = blame(lambda r: key in (frozenset(r.source), frozenset(r.target)))
            report.errors.append(
                f"{label}: bond {result.bond_name(key)} would have order {_number(order)}.\n"
                f"  Likely cause: a fishhook arrow without its partner. One-electron arrows "
                f"must add up to whole bonds."
            )
        elif order > 3:
            label = blame(lambda r: key == frozenset(r.target))
            report.errors.append(
                f"{label}: bond {result.bond_name(key)} would have order {_number(order)} (maximum 3)"
            )
    for a in result.element:
        maximum, electrons = result.maximum(a), result.electrons(a)
        if not maximum or electrons <= maximum or start.electrons(a) > maximum:
            continue

        def adds(r):
            return a in r.target and a not in r.source

        gained = [k for k in result.bonds if a in k and result.bonds[k] > start.bonds.get(k, 0)]
        text = (
            f"{blame(adds)}: atom {result.name(a)} would have {_number(electrons)} electrons "
            f"(maximum {maximum})."
        )
        lost = [k for k in start.bonds if a in k and result.bonds.get(k, 0) < start.bonds[k]]
        if gained and not lost:
            text += (
                f"\n  Likely cause: a bond to {result.name(a)} is formed but "
                f"no bond to it is broken."
            )
        report.errors.append(text)
    return len(report.errors) == before


def _compare(result, stated, balanced, where, report):
    try:
        actual = result.smiles()
    except Exception as exc:
        report.errors.append(f"{where}: the arrows give an impossible structure: {exc}")
        return
    try:
        expected = stated.smiles()
    except Exception as exc:
        report.errors.append(f"{where}: the stated products are impossible: {exc}")
        return
    if actual == expected:
        return
    only_actual = list((Counter(actual) - Counter(expected)).elements())
    only_expected = list((Counter(expected) - Counter(actual)).elements())
    lines = [
        f"{where}: the arrows do not give the stated products.",
        f"  Stated in 'products':  {' + '.join(only_expected) or '(nothing else)'}",
        f"  Result of the arrows:  {' + '.join(only_actual) or '(nothing else)'}",
    ]
    if balanced:
        for a in sorted(result.element):
            if result.charge(a) != stated.charge(a):
                lines.append(
                    f"  {result.name(a)}: charge {_signed(result.charge(a))} from the arrows, "
                    f"{_signed(stated.charge(a))} stated"
                )
        for key in sorted(set(result.bonds) | set(stated.bonds), key=sorted):
            got, want = result.bonds.get(key, 0), stated.bonds.get(key, 0)
            if got != want:
                lines.append(
                    f"  Bond {result.bond_name(key)}: order {_number(got)} from the arrows, "
                    f"{_number(want)} stated"
                )
    report.errors.append("\n".join(lines))


# --------------------------------------------------------------------------
# Stereochemistry (warnings only)


def _stereo(mols):
    found = {}
    for mol in mols:
        for atom in mol.GetAtoms():
            if atom.HasProp("_CIPCode"):
                key = f"stereocentre {atom.GetSymbol()}{atom.GetAtomMapNum()}"
                found[key] = atom.GetProp("_CIPCode")
        for bond in mol.GetBonds():
            if bond.GetStereo() > Chem.BondStereo.STEREOANY:
                ends = sorted((bond.GetBeginAtom(), bond.GetEndAtom()), key=lambda x: x.GetAtomMapNum())
                name = "-".join(f"{x.GetSymbol()}{x.GetAtomMapNum()}" for x in ends)
                found[f"double bond {name}"] = bond.GetStereo().name[-1]
    return found


def _check_stereo(reactants, products, where, report):
    old, new = _stereo(reactants), _stereo(products)
    for key in sorted(set(old) | set(new)):
        if old.get(key) == new.get(key):
            continue
        if key not in old:
            change = f"appears ({new[key]})"
        elif key not in new:
            change = f"disappears (was {old[key]})"
        else:
            change = f"changes from {old[key]} to {new[key]}"
        report.warnings.append(
            f"{where}: {key} {change}. The arrows cannot prove stereochemistry; check it yourself."
        )


# --------------------------------------------------------------------------
# Continuity between steps


class _Memory:
    """Last known form of every atom.

    Two forms match when they are the same molecule after mapped hydrogens
    have been folded into the hydrogen count. This lets a later step give a
    map number to a hydrogen that was only a count before ([CH3:4] becomes
    [H:9][CH2:4]), while a hydrogen that changes its atom is still an error.
    """

    def __init__(self):
        self.form = {}  # map number -> (step number, folded SMILES, explicit H, hidden H)
        self.host = {}  # mapped hydrogen -> atom it is bonded to
        self.symbol = {}

    @staticmethod
    def _fold(mol):
        state = State.from_mols([mol])
        explicit = {}
        for a, z in list(state.element.items()):
            keys = [k for k in state.bonds if a in k]
            if z != 1 or len(keys) != 1:
                continue
            (host,) = keys[0] - {a}
            if state.element[host] == 1:
                continue
            explicit.setdefault(host, set()).add(a)
        hidden = dict(state.hydrogens)
        for host, atoms in explicit.items():
            for a in atoms:
                del state.element[a], state.hydrogens[a], state.nonbonding[a]
                del state.bonds[frozenset((a, host))]
                state.hydrogens[host] += 1
        try:
            smiles = state.smiles()[0]
        except Exception:
            smiles = None  # reported elsewhere as an impossible structure
        return smiles, explicit, hidden

    def remember(self, mols, step):
        for mol in mols:
            smiles, explicit, hidden = self._fold(mol)
            for atom in mol.GetAtoms():
                a = atom.GetAtomMapNum()
                self.symbol[a] = f"{atom.GetSymbol()}{a}"
                self.form[a] = (step, smiles, Chem.MolToSmiles(mol), explicit, hidden)
                self.host.pop(a, None)
            for host, atoms in explicit.items():
                for a in atoms:
                    self.host[a] = host

    def check(self, mols, where, report):
        for number, mol in enumerate(mols, 1):
            maps = [atom.GetAtomMapNum() for atom in mol.GetAtoms()]
            known = [a for a in maps if a in self.form]
            if not known:
                continue
            smiles, explicit, _ = self._fold(mol)
            if smiles is None or any(self.form[a][1] is None for a in known):
                continue
            label = f"{where}, reactant {number}"
            wrong = [a for a in known if a not in self.host and self.form[a][1] != smiles]
            if wrong:
                step, _, last, *_ = self.form[wrong[0]]
                report.errors.append(
                    f"{label}: {', '.join(self.symbol[a] for a in wrong)} "
                    f"changed since step {step}.\n"
                    f"  Last known form: {last}\n"
                    f"  Used here:       {Chem.MolToSmiles(mol)}\n"
                    f"  Carry the species over unchanged, or use new map numbers for a new molecule."
                )
                continue
            here = {a: host for host, atoms in explicit.items() for a in atoms}
            for a in sorted(x for x in known if x in self.host):
                if here.get(a) != self.host[a]:
                    now = f"on {self._name(mol, here[a])}" if a in here else "not bonded to it"
                    report.errors.append(
                        f"{label}: H{a} was last on {self.symbol[self.host[a]]} "
                        f"(step {self.form[a][0]}) but is {now} here"
                    )
            for host, atoms in explicit.items():
                if host not in self.form:
                    continue
                _, _, last, old_explicit, old_hidden = self.form[host]
                fresh = atoms - old_explicit.get(host, set())
                if len(fresh) > old_hidden.get(host, 0):
                    names = ", ".join(f"H{a}" for a in sorted(fresh))
                    report.errors.append(
                        f"{label}: {names} on {self.symbol[host]} replaces a hydrogen that "
                        f"already has a map number.\n  Last known form: {last}"
                    )

    @staticmethod
    def _name(mol, number):
        for atom in mol.GetAtoms():
            if atom.GetAtomMapNum() == number:
                return f"{atom.GetSymbol()}{number}"
        return f"atom {number}"

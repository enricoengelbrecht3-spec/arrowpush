"""Condensed formulas for the small molecules above and below a reaction arrow.

EtO-, H-OEt, Et3N and H2SO4 instead of skeletal drawings. Atoms that take part in a
curved arrow are never hidden inside a formula.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field

from rdkit import Chem, rdBase

HETERO = {5, 7, 8, 14, 15, 16}
HALOGENS = {9, 17, 35, 53}

# Groups on a heteroatom; the attached atom has map number 1.
_GROUPS = {
    "Me": "[CH3:1]", "Et": "C[CH2:1]", "Pr": "CC[CH2:1]", "iPr": "C[CH:1]C", "Bu": "CCC[CH2:1]",
    "tBu": "C[C:1](C)C", "Ph": "c1cc[c:1]cc1", "Bn": "c1ccccc1[CH2:1]", "Ac": "C[C:1]=O",
    "Bz": "c1ccccc1[C:1]=O", "Ts": "Cc1ccc(cc1)[S:1](=O)=O", "Ms": "C[S:1](=O)=O",
    "Tf": "FC(F)(F)[S:1](=O)=O", "SO3H": "O[S:1](=O)=O",
}  # fmt: skip
_FORMULAS = {
    "H2SO4": "OS(=O)(=O)O", "HSO4": "OS(=O)(=O)[O-]", "SO4": "[O-]S(=O)(=O)[O-]",
    "H3PO4": "OP(=O)(O)O", "H2PO4": "OP(=O)(O)[O-]", "HNO3": "O[N+](=O)[O-]", "NO3": "[O-][N+](=O)[O-]",
    "H2CO3": "OC(=O)O", "HCO3": "OC(=O)[O-]", "CO3": "[O-]C(=O)[O-]", "CO2": "O=C=O", "SO2": "O=S=O",
    "SO3": "O=S(=O)=O", "N2": "N#N", "HCN": "C#N", "BF3": "FB(F)F", "BF4": "F[B-](F)(F)F",
    "AlCl3": "Cl[Al](Cl)Cl", "AlCl4": "Cl[Al-](Cl)(Cl)Cl", "FeBr3": "Br[Fe](Br)Br",
    "FeBr4": "Br[Fe-](Br)(Br)Br",
}  # fmt: skip


def _table(entries):
    return {Chem.CanonSmiles(smiles): name for name, smiles in entries.items()}


with rdBase.BlockLogs():
    GROUPS, FORMULAS = _table(_GROUPS), _table(_FORMULAS)


@dataclass
class Condensed:
    """What a drawing of the molecule leaves out."""

    hidden: set[int] = field(default_factory=set)  # atoms inside the label of `core`
    core: int = 0
    groups: list[tuple[str, int]] = field(default_factory=list)  # (name, count) next to `core`
    formula: str = ""  # replaces the whole molecule
    absorbed: dict[int, int] = field(default_factory=dict)  # hydrogen -> the atom that counts it


def _maps(mol):
    return {a.GetAtomMapNum(): a for a in mol.GetAtoms()}


def _canonical(mol, keep, attached=0):
    """SMILES of some atoms of `mol`; only `attached` keeps a map number."""
    part = Chem.RWMol(mol)
    for atom in reversed(list(part.GetAtoms())):
        if atom.GetAtomMapNum() not in keep:
            part.RemoveAtom(atom.GetIdx())
    for atom in part.GetAtoms():
        atom.SetAtomMapNum(int(atom.GetAtomMapNum() == attached))
    try:
        with rdBase.BlockLogs():
            Chem.SanitizeMol(part)
            Chem.RemoveStereochemistry(part)
            text = Chem.MolToSmiles(Chem.RemoveHs(part))
            return text if attached else Chem.CanonSmiles(text)
    except Exception:
        return ""


def _branch(atoms, start, core):
    """Atoms on the `start` side of the bond core-start; empty if it is in a ring."""
    seen, todo = {start}, [start]
    while todo:
        current = todo.pop()
        for near in atoms[current].GetNeighbors():
            m = near.GetAtomMapNum()
            if m == core and current != start:
                return set()
            if m != core and m not in seen:
                seen.add(m)
                todo.append(m)
    return seen


def condense(mol, touched):
    """Condense a molecule whose `touched` atoms have curved arrows."""
    atoms = _maps(mol)
    result = Condensed()
    for m, atom in atoms.items():
        if atom.GetAtomicNum() == 1 and m not in touched and atom.GetDegree() == 1:
            host = atom.GetNeighbors()[0]
            if host.GetAtomicNum() != 1:
                result.absorbed[m] = host.GetAtomMapNum()
    heavy = {m for m, a in atoms.items() if a.GetAtomicNum() != 1}
    if len(heavy) < 2:
        return result
    if not touched:
        formula = FORMULAS.get(_canonical(mol, set(atoms)))
        if formula:
            charge = Chem.GetFormalCharge(mol)
            result.core = min(heavy, key=lambda m: (atoms[m].GetFormalCharge() != charge, m))
            result.formula = formula
            result.hidden = set(atoms) - {result.core} - set(result.absorbed)
            return result
    best = None
    for core in sorted(heavy):
        if atoms[core].GetAtomicNum() not in HETERO:
            continue
        hidden, names = set(), Counter()
        for near in atoms[core].GetNeighbors():
            start = near.GetAtomMapNum()
            bond = mol.GetBondBetweenAtoms(atoms[core].GetIdx(), near.GetIdx())
            branch = _branch(atoms, start, core)
            if bond.GetBondTypeAsDouble() != 1 or not branch or branch & touched:
                continue
            name = GROUPS.get(_canonical(mol, branch, start))
            if name:
                hidden |= branch
                names[name] += 1
        rest = heavy - hidden
        if not names or len(rest) > 2 or any(atoms[m].GetAtomicNum() not in HETERO | HALOGENS for m in rest):
            continue
        if best is None or len(rest) < best[0]:
            best = (len(rest), core, hidden, sorted(names.items()))
    if best:
        _, result.core, result.hidden, result.groups = best
        result.absorbed = {h: host for h, host in result.absorbed.items() if h not in result.hidden}
    return result


# --------------------------------------------------------------------------
# Condition texts that repeat a drawn molecule

_SHORT = {
    "Me": "CH3", "Et": "C2H5", "iPr": "C3H7", "i-Pr": "C3H7", "Pr": "C3H7", "tBu": "C4H9", "t-Bu": "C4H9",
    "Bu": "C4H9", "Ph": "C6H5", "Bn": "C7H7", "Ac": "C2H3O", "Bz": "C7H5O", "Ts": "C7H7SO2",
    "Ms": "CH3SO2", "Tf": "CF3SO2",
}  # fmt: skip
_CATIONS = {"Li", "Na", "K", "Cs"}
_ANIONS = {"Cl", "Br", "I"}
_TOKEN = re.compile(rf"({'|'.join(sorted(_SHORT, key=len, reverse=True))})|([A-Z][a-z]?)|([(\[])|([)\]])|(\d+)")


def composition(text):
    """Element counts of a formula such as NaOEt or (CH3)2NH; None if it is something else."""
    text = re.sub(r"(?<=[A-Za-z0-9)\]])[+\u2212-]$", "", text.strip())
    stack, last, at = [Counter()], None, 0
    while at < len(text):
        match = _TOKEN.match(text, at)
        if not match:
            return None
        short, element, opening, closing, number = match.groups()
        if number:
            if last is None:
                return None
            for key, count in last.items():
                stack[-1][key] += count * (int(number) - 1)
            last = None
        elif opening:
            stack.append(Counter())
            last = None
        else:
            if closing:
                if len(stack) < 2:
                    return None
                last = stack.pop()
            elif short:
                last = composition(_SHORT[short])
            elif Chem.GetPeriodicTable().GetAtomicNumber(element) > 0:
                last = Counter({element: 1})
            stack[-1].update(last)
        at = match.end()
    return stack[0] if len(stack) == 1 and stack[0] else None


def _same(item, mol):
    try:
        with rdBase.BlockLogs():
            wanted = composition(item)
    except RuntimeError:  # not an element
        return False
    if not wanted:
        return False
    have = Counter()
    for atom in mol.GetAtoms():
        have[atom.GetSymbol()] += 1
        have["H"] += atom.GetNumExplicitHs()
    have = +have
    charge = Chem.GetFormalCharge(mol)
    ions = _CATIONS if charge < 0 else _ANIONS if charge > 0 else set()
    if wanted == have:
        return True
    # A salt also counts: NaOEt repeats EtO-.
    return any(wanted == have + Counter({ion: abs(charge)}) for ion in ions)


_HEAT = {"heat", "heating", "\u0394", "hitze", "w\u00e4rme", "erhitzen", "erw\u00e4rmen"}


def without_repeats(text, mols):
    """Drop the parts of a condition text that only name a molecule drawn at the arrow.

    Heat is written as \u0394T.
    """
    parts = re.split(r"(\s*[,;]\s*)", text)
    parts = ["\u0394T" if part.strip().lower() in _HEAT | {"\u03b4"} else part for part in parts]
    kept = [(parts[i - 1] if i else "", part) for i, part in enumerate(parts)
            if i % 2 == 0 and not any(_same(part, mol) for mol in mols)]  # fmt: skip
    return "".join(separator * (i > 0) + part for i, (separator, part) in enumerate(kept))

import json
import math
import xml.etree.ElementTree as ET
from collections import Counter
from functools import lru_cache

import pytest
from rdkit import Chem

import mechanism as cli
from conftest import MECHANISMS, RADICAL, scene_of
from layout import layout
from model import from_dict, load
from to_cdxml import to_cdxml

each = pytest.mark.parametrize("path", MECHANISMS, ids=lambda p: p.stem)


@lru_cache
def text_of(path):
    return to_cdxml(scene_of(path))


@lru_cache
def tree_of(path):
    return ET.fromstring(text_of(path).encode())


def drawn(molecule):
    """SMILES of a scene molecule, without map numbers."""
    mol = Chem.RWMol()
    index = {}
    for a in molecule.atoms:
        atom = Chem.Atom(a.element)
        atom.SetFormalCharge(a.charge)
        atom.SetNumExplicitHs(a.hydrogens)
        atom.SetNoImplicit(True)
        atom.SetNumRadicalElectrons(a.radical)
        index[a.map] = mol.AddAtom(atom)
    for b in molecule.bonds:
        kind = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}[b.order]
        mol.AddBond(index[b.begin], index[b.end], kind)
    return normal(mol)


def normal(mol):
    mol = Chem.Mol(mol)
    Chem.SanitizeMol(mol)
    Chem.RemoveStereochemistry(mol)  # otherwise RemoveHs keeps the H of C=[OH+]
    # Drawn and counted hydrogens are the same molecule.
    hydrogens = sum(a.GetTotalNumHs() + (a.GetAtomicNum() == 1) for a in mol.GetAtoms())
    charges = sorted((a.GetSymbol(), a.GetFormalCharge()) for a in mol.GetAtoms() if a.GetFormalCharge())
    radicals = sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())
    return Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=False), hydrogens, str(charges), radicals


def read_back(text):
    params = Chem.CDXMLParserParams()
    params.removeHs = False
    return [normal(m) for m in Chem.MolsFromCDXML(text, params)]


@each
def test_rdkit_reads_back_the_same_molecules(path):
    expected = Counter(drawn(m) for m in scene_of(path).molecules)
    assert Counter(read_back(text_of(path))) == expected


@each
def test_curve_count_equals_json(path):
    count = sum(len(s["arrows"]) for s in json.loads(path.read_text(encoding="utf-8"))["steps"])
    curves = list(tree_of(path).iter("curve"))
    assert len(curves) == count
    for curve, arrow in zip(curves, scene_of(path).curved):
        points = [float(v) for v in curve.get("CurvePoints").split()]
        assert len(points) == 12
        assert math.dist(points[8:10], arrow.points[3]) < 0.02
        half = arrow.electrons == 1
        assert (curve.get("ArrowheadHead") in ("HalfLeft", "HalfRight")) == half


@each
def test_ids_are_unique_and_references_resolve(path):
    root = tree_of(path)
    objects = [e for e in root.iter() if e.get("id") and e.tag != "font"]
    ids = [e.get("id") for e in objects]
    assert len(ids) == len(set(ids))
    nodes = {e.get("id") for e in root.iter("n")}
    for bond in root.iter("b"):
        assert {bond.get("B"), bond.get("E")} <= nodes
    for item in root.iter("represent"):
        assert item.get("object") in nodes


@each
def test_reaction_arrows(path):
    arrows = list(tree_of(path).iter("arrow"))
    steps = load(path).steps
    assert len(arrows) == len(steps)
    for arrow, step in zip(arrows, steps):
        ends = arrow.get("ArrowheadHead"), arrow.get("ArrowheadTail")
        assert ends == {
            "forward": ("Full", None), "equilibrium": ("HalfLeft", "HalfLeft"), "resonance": ("Full", "Full"),
        }[step.type]  # fmt: skip


@each
def test_atoms_are_where_the_svg_has_them(path):
    nodes = [tuple(map(float, n.get("p").split())) for n in tree_of(path).iter("n")]
    atoms = [(a.x, a.y) for m in scene_of(path).molecules for a in m.atoms]
    assert len(nodes) == len(atoms)
    single = [len(m.atoms) == 1 for m in scene_of(path).molecules for _ in m.atoms]
    # Lone HO- and H2O are placed by their first letter instead.
    assert all(alone or math.dist(p, q) < 0.02 for p, q, alone in zip(nodes, atoms, single))
    assert all(abs(p[1] - q[1]) < 0.02 for p, q in zip(nodes, atoms))


@each
def test_every_visible_charge_is_stored_and_drawn_once(path):
    root = tree_of(path)
    symbols = Counter(r.get("object") for r in root.iter("represent") if r.get("attribute") == "Charge")
    for node in root.iter("n"):
        text = "".join(node.itertext())
        assert "+" not in text and "-" not in text
        assert symbols[node.get("id")] == bool(node.get("Charge"))
    kinds = {g.get("SymbolType") for g in root.iter("graphic")}
    assert kinds <= {"Plus", "Minus", "Electron"}  # and no lone pairs


@each
def test_labels_are_stored_element_first(path):
    """ChemDraw flips right-aligned labels itself: HO is stored as OH if it has a bond.

    It does not do so for atoms without bonds; there HO- and H2O are written out.
    """
    root = tree_of(path)
    bonded = {b.get(end) for b in root.iter("b") for end in "BE"}
    for node in root.iter("n"):
        text = "".join(node.itertext()).strip()
        label = node.find("t")
        if text and node.get("id") not in bonded:
            assert label.get("LabelAlignment") == "Left"
            if node.get("Element") == "8":
                assert text in ("HO", "H2O")
                # The atom sits at the first letter, as in files saved by ChemDraw.
                offset = float(node.get("p").split()[0]) - float(label.get("p").split()[0])
                assert abs(offset - 3.61) < 0.02
        elif text:
            symbol = Chem.GetPeriodicTable().GetElementSymbol(int(node.get("Element", 6)))
            count = int(node.get("NumHydrogens"))
            assert text == symbol + ("H" if count else "") + (str(count) if count > 1 else "")


@each
def test_fits_on_one_page(path):
    page = tree_of(path).find("page")
    assert (page.get("WidthPages"), page.get("HeightPages")) == ("1", "1")


def test_radical_symbol():
    root = tree_of(RADICAL)
    marked = {n.get("id") for n in root.iter("n") if n.get("Radical") == "Doublet"}
    shown = [r.get("object") for r in root.iter("represent") if r.get("attribute") == "Radical"]
    assert len(shown) == 2 and set(shown) == marked


@pytest.mark.parametrize("tag", ["@", "@@"])
def test_stereochemistry_survives(tag):
    start = f"[CH3:4][C{tag}H:2]([Br:3])[CH2:5][CH3:6]"
    data = {"steps": [{
        "reactants": ["[OH-:1]", start],
        "arrows": [{"from": {"lone_pair": 1}, "to": {"new_bond": [1, 2]}},
                   {"from": {"bond": [2, 3]}, "to": {"atom": 3}}],
        "products": ["[OH:1][CH:2]([CH3:4])[CH2:5][CH3:6]", "[Br-:3]"],
    }]}  # fmt: skip
    found = {Chem.MolToSmiles(m) for m in Chem.MolsFromCDXML(to_cdxml(layout(from_dict(data))))}
    assert Chem.CanonSmiles(f"C[C{tag}H](Br)CC") in found


AMINE = "[CH3:11][CH2:12][NH:13][CH2:14][CH3:15]"  # its H is drawn above or below N


def test_stacked_labels_and_text_escaping():
    data = {"title": "A < B & C", "steps": [{
        "reactants": ["[NH:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1", "[H:7][Cl:8]", AMINE],
        "arrows": [{"from": {"lone_pair": 1}, "to": {"new_bond": [1, 7]}},
                   {"from": {"bond": [7, 8]}, "to": {"atom": 8}}],
        "products": ["[H:7][NH+:1]1[CH2:2][CH2:3][CH2:4][CH2:5][CH2:6]1", "[Cl-:8]", AMINE],
    }]}  # fmt: skip
    scene = layout(from_dict(data))
    assert any(a.label and a.label.side in ("up", "down") for m in scene.molecules for a in m.atoms)
    text = to_cdxml(scene)
    assert "A &lt; B &amp; C" in text
    assert Counter(read_back(text)) == Counter(drawn(m) for m in scene.molecules)


def test_command_line_writes_cdxml_only_on_request(tmp_path):
    source = str(next(p for p in MECHANISMS if p.stem == "sn2"))
    svg, cdxml = tmp_path / "a.svg", tmp_path / "a.cdxml"
    assert cli.main(["render", source, "-o", str(svg)]) == 0
    assert [p.name for p in tmp_path.iterdir()] == ["a.svg"]
    assert cli.main(["render", source, "-o", str(svg), "--cdxml", str(cdxml)]) == 0
    ET.parse(cdxml)

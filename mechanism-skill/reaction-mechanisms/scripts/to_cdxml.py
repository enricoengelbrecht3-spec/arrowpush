"""Write a scene as CDXML for ChemDraw. No chemistry and no layout decisions here.

Attribute names and units follow a file saved by ChemDraw 25 and the CDXML DTD:
arrowhead sizes are hundredths of the line width, and a symbol's BoundingBox is its
centre plus a size point.
"""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from itertools import count

from layout import BOLD, BOND, FONT, LINE, TEXT, text_width

BLACK = "0"
PAGE = (540.0, 720.0)
FACES = {"normal": 0, "sub": 32, "sup": 64}
DISPLAY = {"wedge": "WedgeBegin", "hash": "WedgedHashBegin"}
HEADS = {"full": "Full", "left": "HalfLeft", "right": "HalfRight"}


def _n(value):
    text = f"{value:.2f}".rstrip("0").rstrip(".")
    return "0" if text == "-0" else text


def _xy(*values):
    return " ".join(_n(v) for v in values)


def _is_charge(run):
    return run.style in ("sup", "charge", "circle")


class _Writer:
    def __init__(self, scene):
        self.scene = scene
        self.ids = count(1)
        self.depth = count(1)

    def add(self, parent, tag, **attributes):
        """New element with a unique id; None values are left out."""
        given = {k: str(v) for k, v in attributes.items() if v is not None}
        return ET.SubElement(parent, tag, {"id": str(next(self.ids)), **given})

    def draw(self, parent, tag, **attributes):
        return self.add(parent, tag, Z=next(self.depth), **attributes)

    # --- document

    def document(self):
        scene = self.scene
        root = ET.Element(
            "CDXML",
            {
                "BondLength": _n(BOND), "LineWidth": _n(LINE), "BoldWidth": _n(BOLD),
                "BondSpacing": "18", "HashSpacing": "2.5", "MarginWidth": "1.6",
                "ChainAngle": "120", "LabelFont": "3", "LabelSize": _n(FONT), "LabelFace": "96",
                "CaptionFont": "3", "CaptionSize": _n(FONT), "LabelJustification": "Auto",
                "CaptionJustification": "Left", "FractionalWidths": "yes",
                "InterpretChemically": "yes", "color": BLACK, "bgcolor": "1",
            },
        )  # fmt: skip
        colours = ET.SubElement(root, "colortable")
        for rgb in ((1, 1, 1), (0, 0, 0)):
            ET.SubElement(colours, "color", dict(zip("rgb", map(str, rgb))))
        fonts = ET.SubElement(root, "fonttable")
        ET.SubElement(fonts, "font", id="3", charset="iso-8859-1", name="Arial")
        wide, high = (max(1, math.ceil(v / p)) for v, p in zip((scene.width, scene.height), PAGE))
        page = self.add(
            root, "page", BoundingBox=_xy(0, 0, wide * PAGE[0], high * PAGE[1]),
            WidthPages=wide, HeightPages=high,
        )  # fmt: skip
        for index, molecule in enumerate(scene.molecules):
            self.molecule(page, molecule, index)
        for label in scene.texts:
            self.caption(page, label)
        for arrow in scene.arrows:
            self.reaction_arrow(page, arrow)
        for arrow in scene.curved:
            self.curved_arrow(page, arrow)
        return root

    # --- molecules

    def molecule(self, page, molecule, index):
        fragment = self.draw(page, "fragment")
        nodes, charged = {}, {}
        for atom in molecule.atoms:
            # ChemDraw ignores right alignment on an atom without bonds and starts the
            # label at the atom. HO- and H2O are therefore written out, starting at the H.
            literal = not molecule.bonds and atom.label and atom.label.side == "left"
            x = atom.x
            if literal:
                first = atom.label.runs[0]
                x = first.x + text_width(first.text, first.size) / 2
            if atom.hidden:
                bonded = any(atom.map in (b.begin, b.end) for b in molecule.bonds)
                node, charged[atom.map] = self.condensed(fragment, atom, bonded)
                nodes[atom.map] = node.get("id")
                continue
            node = self.draw(
                fragment, "n", p=_xy(x, atom.y),
                Element=atom.element if atom.element != 6 else None,
                NumHydrogens=atom.hydrogens if atom.label else None,
                Charge=atom.charge or None,
                Radical="Doublet" if atom.radical else None,
            )  # fmt: skip
            nodes[atom.map] = node.get("id")
            if literal:
                self.literal_label(node, atom.label)
            elif atom.label:
                self.atom_label(node, atom.label)
        for bond in molecule.bonds:
            self.draw(
                fragment, "b", B=nodes[bond.begin], E=nodes[bond.end],
                Order=bond.order if bond.order > 1 else None,
                Display=DISPLAY.get(bond.stereo),
                # ChemDraw puts ring double bonds inside by itself if nothing is stated.
                DoublePosition="Center" if bond.order == 2 and bond.placement == "center" else None,
            )  # fmt: skip
        for atom in molecule.atoms:
            for run, box in zip(atom.label.runs, atom.label.boxes) if atom.label else ():
                if _is_charge(run):
                    self.charge(fragment, run, box, charged.get(atom.map, nodes[atom.map]))
        for dots in self.scene.dots:
            if dots.molecule == index:
                self.electrons(fragment, dots, nodes[dots.atom])

    def condensed(self, fragment, atom, bonded):
        """A label such as EtO that stands for several atoms, with these atoms inside.

        Returns the node and the id of the inner atom that has the charge.
        """
        runs = [r for r in atom.label.runs if not _is_charge(r)]
        symbol = atom.label.runs[atom.label.core]
        x = atom.x if bonded else runs[0].x + text_width(runs[0].text[:1], runs[0].size) / 2
        node = self.draw(fragment, "n", p=_xy(x, atom.y), NodeType="Fragment")
        inside = self.add(node, "fragment")
        ids, charge = {}, None
        for a in (atom, *atom.hidden):
            ids[a.map] = self.add(
                inside, "n", p=_xy(a.x, a.y), Element=a.element if a.element != 6 else None,
                NumHydrogens=a.hydrogens, Charge=a.charge or None,
            ).get("id")  # fmt: skip
            if a is atom or a.charge and not atom.charge:
                charge = ids[a.map]
        for bond in atom.hidden_bonds:
            self.add(
                inside, "b", B=ids[bond.begin], E=ids[bond.end], Order=bond.order if bond.order > 1 else None
            )
        if bonded:
            outside = self.add(inside, "n", p=_xy(a.x, a.y), NodeType="ExternalConnectionPoint")
            self.add(inside, "b", B=ids[atom.map], E=outside.get("id"))
        if bonded and symbol is not runs[0]:  # right-aligned: Et3N before a bond to the right
            text = ET.SubElement(
                node, "t", p=_xy(symbol.x + text_width(symbol.text, symbol.size), symbol.y),
                LabelJustification="Right", Justification="Right", LabelAlignment="Right",
            )  # fmt: skip
            self.runs(text, [symbol, *(r for r in runs if r is not symbol)], FONT)
        else:
            self.literal_label(node, atom.label)
        return node, charge

    def runs(self, parent, runs, size, bold=False):
        for run in runs:
            face = FACES.get(run.style, 0) + bold
            piece = ET.SubElement(parent, "s", font="3", size=_n(size), color=BLACK)
            if face:
                piece.set("face", str(face))
            piece.text = run.text.replace("\u2212", "-")

    def literal_label(self, node, label):
        runs = [r for r in label.runs if not _is_charge(r)]
        text = ET.SubElement(
            node, "t", p=_xy(runs[0].x, runs[0].y), LabelJustification="Left", LabelAlignment="Left",
        )  # fmt: skip
        self.runs(text, runs, FONT)

    def atom_label(self, node, label):
        """ChemDraw stores the element first and arranges the hydrogens itself.

        On bonded atoms "HO" is the text "OH" with right alignment, and an H below its atom is
        plain "NH" aligned "Below"; the position belongs to the first line.
        """
        symbol = label.runs[label.core]
        hydrogens = "".join(
            r.text for i, r in enumerate(label.runs)
            if i != label.core and not _is_charge(r)
        )  # fmt: skip
        x, y = symbol.x, symbol.y
        side = label.side if hydrogens else "right"
        if side == "left":
            x += text_width(symbol.text, symbol.size)
        elif side == "up":
            y = next(r.y for r in label.runs if r.text == "H" and r is not symbol)
        justify = "Right" if side == "left" else "Left"
        align = {"left": "Right", "right": "Left", "up": "Above", "down": "Below"}[side]
        text = ET.SubElement(
            node, "t", p=_xy(x, y), LabelJustification=justify, Justification=justify, LabelAlignment=align
        )
        piece = ET.SubElement(text, "s", font="3", size=_n(FONT), color=BLACK, face="96")
        piece.text = symbol.text + hydrogens

    def symbol(self, parent, kind, x, y):
        return self.draw(
            parent, "graphic", BoundingBox=_xy(x, y, x - 7.5, y), GraphicType="Symbol", SymbolType=kind
        )

    def charge(self, fragment, run, box, node):
        """Charges are ChemDraw symbols linked to the atom, which stores the value."""
        if len(run.text) > 1:  # "2+": there is no symbol for multiple charges
            text = self.draw(fragment, "t", p=_xy(run.x, run.y), InterpretChemically="no")
            piece = ET.SubElement(text, "s", font="3", size=_n(run.size), color=BLACK)
            piece.text = run.text.replace("\u2212", "-")
            return
        kind = "Plus" if run.text == "+" else "Minus"
        if run.style == "circle":
            kind = f"Circle{kind}"
        graphic = self.symbol(fragment, kind, (box[0] + box[2]) / 2, (box[1] + box[3]) / 2)
        ET.SubElement(graphic, "represent", attribute="Charge", object=node)

    def electrons(self, fragment, dots, node):
        if len(dots.points) == 2:
            return  # lone pairs are left out of ChemDraw files on purpose
        graphic = self.symbol(fragment, "Electron", *dots.points[0])
        ET.SubElement(graphic, "represent", attribute="Radical", object=node)

    # --- everything else

    def caption(self, page, label):
        text = self.draw(
            page, "t", p=_xy(label.runs[0].x, label.runs[0].y), InterpretChemically="no",
            Justification="Left",
        )  # fmt: skip
        sizes = {"plus": 12, "minus": 12, "title": 12, "number": FONT}
        self.runs(text, label.runs, sizes.get(label.kind, TEXT), label.bold)

    def head_sizes(self, head):
        """Length, centre length and half width in hundredths of the line width."""
        tip, corner, notch = head.points[:3]
        axis = math.dist(tip, notch)
        ux, uy = ((tip[0] - notch[0]) / axis, (tip[1] - notch[1]) / axis)
        dx, dy = tip[0] - corner[0], tip[1] - corner[1]
        length, width = dx * ux + dy * uy, abs(dx * uy - dy * ux)
        return {
            "ArrowheadType": "Solid",
            "HeadSize": round(length / LINE * 100),
            "ArrowheadCenterSize": round(axis / LINE * 100),
            "ArrowheadWidth": round(width / LINE * 100),
        }

    def curved_arrow(self, page, arrow):
        # ChemDraw adds the head beyond the last point of a curve: that point is the notch
        # of the head, not its tip (measured in ChemDraw 25). Straight arrows end at the tip.
        p0, p1, p2, p3 = arrow.shaft
        # Each anchor has its incoming handle before it and its outgoing handle after it.
        self.draw(
            page, "curve", FillType="None",
            ArrowheadHead=HEADS[arrow.head.kind], **self.head_sizes(arrow.head),
            CurvePoints=_xy(*p0, *p0, *p1, *p2, *p3, *p3),
        )  # fmt: skip

    def reaction_arrow(self, page, arrow):
        (x0, y0), (x1, y1) = arrow.start, arrow.end
        cx, cy, length = (x0 + x1) / 2, (y0 + y1) / 2, math.dist(arrow.start, arrow.end)
        extra = {}
        if arrow.kind == "equilibrium":
            spacing = abs(arrow.lines[1][1] - arrow.lines[0][1])
            extra = {"ArrowheadTail": "HalfLeft", "ArrowShaftSpacing": round(spacing / LINE * 100)}
        elif arrow.kind == "resonance":
            extra = {"ArrowheadTail": "Full"}
        ys = [p[1] for head in arrow.heads for p in head.points]
        self.draw(
            page, "arrow", BoundingBox=_xy(x0, min(ys), x1, max(ys)), FillType="None",
            ArrowheadHead=HEADS[arrow.heads[0].kind], **extra, **self.head_sizes(arrow.heads[0]),
            Head3D=_xy(x1, y1, 0), Tail3D=_xy(x0, y0, 0), Center3D=_xy(cx, cy, 0),
            MajorAxisEnd3D=_xy(cx + length, cy, 0), MinorAxisEnd3D=_xy(cx, cy + length, 0),
        )  # fmt: skip


def to_cdxml(scene):
    root = _Writer(scene).document()
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">\n'
        + ET.tostring(root, encoding="unicode")
        + "\n"
    )

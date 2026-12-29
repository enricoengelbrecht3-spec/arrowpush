"""Write a scene as CDXML for ChemDraw. No chemistry and no layout decisions here.

Attribute names and units follow a file saved by ChemDraw 25 and the CDXML DTD:
arrowhead sizes are hundredths of the line width, colour 2 is the first entry of
the colour table, and a symbol's BoundingBox is its centre plus a size point.
"""

from __future__ import annotations

import math
import xml.etree.ElementTree as ET
from itertools import count

from layout import BOLD, BOND, FONT, LINE, TEXT, text_width

ACCENT = (0xC0, 0x16, 0x2C)
BLACK, RED = "0", "4"
PAGE = (540.0, 720.0)
FACES = {"normal": 0, "sub": 32, "sup": 64}
DISPLAY = {"wedge": "WedgeBegin", "hash": "WedgedHashBegin"}
HEADS = {"full": "Full", "left": "HalfLeft", "right": "HalfRight"}


def _n(value):
    text = f"{value:.2f}".rstrip("0").rstrip(".")
    return "0" if text == "-0" else text


def _xy(*values):
    return " ".join(_n(v) for v in values)


class _Writer:
    def __init__(self, scene, mono):
        self.scene = scene
        self.accent = BLACK if mono else RED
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
        for rgb in ((255, 255, 255), (0, 0, 0), ACCENT):
            ET.SubElement(colours, "color", dict(zip("rgb", (_n(v / 255) for v in rgb))))
        fonts = ET.SubElement(root, "fonttable")
        ET.SubElement(fonts, "font", id="3", charset="iso-8859-1", name="Arial")
        wide, high = (max(1, math.ceil(v / p)) for v, p in zip((scene.width, scene.height), PAGE))
        page = self.add(
            root, "page", BoundingBox=_xy(0, 0, wide * PAGE[0], high * PAGE[1]),
            WidthPages=wide, HeightPages=high,
        )  # fmt: skip
        for molecule in scene.molecules:
            self.molecule(page, molecule)
        for label in scene.texts:
            self.caption(page, label)
        for arrow in scene.arrows:
            self.reaction_arrow(page, arrow)
        for arrow in scene.curved:
            self.curved_arrow(page, arrow)
        return root

    # --- molecules

    def molecule(self, page, molecule):
        fragment = self.draw(page, "fragment")
        nodes = {}
        for atom in molecule.atoms:
            node = self.draw(
                fragment, "n", p=_xy(atom.x, atom.y),
                Element=atom.element if atom.element != 6 else None,
                NumHydrogens=atom.hydrogens if atom.label else None,
                Charge=atom.charge or None,
                Radical="Doublet" if atom.radical else None,
            )  # fmt: skip
            nodes[atom.map] = node.get("id")
            if atom.label:
                self.atom_label(node, atom.label)
        for bond in molecule.bonds:
            self.draw(
                fragment, "b", B=nodes[bond.begin], E=nodes[bond.end],
                Order=bond.order if bond.order > 1 else None,
                Display=DISPLAY.get(bond.stereo),
                DoublePosition=bond.placement.capitalize() if bond.order == 2 else None,
            )  # fmt: skip
        for atom in molecule.atoms:
            for run, box in zip(atom.label.runs, atom.label.boxes) if atom.label else ():
                if run.style == "charge":
                    self.charge(fragment, run, box, nodes[atom.map])
        for dots in self.scene.dots:
            if dots.step == molecule.step and dots.atom in nodes:
                self.electrons(fragment, dots, nodes[dots.atom])

    def runs(self, parent, runs, size, bold=False):
        for run in runs:
            face = FACES.get(run.style, 0) + bold
            piece = ET.SubElement(parent, "s", font="3", size=_n(size), color=BLACK)
            if face:
                piece.set("face", str(face))
            piece.text = run.text.replace("\u2212", "-")  # as ChemDraw writes charges

    def atom_label(self, node, label):
        runs = [r for r in label.runs if r.style != "charge"]
        symbol = label.runs[label.core]
        if label.side in ("up", "down"):
            hydrogens = [r for r in runs if r.y > symbol.y + 5 or r.y < symbol.y - 5]
            rest = [r for r in runs if r not in hydrogens]
            lines = [hydrogens, rest] if label.side == "up" else [rest, hydrogens]
            text = ET.SubElement(
                node, "t", p=_xy(symbol.x, min(r.y for r in runs if r.style == "normal")),
                LabelJustification="Left", LineHeight="8.8",
                LabelAlignment="Above" if label.side == "up" else "Below",
            )  # fmt: skip
            self.runs(text, lines[0], FONT)
            text[-1].text += "\n"
            self.runs(text, lines[1], FONT)
            return
        side = "Right" if label.side == "left" else "Left"
        x = runs[0].x if side == "Left" else runs[-1].x + text_width(runs[-1].text, runs[-1].size)
        text = ET.SubElement(
            node, "t", p=_xy(x, symbol.y), LabelJustification=side, LabelAlignment=side,
            Justification="Right" if side == "Right" else "Left",
        )  # fmt: skip
        self.runs(text, runs, FONT)

    def symbol(self, parent, kind, x, y):
        return self.draw(
            parent, "graphic", BoundingBox=_xy(x, y, x - 7.5, y), GraphicType="Symbol", SymbolType=kind
        )

    def charge(self, fragment, run, box, node):
        """A charge that stands apart from its label. It is also stored on the atom."""
        if len(run.text) > 1:  # "2+": there is no symbol for multiple charges
            text = self.draw(fragment, "t", p=_xy(run.x, run.y), InterpretChemically="no")
            run_size = run.size
            piece = ET.SubElement(text, "s", font="3", size=_n(run_size), color=BLACK)
            piece.text = run.text.replace("\u2212", "-")
            return
        kind = "Plus" if run.text == "+" else "Minus"
        graphic = self.symbol(fragment, kind, (box[0] + box[2]) / 2, (box[1] + box[3]) / 2)
        ET.SubElement(graphic, "represent", attribute="Charge", object=node)

    def electrons(self, fragment, dots, node):
        if dots.line:
            (x1, y1), (x2, y2) = dots.points
            self.draw(
                fragment, "graphic", BoundingBox=_xy(x1, y1, x2, y2), GraphicType="Line", LineType="Solid"
            )
            return
        for x, y in dots.points:
            graphic = self.symbol(fragment, "Electron", x, y)
            if len(dots.points) == 1:
                ET.SubElement(graphic, "represent", attribute="Radical", object=node)

    # --- everything else

    def caption(self, page, label):
        text = self.draw(
            page, "t", p=_xy(label.runs[0].x, label.runs[0].y), InterpretChemically="no",
            Justification="Left",
        )  # fmt: skip
        sizes = {"plus": 12, "title": 12}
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
        p0, p1, p2, p3 = arrow.points
        # Each anchor has its incoming handle before it and its outgoing handle after it.
        self.draw(
            page, "curve", color=self.accent, FillType="None",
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


def to_cdxml(scene, mono=False):
    root = _Writer(scene, mono).document()
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">\n'
        + ET.tostring(root, encoding="unicode")
        + "\n"
    )

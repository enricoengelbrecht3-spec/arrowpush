"""Turn a validated mechanism into a scene: every position is decided here.

All coordinates are in pt with y pointing down. RDKit's upward y axis is
flipped exactly once, in `_raw_coordinates`.
"""

from __future__ import annotations

import itertools
import math
import re
from dataclasses import dataclass, field, replace

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdCoordGen, rdDepictor

from model import Mechanism, parse_species
from validate import State, match_compounds

BOND = 14.4
LINE = 0.6
FONT = 10.0
CH_STRETCH = 1.4
SMALL = 7.5  # subscripts and superscripts of atom labels
TEXT = 8.0  # conditions and step labels
CAP = 0.716  # cap height of Arial
DOUBLE_GAP = 2.6
BOLD = 2.0
DOT = 0.8  # radius of an electron dot
PAIR_GAP = 3.3  # distance between the two dots of a pair
PAIR_LINE = 5.6  # length of a lone pair drawn as a line
PAIR_WIDTH = 0.9
HEAD = 4.8  # curved arrows: length and half width of the head
HEAD_HALF = 1.2
BIG_HEAD = 9.0  # reaction arrows
BIG_HEAD_HALF = 2.25
NOTCH = 0.875  # length of a head along its axis, relative to its full length
CIRCLE = 3.93  # radius of a circled charge
MARGIN = 14.0
ROW_WIDTH = 540.0 - 2 * MARGIN  # one ChemDraw page
STACK = 8.4  # line distance of an H above or below its atom, as in ChemDraw


# --------------------------------------------------------------------------
# Scene


@dataclass
class Run:
    """A piece of text with one style; (x, y) is the left end of its baseline."""

    text: str
    x: float
    y: float
    size: float
    style: str = "normal"  # normal | sub | sup | charge (sup apart from the label) | circle


@dataclass
class Label:
    runs: list[Run]
    boxes: list[tuple]  # ink boxes (x0, y0, x1, y1)
    kind: str = "atom"  # atom | plus | condition | step-label | title | number
    side: str = "right"  # where the hydrogens of an atom label are
    bold: bool = False
    step: int = 0
    core: int = 0  # index of the element symbol in `runs` and `boxes`

    @property
    def attached(self):
        """Boxes of the hydrogens and the charge."""
        return self.boxes[: self.core] + self.boxes[self.core + 1 :]

    @property
    def text(self):
        return "".join(run.text for run in self.runs)


@dataclass
class SceneAtom:
    map: int
    element: int
    x: float
    y: float
    charge: int
    hydrogens: int
    radical: int
    label: Label | None = None


@dataclass
class SceneBond:
    begin: int  # map numbers; a wedge starts at `begin`
    end: int
    order: int
    stereo: str = ""  # "" | wedge | hash
    placement: str = "center"  # center | left | right, seen from begin to end
    lines: list[tuple] = field(default_factory=list)
    polygon: list[tuple] = field(default_factory=list)


@dataclass
class SceneMolecule:
    atoms: list[SceneAtom]
    bonds: list[SceneBond]
    step: int


@dataclass
class Dots:
    """A lone pair (two points) or an unpaired electron (one point)."""

    atom: int
    points: list[tuple]
    step: int
    line: bool = False  # draw the pair as a line between its two points


@dataclass
class Head:
    points: list[tuple]
    kind: str = "full"  # full | left | right, seen along the arrow's direction


@dataclass
class CurvedArrow:
    points: list[tuple]  # four Bézier control points; the last one is the tip
    shaft: list[tuple]  # the same curve, shortened to end inside the head
    head: Head
    electrons: int
    step: int
    number: int


@dataclass
class ReactionArrow:
    kind: str  # forward | equilibrium | resonance
    lines: list[tuple]
    heads: list[Head]
    start: tuple
    end: tuple
    step: int


@dataclass
class Scene:
    width: float = 0
    height: float = 0
    title: str = ""
    molecules: list[SceneMolecule] = field(default_factory=list)
    dots: list[Dots] = field(default_factory=list)
    curved: list[CurvedArrow] = field(default_factory=list)
    arrows: list[ReactionArrow] = field(default_factory=list)
    texts: list[Label] = field(default_factory=list)  # everything except atom labels


# --------------------------------------------------------------------------
# Text

_WIDTHS = {}
for _w, _chars in (
    (191, "'"), (222, "ijl"), (260, "|"), (278, "ftI!,./:;[\\] \u00a0"), (333, "r()-`\u00b7"),
    (334, "{}"), (355, '"'), (389, "*"), (400, "\u00b0"), (469, "^"), (500, "cksvxyzJ\u03bd"),
    (584, "+<=>~\u2212\u00d7"), (611, "FTZ"), (667, "ABEKPSVXY&\u0394"), (722, "wCDHNRU"),
    (778, "GOQ"), (833, "mM"), (889, "%"), (944, "W"), (1000, "\u2192\u2014"), (1015, "@"),
):  # fmt: skip
    _WIDTHS.update(dict.fromkeys(_chars, _w / 1000))


def text_width(text, size, bold=False):
    return sum(_WIDTHS.get(c, 0.556) for c in text) * size * (1.06 if bold else 1)


def _ink(run, bold=False):
    if run.style == "circle":
        return (run.x, run.y - CIRCLE, run.x + 2 * CIRCLE, run.y + CIRCLE)
    x1 = run.x + text_width(run.text, run.size, bold)
    if run.text == "\u2212":
        return (run.x + 0.3, run.y - 0.42 * run.size, x1 - 0.3, run.y - 0.29 * run.size)
    if run.text == "+":
        return (run.x + 0.3, run.y - 0.6 * run.size, x1 - 0.3, run.y - 0.1 * run.size)
    descent = 0.21 if re.search(r"[gjpqy,;()\[\]]", run.text) else 0.0
    return (run.x, run.y - CAP * run.size, x1, run.y + descent * run.size)


_GROUP = (
    r"(?:H|Li|Be|B|C|N|O|F|Na|Mg|Al|Si|P|S|Cl|K|Ca|Ti|Cr|Mn|Fe|Co|Ni|Cu|Zn|Br|Ru|Rh|Pd|Ag|Sn|I|"
    r"Cs|Os|Pt|Hg|Pb|Ce|Sm|Me|Et|Pr|Bu|Ph|Bn|Ac|Ts|Tf|Ms|Bz|Boc)"
)
_FORMULA = re.compile(
    rf"(?<![A-Za-z0-9])((?:{_GROUP}\d*|[(\[](?:{_GROUP}\d*)+[)\]]\d*)+)([+\u2212-](?![A-Za-z0-9]))?"
    rf"(?![A-Za-z0-9])"
)


def style_formula(text):
    """Split text into (text, style) runs with subscripts in chemical formulas."""
    runs, last = [], 0
    for match in _FORMULA.finditer(text):
        body, sign = match.groups()
        if re.fullmatch(r"C\d+", body) or not (re.search(r"\d", body) or sign):
            continue  # "C2" is an atom position, plain words need no styling
        runs.append((text[last : match.start()], "normal"))
        for part in re.findall(r"\d+|\D+", body):
            runs.append((part, "sub" if part.isdigit() else "normal"))
        if sign:
            runs.append((sign.replace("-", "\u2212"), "sup"))
        last = match.end()
    runs.append((text[last:], "normal"))
    return [r for r in runs if r[0]]


def style_name(text):
    """Titles and step labels: only SN1, SN2 and friends get a subscript."""
    runs = []
    for part in re.split(r"(\bS)(N)(?=(?:1|2|Ar|i)\b)", text):
        runs.append((part, "normal"))
    for i in range(1, len(runs)):
        if runs[i][0] == "N" and runs[i - 1][0] == "S":
            runs[i] = ("N", "sub")
    return [r for r in runs if r[0]]


def _text_label(styled, center, baseline, size, kind, bold=False, step=0):
    sizes = [size if s == "normal" else size * 0.75 for _, s in styled]
    widths = [text_width(t, z, bold) for (t, _), z in zip(styled, sizes)]
    x = center - sum(widths) / 2
    runs = []
    for (text, style), z, w in zip(styled, sizes, widths):
        dy = {"normal": 0, "sub": 0.2 * size, "sup": -0.36 * size}[style]
        runs.append(Run(text, x, baseline + dy, z, style))
        x += w
    return Label(runs, [_ink(r, bold) for r in runs], kind, bold=bold, step=step)


def _styled_width(styled, size, bold=False):
    return sum(text_width(t, size if s == "normal" else size * 0.75, bold) for t, s in styled)


def _wrap(text, limit, size, bold=False):
    lines, line = [], ""
    for word in text.split():
        trial = f"{line} {word}".strip()
        if line and text_width(trial, size, bold) > limit:
            lines.append(line)
            line = word
        else:
            line = trial
    return lines + [line] if line else lines


def _balanced(text, limit, size, bold=False):
    """Wrap into as few lines as `limit` needs, then make them equally long."""
    best = _wrap(text, limit, size, bold)
    while limit > 30:
        limit -= 3
        trial = _wrap(text, limit, size, bold)
        if len(trial) > len(best):
            break
        best = trial
    return best


# --------------------------------------------------------------------------
# Small geometry helpers


def _unit(v):
    n = math.hypot(*v)
    return np.array(v, float) / n if n > 1e-9 else np.array([1.0, 0.0])


def _polar(angle, r=1.0):
    return np.array([math.cos(angle), math.sin(angle)]) * r


def _overlap(a, b, pad=0.0):
    return a[0] < b[2] + pad and b[0] < a[2] + pad and a[1] < b[3] + pad and b[1] < a[3] + pad


def _inside(p, box, pad=0.0):
    return box[0] - pad < p[0] < box[2] + pad and box[1] - pad < p[1] < box[3] + pad


def _exit(origin, direction, boxes, pad, start=0.0):
    """Distance along a ray at which it has left all boxes for good."""
    last = start
    for t in np.arange(start, 45, 0.3):
        if any(_inside(origin + direction * t, b, pad) for b in boxes):
            last = t + 0.3
    return last


def _union(boxes):
    return (
        min(b[0] for b in boxes), min(b[1] for b in boxes),
        max(b[2] for b in boxes), max(b[3] for b in boxes),
    )  # fmt: skip


def _segment_distance(points, a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ab = b - a
    t = np.clip(((points - a) @ ab) / max(ab @ ab, 1e-9), 0, 1)
    return np.linalg.norm(points - (a + t[..., None] * ab), axis=-1)


def _crosses(points, a, b):
    """True for each polyline that cuts through the segment a-b."""
    ab = b - a
    side = (points[..., 0] - a[0]) * ab[1] - (points[..., 1] - a[1]) * ab[0]
    along = ((points - a) @ ab) / max(ab @ ab, 1e-9)
    within = (along[:, 1:] > 0) & (along[:, 1:] < 1)
    return ((side[:, 1:] * side[:, :-1] < 0) & within).any(axis=1)


# --------------------------------------------------------------------------
# Molecules


class Species:
    """One molecule: chemistry plus its position while the state is composed."""

    def __init__(self, smiles, pair_gap=PAIR_LINE, circled=False, number=""):
        self.circled = circled  # charges as circled symbols
        self.number = number
        self.pair_gap = pair_gap or PAIR_GAP
        self.hide_pairs = pair_gap is None
        self.paired = set()  # atoms that show their lone pairs
        self.mol = parse_species(smiles)
        self.state = State.from_mols([self.mol])
        self.maps = [a.GetAtomMapNum() for a in self.mol.GetAtoms()]
        self.key = frozenset(self.maps)
        self.neighbours = {m: [] for m in self.maps}
        for pair in self.state.bonds:
            a, b = pair
            self.neighbours[a].append(b)
            self.neighbours[b].append(a)
        self.pos = {}
        self.wedges = {}
        self.labels = {}

    def element(self, m):
        return self.state.element[m]

    def order(self, a, b):
        return int(self.state.bonds[frozenset((a, b))])

    def heavy(self):
        return [m for m in self.maps if self.element(m) != 1]

    def box(self):
        boxes = [b for label in self.labels.values() for b in label.boxes]
        boxes += [(x - 1, y - 1, x + 1, y + 1) for x, y in self.pos.values()]
        return _union(boxes)

    def shift(self, delta):
        self.pos = {m: p + delta for m, p in self.pos.items()}
        for label in self.labels.values():
            _shift_label(label, *delta)


def _shift_label(label, dx, dy):
    for run in label.runs:
        run.x += dx
        run.y += dy
    label.boxes = [(a + dx, b + dy, c + dx, d + dy) for a, b, c, d in label.boxes]


def _raw_coordinates(species):
    """RDKit coordinates, scaled, flipped to y-down and turned to tidy angles."""
    mol = Chem.Mol(species.mol)
    try:
        rdCoordGen.AddCoords(mol)
    except Exception:
        rdDepictor.Compute2DCoords(mol)
    if mol.GetNumAtoms() > 1:
        conformer = mol.GetConformer()
        points = conformer.GetPositions()[:, :2]
        if not np.isfinite(points).all():
            rdDepictor.Compute2DCoords(mol)
    conformer = mol.GetConformer()
    Chem.WedgeMolBonds(mol, conformer)
    points = conformer.GetPositions()[:, :2] * [1, -1]  # the only y flip
    wedges = {}
    lengths, turn = [], 0j
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        v = points[j] - points[i]
        lengths.append(math.hypot(*v))
        weight = 4 if bond.IsInRing() else 1
        turn += weight * np.exp(12j * math.atan2(v[1], v[0]))
        kind = {Chem.BondDir.BEGINWEDGE: "wedge", Chem.BondDir.BEGINDASH: "hash"}.get(bond.GetBondDir())
        if kind:
            wedges[(species.maps[i], species.maps[j])] = kind
    points = points - points.mean(axis=0)
    if lengths:
        points *= BOND / (sum(lengths) / len(lengths))
        angle = -math.atan2(turn.imag, turn.real) / 12  # bonds to multiples of 30 degrees
        points = points @ _rotation(angle).T
    # Bonds from carbon to a drawn hydrogen are longer, so that the arrow which
    # starts at their middle has room next to the neighbouring bond.
    for i, m in enumerate(species.maps):
        if species.element(m) == 1 and len(species.neighbours[m]) == 1:
            host = species.neighbours[m][0]
            if species.element(host) == 6:
                j = species.maps.index(host)
                points[i] = points[j] + (points[i] - points[j]) * CH_STRETCH
    species.raw = points
    species.raw_wedges = wedges


def _rotation(angle):
    c, s = math.cos(angle), math.sin(angle)
    return np.array([[c, -s], [s, c]])


def _orient(species, previous, groups, partners, leaving):
    """Choose rotation and reflection: like before, tidy, and facing its partner.

    previous: map -> position in the last state. partners: list of
    (own atom, direction to the partner as +1/-1). leaving: set of bonds that
    lose electrons, for collinear attack.
    """
    _raw_coordinates(species)
    raw, maps = species.raw, species.maps
    shared = [m for m in maps if m in previous and species.element(m) != 1]
    if len(shared) < 2:
        shared = [m for m in maps if m in previous]
    old = np.array([previous[m] for m in shared]) if len(shared) >= 2 else None
    index = [maps.index(m) for m in shared]
    # The largest fragment sets the orientation; pieces that were separate count little.
    main = max(groups, key=lambda g: len(g & set(shared)), default=frozenset())
    weights = np.array([1.0 if m in main else 0.1 for m in shared])[:, None]
    heavy = len(species.heavy())
    best = None
    for mirror in (False, True):
        base = raw * [-1, 1] if mirror else raw
        for k in range(12):
            points = base @ _rotation(k * math.pi / 6).T
            at = dict(zip(maps, points))
            cost = 0.05 * mirror + 0.01 * min(k, 12 - k)
            cost += _tidiness(species, at, heavy)
            if old is not None:
                a, b = points[index], old
                total = weights.sum()
                d = (a - (a * weights).sum(axis=0) / total) - (b - (b * weights).sum(axis=0) / total)
                cost += 2.2 * math.sqrt((weights * d**2).sum() / total) / BOND
            for atom, side in partners:
                reach = max(p[0] * side for p in points) - at[atom][0] * side
                cost += 1.3 * reach / BOND
                for n in species.neighbours[atom]:
                    towards = _unit(at[n] - at[atom])[0] * side
                    if frozenset((atom, n)) in leaving and (
                        species.element(atom) == 1 or species.order(atom, n) == 1
                    ):
                        cost += 2.0 * (1 + towards)
                    else:
                        cost += 1.2 * max(0.0, towards) ** 2
            if best is None or cost < best[0] - 1e-9:
                best = (cost, at, mirror)
    _, at, mirror = best
    swap = {"wedge": "hash", "hash": "wedge"}
    species.pos = {m: np.array(p) for m, p in at.items()}
    species.wedges = {
        key: swap[kind] if mirror else kind for key, kind in species.raw_wedges.items()
    }
    _make_labels(species)


def _tidiness(species, at, heavy):
    cost = 0.0
    for pair, order in species.state.bonds.items():
        a, b = pair
        v = _unit(at[b] - at[a])
        if len(species.maps) == 2 or heavy == 2 and 1 not in (species.element(a), species.element(b)):
            cost += 0.8 * abs(v[1])
        elif heavy > 2 and len(species.state.bonds) > 2:
            cost += 0.25 * (abs(v[1]) < 0.1) / len(species.state.bonds) * 3
        if order == 2 and 8 in (species.element(a), species.element(b)):
            up = v[1] if species.element(b) == 8 else -v[1]
            cost += 0.25 * max(0.0, up)
    return cost


# --- atom labels -----------------------------------------------------------


def _needs_label(species, m):
    state = species.state
    if species.element(m) != 6:
        return True
    near = species.neighbours[m]
    if not near or state.charge(m) or state.nonbonding[m]:
        return True
    if len(species.heavy()) <= 2:
        return True
    if len(near) == 2 and all(species.order(m, n) != 1 for n in near):
        return True  # cumulated double bonds look like one long bond
    return len(near) == 2 and abs(_cos(species, m, *near)) > 0.99 and all(
        species.order(m, n) < 3 for n in near
    )


def _cos(species, m, a, b):
    p = species.pos
    return float(_unit(p[a] - p[m]) @ _unit(p[b] - p[m]))


CHARGE_COST = {"right": 0, "left": 1.5, "up": 0.9, "down": 1.6, "low right": 1.7, "low left": 1.9}


def _make_labels(species):
    species.labels = {}
    wanted = [m for m in species.maps if _needs_label(species, m)]
    core = {}
    ring = {a.GetAtomMapNum(): a.IsInRing() for a in species.mol.GetAtoms()}
    for m in wanted:
        core[m] = _atom_label(species, m, "right", "right", bare=True)
    for m in wanted * 3:  # later rounds see where all other labels ended up
        h, charge = species.state.hydrogens[m], species.state.charge(m)
        best = None
        for rank, (side, sign) in enumerate(
            itertools.product(("right", "left", "up", "down") if h else ("right",), ("right", "left", "up", "down", "low right", "low left") if charge else ("right",))
        ):
            label = _atom_label(species, m, side, sign)
            cost = [0, 0.4, 3, 3][("right", "left", "up", "down").index(side)] + CHARGE_COST[sign]
            if not species.neighbours[m] and h == 1 and charge < 0:
                cost += 1.0 * (side == "right")  # HO-, not OH-
            if not species.neighbours[m] and h == 2 and side == "left":
                cost -= 1.0  # H2O
            if not species.neighbours[m] and h > 2 and side == "left":
                cost += 0 if species.element(m) == 8 else 2
                cost -= 1.0 * (species.element(m) == 8)  # H3O+, but NH3 and CH4
            if charge < 0 and sign in ("up", "down") and not species.circled:
                cost += 8  # a minus there looks like a lone pair line
            if side == sign and side in ("up", "down") or h and sign == f"low {side}":
                continue
            extra = label.attached
            if h and species.neighbours[m]:  # hydrogens point away from the bonds
                way = {"right": (1, 0), "left": (-1, 0), "up": (0, -1), "down": (0, 1)}[side]
                mean = np.mean([_unit(species.pos[n] - species.pos[m]) for n in species.neighbours[m]], axis=0)
                cost += (12.0 if ring[m] else 3.0) * max(0.0, float(mean @ way))
            for n in species.neighbours[m]:
                a, b = species.pos[m], species.pos[n]
                samples = a + np.linspace(0.1, 1, 12)[:, None] * (b - a)
                cost += 1.5 * sum(_inside(p, box, 1.8) for p in samples for box in extra)
                hydrogen = [_ink(run) for run in label.runs if run.text == "H"]
                if species.element(m) != 1 and h:  # a bond must never run into the H
                    cost += 10 * any(_inside(p, box, 0.3) for p in samples for box in hydrogen)
            for other in species.maps:
                if other != m:
                    cost += 6 * any(_inside(species.pos[other], box, 2.0) for box in extra)
                    if other in species.labels:
                        boxes = species.labels[other].boxes
                    elif other in core:
                        boxes = core[other].boxes
                    else:
                        continue
                    cost += 4 * any(_overlap(x, y, 0.5) for x in extra for y in boxes)
                    cost += 4 * any(_overlap(x, y, 1.6) for x in extra for y in boxes)
            cost += rank * 1e-3
            if best is None or cost < best[0]:
                best = (cost, label)
        species.labels[m] = best[1]


def _atom_label(species, m, side, sign, bare=False):
    """Element at the atom position; hydrogens on `side`, charge on `sign`."""
    x, y = species.pos[m]
    symbol = Chem.GetPeriodicTable().GetElementSymbol(species.element(m))
    h = 0 if bare else species.state.hydrogens[m]
    charge = 0 if bare else int(species.state.charge(m))
    base = y + CAP * FONT / 2
    # Two-letter symbols are centred as a whole.
    width = text_width(symbol, FONT)
    element = Run(symbol, x - width / 2, base, FONT)
    left, right = element.x, element.x + width
    before, after, stacked = [], [], []
    count = str(h) if h > 1 else ""
    if h and side == "right":
        after.append(Run("H", right, base, FONT))
        right += text_width("H", FONT)
        if count:
            after.append(Run(count, right, base + 2.0, SMALL, "sub"))
            right += text_width(count, SMALL)
    elif h and side == "left":
        w = text_width(count, SMALL)
        if count:
            before.append(Run(count, left - w, base + 2.0, SMALL, "sub"))
        left -= w + text_width("H", FONT)
        before.insert(0, Run("H", left, base, FONT))
    elif h:
        dy = -STACK if side == "up" else STACK
        hx = x - text_width("H", FONT) / 2
        stacked.append(Run("H", hx, base + dy, FONT))
        if count:
            stacked.append(Run(count, hx + text_width("H", FONT), base + dy + 2.0, SMALL, "sub"))
    if abs(charge) == 1 and species.circled:
        stacked.append(_circle(species.pos[m], charge, sign, [_ink(r) for r in [*before, element, *after, *stacked]]))
    elif charge:
        text = (str(abs(charge)) if abs(charge) > 1 else "") + ("+" if charge > 0 else "\u2212")
        w = text_width(text, SMALL)
        # Leave room for a lone pair line between the symbol and its charge.
        room = 3.4 if m in species.paired and species.pair_gap == PAIR_LINE else 0.3
        apart = "charge" if room > 1 and not (h and side == sign) else "sup"
        if sign == "right":
            after.append(Run(text, right + (0.3 if h and side == "right" else room), base - 4.4, SMALL, apart))
        elif sign == "left":
            before.insert(0, Run(text, left - w - (0.3 if h and side == "left" else room), base - 4.4, SMALL, apart))
        else:
            low = 0.29 if charge < 0 else 0.1  # ink of the sign above its baseline
            top = y - CAP * FONT / 2 - 1.5 + low * SMALL
            under = y + CAP * FONT / 2 + 1.5 + (0.42 if charge < 0 else 0.6) * SMALL
            if sign.startswith("low"):
                edge = x + width / 2 + 0.6 if sign == "low right" else x - width / 2 - 0.6 - w
                stacked.append(Run(text, edge, under - 2.6, SMALL, "charge"))
            else:
                stacked.append(Run(text, x - w / 2, top if sign == "up" else under, SMALL, "charge"))
    runs = before + [element] + after + stacked
    return Label(runs, [_ink(r) for r in runs], side=side, core=len(before))


def _circle(position, charge, sign, boxes):
    """A circled charge as close to the atom as the label allows."""
    u = _unit({
        "right": (1, -1), "left": (-1, -1), "up": (0, -1), "down": (0, 1),
        "low right": (1, 1), "low left": (-1, 1),
    }[sign])  # fmt: skip
    r = 9.2
    while True:
        x, y = position + u * r
        gaps = (
            math.hypot(max(b[0] - x, 0, x - b[2]), max(b[1] - y, 0, y - b[3])) for b in boxes
        )
        if min(gaps) >= CIRCLE + 1.0:
            return Run("+" if charge > 0 else "\u2212", x - CIRCLE, y, SMALL, "circle")
        r += 0.2


# --- bonds -----------------------------------------------------------------


def _scene_bonds(species):
    bonds = []
    rings = [
        [species.maps[i] for i in ring] for ring in species.mol.GetRingInfo().AtomRings()
    ]
    for pair, order in species.state.bonds.items():
        a, b = sorted(pair)
        stereo = species.wedges.get((a, b)) or species.wedges.get((b, a)) or ""
        if (b, a) in species.wedges:
            a, b = b, a
        bonds.append(_scene_bond(species, a, b, int(order), stereo, rings))
    return bonds


def _scene_bond(species, a, b, order, stereo, rings):
    pa, pb = species.pos[a], species.pos[b]
    u = _unit(pb - pa)
    n = np.array([-u[1], u[0]])  # right-hand side when looking from a to b, y down
    trim_a = _exit(pa, u, species.labels[a].boxes, 1.1) if a in species.labels else 0.0
    trim_b = _exit(pb, -u, species.labels[b].boxes, 1.1) if b in species.labels else 0.0
    length = math.hypot(*(pb - pa))
    if trim_a + trim_b > length - 3:  # never let a bond vanish behind its labels
        scale = max(0.0, length - 3) / (trim_a + trim_b)
        trim_a, trim_b = trim_a * scale, trim_b * scale
    start, end = pa + u * trim_a, pb - u * trim_b
    bond = SceneBond(a, b, order, stereo)

    def line(offset, cut_a=0.0, cut_b=0.0):
        p, q = start + n * offset + u * cut_a, end + n * offset - u * cut_b
        return (*map(float, p), *map(float, q))

    if stereo == "wedge":
        half = BOLD / 2 + 0.6
        bond.polygon = [tuple(map(float, p)) for p in (start, end + n * half, end - n * half)]
    elif stereo == "hash":
        count = max(4, int(math.hypot(*(end - start)) / 1.9))
        for i in range(count + 1):
            t = i / count
            c, half = start + (end - start) * t, 0.3 + (BOLD / 2 + 0.3) * t
            bond.lines.append((*map(float, c - n * half), *map(float, c + n * half)))
    elif order == 1:
        bond.lines = [line(0)]
    elif order == 3:
        bond.lines = [line(0), line(DOUBLE_GAP), line(-DOUBLE_GAP)]
    else:
        side = _double_side(species, a, b, n, rings)
        if side == 0:
            bond.lines = [line(DOUBLE_GAP / 2), line(-DOUBLE_GAP / 2)]
        else:
            bond.placement = "right" if side > 0 else "left"
            bond.lines = [
                line(0),
                line(
                    side * DOUBLE_GAP,
                    1.6 if a not in species.labels and len(species.neighbours[a]) > 1 else 0,
                    1.6 if b not in species.labels and len(species.neighbours[b]) > 1 else 0,
                ),
            ]
    return bond


def _double_side(species, a, b, n, rings):
    near = [(a, x) for x in species.neighbours[a] if x != b]
    near += [(b, x) for x in species.neighbours[b] if x != a]
    sizes = len(species.neighbours[a]) - 1, len(species.neighbours[b]) - 1
    if not near or (min(sizes) == 0 and max(sizes) >= 2):
        return 0
    for ring in sorted(rings, key=len):
        if a in ring and b in ring:
            centre = np.mean([species.pos[m] for m in ring], axis=0)
            return 1 if (centre - species.pos[a]) @ n > 0 else -1
    score = sum(np.sign(round(float((species.pos[x] - species.pos[o]) @ n), 3)) for o, x in near)
    if score == 0 and all(abs((species.pos[x] - species.pos[o]) @ n) < 1 for o, x in near):
        return 0
    return 1 if score >= 0 else -1


# --------------------------------------------------------------------------
# Electron dots


def _label_boxes(species, m):
    return species.labels[m].boxes if m in species.labels else []


_ANGLES = [k * math.pi / 12 for k in range(24)]


def _pair_points(species, m, angle, count=2):
    """Two dots, or the ends of a line, just outside the element symbol."""
    p, u = species.pos[m], _polar(angle)
    symbol = [_atom_label(species, m, "right", "right", bare=True).boxes[0]]
    v = np.array([-u[1], u[0]]) * species.pair_gap / 2
    offsets = (v, -v) if count == 2 else (v * 0,)
    r = 3.0
    while any(_inside(p + u * r + o, symbol[0], DOT + 0.9) for o in (*offsets, v * 0)):
        r += 0.2
    return [p + u * r + o for o in offsets]


def _with_middle(points):
    return [*points, np.mean(points, axis=0)] if len(points) == 2 else points


def _slot_costs(species, m, count, obstacles):
    """Cost of each direction for a pair (or single electron) on atom m."""
    costs = []
    p = species.pos[m]
    own = species.labels[m].attached if m in species.labels else []
    others = [b for x in species.maps if x != m for b in _label_boxes(species, x)]
    for angle in _ANGLES:
        dots = _with_middle(_pair_points(species, m, angle, count))
        degrees = round(math.degrees(angle))
        cost = 0.9 * (degrees % 90 != 0)
        if count == 2 and species.pair_gap == PAIR_LINE:  # tilted lines look careless
            cost = 0 if degrees % 90 == 0 else 1.5 if degrees % 45 == 0 else 5
        for n in species.neighbours[m]:
            d = species.pos[n] - p
            gap = abs((angle - math.atan2(d[1], d[0]) + math.pi) % (2 * math.pi) - math.pi)
            cost += 40 * max(0, math.radians(50) - gap) + 1.5 * max(0, math.radians(90) - gap)
        for dot in dots:
            cost += 12 * sum(_inside(dot, b, DOT + 0.8) for b in own + others)
            cost += 3 * sum(_inside(dot, b, DOT + 2.2) for b in others)
            for q in obstacles:
                cost += 6 * (math.hypot(*(dot - q)) < 3.2)
        costs.append(cost)
    return costs


def _spread(chosen):
    cost = 0.0
    for a, b in itertools.combinations(chosen, 2):
        gap = abs((a - b + 12) % 24 - 12) * 15
        cost += 60 * (gap < 60) + max(0, 90 - gap) * 0.08 
    return cost


def _fill_slots(costs, count, fixed=()):
    """Best directions for `count` pairs, given those already fixed."""
    free = count - len(fixed)
    order = sorted(range(24), key=lambda i: costs[i])[:16]
    best = min(
        (sum(costs[i] for i in combo) + _spread((*fixed, *combo)), combo)
        for combo in itertools.combinations(order, max(free, 0))
    )
    return best[0], (*fixed, *best[1])


# --------------------------------------------------------------------------
# One state: the molecules between two reaction arrows, with curved arrows


class StateLayout:
    def __init__(self, number, species, previous, groups, arrows, show_all):
        self.number = number  # step whose curved arrows are drawn here
        self.species = species
        self.arrows = arrows
        self.show_all = show_all
        self.plus = []
        self.dots = []
        self.curves = []
        self.owner = {m: s for s in species for m in s.maps}
        self.pairs = self._visible_pairs()
        for m in self.pairs:
            if not self.owner[m].hide_pairs:
                self.owner[m].paired.add(m)
        self._compose(previous, groups)
        self._route()

    def _visible_pairs(self):
        """Atom -> number of lone pairs to draw."""
        pairs = {}
        shown = {8, 7, 6, 9, 15, 16, 17, 34, 35, 53, 1, 5}
        for m, s in self.owner.items():
            n = int(s.state.nonbonding[m]) // 2
            if n and self.show_all and s.element(m) in shown:
                pairs[m] = n
        for arrow in self.arrows:
            if arrow.source_kind == "lone_pair":
                m = arrow.source[0]
                pairs[m] = max(1, min(4, int(self.owner[m].state.nonbonding[m]) // 2))
        return pairs

    # --- molecules side by side

    def _compose(self, previous, groups):
        leaving = {frozenset(a.source) for a in self.arrows if a.source_kind == "bond"}
        contacts = []
        for arrow in self.arrows:
            if arrow.target_kind != "new_bond":
                continue
            a, b = arrow.target
            if self.owner[a] is not self.owner[b] and (a, b) not in contacts and (b, a) not in contacts:
                contacts.append((a, b))
        rank = {id(s): i for i, s in enumerate(self.species)}
        for s in self.species:
            partners = []
            for a, b in contacts:
                for own, other in ((a, b), (b, a)):
                    if self.owner[own] is s:
                        side = 1 if rank[id(self.owner[other])] > rank[id(s)] else -1
                        partners.append((own, side))
            _orient(s, previous, groups, partners, leaving)
        fishhooks = {frozenset(a.target) for a in self.arrows if a.electrons == 1}
        x = 0.0
        for i, s in enumerate(self.species):
            box = s.box()
            before = self.species[:i]
            touch = next(
                ((a, b) if self.owner[b] is s else (b, a) for a, b in contacts
                 if (self.owner[a] is s and self.owner[b] in before)
                 or (self.owner[b] is s and self.owner[a] in before)),
                None,
            )  # fmt: skip
            own = next((m for c in contacts for m in c if self.owner[m] is s), None)
            gap = 0.0 if i == 0 else 24.0 if not touch else 46.0 if frozenset(touch) in fishhooks else 34.0
            heights = [p[1] for p in s.pos.values()]
            dy = -(min(heights) + max(heights)) / 2  # charges must not push a label off the line
            if touch:
                dy = self.owner[touch[0]].pos[touch[0]][1] - s.pos[touch[1]][1]
            elif own:
                dy = -s.pos[own][1]
            s.shift(np.array([x + gap - box[0], dy]))
            if i:
                self.plus.append(_text_label([("+", "normal")], x + gap / 2, 0.35 * 12, 12, "plus"))
            x = s.box()[2]

    # --- curved arrows and dots

    def _route(self):
        self.boxes = [b for s in self.species for l in s.labels.values() for b in l.boxes]
        self.boxes += [b for p in self.plus for b in p.boxes]
        self.bonds = {}
        for s in self.species:
            for bond in _scene_bonds(s):
                self.bonds[frozenset((bond.begin, bond.end))] = (s, bond)
        singles = [m for m in self.owner if int(self.owner[m].state.nonbonding[m]) % 2]
        pairs = self.pairs
        self.single_at = {}
        for m in singles:
            if m in pairs:
                continue
            aim = next((a for a in self.arrows if a.source == (m,)), None)
            costs = _slot_costs(self.owner[m], m, 1, [])
            if aim:
                direction = self._goal(aim) - self.owner[m].pos[m]
                want = math.atan2(direction[1], direction[0])
                costs = [c + 2 * (1 - math.cos(a - want)) for c, a in zip(costs, _ANGLES)]
            k = costs.index(min(costs))
            self.single_at[m] = _pair_points(self.owner[m], m, _ANGLES[k], 1)
        chosen = [None] * len(self.arrows)
        slots = {m: () for m in pairs}
        used = {}
        for round_ in range(3):
            for i, arrow in enumerate(self.arrows):
                used.pop(i, None)
                chosen[i] = None
                others = [c for c in chosen if c is not None]
                dots = [] if self.species[0].hide_pairs else [
                    (m, p) for m, ks in slots.items() for k in ks for p in _with_middle(_pair_points(self.owner[m], m, _ANGLES[k]))
                    if arrow.source != (m,)
                ]  # fmt: skip
                dots += [(m, p[0]) for m, p in self.single_at.items() if arrow.source != (m,)]
                chosen[i], slot = self._best_curve(arrow, others, [p for _, p in dots], pairs, used)
                if slot is not None:
                    used[i] = slot
            for m, count in pairs.items():
                fixed = tuple(
                    k for i, k in used.items() if self.arrows[i].source == (m,)
                )
                obstacles = [p for c in chosen if c is not None for p in _samples(c[None])[0]]
                costs = _slot_costs(self.owner[m], m, 2, obstacles)
                count = max(count, len(fixed))
                slots[m] = _fill_slots(costs, count, fixed)[1]
        for m, ks in slots.items():
            for k in () if self.owner[m].hide_pairs else ks:
                self.dots.append((m, _pair_points(self.owner[m], m, _ANGLES[k])))
        self.dots += [(m, p) for m, p in self.single_at.items()]
        self.curves = chosen

    def _middle(self, pair):
        a, b = pair
        return (self.owner[a].pos[a] + self.owner[b].pos[b]) / 2

    def _goal(self, arrow):
        if arrow.target_kind == "atom":
            m = arrow.target[0]
            return self.owner[m].pos[m]
        if arrow.target_kind == "new_bond" and arrow.electrons == 2:
            m = self._attacked(arrow)
            return self.owner[m].pos[m]
        return self._middle(arrow.target)

    @staticmethod
    def _attacked(arrow):
        return next(m for m in arrow.target if m not in arrow.source)

    def _bond_ports(self, pair, pad):
        """Points beside the middle of a drawn bond, with outward normals."""
        s, bond = self.bonds[frozenset(pair)]
        a, b = s.pos[bond.begin], s.pos[bond.end]
        u = _unit(b - a)
        n = np.array([-u[1], u[0]])
        # The visible middle: labels can hide a good part of the bond.
        first = np.array(bond.lines[0]) if bond.order != 2 and not bond.stereo else None
        middle = (first[:2] + first[2:]) / 2 if first is not None else self._visible_middle(s, bond)
        reach = {1: 0.0, -1: 0.0}
        if bond.order == 3:
            reach = {1: DOUBLE_GAP, -1: DOUBLE_GAP}
        elif bond.order == 2:
            if bond.placement == "center":
                reach = {1: DOUBLE_GAP / 2, -1: DOUBLE_GAP / 2}
            else:
                reach[1 if bond.placement == "right" else -1] = DOUBLE_GAP
        elif bond.stereo:
            reach = {1: BOLD / 2, -1: BOLD / 2}
        return [(middle + n * k * (reach[k] + pad), n * k, u) for k in (1, -1)]

    @staticmethod
    def _visible_middle(s, bond):
        a, b = s.pos[bond.begin], s.pos[bond.end]
        u = _unit(b - a)
        t0 = _exit(a, u, _label_boxes(s, bond.begin), 1.1)
        t1 = _exit(b, -u, _label_boxes(s, bond.end), 1.1)
        length = math.hypot(*(b - a))
        return a + u * (t0 + max(length - t1, t0)) / 2

    def _starts(self, arrow, pairs, used):
        """(point, tangent, cost, slot) for each way to leave the source."""
        out = []
        goal = self._goal(arrow)
        if arrow.source_kind == "bond":
            for point, normal, u in self._bond_ports(arrow.source, 0.9):
                along = u if (goal - point) @ u > 0 else -u
                for tilt in (0.0, 0.5, 1.0):
                    out.append((point, _unit(normal + along * tilt), 0.3 * tilt, None))
            return out
        m = arrow.source[0]
        s = self.owner[m]
        aim = _unit(goal - s.pos[m])
        if arrow.source_kind == "radical" or m not in pairs:
            dot = self.single_at[m][0] if m in self.single_at else _pair_points(s, m, math.atan2(aim[1], aim[0]), 1)[0]
            u = _unit(dot - s.pos[m])
            for turn in (-0.9, -0.45, 0, 0.45, 0.9):
                v = _rotation(turn) @ u
                out.append((dot + v * 1.8, v, 0.2 * abs(turn), None))
            return out
        costs = _slot_costs(s, m, 2, [])
        taken = [k for i, k in used.items() if self.arrows[i].source == (m,)]
        for k, angle in enumerate(_ANGLES):
            if any(abs((k - t + 12) % 24 - 12) < 5 for t in taken):
                continue
            if costs[k] > 9:
                continue
            total = 2 * costs[k] if s.hide_pairs else _fill_slots(costs, pairs[m], (k,))[0] + costs[k]
            u = _polar(angle)
            point = np.mean(_pair_points(s, m, angle), axis=0) + u * (0 if s.hide_pairs else 1.9)
            cost = 0.5 * total + 2.2 * (1 - float(u @ aim))
            for turn in (-0.8, -0.4, 0, 0.4, 0.8):
                out.append((point, _rotation(turn) @ u, cost + 0.2 * abs(turn), k))
        return out

    def _ends(self, arrow):
        """(point, outward tangent, cost) for each way to reach the target."""
        out = []
        if arrow.target_kind == "bond":
            for point, normal, u in self._bond_ports(arrow.target, 1.3):
                for tilt in (-0.6, 0, 0.6):
                    out.append((point, _unit(normal + u * tilt), 0.3 * abs(tilt)))
            return out
        if arrow.target_kind == "new_bond" and arrow.electrons == 1:
            a, b = arrow.target
            pa, pb = self.owner[a].pos[a], self.owner[b].pos[b]
            u = _unit(pb - pa)
            n = np.array([-u[1], u[0]])
            t0 = _exit(pa, u, _label_boxes(self.owner[a], a), 1)
            t1 = _exit(pb, -u, _label_boxes(self.owner[b], b), 1)
            middle = pa + u * (t0 + math.hypot(*(pb - pa)) - t1) / 2
            supplier = pa if a in arrow.source else pb
            back = _unit(supplier - middle)
            if self.owner[a] is not self.owner[b]:  # meet above the plus sign
                for tilt in (0.3, 0.7, 1.2, 2.0):
                    out.append((middle + back * 2.2 - [0, 8.5], _unit(back * tilt - [0, 1]), 0.0))
                return out
            for k in (1, -1):
                for tilt in (0.3, 0.7, 1.2):
                    out.append((middle + back * 2.2, _unit(n * k + back * tilt), 0.3 * (k * n[1] > 0)))
            return out
        if arrow.target_kind == "new_bond":
            m = self._attacked(arrow)
            other = next(x for x in arrow.target if x != m)
            want = _unit(self.owner[other].pos[other] - self.owner[m].pos[m])
            weight = 1.6
        else:
            m, want, weight = arrow.target[0], None, 0.0
        s = self.owner[m]
        symbol = [_atom_label(s, m, "right", "right", bare=True).boxes[0]] if m in s.labels else []
        for angle in _ANGLES:
            u = _polar(angle)
            r = max(_exit(s.pos[m], u, symbol, 1.4), 2.2)
            cost = weight * (1 - float(u @ want)) if want is not None else 0.0
            for n in s.neighbours[m]:
                v = _unit(s.pos[n] - s.pos[m])
                cost += 6 * max(0.0, float(v @ u) - 0.75)
            tip = s.pos[m] + u * r
            if m in s.labels:  # point at the atom itself, not at its hydrogens
                cost += 3 * any(_inside(tip, b, 2.0) for b in s.labels[m].attached)
            out.append((tip, u, cost))
        return out

    def _best_curve(self, arrow, others, dots, pairs, used):
        starts, ends = self._starts(arrow, pairs, used), self._ends(arrow)
        curves, base, slot = [], [], []
        for (p0, d0, c0, k), (p3, d3, c3) in itertools.product(starts, ends):
            chord = max(math.hypot(*(p3 - p0)), 9.0)
            for f in (0.28, 0.36, 0.45, 0.55, 0.7, 0.95) + ((1.25,) if chord < 12 else ()):
                length = f * chord
                curves.append((p0, p0 + d0 * length, p3 + d3 * length, p3))
                base.append(c0 + c3)
                slot.append(k)
        curves, base = np.array(curves), np.array(base)
        cost = base + self._curve_costs(curves, arrow, others, dots)
        i = int(cost.argmin())
        return curves[i], slot[i]

    def _curve_costs(self, curves, arrow, others, dots):
        pts = _samples(curves)  # (n, samples, 2)
        weight = np.ones(pts.shape[1])
        weight[-7:] = 2.0  # the head needs the most room
        cost = np.zeros(len(curves))
        for box in self.boxes:
            x, y = pts[..., 0], pts[..., 1]
            hit = (x > box[0] - 1) & (x < box[2] + 1) & (y > box[1] - 1) & (y < box[3] + 1)
            cost += 1.6 * (hit * weight).sum(axis=1)
        far0 = np.linalg.norm(pts - pts[:, :1], axis=-1) > 1.5
        far1 = np.linalg.norm(pts - pts[:, -1:], axis=-1) > 1.5
        for key, (s, bond) in self.bonds.items():
            d = _segment_distance(pts, s.pos[bond.begin], s.pos[bond.end])
            reach = 1.6 + (DOUBLE_GAP * 0.6 if bond.order > 1 else 0)
            hit = d < reach
            if key == frozenset(arrow.source):
                hit &= far0
            if key == frozenset(arrow.target):
                hit &= far1
            cost += 0.9 * (hit * weight).sum(axis=1)
            cost += 7.0 * _crosses(pts[:, 1:-1], s.pos[bond.begin], s.pos[bond.end])
        for dot in dots:
            cost += 1.5 * ((np.linalg.norm(pts - dot, axis=-1) < 2.4) * weight).sum(axis=1)
        for curve in others:
            line = _samples(curve[None])[0]
            d = np.linalg.norm(pts[:, :, None] - line[None, None], axis=-1)
            cost += 1.2 * ((d.min(axis=2) < 2.6) * weight).sum(axis=1)
            cost += 6.0 * (np.linalg.norm(pts[:, -1] - curve[3], axis=-1) < 4.0) * (arrow.electrons == 2)
        steps = np.diff(pts, axis=1)
        length = np.linalg.norm(steps, axis=-1).sum(axis=1)
        chord = np.linalg.norm(curves[:, 3] - curves[:, 0], axis=-1)
        cost += 0.05 * length + 0.5 * np.maximum(0, length / np.maximum(chord, 6) - 1.6)
        cost += 1.0 * np.maximum(0, 14 - length)  # too short to be read as an arrow
        # Bulge on one side only, and visibly curved.
        axis = curves[:, 3] - curves[:, 0]
        side = [
            axis[:, 0] * (curves[:, i, 1] - curves[:, 0, 1]) - axis[:, 1] * (curves[:, i, 0] - curves[:, 0, 0])
            for i in (1, 2)
        ]
        height = [v / np.maximum(chord, 1) for v in side]
        cost += 9.0 * (height[0] * height[1] < 0)
        cost += 1.0 * np.maximum(0, 4 - np.abs(height[0] + height[1]) / 2)
        # Sharp turns look broken.
        heading = np.unwrap(np.arctan2(steps[..., 1], steps[..., 0]), axis=1)
        bend = np.abs(np.diff(heading, axis=1))
        sizes = np.linalg.norm(steps, axis=-1)
        tight = bend / np.maximum((sizes[:, 1:] + sizes[:, :-1]) / 2, 0.05)
        cost += 3.0 * np.maximum(0, tight.max(axis=1) * np.maximum(chord, 8) - np.where(chord < 12, 4.5, 2.8))
        cost += 1.5 * np.maximum(0, bend.sum(axis=1) - 3.6)
        return cost

    # --- result

    def extent(self):
        boxes = [s.box() for s in self.species] + [b for p in self.plus for b in p.boxes]
        for curve in self.curves:
            pts = _samples(curve[None])[0]
            boxes.append((*(pts.min(axis=0) - 2), *(pts.max(axis=0) + 2)))
        for _, points in self.dots:
            boxes += [(p[0] - DOT, p[1] - DOT, p[0] + DOT, p[1] + DOT) for p in points]
        return _union(boxes)

    def level(self):
        """Height of the reaction arrow: the line of the contacts and plus signs."""
        return 0.0

    def positions(self):
        return {m: s.pos[m].copy() for s in self.species for m in s.maps}

    def number_line(self):
        """Lowest point of the drawing if a compound number goes below it."""
        return self.extent()[3] if any(s.number for s in self.species) else None

    def emit(self, scene, delta, number_line):
        for s in self.species:
            s.shift(delta)
            if s.number:
                box = s.box()
                scene.texts.append(
                    _text_label(
                        [(s.number, "normal")], (box[0] + box[2]) / 2, number_line, FONT, "number",
                        True, self.number,
                    )
                )  # fmt: skip
            atoms = [
                SceneAtom(
                    m, s.element(m), *map(float, s.pos[m]), int(s.state.charge(m)),
                    s.state.hydrogens[m], int(s.state.nonbonding[m]) % 2, s.labels.get(m),
                )
                for m in s.maps
            ]  # fmt: skip
            scene.molecules.append(SceneMolecule(atoms, _scene_bonds(s), self.number))
        for label in self.plus:
            _shift_label(label, *delta)
            label.step = self.number
            scene.texts.append(label)
        for m, points in self.dots:
            line = len(points) == 2 and self.owner[m].pair_gap == PAIR_LINE
            scene.dots.append(
                Dots(m, [tuple(map(float, p + delta)) for p in points], self.number, line)
            )
        for i, (arrow, curve) in enumerate(zip(self.arrows, self.curves), 1):
            scene.curved.append(_finish_curve(curve + delta, arrow.electrons, self.number, i))


_T = np.linspace(0, 1, 25)
_BASIS = np.stack([(1 - _T) ** 3, 3 * _T * (1 - _T) ** 2, 3 * _T**2 * (1 - _T), _T**3], axis=1)


def _samples(curves):
    return np.einsum("sk,nkd->nsd", _BASIS, curves)


def _finish_curve(curve, electrons, step, number):
    """Add the head and shorten the shaft so that it ends inside the head."""
    tip = curve[3]
    total = np.linalg.norm(np.diff(_samples(curve[None])[0], axis=0), axis=1).sum()
    size = HEAD * min(1.0, max(0.65, total / 14))
    fine = np.linspace(0, 1, 400)
    basis = np.stack([(1 - fine) ** 3, 3 * fine * (1 - fine) ** 2, 3 * fine**2 * (1 - fine), fine**3], axis=1)
    pts = basis @ curve
    away = np.linalg.norm(pts - tip, axis=1)
    index = max(int(np.nonzero(away > size * 0.95)[0][-1]), 1) if (away > size * 0.95).any() else 1
    u = _unit(tip - pts[index])
    cut = np.nonzero(away > size * NOTCH)[0]
    t = fine[cut[-1]] if len(cut) else 0.5
    p01, p12, p23 = (curve[i] + (curve[i + 1] - curve[i]) * t for i in range(3))
    p012, p123 = p01 + (p12 - p01) * t, p12 + (p23 - p12) * t
    end = p012 + (p123 - p012) * t
    # Run straight into the notch: ChemDraw continues the last direction for the head.
    notch = tip - u * size * NOTCH
    shaft = [curve[0], p01, notch - u * np.linalg.norm(end - p012), notch]
    kind = "full"
    if electrons == 1:
        # The barb goes on the outer side of the bend.
        chord, bulge = tip - curve[0], (curve[1] + curve[2]) / 2 - curve[0]
        kind = "left" if chord[0] * bulge[1] - chord[1] * bulge[0] < 0 else "right"
    return CurvedArrow(
        [tuple(map(float, p)) for p in curve],
        [tuple(map(float, p)) for p in shaft],
        _head(tip, u, kind, size / HEAD),
        electrons,
        step,
        number,
    )


def _head(tip, u, kind="full", scale=1.0, length=HEAD, half=HEAD_HALF):
    n = np.array([-u[1], u[0]])  # to the right of the direction of travel
    length, half = length * scale, half * scale
    back, notch = tip - u * length, tip - u * length * NOTCH
    points = {
        "full": [tip, back + n * half, notch, back - n * half],
        "left": [tip, back - n * half, notch],
        "right": [tip, back + n * half, notch],
    }[kind]
    return Head([tuple(map(float, p)) for p in points], kind)


def _big_head(tip, u, kind="full"):
    return _head(tip, u, kind, length=BIG_HEAD, half=BIG_HEAD_HALF)


# --------------------------------------------------------------------------
# Reaction arrows


class ArrowLayout:
    def __init__(self, number, step, show_name):
        self.number, self.step = number, step
        self.above = [style_formula(t) for t in _balanced(step.above, 90, TEXT)]
        self.below = [style_formula(t) for t in _balanced(step.below, 90, TEXT)]
        self.name = [style_name(t) for t in _balanced(step.label if show_name else "", 78, TEXT, True)]
        widths = [_styled_width(t, TEXT) for t in self.above + self.below]
        widths += [_styled_width(t, TEXT, True) for t in self.name]
        self.width = max([42.0] + [w + 8 for w in widths])
        self.up = 6 + 10 * (len(self.above) + len(self.name)) + (2 if self.name else 0)
        self.down = 6 + 10 * len(self.below)

    def emit(self, scene, x, y):
        x0, x1 = x, x + self.width
        u, v = np.array([1.0, 0.0]), np.array([-1.0, 0.0])
        kind = self.step.type
        if kind == "equilibrium":
            g = 0.9
            lines = [(x0, y - g, x1 - 1, y - g), (x0 + 1, y + g, x1, y + g)]
            heads = [_big_head(np.array([x1, y - g]), u, "left"), _big_head(np.array([x0, y + g]), v, "left")]
        elif kind == "resonance":
            lines = [(x0 + 7, y, x1 - 7, y)]
            heads = [_big_head(np.array([x1, y]), u), _big_head(np.array([x0, y]), v)]
        else:
            lines, heads = [(x0, y, x1 - 7, y)], [_big_head(np.array([x1, y]), u)]
        scene.arrows.append(ReactionArrow(kind, lines, heads, (x0, y), (x1, y), self.number))
        centre, base = (x0 + x1) / 2, y - 5.5
        for styled in reversed(self.above):
            scene.texts.append(_text_label(styled, centre, base, TEXT, "condition", step=self.number))
            base -= 10
        base -= 2
        for styled in reversed(self.name):
            scene.texts.append(_text_label(styled, centre, base, TEXT, "step-label", True, self.number))
            base -= 10
        base = y + 5.5 + CAP * TEXT
        for styled in self.below:
            scene.texts.append(_text_label(styled, centre, base, TEXT, "condition", step=self.number))
            base += 10


# --------------------------------------------------------------------------
# Page


def layout_for_chemdraw(mechanism: Mechanism) -> Scene:
    """ChemDraw files have circled charges and no lone pairs."""
    return layout(replace(mechanism, lone_pair_style="none"), circled=True)


def layout(mechanism: Mechanism, circled=False) -> Scene:
    numbers = match_compounds(mechanism)[0]

    def make(smiles):
        return Species(smiles, pair_gap, circled, numbers.get(smiles, ""))

    show_all = mechanism.show_lone_pairs == "all"
    pair_gap = {"lines": PAIR_LINE, "dots": PAIR_GAP, "none": None}[mechanism.lone_pair_style]
    states, previous, groups, made = [], {}, [], []
    for number, step in enumerate(mechanism.steps, 1):
        species = [make(s) for s in step.reactants]
        used = {m for s in species for m in s.maps}
        # By-products that the next step does not use are still shown, once.
        species += [make(s) for s in made if not used & set(Species(s).maps)]
        state = StateLayout(number, species, previous, groups, step.arrows, show_all)
        states.append(state)
        previous, made = state.positions(), step.products
        groups = [s.key for s in species]
    states.append(StateLayout(len(mechanism.steps) + 1, [make(s) for s in made], previous, groups, [], show_all))
    arrows = [ArrowLayout(i, step, mechanism.show_step_names) for i, step in enumerate(mechanism.steps, 1)]

    gap = 12.0
    rows, width = [[states[0]]], _wide(states[0])
    for arrow, state in zip(arrows, states[1:]):
        extra = gap + arrow.width + gap + _wide(state)
        if width + extra > ROW_WIDTH:
            rows.append([])
            width = -gap
        rows[-1] += [arrow, state]
        width += extra

    scene = Scene(title=mechanism.title)
    y = MARGIN
    if mechanism.title and mechanism.show_title:
        styled = style_name(mechanism.title)
        w = _styled_width(styled, 12, True)
        scene.texts.append(_text_label(styled, MARGIN + w / 2, y + CAP * 12, 12, "title", True))
        scene.width = MARGIN + w
        y += 12 + 14
    for row in rows:
        up = max(i.up if isinstance(i, ArrowLayout) else i.level() - i.extent()[1] for i in row)
        down = max(i.down if isinstance(i, ArrowLayout) else i.extent()[3] - i.level() for i in row)
        axis, x = y + up, MARGIN
        # The numbers of a row stand on one line below its molecules.
        lines = [i.number_line() for i in row if isinstance(i, StateLayout)]
        lines = [line for line in lines if line is not None]
        number_line = max(lines, default=0) + 5 + CAP * FONT
        if lines:
            down = max(down, number_line)
        for item in row:
            if isinstance(item, ArrowLayout):
                item.emit(scene, x, axis)
                x += item.width + gap
            else:
                box = item.extent()
                item.emit(scene, np.array([x - box[0], axis - item.level()]), axis + number_line)
                x += box[2] - box[0] + gap
        scene.width = max(scene.width, x - gap)
        y = axis + down + 26
    scene.width += MARGIN
    scene.height = y - 26 + MARGIN
    return scene


def _wide(state):
    box = state.extent()
    return box[2] - box[0]

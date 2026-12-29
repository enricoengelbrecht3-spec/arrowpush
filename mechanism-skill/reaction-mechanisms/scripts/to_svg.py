"""Write a scene as SVG. No chemistry and no layout decisions here."""

from __future__ import annotations

from xml.sax.saxutils import escape

from layout import CIRCLE, DOT, LINE, PAIR_WIDTH

ACCENT = "#c0162c"
FONT_FAMILY = "Arial, Helvetica, sans-serif"


def _n(value):
    text = f"{value:.2f}".rstrip("0").rstrip(".")
    return "0" if text == "-0" else text


def _points(points):
    return " ".join(f"{_n(x)},{_n(y)}" for x, y in points)


def _polygon(points, css, fill):
    return f'<path class="{css}" d="M{" L".join(f"{_n(x)} {_n(y)}" for x, y in points)} Z" fill="{fill}"/>'


def _line(line, css):
    x1, y1, x2, y2 = map(_n, line)
    return f'<line class="{css}" x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}"/>'


def _text(label, css):
    weight = ' font-weight="bold"' if label.bold else ""
    spans = "".join(
        f'<tspan x="{_n(r.x)}" y="{_n(r.y)}" font-size="{_n(r.size)}">{escape(r.text)}</tspan>'
        for r in label.runs
        if r.style != "circle"
    )
    return f'<text class="{css}" xml:space="preserve"{weight}>{spans}</text>'


def _circled(run):
    """A charge as the circled symbol of ChemDraw."""
    x, y, arm = run.x + CIRCLE, run.y, 2.0
    cross = f"M{_n(x - arm)} {_n(y)}h{_n(2 * arm)}"
    if run.text == "+":
        cross += f"M{_n(x)} {_n(y - arm)}v{_n(2 * arm)}"
    return (
        f'<g class="charge" fill="none" stroke="#000000" stroke-width="{LINE}">'
        f'<circle cx="{_n(x)}" cy="{_n(y)}" r="3.75"/><path d="{cross}"/></g>'
    )


def to_svg(scene, transparent=False, red=False):
    accent = ACCENT if red else "#000000"
    w, h = _n(scene.width), _n(scene.height)
    out = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{_n(scene.width * 4 / 3)}" height="{_n(scene.height * 4 / 3)}" viewBox="0 0 {w} {h}">',
        f"<title>{escape(scene.title or 'Reaction mechanism')}</title>",
    ]
    if not transparent:
        out.append(f'<rect class="background" width="{w}" height="{h}" fill="#ffffff"/>')
    out.append(
        f'<g stroke="#000000" stroke-width="{LINE}" stroke-linecap="round" '
        f'stroke-linejoin="round" fill="none">'
    )
    for molecule in scene.molecules:
        out.append(f'<g class="molecule step-{molecule.step}">')
        for bond in molecule.bonds:
            css = f"bond {bond.stereo}".strip()
            if bond.polygon:
                out.append(_polygon(bond.polygon, css, "#000000"))
            out += [_line(line, css) for line in bond.lines]
        out.append("</g>")
    for arrow in scene.arrows:
        out.append(f'<g class="reaction-arrow {arrow.kind} step-{arrow.step}">')
        out += [_line(line, "shaft") for line in arrow.lines]
        out += [_polygon(head.points, "head", "#000000") for head in arrow.heads]
        out.append("</g>")
    out.append("</g>")
    out.append(f'<g fill="#000000" font-family="{FONT_FAMILY}">')
    for molecule in scene.molecules:
        for atom in molecule.atoms:
            if atom.label:
                out.append(_text(atom.label, f"atom step-{molecule.step}"))
                out += [_circled(run) for run in atom.label.runs if run.style == "circle"]
    for label in scene.texts:
        out.append(_text(label, f"{label.kind} step-{label.step}" if label.step else label.kind))
    for dots in scene.dots:
        kind = "lone-pair" if len(dots.points) == 2 else "radical"
        out.append(f'<g class="{kind} step-{dots.step}">')
        if dots.line:
            (x1, y1), (x2, y2) = dots.points
            out.append(
                f'<line x1="{_n(x1)}" y1="{_n(y1)}" x2="{_n(x2)}" y2="{_n(y2)}" '
                f'stroke="#000000" stroke-width="{PAIR_WIDTH}" stroke-linecap="round"/>'
            )
        else:
            out += [f'<circle cx="{_n(x)}" cy="{_n(y)}" r="{DOT}"/>' for x, y in dots.points]
        out.append("</g>")
    out.append("</g>")
    for arrow in scene.curved:
        a, b, c, d = arrow.shaft
        out.append(
            f'<g class="curved-arrow step-{arrow.step}" stroke="{accent}" stroke-width="0.8" '
            f'stroke-linecap="round" stroke-linejoin="round">'
        )
        out.append(
            f'<path class="shaft" fill="none" d="M{_n(a[0])} {_n(a[1])} C{_points([b, c, d])}"/>'
        )
        points = " L".join(f"{_n(x)} {_n(y)}" for x, y in arrow.head.points)
        out.append(f'<path class="head" d="M{points} Z" fill="{accent}" stroke-width="0.3"/>')
        out.append("</g>")
    out.append("</svg>")
    return "\n".join(out) + "\n"

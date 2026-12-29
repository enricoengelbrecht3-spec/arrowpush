"""Render every example (or the given JSON files) to out/ as SVG, PNG and CDXML.

NAME.chemdraw.png shows the layout of the ChemDraw file. It is drawn by this
script, not by ChemDraw, so it only helps to judge positions.
"""

import sys
import time
from pathlib import Path

import resvg_py

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "reaction-mechanisms" / "scripts"))

from layout import CIRCLE, layout_for_chemdraw  # noqa: E402
from mechanism import main  # noqa: E402
from model import load  # noqa: E402
from to_svg import to_svg  # noqa: E402


def png(svg):
    return bytes(resvg_py.svg_to_bytes(svg_string=svg, zoom=3, background="#ffffff"))


def chemdraw_preview(path):
    scene = layout_for_chemdraw(load(path))
    circles = "".join(
        f'<circle cx="{r.x + CIRCLE:.2f}" cy="{r.y:.2f}" r="3.75" fill="none" stroke="#000" stroke-width="0.6"/>'
        f'<path d="M{r.x + CIRCLE - 2:.2f} {r.y:.2f}h4{f"M{r.x + CIRCLE:.2f} {r.y - 2:.2f}v4" if r.text == "+" else ""}" '
        f'stroke="#000" stroke-width="0.6"/>'
        for m in scene.molecules for a in m.atoms if a.label for r in a.label.runs if r.style == "circle"
    )  # fmt: skip
    for molecule in scene.molecules:
        for atom in molecule.atoms:
            if atom.label:
                atom.label.runs = [r for r in atom.label.runs if r.style != "circle"]
    return png(to_svg(scene, mono=True).replace("</svg>", circles + "</svg>"))


files = [Path(p) for p in sys.argv[1:]] or [
    *sorted((ROOT / "reaction-mechanisms" / "examples").glob("*.json")),
    ROOT / "tests" / "radical_addition.json",
]
out = ROOT / "out"
out.mkdir(exist_ok=True)
for path in files:
    target = out / f"{path.stem}.svg"
    start = time.perf_counter()
    if main(["render", str(path), "-o", str(target), "--cdxml", str(target.with_suffix(".cdxml"))]):
        sys.exit(1)
    target.with_suffix(".png").write_bytes(png(target.read_text(encoding="utf-8")))
    (out / f"{path.stem}.chemdraw.png").write_bytes(chemdraw_preview(path))
    print(f"  {time.perf_counter() - start:.1f} s")

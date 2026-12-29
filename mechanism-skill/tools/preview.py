"""Render every example (or the given JSON files) to out/ as SVG, PNG and CDXML.

The SVG has the layout and the style of the ChemDraw file, so the PNG shows both.
"""

import sys
import time
from pathlib import Path

import resvg_py

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "reaction-mechanisms" / "scripts"))

from mechanism import main  # noqa: E402


def png(svg):
    return bytes(resvg_py.svg_to_bytes(svg_string=svg, zoom=3, background="#ffffff"))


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
    print(f"  {time.perf_counter() - start:.1f} s")

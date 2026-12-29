"""Check and draw reaction mechanisms.

python mechanism.py check  in.json
python mechanism.py render in.json -o out.svg [--png out.png] [--cdxml out.cdxml]
"""

from __future__ import annotations

import argparse
import sys

try:
    import rdkit  # noqa: F401
except ImportError:
    sys.exit("RDKit is missing. Install it with: python -m pip install rdkit")

from model import FormatError, load
from validate import validate


def check(path):
    """Load and validate; print the report. Returns the mechanism or None."""
    try:
        mechanism = load(path)
    except FormatError as exc:
        errors, warnings, mechanism = exc.errors, [], None
    else:
        report = validate(mechanism)
        errors, warnings = report.errors, report.warnings
    for text in errors:
        print(f"ERROR    {text}", file=sys.stderr)
    for text in warnings:
        print(f"WARNING  {text}", file=sys.stderr)
    if errors:
        print(f"\nFAILED: {len(errors)} error(s), {len(warnings)} warning(s)", file=sys.stderr)
        return None
    return mechanism


def main(argv=None):
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description="Check and draw reaction mechanisms.")
    commands = parser.add_subparsers(dest="command", required=True)
    sub = commands.add_parser("check", help="validate a mechanism file")
    sub.add_argument("input")
    sub = commands.add_parser("render", help="validate, then draw")
    sub.add_argument("input")
    sub.add_argument("-o", "--output", required=True, metavar="OUT.svg")
    sub.add_argument("--cdxml", metavar="OUT.cdxml", help="also write an editable ChemDraw file")
    sub.add_argument("--png", metavar="OUT.png", help="also write a PNG (needs resvg-py)")
    sub.add_argument("--transparent", action="store_true", help="no white background")
    sub.add_argument("--red", action="store_true", help="red curved arrows in the SVG")
    args = parser.parse_args(argv)

    if getattr(args, "png", None):
        try:
            import resvg_py
        except ImportError:
            print("ERROR    --png needs resvg-py: python -m pip install resvg-py", file=sys.stderr)
            return 1

    mechanism = check(args.input)
    if mechanism is None:
        return 1
    if args.command == "check":
        print(f"OK: {len(mechanism.steps)} step(s), electron bookkeeping is consistent")
        return 0

    from layout import layout, layout_for_chemdraw
    from to_svg import to_svg

    scene = layout(mechanism)
    files = {args.output: to_svg(scene, args.transparent, args.red)}
    if args.png:
        svg = files[args.output]
        background = None if args.transparent else "#ffffff"
        files[args.png] = bytes(resvg_py.svg_to_bytes(svg_string=svg, zoom=3, background=background))
    if args.cdxml:
        from to_cdxml import to_cdxml

        same = mechanism.lone_pair_style == "none"
        files[args.cdxml] = to_cdxml(scene if same else layout_for_chemdraw(mechanism))
    for path, content in files.items():
        try:
            with open(path, "wb") as handle:
                handle.write(content if isinstance(content, bytes) else content.encode("utf-8"))
        except OSError as exc:
            print(f"ERROR    Cannot write {path}: {exc.strerror}", file=sys.stderr)
            return 1
        print(f"Wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

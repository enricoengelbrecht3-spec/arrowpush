# arrowpush

A Claude skill, `reaction-mechanisms`, that creates organic reaction mechanisms
with curved electron-pushing arrows, checks the electron bookkeeping and draws
them. Claude writes only the chemistry as JSON; code does all the geometry.

**Limit:** a mechanism that passes the check has consistent electron
bookkeeping. This does not prove that the pathway is the real one, and the
arrows cannot prove stereochemistry.

## Use

```
python reaction-mechanisms/scripts/mechanism.py check  in.json
python reaction-mechanisms/scripts/mechanism.py render in.json -o out.svg [--cdxml out.cdxml]
```

The JSON format is described in `reaction-mechanisms/references/format.md`. To install
the skill, build the zip and upload `dist/reaction-mechanisms.zip` to Claude.

## Development

```
uv sync
uv run pytest                        # all tests
uv run python tools/preview.py       # draws all examples into out/
uv run python tools/build_skill.py   # writes dist/reaction-mechanisms.zip
```

The only runtime dependency is RDKit. The CDXML attributes
in `to_cdxml.py` follow files saved by ChemDraw 21 and 25. See `SPEC.md` for the full
specification.

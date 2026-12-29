# arrowpush

A Claude skill, `reaction-mechanisms`, that creates organic reaction mechanisms
with curved electron-pushing arrows, checks the electron bookkeeping and draws
them. Claude writes only the chemistry as JSON; code does all the geometry.

**Limit:** a mechanism that passes the check has consistent electron
bookkeeping. This does not prove that the pathway is the real one, and the
arrows cannot prove stereochemistry.

## Development

```
uv sync
uv run pytest
uv run python reaction-mechanisms/scripts/mechanism.py check reaction-mechanisms/examples/sn2.json
```

The only runtime dependency is RDKit. See `SPEC.md` for the full specification.

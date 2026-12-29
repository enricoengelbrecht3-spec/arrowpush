"""Pack the skill folder into dist/reaction-mechanisms.zip."""

import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SKILL = ROOT / "reaction-mechanisms"


def build(target=ROOT / "dist" / "reaction-mechanisms.zip"):
    target.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(SKILL.rglob("*")):
            if path.is_file() and "__pycache__" not in path.parts and not path.name.startswith("."):
                archive.write(path, path.relative_to(ROOT).as_posix())
    return target


if __name__ == "__main__":
    print(f"Wrote {build()}")

"""Pack the plugin into dist/reaction-mechanisms.zip.

The zip has the usual plugin layout: .claude-plugin/plugin.json and skills/reaction-mechanisms/.
"""

import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SKILL = ROOT / "reaction-mechanisms"


def build(target=ROOT / "dist" / "reaction-mechanisms.zip"):
    target.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(SKILL.rglob("*")):
            if path.is_file() and "__pycache__" not in path.parts and not path.name.startswith("."):
                inside = path.relative_to(SKILL)
                if inside.parts[0] != ".claude-plugin":
                    inside = Path("skills", SKILL.name, inside)
                archive.write(path, inside.as_posix())
    return target


if __name__ == "__main__":
    print(f"Wrote {build()}")

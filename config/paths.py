"""Repository paths and machine settings for Python scripts.

    import sys; sys.path.insert(0, "config"); from paths import REPO, CONFIG

REPO is the repository root (CYS_REPO or the parent of this file); CONFIG holds the settings from
config/paths.yml, overridden by config/paths.local.yml and by CYS_<KEY> environment variables.
Scripts in this repository use paths relative to REPO and are run from the repository root.
"""
import os, re
from pathlib import Path

REPO = Path(os.environ.get("CYS_REPO", Path(__file__).resolve().parents[1])).resolve()


def _read(path):
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            m = re.match(r'^([a-z_]+):\s*"?([^"#]*)"?', line)
            if m:
                out[m.group(1)] = m.group(2).strip()
    return out


CONFIG = _read(REPO / "config" / "paths.yml")
CONFIG.update(_read(REPO / "config" / "paths.local.yml"))
for _k in list(CONFIG):
    CONFIG[_k] = os.environ.get("CYS_" + _k.upper(), CONFIG[_k]) or CONFIG[_k]

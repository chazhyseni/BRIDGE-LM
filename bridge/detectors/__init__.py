"""Reference detectors shipped with BRIDGE-LM.

Each sub-directory is an ordinary detector directory (``probe.npz`` and
``probe.json``). A bundled detector is addressed by its directory name
wherever a detector path is accepted.
"""

from __future__ import annotations

from pathlib import Path

from ..probe import META_FILE


def bundled() -> dict[str, Path]:
    """Name and location of every bundled detector."""
    root = Path(__file__).resolve().parent
    return {entry.name: entry for entry in sorted(root.iterdir()) if (entry / META_FILE).is_file()}


def resolve(model: str | Path) -> Path:
    """A detector directory, or the location of the bundled detector of that name."""
    path = Path(model)
    if path.is_dir():
        return path
    names = bundled()
    if str(model) in names:
        return names[str(model)]
    available = ", ".join(names) if names else "none"
    raise FileNotFoundError(f"{model}: neither a detector directory nor a bundled detector (bundled: {available})")

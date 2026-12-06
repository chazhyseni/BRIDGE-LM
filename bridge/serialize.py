"""Strict JSON output: NumPy values become plain Python, undefined numbers become ``null``."""

from __future__ import annotations

import json
import math
import re
from typing import Any, TextIO

import numpy as np


def to_jsonable(value: Any) -> Any:
    """Recursively convert ``value`` into standards-compliant JSON data."""
    if isinstance(value, dict):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return to_jsonable(value.tolist())
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        number = float(value)
        return number if math.isfinite(number) else None
    return value


def dump(value: Any, handle: TextIO, **kwargs: Any) -> None:
    """Write ``value`` as strict JSON followed by a newline."""
    json.dump(to_jsonable(value), handle, allow_nan=False, **kwargs)
    handle.write("\n")


_SCALAR_LIST = re.compile(r"\[\n\s*([^\[\]{}]*?)\n\s*\]")


def dumps(value: Any, inline_lists: bool = False, **kwargs: Any) -> str:
    """``value`` as strict JSON; with ``inline_lists``, indented output keeps each list of scalars on one line."""
    text = json.dumps(to_jsonable(value), allow_nan=False, **kwargs)
    if inline_lists:  # a list holding a string with a bracket or brace is left as it is
        text = _SCALAR_LIST.sub(lambda m: "[" + ", ".join(re.split(r",\n\s*", m.group(1))) + "]", text)
    return text

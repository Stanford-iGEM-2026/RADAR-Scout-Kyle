"""Strict JSON writing for the dashboard payloads.

``json.dump`` emits bare ``NaN`` / ``Infinity`` by default. Python reads those
back happily, so nothing in the build ever complains — but they are not valid
JSON, and ``JSON.parse`` in the browser rejects the whole file. When the fetch
that consumed such a file was wrapped in a ``.catch(() => null)``, the panel it
fed simply vanished with no error anywhere: the keloid per-cell-type abundance
panel was missing for exactly this reason.

Writing through :func:`write_json` makes the failure impossible rather than
merely unlikely: non-finite floats become ``null``, and ``allow_nan=False`` turns
anything that still slips through into a loud exception at build time instead of
a silent hole in the portal.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any


def clean(obj: Any) -> Any:
    """Recursively replace non-finite floats with None.

    Also normalises numpy scalars, which ``json`` cannot serialise at all.
    """
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean(v) for v in obj]
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    # numpy scalars expose .item(); pandas NA/NaT are caught by the float branch
    item = getattr(obj, "item", None)
    if item is not None and hasattr(obj, "dtype"):
        return clean(item())
    return obj


def write_json(obj: Any, path: str | Path, **kwargs) -> None:
    """Write ``obj`` as strictly-valid JSON, or raise."""
    with open(path, "w") as fh:
        # allow_nan=False: if clean() somehow missed a non-finite value we want a
        # traceback here, not a file the browser silently refuses to parse.
        json.dump(clean(obj), fh, allow_nan=False, **kwargs)

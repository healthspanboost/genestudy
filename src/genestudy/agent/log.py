"""Append-only JSONL log of everything exchanged with the LLM API.

One line per event. Contains genome-derived data: keep the file private.
"""
from __future__ import annotations

import json
import threading
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def _default(o: Any) -> Any:
    if hasattr(o, "model_dump"):  # SDK (pydantic) objects
        return o.model_dump(mode="json", exclude_none=True)
    return str(o)


class ApiLog:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.session = uuid.uuid4().hex[:12]
        self._lock = threading.Lock()  # investigations call models from several threads

    def write(self, event: str, **data: Any) -> None:
        rec = {"ts": datetime.now(timezone.utc).isoformat(timespec="milliseconds"),
               "session": self.session, "event": event, **data}
        line = json.dumps(rec, default=_default, ensure_ascii=False) + "\n"
        with self._lock, open(self.path, "a", encoding="utf-8") as f:
            f.write(line)

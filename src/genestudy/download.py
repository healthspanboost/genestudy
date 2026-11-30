"""Shared helpers for fetching public reference files."""
from __future__ import annotations

import urllib.request
from pathlib import Path

USER_AGENT = "genestudy (open-source; https://github.com/healthspanboost/genestudy)"


def remote_release(url: str) -> str:
    """Server Last-Modified header, used as the release identifier."""
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.headers.get("Last-Modified", "unknown")


def download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=600) as resp, open(tmp, "wb") as out:
        while chunk := resp.read(1 << 20):
            out.write(chunk)
    tmp.replace(dest)
    return dest

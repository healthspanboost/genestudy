"""Shared helpers for fetching public reference files."""
from __future__ import annotations

import urllib.error
import urllib.request
from pathlib import Path
from urllib.parse import urlparse

USER_AGENT = "genestudy (open-source; https://github.com/healthspanboost/genestudy)"


class DownloadError(RuntimeError):
    """A reference file could not be fetched. The message names the site and a workaround."""

    def __init__(self, url: str, err: Exception):
        reason = getattr(err, "reason", None) or err
        self.url = url
        super().__init__(
            f"Could not download from {urlparse(url).hostname}: {reason}\n"
            f"  URL: {url}\n"
            f"  Your network may block this site. You can download the file in a browser,\n"
            f"  put it in one folder with the others, and import with --dir <folder>.")


def _open(req: urllib.request.Request, timeout: int):
    try:
        return urllib.request.urlopen(req, timeout=timeout)
    except (urllib.error.URLError, OSError) as e:
        raise DownloadError(req.full_url, e) from e


def remote_release(url: str) -> str:
    """Server Last-Modified header, used as the release identifier."""
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    with _open(req, 60) as resp:
        return resp.headers.get("Last-Modified", "unknown")


def download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with _open(req, 600) as resp, open(tmp, "wb") as out:
            while chunk := resp.read(1 << 20):
                out.write(chunk)
    except (urllib.error.URLError, OSError) as e:  # dropped mid-transfer
        tmp.unlink(missing_ok=True)
        raise e if isinstance(e, DownloadError) else DownloadError(url, e) from e
    tmp.replace(dest)
    return dest


def obtain(url: str, cache_dir: Path, local_dir: Path | None = None,
           filename: str | None = None) -> Path:
    """Use the file from `local_dir` if the user put it there; otherwise download it."""
    name = filename or url.rsplit("/", 1)[-1].split("?")[0]
    if local_dir and (Path(local_dir) / name).exists():
        return Path(local_dir) / name
    return download(url, Path(cache_dir) / name)


def release_or_local(check, local_dir: Path | None) -> str:
    """Remote release id; with a local folder, tolerate the site being unreachable."""
    try:
        return check()
    except DownloadError:
        if local_dir:
            return "local files"
        raise

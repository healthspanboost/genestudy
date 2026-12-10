"""Plain-language diagnosis when a database file can't be opened or created."""
from __future__ import annotations

import os
from pathlib import Path


def _in_docker() -> bool:
    return Path("/.dockerenv").exists()


def diagnose(path: str | Path, label: str = "Database", need_write: bool = False) -> str | None:
    """Why `path` can't be used, or None if it looks fine."""
    p = Path(path).resolve()
    uid = os.getuid()
    docker = _in_docker()
    fix_owner = ("Run docker with --user $(id -u):$(id -g) so the container acts as you."
                 if docker else "Fix the permissions (chmod/chown) or choose another folder.")
    if p.exists():
        st = p.stat()
        if not os.access(p, os.R_OK) or (need_write and not os.access(p, os.W_OK)):
            return (f"{label} {p} is not {'writable' if need_write else 'readable'} "
                    f"(owner uid {st.st_uid}, mode {oct(st.st_mode & 0o777)}; running as uid "
                    f"{uid}). {fix_owner}")
        if need_write and not os.access(p.parent, os.W_OK):
            return (f"Folder {p.parent} is not writable (running as uid {uid}); SQLite needs it "
                    f"for its journal file. {fix_owner}")
        return None
    d = p.parent
    if not d.exists():
        return f"{label} {p}: folder {d} does not exist."
    if not os.access(d, os.W_OK):
        st = d.stat()
        msg = (f"{label} {p} does not exist and can't be created: folder {d} is not writable "
               f"(owner uid {st.st_uid}, running as uid {uid}). {fix_owner}")
        if docker and st.st_uid == 0:
            msg += (" The folder is owned by root: if it didn't exist on your computer, Docker "
                    "created it as root. Mount the folder that holds your files, e.g. "
                    "-v \"$PWD\":/data.")
        return msg
    return None

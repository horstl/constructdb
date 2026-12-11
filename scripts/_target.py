"""Working out which database a script is about to open, before it opens it.

A script run by hand does not inherit the systemd unit's environment, so
without this it opens `<repo>/data/constructdb.sqlite3` — creates it, in
fact, empty — and reports cheerfully that there are no constructs. That
is the worst possible failure for a script whose whole job is to change
every construct: it looks like a clean no-op.

So the check happens here, and it happens *before* `app.config` is
imported, because importing that module creates the data directory as a
side effect. Scripts call `resolve()` first and import the application
only once it has returned.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _database_path() -> tuple[str, Path | None]:
    """The URL and, for SQLite, the file — the same rule app/config.py uses.

    Deliberately duplicated rather than imported: importing the real
    thing is what this is trying to avoid doing too early. The two must
    agree, which is what tests/test_scripts.py checks.
    """
    data_dir = Path(os.environ.get("CONSTRUCTDB_DATA", REPO / "data"))
    url = os.environ.get(
        "CONSTRUCTDB_DATABASE_URL",
        f"sqlite:///{data_dir / 'constructdb.sqlite3'}")
    if url.startswith("sqlite:///"):
        return url, Path(url[len("sqlite:///"):])
    return url, None


def resolve(data_dir: str | None = None, *, writing: bool,
            quiet: bool = False) -> Path | None:
    """Point at the right database or explain why the script is stopping.

    `data_dir` comes from --data-dir and is applied to the environment
    before anything reads it. Returns the SQLite path, or None for any
    other backend, and exits rather than returning when the database is
    not there.

    `quiet` suppresses only the line naming the database, for a cron job
    that should say nothing when there is nothing to say. Anything that
    stops the script is still printed, to stderr, where cron will mail
    it.
    """
    if data_dir:
        os.environ["CONSTRUCTDB_DATA"] = str(Path(data_dir).expanduser())

    url, path = _database_path()
    if path is None:
        if not quiet:
            print(f"database: {url}")
        return None

    if not path.exists():
        print(f"No database at {path}", file=sys.stderr)
        print(file=sys.stderr)
        print("That is where this script looks when nothing tells it "
              "otherwise, which is almost never where the live database "
              "is. Point it at the real one:", file=sys.stderr)
        print(file=sys.stderr)
        print(f"    {Path(sys.argv[0]).name} --data-dir /var/lib/constructdb "
              "...", file=sys.stderr)
        print(file=sys.stderr)
        print("or set CONSTRUCTDB_DATA, as the systemd unit does. The "
              "directory the unit uses is in its Environment= line:",
              file=sys.stderr)
        print("    systemctl show constructdb -p Environment",
              file=sys.stderr)
        sys.exit(2)

    if not quiet:
        print(f"database: {path}")

    # Writing as root leaves root-owned -wal and -shm files beside the
    # database, and the service, which runs as another user, then cannot
    # write to its own database. A read-only pass is harmless.
    if writing and hasattr(os, "geteuid") and os.geteuid() == 0:
        try:
            owner = path.owner()
        except Exception:                           # noqa: BLE001
            owner = None
        # Only a problem when the database belongs to somebody else. A
        # database root owns is one root may write to.
        if owner is None or owner == "root":
            return path
        print(file=sys.stderr)
        print(f"Refusing to write as root: that would leave root-owned "
              f"journal files next to a database owned by {owner}, and "
              f"the service would stop being able to write to it.",
              file=sys.stderr)
        print(f"Run it as that user instead:", file=sys.stderr)
        print(f"    sudo -u {owner} {sys.executable} "
              f"{' '.join(sys.argv)}", file=sys.stderr)
        print("(--dry-run is fine as root: it writes nothing.)",
              file=sys.stderr)
        sys.exit(2)

    return path

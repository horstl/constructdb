"""Configuration, read from the environment with sane defaults.

Settings are read from environment variables so that nothing secret has to
live in the repository. In production the systemd unit supplies them.
"""

from __future__ import annotations

import os
import secrets
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = Path(os.environ.get("CONSTRUCTDB_DATA", BASE_DIR / "data"))
DATA_DIR.mkdir(parents=True, exist_ok=True)

DATABASE_URL = os.environ.get(
    "CONSTRUCTDB_DATABASE_URL", f"sqlite:///{DATA_DIR / 'constructdb.sqlite3'}"
)

# Shared password for the whole group. Access is already restricted to the
# institute IP range at the reverse proxy; this is a second, weak layer, not
# the primary control.
SHARED_PASSWORD = os.environ.get("CONSTRUCTDB_PASSWORD", "change-me")

# A second password that gets in but cannot change anything: for a student
# before they are shown how, for a visiting collaborator, for a screen in
# the lab. The password decides the role, so there is nothing to choose at
# the login box and nothing to get wrong.
#
# Left unset there is no viewer role at all, which is the right default:
# an empty password must never be the one that happens to match. Setting
# it to the editor password is refused for the same reason.
VIEWER_PASSWORD = os.environ.get("CONSTRUCTDB_VIEWER_PASSWORD", "").strip()
if VIEWER_PASSWORD and VIEWER_PASSWORD == SHARED_PASSWORD:
    raise RuntimeError(
        "CONSTRUCTDB_VIEWER_PASSWORD is the same as CONSTRUCTDB_PASSWORD. "
        "One of them would silently decide the role; set them differently "
        "or leave the viewer one unset.")

# Used to sign the session cookie. Generated per start if not supplied,
# which simply means everyone is logged out when the service restarts.
SECRET_KEY = os.environ.get("CONSTRUCTDB_SECRET_KEY") or secrets.token_hex(32)

SITE_NAME = os.environ.get("CONSTRUCTDB_SITE_NAME", "ConstructDB")

# Optional eLabFTW integration. Left empty, the construct page simply shows
# a link field that users fill in by hand.
ELABFTW_URL = os.environ.get("CONSTRUCTDB_ELABFTW_URL", "")
ELABFTW_API_KEY = os.environ.get("CONSTRUCTDB_ELABFTW_API_KEY", "")

CHARGE_PH = float(os.environ.get("CONSTRUCTDB_CHARGE_PH", "7.0"))

# How long a deleted construct stays recoverable in the trash. Nothing is
# removed automatically by the application itself: the purge script has to
# run, normally from cron, so a deletion can always be undone up to the
# moment someone runs it.
TRASH_RETENTION_DAYS = int(os.environ.get("CONSTRUCTDB_TRASH_DAYS", "180"))

# How far back the saved versions of a construct go. Same default and the
# same rule: nothing disappears until the purge script runs. Kept as its
# own setting because the two answer different questions — one is how
# long you have to notice a deletion, the other how far back you can read
# what a construct used to be.
REVISION_RETENTION_DAYS = int(
    os.environ.get("CONSTRUCTDB_REVISION_DAYS", "180"))

# Upload ceiling for a structure model. A predicted model of a large
# protein is a few megabytes; anything far beyond that is usually a
# trajectory or a whole asymmetric unit with every water in it.
MAX_STRUCTURE_BYTES = int(os.environ.get("CONSTRUCTDB_MAX_STRUCTURE_MB", "40")) * 1_000_000

# An order confirmation is a few kilobytes of text. A file far larger than
# this is not an order, and parsing it would be a waste of everyone's time.
MAX_ORDER_BYTES = int(os.environ.get("CONSTRUCTDB_MAX_ORDER_KB", "4000")) * 1000

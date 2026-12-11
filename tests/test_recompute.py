"""The script that brings old constructs up to the current calculations.

Nothing is recomputed on its own: a construct keeps the numbers it was
given when it was entered. That is the right default — numbers in a
thesis should not change under you — but it means an upgrade that changes
how a protein is derived reaches only the constructs entered afterwards.
This script is the other half of that bargain, so it has to be safe to
run on a live database and honest about what it changed.
"""

import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-recompute-")
ENV = dict(os.environ,
           CONSTRUCTDB_DATA=TMP,
           CONSTRUCTDB_DATABASE_URL=f"sqlite:///{TMP}/recompute.sqlite3",
           CONSTRUCTDB_PASSWORD="testpw",
           CONSTRUCTDB_SECRET_KEY="0" * 64)
os.environ.update(ENV)

from fastapi.testclient import TestClient      # noqa: E402

from app.db import SessionLocal                # noqa: E402
from app.main import app                       # noqa: E402
from app.models import Construct               # noqa: E402
from tests.build_fixtures import (             # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture,
)

SCRIPT = ROOT / "scripts" / "recompute_properties.py"
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
client = TestClient(app)
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def run(*args):
    done = subprocess.run([sys.executable, str(SCRIPT), *args],
                          env=ENV, capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def main() -> int:
    vector, insert, _ = build_golden_gate_fixture()
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG,
        "processing": '[{"name": "TEV", "motif": "ENLYFQ", '
                      '"cut_after": 6, "terminus": "N"}]'})
    for name in ("first", "second"):
        client.post("/constructs/new", data={
            "project_id": "1", "name": name, "vector_ids": ["1"],
            "insert_sequence": insert})

    print("on a database that is already current:")
    code, out = run("--dry-run")
    check("it runs", code == 0, out.strip().splitlines()[-1:])
    check("and finds nothing to do", "0 changed" in out, out)

    # Age one construct by hand, the way the Met-excision build left it:
    # a protein one residue short and a mass 131.2 Da light.
    with SessionLocal() as session:
        old = session.query(Construct).order_by(Construct.id).first()
        identifier = old.identifier
        old.full_protein = old.full_protein[1:]
        props = dict(old.properties_json)
        full = dict(props["full"])
        full["mw"] = round(full["mw"] - 131.2, 1)
        full["length"] -= 1
        props["full"] = full
        old.properties_json = props
        session.commit()

    print("on a construct left behind by an older version:")
    code, out = run("--dry-run")
    check("the dry run names it", identifier in out, out)
    check("and says what would change",
          "387 aa" in out and "42589.2 Da" in out, out)
    check("it writes nothing", "nothing written" in out)

    with SessionLocal() as session:
        again = session.query(Construct).order_by(Construct.id).first()
        check("the database is untouched after a dry run",
              again.properties_json["full"]["length"] == 386,
              str(again.properties_json["full"]["length"]))

    code, out = run()
    check("the real run reports the same change",
          "1 changed" in out and identifier in out, out)

    with SessionLocal() as session:
        fixed = session.query(Construct).order_by(Construct.id).first()
        check("the protein is derived again, not just its numbers",
              fixed.full_protein.startswith("M"),
              "recomputing the properties of a stale sequence would give "
              "new numbers for the wrong protein")
        check("and the mass follows it",
              fixed.properties_json["full"]["length"]
              == len(fixed.full_protein))
        check("the methionine shows up as the alternative mass",
              fixed.properties_json["full"]["mw_met_removed"] is not None)

    print("running it twice:")
    code, out = run()
    check("the second run changes nothing", "0 changed" in out, out)

    print("picking constructs by name:")
    code, out = run(identifier, "PET-9999", "--dry-run")
    check("only the named one is considered", "1 construct(s)" in out, out)
    check("and a name that does not exist is called out",
          "PET-9999 is not in the database" in out, out)

    print("what it leaves alone:")
    with SessionLocal() as session:
        kept = session.query(Construct).order_by(Construct.id).first()
        check("the identifier", kept.identifier == identifier)
        check("the name", kept.name == "first")
        check("the history", not kept.history_json
              or "recompute" not in str(kept.history_json).lower(),
              "a recomputation is not a change somebody made")

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all recompute tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""The script that re-judges stored sequencing reads.

A read is judged once, at upload, and the verdict is stored. So a change
to the judging rules does not reach the reads already in the database —
which is the right default, but it means the only way to apply a new
rule to old data is this script.

What has to be true of it: it re-derives the verdict from the trace
rather than from the stored report, it corrects a stale verdict, a
dry run writes nothing, and a read whose file has gone from disk is
reported rather than silently reset.
"""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-recheck-")
ENV = dict(os.environ,
           CONSTRUCTDB_DATA=TMP,
           CONSTRUCTDB_DATABASE_URL=f"sqlite:///{TMP}/recheck.sqlite3",
           CONSTRUCTDB_PASSWORD="testpw",
           CONSTRUCTDB_SECRET_KEY="0" * 64)
os.environ.update(ENV)

from fastapi.testclient import TestClient      # noqa: E402
from sqlalchemy import select                   # noqa: E402

from app.db import SessionLocal                 # noqa: E402
from app.main import app                        # noqa: E402
from app.models import Construct                # noqa: E402
from tests.build_ab1 import build, read_of      # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture,
)

SCRIPT = ROOT / "scripts" / "recheck_reads.py"
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = '[{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]'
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


def state_of(identifier="PET-0001"):
    with SessionLocal() as session:
        c = session.scalar(select(Construct)
                           .where(Construct.identifier == identifier))
        return c.verification.get("state")


def main() -> int:
    vector, insert, _ = build_golden_gate_fixture()
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV})
    client.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase", "vector_ids": ["1"],
        "insert_sequence": insert})

    with SessionLocal() as session:
        c = session.scalar(select(Construct)
                           .where(Construct.identifier == "PET-0001"))
        plasmid = c.assembled_sequence
        cds_start = plasmid.find(c.cds[:45])

    # one clean read, and one with a gap inside a dye blob
    fwd, q1 = read_of(plasmid, start=cds_start - 50, length=800,
                      tail_from=700)
    rev, q2 = read_of(plasmid, start=cds_start + 380, length=820,
                      tail_from=700, reverse=True)
    for name, (seq, qual), primer in [("fwd.ab1", (fwd, q1), "T7"),
                                      ("rev.ab1", (rev, q2), "T7term")]:
        client.post("/constructs/PET-0001/reads",
                    files={"read_files": (name, build(seq, qual, name[:3]),
                                          "application/octet-stream")},
                    data={"primer": primer})

    print("a database already in step:")
    code, out = run("--dry-run")
    check("the script runs", code == 0, out.strip().splitlines()[-1:])
    check("it names the database", "database:" in out)
    check("it counts the reads", "2 read(s)" in out, out.splitlines()[1])
    check("and changes nothing", "0 read(s) changed" in out
          and "0 verdict(s) changed" in out)

    print("a verdict left behind by an older version:")
    # exactly the case this exists for: the stored report says one thing,
    # the trace says another. Faked by editing the stored report, which
    # is what an upgrade effectively does.
    with SessionLocal() as session:
        c = session.scalar(select(Construct)
                           .where(Construct.identifier == "PET-0001"))
        record = c.reads[0]
        stale = dict(record.report)
        stale["differences"] = [{
            "kind": "substitution", "plasmid_position": 123,
            "expected": "A", "observed": "G", "quality": 55,
            "read_position": 60, "in_cds": True, "cassette": "",
            "codon_number": 9, "aa_expected": "K", "aa_observed": "E",
            "silent": False, "text": "invented by an older version"}]
        record.report_json = stale
        c.verification_json = {"state": "mismatch", "covered_pct": 100.0,
                               "gaps": [], "n_differences": 1,
                               "explanation": "stale"}
        session.commit()
    check("the stale verdict is in place", state_of() == "mismatch")

    code, out = run("--dry-run")
    check("a dry run reports the correction",
          "1 read(s) changed" in out and "verdict mismatch →" in out,
          [l.strip() for l in out.splitlines() if "verdict" in l][:1])
    check("but writes nothing", state_of() == "mismatch",
          "a dry run that writes is worse than no dry run")

    code, out = run()
    check("the real run fixes it", code == 0 and state_of() == "confirmed",
          state_of())
    check("and says so", "1 verdict(s) changed" in out)

    code, out = run("--dry-run")
    check("running it again changes nothing",
          "0 read(s) changed" in out and "0 verdict(s) changed" in out,
          "it has to be safe to run twice")

    print("a read whose file has gone:")
    with SessionLocal() as session:
        c = session.scalar(select(Construct)
                           .where(Construct.identifier == "PET-0001"))
        path = Path(c.reads[0].stored_path)
        kept = path.read_bytes()
        path.unlink()
    code, out = run("--dry-run")
    check("it is reported, not reset",
          "file is gone from disk" in out and "1 read(s) have no file" in out)
    check("and the run still succeeds", code == 0)
    path.write_bytes(kept)

    print("picking out one construct:")
    code, out = run("--dry-run", "PET-0001")
    check("only that one is looked at", "1 construct(s)" in out)
    code, out = run("--dry-run", "PET-9999")
    check("an unknown identifier is named, not ignored",
          "PET-9999 is not in the database" in out)

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all recheck tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

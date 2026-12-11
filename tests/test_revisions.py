"""Saved versions of a construct, and putting one back.

The thing that would make this feature worse than useless is a restore
that half works — a construct whose name goes back but whose protein
does not, or one that comes back with a sequence that no longer follows
from its own insert. So most of what is checked here is not "the button
exists" but "after pressing it, the construct is byte-for-byte what it
was", compared field by field against a copy taken beforehand.

The second thing checked is that versions are taken at all, from every
route that changes anything, without the route having to ask. That is
the point of hanging the snapshot off the session rather than calling it
by hand, and it is worth a test that goes through the routes one by one.
"""

import datetime as dt
import json
import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-revisions-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/rev.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_VIEWER_PASSWORD"] = "viewpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app import revisions                       # noqa: E402
from app.db import SessionLocal                 # noqa: E402
from app.main import app                        # noqa: E402
from app.models import Construct, Revision      # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture, build_two_site_fixture,
)

VECTOR, INSERT, _ = build_golden_gate_fixture()
TWO = build_two_site_fixture()
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = json.dumps([{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6,
                   "terminus": "N", "required": True}])

client = TestClient(app)
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def state(identifier):
    """Everything derived about a construct, for comparing before/after."""
    with SessionLocal() as session:
        c = session.scalar(
            __import__("sqlalchemy").select(Construct)
            .where(Construct.identifier == identifier))
        return {
            "name": c.name, "comment": c.comment, "box": c.box,
            "insert": c.insert_sequence, "vector": c.vector.name,
            "assembled": c.assembled_sequence, "cds": c.cds,
            "mature": c.mature_protein, "full": c.full_protein,
            "properties": c.properties_json,
            "cassettes": [(k.position, k.insert_sequence, k.mature_protein)
                          for k in c.extra_cassettes],
            "elabftw": c.elabftw_url,
        }


def versions(identifier):
    with SessionLocal() as session:
        sa = __import__("sqlalchemy")
        c = session.scalar(sa.select(Construct)
                           .where(Construct.identifier == identifier))
        return list(session.scalars(
            sa.select(Revision).where(Revision.construct_id == c.id)
            .order_by(Revision.at, Revision.id)))


def version_ids(identifier):
    return [r.id for r in versions(identifier)]


def setup():
    r = client.post("/login", data={"password": "testpw"},
                    follow_redirects=False)
    assert r.status_code == 303
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/boxes", data={"name": "box 3", "location": "freezer A"})
    client.post("/people", data={"full_name": "Horst Lechner"})
    r = client.post("/vectors", data={
        "name": "pGGO08", "sequence": VECTOR, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV},
        follow_redirects=False)
    assert r.status_code == 303, r.text[:300]
    r = client.post("/vectors", data={
        "name": "pTwoSite", "sequence": TWO.vector, "method": "golden_gate",
        "enzyme": "BsaI", "enzyme2": "SapI",
        "orf_anchor": TWO.anchor_a, "orf_end_anchor": TWO.end_anchor_a,
        "orf_anchor2": TWO.anchor_b, "orf_end_anchor2": TWO.end_anchor_b,
        "processing": TEV}, follow_redirects=False)
    assert r.status_code == 303, r.text[:300]
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase", "vector_ids": ["1"],
        "insert_sequence": INSERT}, follow_redirects=False)
    assert r.status_code == 303, r.text[:300]


def main() -> int:
    setup()

    print("a version is written when the construct is entered:")
    check("there is one straight away", len(versions("PET-0001")) == 1,
          "otherwise the first correction has nothing to go back to")
    check("and it holds what was typed, not what was computed",
          "mature_protein" not in versions("PET-0001")[0].data
          and versions("PET-0001")[0].data["insert_sequence"] == INSERT)

    print("every route that changes something leaves one:")
    before = len(versions("PET-0001"))
    steps = [
        ("renaming", "/constructs/PET-0001/edit",
         {"name": "TrCutinase wild type"}),
        ("a comment", "/constructs/PET-0001/edit",
         {"name": "TrCutinase wild type", "comment": "from the 2019 order"}),
        ("a box", "/constructs/PET-0001/edit",
         {"name": "TrCutinase wild type", "comment": "from the 2019 order",
          "box_mode": "select", "box_id": "1"}),
        ("a link", "/constructs/PET-0001/edit",
         {"name": "TrCutinase wild type", "comment": "from the 2019 order",
          "box_mode": "select", "box_id": "1",
          "elabftw_url": "https://elab/experiments/7"}),
        ("a renumber", "/constructs/PET-0001/identifier",
         {"identifier": "PET-0042", "changed_by": "Horst"}),
    ]
    for label, url, data in steps:
        was = len(versions(data.get("identifier", "PET-0001").replace(
            "PET-0042", "PET-0001")))
        r = client.post(url, data=data, follow_redirects=False)
        now_id = "PET-0042" if url.endswith("/identifier") else "PET-0001"
        check(f"{label} is recorded", r.status_code == 303
              and len(versions(now_id)) == was + 1,
              f"{was} -> {len(versions(now_id))}")
    # renumbered: everything below uses the new identifier
    check("the versions followed the renumbered construct",
          len(versions("PET-0042")) == before + len(steps))

    print("a save that changes nothing does not:")
    was = len(versions("PET-0042"))
    client.post("/constructs/PET-0042/edit",
                data={"name": "TrCutinase wild type",
                      "comment": "from the 2019 order",
                      "box_mode": "select", "box_id": "1",
                      "elabftw_url": "https://elab/experiments/7"})
    check("no empty version written", len(versions("PET-0042")) == was,
          "a page saved twice should not fill the history")

    print("the history page:")
    page = client.get("/constructs/PET-0042/history").text
    stamps = re.findall(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2}",
                        page.split("<tbody>")[1].split("</tbody>")[0])
    check("lists them newest first", stamps == sorted(stamps, reverse=True),
          f"{len(stamps)} rows")
    check("says what each one changed",
          "comment" in page and "eLabFTW link" in page)
    check("the oldest is marked as the starting point",
          "entered into the database" in page)
    check("the newest is marked as current", ">now<" in page)
    check("a sequence is summarised, not printed",
          "insert sequence" not in page or INSERT[:40] not in page,
          "a version table full of 800 bp of DNA is unreadable")
    check("the construct page links to it",
          "/history" in client.get("/constructs/PET-0042").text)
    check("a box is named, not numbered",
          "box 3" in page and "box nothing → 1" not in page,
          "the snapshot stores ids; the page must not show them")
    check("and the box is listed once, not twice",
          page.count("box 3") == 1,
          "the construct keeps the name alongside the link; one row is "
          "enough")

    print("restoring:")
    earliest = version_ids("PET-0042")[0]
    page = client.get(f"/constructs/PET-0042/history?confirm={earliest}").text
    check("asks first, and says what would change",
          "would change" in page and "Restore this version" in page)
    check("and warns that the identifier is not part of it",
          "identifier is never restored" in page)

    was = len(versions("PET-0042"))
    r = client.post(f"/constructs/PET-0042/history/{earliest}/restore",
                    data={"changed_by": "Horst"}, follow_redirects=False)
    check("the restore goes through", r.status_code == 303, str(r.status_code))
    after = state("PET-0042")
    check("the name went back", after["name"] == "TrCutinase")
    check("the comment went back", after["comment"] == "")
    check("the link went back", after["elabftw"] == "")
    check("the identifier did not", "PET-0042" in client.get(
        "/constructs/PET-0042").text,
        "it is written on a tube")
    check("the restore is itself a version",
          len(versions("PET-0042")) == was + 1,
          f"{was} -> {len(versions('PET-0042'))}")
    check("so it can be undone in turn",
          "Restore" in client.get("/constructs/PET-0042/history").text)
    check("and it is attributed",
          versions("PET-0042")[-1].who == "Horst")

    print("a restore that has to reassemble:")
    original = state("PET-0042")
    second = build_golden_gate_fixture()[1]      # the same insert again
    mutated = INSERT.replace(INSERT[60:63], "TGG", 1)
    r = client.post("/constructs/PET-0042/correct", data={
        "insert_sequence": mutated, "vector_id": "1",
        "name": "TrCutinase point mutant", "changed_by": "Horst",
        "why": "wrong fragment ordered"}, follow_redirects=False)
    check("the correction went through", r.status_code == 303)
    changed = state("PET-0042")
    check("and really changed the protein",
          changed["mature"] != original["mature"],
          f"{len(original['mature'])} aa -> {len(changed['mature'])} aa")
    check("the reason was recorded with the version",
          versions("PET-0042")[-1].why == "wrong fragment ordered")
    page = client.get("/constructs/PET-0042/history").text
    check("a same-length correction says how it differs, not its length",
          "base different" in page or "bases different" in page,
          "'819 bp → 819 bp' is the least useful line this page "
          "could print")

    target = version_ids("PET-0042")[-2]
    r = client.post(f"/constructs/PET-0042/history/{target}/restore",
                    data={"changed_by": "Horst"}, follow_redirects=False)
    check("restoring the version before it works", r.status_code == 303)
    back = state("PET-0042")
    differs = [k for k in original if original[k] != back[k]]
    check("the construct is exactly what it was", not differs,
          "differs in " + ", ".join(differs) if differs else
          "every derived field included")
    check("including the assembled plasmid, byte for byte",
          back["assembled"] == original["assembled"])
    check("and the computed properties",
          back["properties"] == original["properties"],
          "recomputed from the restored insert, not copied out of the "
          "snapshot")

    print("a second cassette is part of the version:")
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "two genes", "vector_ids": ["2"],
        "insert_sequence": TWO.insert_a, "insert_sequence2": TWO.insert_b},
        follow_redirects=False)
    check("the two-cassette construct was made", r.status_code == 303,
          r.text[:200] if r.status_code != 303 else "")
    two = [c for c in re.findall(r"PET-\d{4}",
                                 client.get("/constructs").text)
           if c not in ("PET-0042",)]
    ident = sorted(set(two))[-1]
    whole = state(ident)
    check("it has two cassettes", len(whole["cassettes"]) == 1,
          "the first lives on the construct row itself")
    r = client.post(f"/constructs/{ident}/correct", data={
        "insert_sequence": TWO.insert_a, "insert_sequence2": "",
        "vector_id": "2", "name": "two genes"}, follow_redirects=False)
    check("dropping the second insert worked", r.status_code == 303)
    check("and it is gone", state(ident)["cassettes"] == [])
    back_to = version_ids(ident)[0]
    client.post(f"/constructs/{ident}/history/{back_to}/restore",
                data={"changed_by": "Horst"})
    check("restoring brings the second gene back",
          state(ident)["cassettes"] == whole["cassettes"],
          "with its own protein, reassembled")

    print("the trash is part of it too:")
    client.post(f"/constructs/{ident}/delete",
                data={"by": "Horst", "reason": "duplicate"})
    check("deleting leaves a version",
          versions(ident)[-1].data["deleted_at"] is not None)
    out = version_ids(ident)[-2]
    client.post(f"/constructs/{ident}/history/{out}/restore",
                data={"changed_by": "Horst"})
    with SessionLocal() as session:
        sa = __import__("sqlalchemy")
        c = session.scalar(sa.select(Construct)
                           .where(Construct.identifier == ident))
        check("and restoring takes it back out", c.deleted_at is None)

    print("pruning:")
    with SessionLocal() as session:
        sa = __import__("sqlalchemy")
        rows = list(session.scalars(sa.select(Revision)))
        old = rows[0]
        old.at = revisions.utcnow() - dt.timedelta(days=400)
        session.commit()
    with SessionLocal() as session:
        gone = revisions.prune(session, keep_days=183)
        session.commit()
    check("a version past the window is dropped", gone == 1, f"{gone}")
    with SessionLocal() as session:
        sa = __import__("sqlalchemy")
        # every construct still has at least one
        counts = {}
        for row in session.scalars(sa.select(Revision)):
            counts[row.construct_id] = counts.get(row.construct_id, 0) + 1
        check("every construct still has one",
              all(n >= 1 for n in counts.values()), str(counts))
    with SessionLocal() as session:
        for row in session.scalars(__import__("sqlalchemy").select(Revision)):
            row.at = revisions.utcnow() - dt.timedelta(days=400)
        session.commit()
    with SessionLocal() as session:
        revisions.prune(session, keep_days=183)
        session.commit()
    with SessionLocal() as session:
        sa = __import__("sqlalchemy")
        left = {}
        for row in session.scalars(sa.select(Revision)):
            left[row.construct_id] = left.get(row.construct_id, 0) + 1
        check("the most recent one survives however old it is",
              left and all(n == 1 for n in left.values()),
              "a construct nobody touched for a year still has a state")

    print("a viewer:")
    viewer = TestClient(app)
    viewer.post("/login", data={"password": "viewpw"})
    check("can read the versions",
          viewer.get("/constructs/PET-0042/history").status_code == 200)
    check("is not offered the restore button",
          "Restore" not in viewer.get(
              "/constructs/PET-0042/history").text)
    rid = version_ids("PET-0042")[0]
    check("and is refused if they post anyway",
          viewer.post(f"/constructs/PET-0042/history/{rid}/restore",
                      data={}, follow_redirects=False).status_code == 403)

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all revision tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

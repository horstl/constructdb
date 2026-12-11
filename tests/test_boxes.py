"""The box list: where the tubes are, as rows rather than as free text.

The same argument as the people table. A box typed by hand is three
boxes as soon as two people spell it differently, and "what is in box 3"
stops answering the question. What this adds beyond the people table is
the location, which is the thing somebody standing in a corridor
actually needs.
"""

import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-boxes-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/boxes.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app.db import SessionLocal                # noqa: E402
from app.main import app                       # noqa: E402
from app.models import Construct               # noqa: E402
from tests.build_fixtures import (             # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture,
)

VECTOR, INSERT, _ = build_golden_gate_fixture()
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
client = TestClient(app)
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def box_id(name):
    for m in re.finditer(r'href="[^"]*/boxes/(\d+)">([^<]+)</a>',
                         client.get("/boxes").text):
        if m.group(2).strip() == name:
            return int(m.group(1))
    return None


def setup():
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": VECTOR, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": "[]"})


def main() -> int:
    setup()

    print("before there are any boxes:")
    page = client.get("/constructs/new").text
    check("the form falls back to a text field",
          'name="box"' in page and 'name="box_id"' not in page,
          "a fresh installation is not blocked on filling the freezer first")
    check("it points at the box list", "/boxes" in page)
    client.post("/constructs/new", data={
        "project_id": "1", "name": "typed", "vector_ids": ["1"],
        "insert_sequence": INSERT, "box": "old scribbled box",
        "box_mode": "text"})
    check("and what is typed is kept",
          "old scribbled box" in client.get("/constructs").text)

    print("adding boxes:")
    r = client.post("/boxes", data={
        "name": "PETase box 3", "location": "freezer A, room BC 102.103"},
        follow_redirects=False)
    check("a box can be added", r.status_code == 303)
    client.post("/boxes", data={"name": "designs 2026",
                                "location": "−80 in the corridor"})
    page = client.get("/boxes").text
    check("both are listed",
          "PETase box 3" in page and "designs 2026" in page)
    check("with where they stand", "room BC 102.103" in page)
    r = client.post("/boxes", data={"name": " petase BOX 3 "},
                    follow_redirects=False)
    check("the same box twice is refused",
          "already+a+box" in (r.headers.get("location") or ""),
          "one box is one row however it is spelled")
    r = client.post("/boxes", data={"name": "  "}, follow_redirects=False)
    check("a nameless box is refused",
          "needs+a+name" in (r.headers.get("location") or ""))

    three = box_id("PETase box 3")
    check("each has a page", three is not None)

    print("picking one on a construct:")
    page = client.get("/constructs/new").text
    check("the field is a dropdown now",
          'name="box_id"' in page and 'name="box"' not in page)
    check("showing the location beside the name",
          "PETase box 3 — freezer A, room BC 102.103" in page,
          "which box is meant is the name; where to walk is the location")
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "stored properly", "vector_ids": ["1"],
        "insert_sequence": INSERT, "box_id": str(three),
        "box_mode": "select"}, follow_redirects=False)
    check("it is accepted", r.status_code == 303)
    page = client.get("/constructs").text
    check("the overview links the box",
          f'/boxes/{three}"' in page and "PETase box 3" in page)
    page = client.get(f"/boxes/{three}").text
    check("and the box page lists what is in it",
          "stored properly" in page and "PET-0002" in page)
    check("with the location at the top", "room BC 102.103" in page)

    print("free text that predates the list:")
    check("is still shown on the construct it is on",
          "old scribbled box" in client.get("/constructs").text,
          "nothing was migrated; picking a box from the dropdown is what "
          "links one")
    check("and the boxes page does not mention it",
          "old scribbled box" not in client.get("/boxes").text,
          "a page of boxes lists boxes; strings on constructs would read "
          "as a problem to somebody who has never seen the old field")

    print("editing and retiring:")
    r = client.post(f"/boxes/{three}/edit", data={
        "name": "PETase box 3", "location": "freezer B, room BC 102.104",
        "retired": "1"}, follow_redirects=False)
    check("a box can be moved and retired", r.status_code == 303)
    page = client.get(f"/boxes/{three}").text
    check("the new location shows", "room BC 102.104" in page)
    check("and it is marked out of use", "no longer in use" in page)
    check("what is in it is still listed", "PET-0002" in page,
          "a retired box still holds tubes")
    page = client.get("/constructs/new").text
    check("a retired box is not offered for new constructs",
          "PETase box 3" not in page)
    page = client.get("/constructs/PET-0002").text
    check("but stays selected on the construct that is in it",
          "PETase box 3" in page,
          "the tubes have not moved because the box was retired")

    print("deleting:")
    r = client.post(f"/boxes/{three}/delete", follow_redirects=False)
    check("a box with something in it is not deleted",
          "instead+of+deleting" in (r.headers.get("location") or ""))
    client.post("/boxes", data={"name": "typo box"})
    spare = box_id("typo box")
    r = client.post(f"/boxes/{spare}/delete", follow_redirects=False)
    check("an empty one is", r.status_code == 303)
    check("and is gone", box_id("typo box") is None)

    print("taking a construct back out of a box:")
    r = client.post("/constructs/PET-0002/edit", data={
        "name": "stored properly", "comment": "", "expression_notes": "",
        "ordered_from": "", "order_date": "", "box_id": "",
        "box_mode": "select"}, follow_redirects=False)
    check("the link can be cleared", r.status_code == 303)
    with SessionLocal() as session:
        c = session.query(Construct).filter_by(identifier="PET-0002").one()
        check("nothing is left pointing at the box",
              c.box_id is None and c.box == "")

    print("and the text field is not wiped by a form that has no dropdown:")
    with SessionLocal() as session:
        c = session.query(Construct).filter_by(identifier="PET-0001").one()
        c.box_id, c.box = None, "written by hand"
        session.commit()
    client.post("/constructs/PET-0001/edit", data={
        "name": "typed", "comment": "", "expression_notes": "",
        "ordered_from": "", "order_date": ""})
    with SessionLocal() as session:
        c = session.query(Construct).filter_by(identifier="PET-0001").one()
        check("it survives a save that did not mention it",
              c.box == "written by hand", c.box)

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all box tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

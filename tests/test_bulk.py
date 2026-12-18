"""Updating many constructs from an edited copy of the export.

The feature exists so that twenty constructs made the same way can have
the same sentence typed once. It is also the only way to change many
records at once, so most of what is checked here is what it refuses to
do: create, delete, or write back a number that is derived from the
sequence rather than typed by a person.

Everything goes through the web interface, as a person would do it:
download the workbook, edit cells, upload, read the preview, confirm.
"""

import html
import io
import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-bulk-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_VIEWER_PASSWORD"] = "viewpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient                  # noqa: E402
from openpyxl import load_workbook                         # noqa: E402
from sqlalchemy import select                              # noqa: E402

from app.db import SessionLocal                            # noqa: E402
from app.main import app                                   # noqa: E402
from app.models import Construct, Person                   # noqa: E402
from app.revisions import history as rev_history           # noqa: E402
from tests.build_fixtures import (END_ANCHOR_GG,           # noqa: E402
                                  build_golden_gate_fixture)

failures: list[str] = []
NOTES = "BL21(DE3), 18 °C, 0.1 mM IPTG overnight"


def check(label: str, ok, detail: str = "") -> None:
    print(f"  {'ok  ' if ok else 'FAIL'}  {label}"
          + (f"  -- {detail}" if detail else ""))
    if not ok:
        failures.append(label)


def main() -> int:
    vector, insert, _ = build_golden_gate_fixture()
    client = TestClient(app)
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/people", data={"full_name": "Horst Lechner"})
    client.post("/vectors", data={
        "name": "pGGO08", "sequence": vector, "method": "golden_gate",
        "enzyme": "BsaI",
        "orf_anchor": "ATGGGTTCTTCTCACCACCACCACCACCAC",
        "orf_end_anchor": END_ANCHOR_GG})
    for n in range(5):
        client.post("/constructs/new", data={
            "project_id": "1", "name": f"variant {n}",
            "vector_ids": ["1"], "insert_sequence": insert})

    def download():
        return load_workbook(io.BytesIO(client.get("/export.xlsx").content))

    def upload(book):
        buf = io.BytesIO()
        book.save(buf)
        return client.post("/export/update",
                           files={"workbook": ("edited.xlsx", buf.getvalue())})

    def plan_from(page: str) -> str:
        found = re.search(r'name="plan_json" value="(.*?)"', page, re.S)
        return html.unescape(found.group(1)) if found else ""

    def columns(sheet):
        return {cell.value: i + 1 for i, cell in enumerate(sheet[1])}

    def construct(identifier):
        with SessionLocal() as session:
            return session.scalar(select(Construct).where(
                Construct.identifier == identifier))

    print("the export link leads to a page, and the upload is folded away:")
    page = client.get("/export").text
    check("the page offers the download",
          "/export.xlsx" in page)
    check("the update is behind a fold, not in the open",
          "<details" in page and "Update records from an edited export" in page)

    print()
    print("a round trip fills a column in for the whole project:")
    book = download()
    sheet = book["Constructs"]
    col = columns(sheet)
    for row in range(2, sheet.max_row + 1):
        sheet.cell(row, col["Expression notes"]).value = NOTES
    sheet.cell(2, col["Comment"]).value = "first of the series"
    sheet.cell(2, col["Person"]).value = "Horst Lechner"
    page = upload(book).text
    check("the preview counts the rows it read", "5 row(s) read" in page,
          "5 rows")
    check("and the changes it would make", "7 change(s)" in page)
    check("nothing is written yet",
          (construct("PET-0001").expression_notes or "") == "",
          "the preview must not touch the database")

    client.post("/export/update/apply",
                data={"plan_json": plan_from(page), "changed_by": "hl",
                      "why": "same expression for the whole project"})
    with SessionLocal() as session:
        rows = session.scalars(select(Construct)
                               .order_by(Construct.id)).all()
        check("every construct got the notes",
              all(r.expression_notes == NOTES for r in rows),
              f"{sum(1 for r in rows if r.expression_notes == NOTES)}/5")
        check("the one comment went to the one construct",
              rows[0].comment == "first of the series"
              and all(not r.comment for r in rows[1:]))
        check("the person was linked, not typed",
              rows[0].person_id is not None
              and rows[0].owner_name == "Horst Lechner",
              rows[0].owner_name)

    print()
    print("it is recorded, and can be put back:")
    with SessionLocal() as session:
        row = session.scalar(select(Construct).where(
            Construct.identifier == "PET-0001"))
        revisions = rev_history(session, row)
        check("the change is a version of its own", len(revisions) >= 2,
              f"{len(revisions)} revision(s)")
        summary = revisions[0]["summary"] if revisions else ""
        check("named in the version's summary",
              "expression notes" in summary and "comment" in summary,
              summary[:70])
    check("and the construct's Versions page opens",
          client.get("/constructs/PET-0001/history").status_code == 200)

    print()
    print("a second upload of the same file changes nothing:")
    page = upload(download()).text
    check("the file matches the database", "Nothing to change" in page,
          "a no-op round trip must be a no-op")

    print()
    print("what it will not do:")
    book = download()
    sheet = book["Constructs"]
    col = columns(sheet)

    # a derived number, typed over in the spreadsheet
    before = (construct("PET-0002").properties or {}).get("mature", {}).get("mw")
    sheet.cell(3, col["MW mature (Da)"]).value = 99999
    sheet.cell(3, col["Mature protein (aa)"]).value = 7
    sheet.cell(3, col["Status"]).value = "ok ok ok"
    sheet.cell(3, col["Plasmid (bp)"]).value = 11
    # an identifier that is not in the database
    sheet.cell(4, col["ID"]).value = "PET-9999"
    sheet.cell(4, col["Comment"]).value = "should not be created"
    # a person who is not in the database
    sheet.cell(5, col["Person"]).value = "Nobody At All"
    # and one real edit, so the plan is not empty
    sheet.cell(6, col["Comment"]).value = "a real edit"
    page = upload(book).text

    check("a derived column is not even read",
          "99999" not in page and "ok ok ok" not in page,
          "the protein is worked out from the sequence, not from a cell")
    check("an unknown identifier is reported", "PET-9999" in page)
    check("an unknown person is reported", "Nobody At All" in page)
    check("only the real edit is proposed", "1 change(s)" in page)

    client.post("/export/update/apply",
                data={"plan_json": plan_from(page), "changed_by": "hl"})
    with SessionLocal() as session:
        after = (session.scalar(select(Construct).where(
            Construct.identifier == "PET-0002")).properties
            or {}).get("mature", {}).get("mw")
        check("the mature MW is a real number to begin with",
              isinstance(before, (int, float)) and before > 1000,
              f"{before}")
        check("and the spreadsheet did not change it",
              after == before, f"{before} -> {after}")
        check("no construct was created",
              session.scalar(select(Construct).where(
                  Construct.identifier == "PET-9999")) is None)
        check("no person was created",
              session.scalar(select(Person).where(
                  Person.full_name == "Nobody At All")) is None)
        check("none were deleted",
              len(session.scalars(select(Construct)).all()) == 5)
        check("and the real edit went through",
              (session.scalar(select(Construct).where(
                  Construct.identifier == "PET-0005")).comment
               == "a real edit"))

    print()
    print("a file that is not an export is refused, not half-applied:")
    from openpyxl import Workbook
    other = Workbook()
    other.active.title = "Sheet1"
    other.active["A1"] = "nothing to do with constructs"
    page = upload(other).text
    check("it says so", "No sheet named Constructs" in page)
    check("and offers no confirmation to click",
          'name="plan_json"' not in page)

    bad = client.post("/export/update",
                      files={"workbook": ("x.xlsx", b"not a spreadsheet")})
    check("a file that is not a spreadsheet is refused",
          bad.status_code == 400, str(bad.status_code))

    print()
    print("a viewer cannot reach it:")
    viewer = TestClient(app)
    viewer.post("/login", data={"password": "viewpw"})
    page = viewer.get("/export").text
    check("the download is still offered", "/export.xlsx" in page)
    check("but the update is not shown",
          "Update records from an edited export" not in page)
    denied = viewer.post("/export/update",
                         files={"workbook": ("edited.xlsx", b"x")})
    check("and posting to it is refused", denied.status_code in (403, 200)
          and "plan_json" not in denied.text, str(denied.status_code))

    print()
    if failures:
        print(f"{len(failures)} check(s) failed:")
        for name in failures:
            print(f"  - {name}")
        return 1
    print("all bulk-update tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

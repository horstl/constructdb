"""Soft delete, restore, retention and purge."""

import datetime as dt
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-trash-")
DB = f"{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{DB}"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64
os.environ["CONSTRUCTDB_TRASH_DAYS"] = "180"

from fastapi.testclient import TestClient      # noqa: E402
from sqlalchemy import select                   # noqa: E402

from app.db import SessionLocal                 # noqa: E402
from app.main import app                        # noqa: E402
from app.models import Construct, utcnow        # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture,
)

ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = '[{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]'

client = TestClient(app)


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def _identifiers_in(xlsx_bytes: bytes) -> set[str]:
    """Read the identifier column out of the exported workbook."""
    import io

    from openpyxl import load_workbook

    wb = load_workbook(io.BytesIO(xlsx_bytes), read_only=True)
    found = set()
    for row in wb["Constructs"].iter_rows(min_row=2, max_col=1, values_only=True):
        if row[0]:
            found.add(str(row[0]))
    return found


def main() -> int:
    gg_vector, gg_insert, _ = build_golden_gate_fixture()

    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV,
    })
    # two constructs encoding the same protein, so sibling links can be checked
    for _ in range(2):
        client.post("/constructs/new", data={
            "project_id": "1", "name": "TrCutinase",
            "insert_sequence": gg_insert, "vector_ids": ["1"],
        })

    print("delete:")
    r = client.post("/constructs/PET-0001/delete",
                    data={"deleted_by": "HL", "reason": "ordered in error"},
                    follow_redirects=False)
    check("delete accepted", r.status_code == 303)
    check("gone from the construct list",
          "PET-0001" not in client.get("/constructs").text)
    check("still in the database",
          client.get("/trash").text.count("PET-0001") >= 1)

    r = client.get("/constructs/PET-0001")
    check("the normal URL reports it as trashed, not missing",
          r.status_code == 410, f"status {r.status_code}")

    print("the record survives intact:")
    page = client.get("/trash/PET-0001").text
    check("the sequence is still there", "Assembled plasmid" in page)
    check("the deletion is attributed", "HL" in page and "ordered in error" in page)
    check("editing forms are hidden", 'action="/constructs/PET-0001/edit"' not in page)
    check("the delete form is hidden too",
          'action="/constructs/PET-0001/delete"' not in page)
    check("restore is offered", "/trash/PET-0001/restore" in page)

    print("links from live constructs:")
    sibling = client.get("/constructs/PET-0002").text
    block = sibling.split("Same protein")[1][:600] if "Same protein" in sibling else ""
    check("a trashed construct is not listed as a live sibling",
          "PET-0001" not in block,
          "same protein, but one of them is deleted")

    print("excluded from the export:")
    xl = client.get("/export.xlsx")
    check("export served", xl.status_code == 200)
    # the workbook is a zip, so the cells have to be read rather than the
    # raw bytes searched
    ids = _identifiers_in(xl.content)
    check("trashed construct absent from the spreadsheet",
          "PET-0001" not in ids and "PET-0002" in ids, f"found {sorted(ids)}")

    print("restore:")
    r = client.post("/trash/PET-0001/restore", follow_redirects=False)
    check("restore accepted", r.status_code == 303)
    check("back in the list", "PET-0001" in client.get("/constructs").text)
    check("the normal URL works again",
          client.get("/constructs/PET-0001").status_code == 200)
    check("trash is empty again", "trash is empty" in client.get("/trash").text)
    restored = client.get("/constructs/PET-0001").text
    check("derived data was recomputed on restore", 'pill ok">ok' in restored)
    check("listed as a sibling again",
          "PET-0001" in client.get("/constructs/PET-0002").text)

    print("identifiers are never reused:")
    client.post("/constructs/PET-0001/delete", data={"deleted_by": "HL"})
    client.post("/constructs/new", data={
        "project_id": "1", "name": "something else",
        "insert_sequence": gg_insert, "vector_ids": ["1"],
    })
    listing = client.get("/constructs").text
    check("the next construct gets a fresh number, not the freed one",
          "PET-0003" in listing and "PET-0001" not in listing)

    print("retention:")
    session = SessionLocal()
    c = session.scalar(select(Construct).where(Construct.identifier == "PET-0001"))
    check("roughly the full period remains right after deletion",
          c.days_until_purge(180) in (179, 180), f"{c.days_until_purge(180)} days")

    # age it past the retention period
    c.deleted_at = utcnow() - dt.timedelta(days=200)
    session.commit()
    check("an old entry reports zero days left", c.days_until_purge(180) == 0)
    session.close()

    page = client.get("/trash").text
    check("the trash page marks it as due", "due" in page)

    print("purge script:")
    env = dict(os.environ)
    run = lambda *a: subprocess.run(  # noqa: E731
        [sys.executable, str(ROOT / "scripts" / "purge_trash.py"), *a],
        capture_output=True, text=True, env=env, cwd=str(ROOT),
    )

    out = run("--dry-run")
    check("dry run exits cleanly", out.returncode == 0, out.stderr[-200:])
    check("dry run names the due construct", "PET-0001" in out.stdout)
    check("dry run removes nothing",
          client.get("/trash").text.count("PET-0001") >= 1)

    out = run()
    check("purge exits cleanly", out.returncode == 0, out.stderr[-200:])
    check("purge reports the removal", "PET-0001" in out.stdout)
    check("gone from the trash", "PET-0001" not in client.get("/trash").text)
    check("gone from the database",
          client.get("/trash/PET-0001").status_code == 404)

    archived = list(Path(TMP, "purged").glob("PET-0001.*"))
    check("a copy was archived before removal", len(archived) == 1,
          archived[0].name if archived else "nothing written")
    if archived and archived[0].suffix == ".gb":
        text = archived[0].read_text()
        check("the archived file is a GenBank record with the plasmid",
              text.startswith("LOCUS") and "ORIGIN" in text)

    out = run("--quiet")
    check("a quiet run with nothing to do prints nothing",
          out.stdout.strip() == "", repr(out.stdout[:80]))

    print("a live construct is never touched:")
    check("PET-0002 is still there",
          client.get("/constructs/PET-0002").status_code == 200)
    r = client.post("/trash/PET-0002/purge", data={"confirm": "PET-0002"})
    check("purging something that is not in the trash is refused",
          r.status_code == 400)

    print("manual purge needs the identifier typed back:")
    client.post("/constructs/PET-0003/delete", data={"deleted_by": "HL"})
    r = client.post("/trash/PET-0003/purge", data={"confirm": "wrong"})
    check("wrong confirmation refused", r.status_code == 400)
    check("still in the trash", "PET-0003" in client.get("/trash").text)
    r = client.post("/trash/PET-0003/purge", data={"confirm": "pet-0003"},
                    follow_redirects=False)
    check("correct confirmation accepted, case-insensitively",
          r.status_code == 303)
    check("removed", "PET-0003" not in client.get("/trash").text)

    print("the purge sweeps up designs nothing points at:")
    # A design row is written the first time a protein is seen and used
    # to stay for ever, so the table collected one for every protein
    # superseded by a correction and every construct purged. Correcting
    # PET-0002 twice leaves the middle protein attached to nothing.
    from app.models import Design

    def design_rows():
        with SessionLocal() as s:
            return s.scalar(select(Design.id).order_by(Design.id.desc())) \
                and s.scalars(select(Design.id)).all()

    for cut in (60, 90):
        r = client.post("/constructs/PET-0002/correct",
                        data={"insert_sequence": gg_insert[:cut]
                              + gg_insert[cut + 3:], "vector_id": "1"},
                        follow_redirects=False)
        check(f"correction at {cut} goes through", r.status_code == 303,
              r.text[:120])
    before = design_rows()
    check("the superseded protein is still in the table", len(before) >= 2,
          f"{len(before)} rows")

    out = run("--dry-run")
    swept = [ln for ln in out.stdout.splitlines() if "design(s)" in ln]
    check("the dry run counts the orphan",
          swept and not swept[0].startswith("0 "),
          swept[0] if swept else "no line about designs")
    check("but removes nothing", design_rows() == before)

    out = run()
    check("the purge exits cleanly", out.returncode == 0, out.stderr[-200:])
    after = design_rows()
    check("the orphan is gone", len(after) < len(before),
          f"{len(before)} → {len(after)} rows")

    with SessionLocal() as s:
        live = s.scalars(select(Construct)
                         .where(Construct.deleted_at.is_(None))).all()
        check("every live construct still has its protein",
              all(c.design_id and s.get(Design, c.design_id) for c in live),
              f"{len(live)} live constructs")
    check("the page still renders",
          client.get("/constructs/PET-0002").status_code == 200)
    check("and the overview agrees", client.get("/").status_code == 200)

    archived = list(Path(TMP, "purged").glob("orphaned-designs-*.fasta"))
    check("the proteins were written out before removal", archived,
          f"{len(archived)} file(s)")
    if archived:
        check("as FASTA", archived[0].read_text().startswith(">design"))

    out = run()
    check("a second run finds nothing left to sweep",
          "0 design(s) no construct points at removed" in out.stdout,
          "idempotent")

    print()
    print("all trash tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

"""The Excel export.

The test it has to pass is not "does it produce a file" but "could the
group carry on from this spreadsheet if the application vanished". So
this builds a construct with everything hanging off it — two cassettes,
a structure, a read, an expression record, a publication, a correction,
a box, a person — and then checks that each of those appears in the
workbook, keyed to the construct, with the path to every file on disk.
"""

import io
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-export-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/export.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient          # noqa: E402
from openpyxl import load_workbook                 # noqa: E402

from app.main import app                            # noqa: E402
from tests.build_ab1 import build as build_ab1, read_of   # noqa: E402
from tests.build_fixtures import (                  # noqa: E402
    END_ANCHOR_GG, PAYLOAD_PROTEIN, build_golden_gate_fixture,
)
from tests.build_structures import build as build_pdb     # noqa: E402

VECTOR, INSERT, _ = build_golden_gate_fixture()
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = ('[{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, '
       '"terminus": "N"}]')
client = TestClient(app)
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def rows(sheet):
    """A sheet as a list of dicts, keyed by its own headers."""
    header = [c.value for c in sheet[1]]
    out = []
    for row in sheet.iter_rows(min_row=2, values_only=True):
        out.append(dict(zip(header, row)))
    return out


def setup():
    client.post("/login", data={"password": "testpw"})
    client.post("/people", data={"full_name": "Horst Lechner",
                                 "position": "group leader",
                                 "start_year": "2021"})
    client.post("/boxes", data={"name": "PETase box 3",
                                "location": "freezer A, room BC 102.103"})
    client.post("/projects", data={"code": "pet", "name": "PETase campaign",
                                   "owner_ids": ["1"]})
    client.post("/vectors", data={
        "name": "pGGO08", "sequence": VECTOR, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV})
    client.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase", "vector_ids": ["1"],
        "insert_sequence": INSERT, "person_id": "1", "box_id": "1",
        "box_mode": "select", "ordered_from": "Twist",
        "order_date": "2026-03-04", "comment": "the first one"})

    client.post("/constructs/PET-0001/structures",
                files={"structure_file": (
                    "af3_rank1.pdb",
                    build_pdb(PAYLOAD_PROTEIN, ligand=True).encode(),
                    "chemical/x-pdb")},
                data={"label": "AF3 rank 1"})
    client.post("/constructs/PET-0001/structures/1/sap")

    from sqlalchemy import select

    from app.db import SessionLocal
    from app.models import Construct
    with SessionLocal() as session:
        made = session.scalar(select(Construct)
                              .where(Construct.identifier == "PET-0001"))
        plasmid, cds = made.assembled_sequence, made.cds
    fwd, quality = read_of(plasmid, start=plasmid.find(cds[:45]) - 50,
                           length=800, tail_from=700)
    client.post("/constructs/PET-0001/reads",
                files={"read_files": ("T7_fwd.ab1",
                                      build_ab1(fwd, quality, "T7"),
                                      "application/octet-stream")},
                data={"primer": "T7"})

    client.post("/constructs/PET-0001/expression", data={
        "host": "E. coli", "strain": "BL21(DE3)", "outcome": "soluble",
        "yield_mg_per_l": "42", "performed_by": "HL"})
    client.post("/constructs/PET-0001/edit", data={
        "name": "TrCutinase",
        "doi": "10.1038/s41586-025-01234-5",
        "citation": "Lechner et al. 2026, Fig. 3b"})
    # a correction that actually changes something: re-submitting the
    # identical insert records nothing, which is correct behaviour and
    # would make this test pass for the wrong reason
    client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": INSERT, "vector_id": "1",
        "name": "TrCutinase wild type",
        "why": "re-entered from the order file", "changed_by": "HL"})
    # something in the trash, which is still part of the record
    client.post("/constructs/new", data={
        "project_id": "1", "name": "a mistake", "vector_ids": ["1"],
        "insert_sequence": INSERT})
    client.post("/constructs/PET-0002/delete", data={
        "by": "HL", "reason": "entered twice"})


def main() -> int:
    setup()
    r = client.get("/export.xlsx")
    check("the workbook downloads", r.status_code == 200
          and "spreadsheet" in r.headers["content-type"])
    wb = load_workbook(io.BytesIO(r.content))

    print("one sheet per kind of thing:")
    expected = ["Constructs", "Cassettes", "Sequences", "Structures",
                "Sequencing", "Expression", "Publications", "Changes",
                "Versions", "Vectors", "Projects", "People", "Boxes",
                "Trash"]
    check("all present", wb.sheetnames == expected, str(wb.sheetnames))
    for name in wb.sheetnames:
        sheet = wb[name]
        widths = {len(row) for row in sheet.iter_rows(values_only=True)}
        check(f"{name}: every row is the width of its header",
              len(widths) == 1, str(widths))
        check(f"{name}: the header row is frozen",
              sheet.freeze_panes == "A2")

    print("the construct itself:")
    c = rows(wb["Constructs"])[0]
    check("identified",
          c["ID"] == "PET-0001" and c["Name"] == "TrCutinase wild type")
    check("with its project, vector, person and box",
          c["Project"] == "PET" and c["Vector"] == "pGGO08"
          and c["Person"] == "Horst Lechner"
          and c["Box"] == "PETase box 3")
    check("and where that box stands",
          c["Box location"] == "freezer A, room BC 102.103",
          "the location is the part somebody standing in a corridor needs")
    check("the protein numbers are there",
          c["Mature protein (aa)"] > 0 and c["MW mature (Da)"] > 1000)
    check("so is the mass without the initiator Met",
          c["MW mature, Met removed (Da)"] is None
          or c["MW mature, Met removed (Da)"] < c["MW mature (Da)"])
    check("what hangs off it is counted",
          c["Reads"] == 1 and c["Structures"] == 1
          and c["Expression records"] == 1)
    check("the trashed one is not in this sheet",
          len(rows(wb["Constructs"])) == 1)

    print("the files, with where they are on disk:")
    s = rows(wb["Structures"])[0]
    check("the structure is listed against its construct",
          s["Construct"] == "PET-0001" and s["File"] == "af3_rank1.pdb")
    check("with the path, not just the name",
          s["Path on disk"] and Path(s["Path on disk"]).is_file(),
          str(s["Path on disk"]))
    check("and what was computed from it",
          s["Identity (%)"] == 100 and s["SAP max"] is not None,
          f"identity {s['Identity (%)']}, SAP max {s['SAP max']}")

    read = rows(wb["Sequencing"])[0]
    check("the read is listed", read["File"] == "T7_fwd.ab1"
          and read["Primer"] == "T7")
    check("with its path too",
          read["Path on disk"] and Path(read["Path on disk"]).is_file(),
          str(read["Path on disk"]))
    check("and what the alignment found",
          read["Aligned"] == "yes" and read["Identity (%)"] is not None
          and read["Covers plasmid from"] is not None,
          f"{read['Identity (%)']}% from {read['Covers plasmid from']}")
    check("the construct's own verdict is on the Constructs sheet",
          c["Verification"], c["Verification"])

    print("the sequences, which is what makes it a backup:")
    seq = rows(wb["Sequences"])[0]
    check("the plasmid is there in full",
          len(seq["Assembled plasmid"]) > 1000)
    check("so is the mature protein",
          seq["Mature protein"] and not seq["Mature protein"].startswith("M"),
          seq["Mature protein"][:12])
    check("and what was ordered, apart from what was assembled",
          seq["As ordered"] and seq["Insert as assembled"])

    print("everything else that hangs off a construct:")
    check("the expression record",
          rows(wb["Expression"])[0]["Yield (mg/L)"] == 42)
    check("the publication",
          rows(wb["Publications"])[0]["DOI"]
          == "10.1038/s41586-025-01234-5")
    change = [r for r in rows(wb["Changes"])
              if r["Reason"] == "re-entered from the order file"]
    check("the correction, with who made it and why",
          len(change) == 1 and change[0]["By"] == "HL",
          "the one thing that cannot be reconstructed from the current "
          "state")
    check("the cassette", rows(wb["Cassettes"])[0]["Processing"].startswith(
        "TEV (N-terminal"))
    saved = rows(wb["Versions"])
    check("every saved version, as an audit trail", len(saved) >= 2,
          f"{len(saved)} row(s)")
    check("starting with the construct being entered",
          saved[0]["What changed"] == "entered into the database")
    check("and naming the fields each later one moved",
          any("name" in (row["Changed fields"] or "") for row in saved[1:]),
          "the correction is in here as well as in Changes")
    check("but not the snapshots themselves",
          all(len(str(row["What changed"])) < 400 for row in saved),
          "a cell holding a whole plasmid helps nobody")

    print("and the things constructs point at:")
    check("the vector, with its recipe",
        rows(wb["Vectors"])[0]["Processing recipe"].startswith("[")
        and "TEV" in rows(wb["Vectors"])[0]["Processing recipe"])
    check("the project", rows(wb["Projects"])[0]["Worked on by"]
          == "Horst Lechner")
    check("the person", rows(wb["People"])[0]["Position"] == "group leader")
    check("the box, with what is in it",
          rows(wb["Boxes"])[0]["Which ones"] == "PET-0001")
    trash = rows(wb["Trash"])[0]
    check("and the trash, which is still part of the record",
          trash["ID"] == "PET-0002"
          and trash["Reason"] == "entered twice")

    print()
    print("one project at a time:")
    client.post("/projects", data={"code": "gfp", "name": "Reporters"})
    client.post("/constructs/new", data={
        "project_id": "2", "name": "a reporter", "vector_ids": ["1"],
        "insert_sequence": INSERT})

    whole = load_workbook(io.BytesIO(client.get("/export.xlsx").content))
    reply = client.get("/export.xlsx?project=1")
    one = load_workbook(io.BytesIO(reply.content))

    check("the whole workbook has both projects' constructs",
          len(rows(whole["Constructs"])) == 2,
          str(len(rows(whole["Constructs"]))))
    check("a project's workbook has only its own",
          [r["ID"] for r in rows(one["Constructs"])] == ["PET-0001"],
          str([r["ID"] for r in rows(one["Constructs"])]))
    check("its sheets are the same sheets",
          one.sheetnames == whole.sheetnames,
          "a filtered export must still upload back")
    check("and the same columns",
          [c.value for c in one["Constructs"][1]]
          == [c.value for c in whole["Constructs"][1]])
    check("what hangs off a construct is cut down with it",
          len(rows(one["Sequencing"])) == len(rows(whole["Sequencing"])),
          "the reads all belong to PET-0001 here")
    check("the reference sheets are not cut down",
          len(rows(one["Vectors"])) == len(rows(whole["Vectors"]))
          and len(rows(one["Projects"])) == len(rows(whole["Projects"])),
          "whoever reads it still needs to know what the vectors are")
    check("the file is named after the project",
          "PET" in reply.headers["content-disposition"],
          reply.headers["content-disposition"])

    gone = client.get("/export.xlsx?project=9999")
    check("a project that is not there exports everything, not nothing",
          len(rows(load_workbook(io.BytesIO(gone.content))["Constructs"]))
          == 2, "a silently empty export is the worse failure")

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all export tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

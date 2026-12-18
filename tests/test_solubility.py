"""How soluble it was, as a number.

A gel of a lysate answers one question and the answer has three useful
states: it stayed in the supernatant, it went into the pellet, or some
of each. Writing that as 0, 0.5 and 1 makes the column sortable and
averageable across a project, which "mostly inclusion bodies, a bit
soluble" is not.

The field was free text before, so this checks two things: that the
three states survive every way a person or a spreadsheet might write
them, and that text which is not one of them is kept rather than
discarded -- an older record's own words are worth more than a tidy
column.
"""

import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-sol-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient                  # noqa: E402
from sqlalchemy import select                              # noqa: E402

from app.db import SessionLocal                            # noqa: E402
from app.main import app                                   # noqa: E402
from app.models import (SOLUBILITY, ExpressionRecord,      # noqa: E402
                        normalise_solubility)
from tests.build_fixtures import (END_ANCHOR_GG,           # noqa: E402
                                  build_golden_gate_fixture)

failures: list[str] = []


def check(label, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {label}"
          + (f"  -- {detail}" if detail else ""))
    if not ok:
        failures.append(label)


def main() -> int:
    print("the scale has the three states a gel can show:")
    values = [v for v, _ in SOLUBILITY]
    check("0, 0.5 and 1", values == ["0", "0.5", "1"], str(values))
    check("each one says what it means in words",
          all(len(label) > len(value) + 3 for value, label in SOLUBILITY),
          "a bare number in a dropdown is a quiz")

    print()
    print("however it arrives, it means the same thing:")
    same = {
        "0": ["0", 0, 0.0, "0.0", "0%"],
        "0.5": ["0.5", 0.5, ".5", "0,5", "50%", " 0.5 "],
        "1": ["1", 1, 1.0, "1.0", "100%"],
    }
    for want, written in same.items():
        got = {normalise_solubility(v) for v in written}
        check(f"-> {want}", got == {want}, f"{written} gave {sorted(got)}")

    print()
    print("what it will not do:")
    check("an empty cell stays empty",
          normalise_solubility("") == ""
          and normalise_solubility(None) == "")
    check("a number that is not one of the three is kept as typed",
          normalise_solubility("0.7") == "0.7",
          "somebody measuring a real fraction is not making a mistake")
    check("and so is text from before the scale existed",
          normalise_solubility("inclusion bodies") == "inclusion bodies",
          "an old record's own words beat a tidy column")

    print()
    print("through the form and onto the page:")
    vector, insert, _ = build_golden_gate_fixture()
    client = TestClient(app)
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/vectors", data={
        "name": "pGGO08", "sequence": vector, "method": "golden_gate",
        "enzyme": "BsaI",
        "orf_anchor": "ATGGGTTCTTCTCACCACCACCACCACCAC",
        "orf_end_anchor": END_ANCHOR_GG})
    client.post("/constructs/new", data={
        "project_id": "1", "name": "a variant", "vector_ids": ["1"],
        "insert_sequence": insert})

    page = client.get("/constructs/PET-0001").text
    check("the form offers the three, not a text box",
          'name="soluble_fraction"' in page
          and 'value="0.5"' in page and "<select" in page)

    client.post("/constructs/PET-0001/expression",
                data={"host": "E. coli", "outcome": "insoluble",
                      "soluble_fraction": "0"})
    with SessionLocal() as session:
        row = session.scalars(select(ExpressionRecord)).first()
        check("0 is stored, not dropped as a falsy value",
              row.soluble_fraction == "0", repr(row.soluble_fraction))
        check("and shown as words",
              row.soluble_label == "not soluble", row.soluble_label)

    page = client.get("/constructs/PET-0001").text
    check("the record reads as a sentence on the page",
          "not soluble" in page,
          "a bare 0 in a table tells the reader nothing")

    print()
    if failures:
        print(f"{len(failures)} check(s) failed:")
        for name in failures:
            print(f"  - {name}")
        return 1
    print("all solubility tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

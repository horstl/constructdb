"""Correcting a construct after it was entered, and recovering from a
rejected form submission.

A construct whose insert sequence was pasted wrongly must be fixable in
place: it keeps its identifier, because that is already written on a tube,
and everything derived from the sequence is recomputed.
"""

import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-fix-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app.main import app                        # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, END_ANCHOR_GIBSON, PAYLOAD_PROTEIN,
    build_gibson_fixture, build_golden_gate_fixture,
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


def main() -> int:
    gg_vector, gg_insert, _ = build_golden_gate_fixture()
    gib_vector, gib_insert, _ = build_gibson_fixture()

    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    for name, seq, method, end in (
        ("pET28-GG", gg_vector, "golden_gate", END_ANCHOR_GG),
        ("pET28-Gibson", gib_vector, "gibson", END_ANCHOR_GIBSON),
    ):
        client.post("/vectors", data={
            "name": name, "sequence": seq, "method": method, "enzyme": "BsaI",
            "orf_anchor": ORF_ANCHOR, "orf_end_anchor": end, "processing": TEV,
        })

    print("a rejected submission keeps what was typed:")
    long_seq = gg_insert
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "typo run", "insert_sequence": long_seq,
        "comment": "a comment worth keeping", "created_by": "HL",
        "ordered_from": "IDT",
        # no vector selected
    })
    check("rejected with a form, not a JSON error", r.status_code == 400
          and "text/html" in r.headers.get("content-type", ""))
    body = r.text
    check("the error is explained", "Select at least one vector" in body)
    check("the pasted sequence is still in the textarea", long_seq[:60] in body,
          "otherwise it would have to be pasted again")
    check("the name survived", 'value="typo run"' in body)
    check("the comment survived", "a comment worth keeping" in body)
    check("the supplier survived", 'value="IDT"' in body)

    r = client.post("/constructs/new", data={
        "project_id": "1", "insert_sequence": "ACGT!!!NONSENSE",
        "vector_ids": ["1"],
    })
    check("a non-DNA sequence is rejected into the form too",
          r.status_code == 400 and "non-DNA" in r.text)

    print("creating a construct with a wrong sequence:")
    # knock out the 5' BsaI site, so no fragment can be released at all
    broken = gg_insert.replace("GGTCTCA", "GGTATCA", 1)
    assert broken != gg_insert
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "wrong sequence",
        "insert_sequence": broken, "vector_ids": ["1"], "created_by": "HL",
    }, follow_redirects=False)
    check("saved despite not assembling", r.status_code == 303)
    page = client.get("/constructs/PET-0001").text
    check("flagged as an error", 'pill error' in page)
    check("the reason is shown", "not flanked" in page or "Assembly failed" in page)
    check("the correction form is present and open",
          "Correct this construct" in page and "<details" in page)
    check("it is pre-filled with the sequence as entered", broken[:40] in page)

    print("correcting it:")
    r = client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": gg_insert, "vector_id": "1",
        "name": "fixed sequence", "changed_by": "HL",
        "why": "pasted the wrong fragment",
    }, follow_redirects=False)
    check("correction accepted", r.status_code == 303)
    page = client.get("/constructs/PET-0001").text
    check("now assembles", 'pill ok">ok' in page)
    check("the protein appears", PAYLOAD_PROTEIN[:30] in page)
    check("the identifier did not change", "PET-0001" in page)
    check("renamed", "fixed sequence" in page)

    print("the change is recorded:")
    check("history section shown", "Change history" in page)
    check("and it is the last thing before the editing forms",
          page.index("<h2>Change history</h2>")
          > page.index("<h2>Sequence verification</h2>")
          and page.index("<h2>Change history</h2>")
          < page.index("<h2>Editing</h2>"),
          "asked for as the very last point of the record")
    check("the sequence change is described", "insert sequence replaced" in page)
    check("attributed", "HL" in page)
    check("the reason is kept", "pasted the wrong fragment" in page)

    print("changing the vector of an existing construct:")
    r = client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": gib_insert, "vector_id": "2",
        "name": "fixed sequence", "changed_by": "HL",
        "why": "belongs in the Gibson vector",
    }, follow_redirects=False)
    check("accepted", r.status_code == 303)
    page = client.get("/constructs/PET-0001").text
    check("reassembled in the new vector", "pET28-Gibson" in page
          and 'pill ok">ok' in page)
    check("the vector change is in the history",
          "vector changed from pET28-GG to pET28-Gibson" in page)
    check("both history entries are kept", page.count("<td class=\"small\">HL</td>") >= 2)

    print("a correction that still does not assemble:")
    r = client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": "ACGTACGTACGTACGTACGTACGT", "vector_id": "2",
        "changed_by": "HL",
    }, follow_redirects=False)
    check("still saved, so it can be corrected again", r.status_code == 303)
    page = client.get("/constructs/PET-0001").text
    check("flagged as an error again", 'pill error' in page)
    check("the correction form is still available", "Correct this construct" in page)

    r = client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": "not dna at all!!", "vector_id": "2",
    })
    check("a non-DNA correction is refused", r.status_code == 400)

    print("a correction that assembles but shifts the frame:")
    # drop 20 bp from inside the payload: it still assembles, so this is a
    # warning rather than a failure, and the frame check is what catches it
    shifted = gg_insert[:60] + gg_insert[80:]
    client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": shifted, "vector_id": "1", "changed_by": "HL",
    })
    page = client.get("/constructs/PET-0001").text
    check("flagged as a warning, not an error", 'pill warning' in page)
    check("the frameshift is reported", "out of frame" in page)
    check("still correctable", "Correct this construct" in page)

    r = client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": gib_insert, "vector_id": "999",
    })
    check("an unknown vector is refused", r.status_code == 400)

    print("renumbering a construct onto a free identifier:")
    # a construct that existed before this database already has a number
    # written on its tube; the one allocated on the way in is the wrong one
    r = client.post("/constructs/PET-0001/identifier",
                    data={"identifier": "PET-0042", "changed_by": "HL",
                          "why": "entered from the old freezer list"},
                    follow_redirects=False)
    check("the change is accepted", r.status_code == 303,
          r.headers.get("location", r.text[:120]))
    check("the construct answers to the new number",
          client.get("/constructs/PET-0042").status_code == 200)
    check("and not to the old one",
          client.get("/constructs/PET-0001").status_code == 404)
    page = client.get("/constructs/PET-0042").text
    check("the change is in the history",
          "identifier changed from PET-0001 to PET-0042" in page
          and "entered from the old freezer list" in page)

    print("the counter keeps out of the way:")
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "next one", "insert_sequence": gg_insert,
        "vector_ids": ["1"]}, follow_redirects=False)
    nxt = r.headers["location"].rsplit("/", 1)[-1]
    check("the next construct is numbered past the renumbered one",
          nxt == "PET-0043", f"got {nxt}, which would have collided")

    print("an identifier that is taken:")
    r = client.post(f"/constructs/{nxt}/identifier",
                    data={"identifier": "PET-0042"})
    check("is refused", r.status_code == 400)
    check("and says who has it", "already belongs to" in r.text)
    client.post("/constructs/PET-0042/delete", data={"reason": "test"})
    r = client.post(f"/constructs/{nxt}/identifier",
                    data={"identifier": "PET-0042"})
    check("still refused once that construct is in the trash",
          r.status_code == 400 and "trash" in r.text,
          "it can be restored, and the number is on a tube either way")
    client.post("/constructs/PET-0042/restore")

    print("what an identifier may be:")
    r = client.post(f"/constructs/{nxt}/identifier", data={"identifier": "7"},
                    follow_redirects=False)
    check("a bare number is filled out to the project's scheme",
          r.status_code == 303
          and client.get("/constructs/PET-0007").status_code == 200,
          f"{r.status_code} {r.headers.get('location', '')}")
    r = client.post("/constructs/PET-0007/identifier",
                    data={"identifier": "ZZZ-0009"})
    check("another project's code is refused", r.status_code == 400,
          "a construct's number has to match the project it is in")
    r = client.post("/constructs/PET-0007/identifier",
                    data={"identifier": "nonsense"})
    check("something that is not an identifier is refused",
          r.status_code == 400)
    r = client.post("/constructs/PET-0007/identifier",
                    data={"identifier": "PET-0007"}, follow_redirects=False)
    check("leaving it unchanged is not an error", r.status_code == 303)

    print()
    print("all correction tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

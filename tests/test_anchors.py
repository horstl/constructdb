"""Reading a vector's ORF anchors from its own annotations.

Typing an anchor by hand means opening the map, finding the start codon
and copying thirty bases without going wrong. The GenBank file already
says where the cassette is, so this reads it. Tested against a real
vector from the lab, rather than a synthetic one.
"""

import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-anchors-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402
from sqlalchemy import select                   # noqa: E402

from app.db import SessionLocal                 # noqa: E402
from app.genbank_io import parse_vector_genbank  # noqa: E402
from app.main import app                         # noqa: E402
from app.models import Vector                    # noqa: E402
from app.processing import detect_anchors        # noqa: E402

from tests import lab_fixtures             # noqa: E402

# Every check here is against the lab's own vector: a synthetic plasmid
# is built by the same code that reads it, so it cannot catch what this
# suite exists to catch.
if not lab_fixtures.have("lab-vector.gb"):
    lab_fixtures.skip_suite("lab-vector.gb")

GENBANK = (ROOT / "tests" / "lab-vector.gb").read_text()
# Taken from the file rather than written out here, so the suite carries
# no construct name of its own: whatever LOCUS says is what the upload
# should end up calling the vector.
LOCUS_NAME = GENBANK.split("\n", 1)[0].split()[1]
# a real insert, with homology arms that land at the plasmid origin rather
# than in the cassette: it assembles, but not where it was meant to
MISPLACED_INSERT = (
    "GCCCTGACGGGCTTGTCTGCATGGGCAGCAGCCATCATCATCATCATCACAGCAGCGGCGAAAACCTGT"
    "ATTTTCAGGGCAGCCATATGTGTAGGGCTGCAAGCCTATTGCCGGGTACTTGGCAGGTTACCATGACCA"
    "ATGAAGATGGCCAAACGTCTCAGGGTCAAATGCACTTTCAGCCGCGTAGCCCGTACACCTTGGACGTGA"
    "AGGCGCAGGGTACGATCTCGGACGGCCGTCCGATTAGCGGTAAGGGCAAGGTGACGTGCAAAACCCCGG"
    "ATACCATGGATGTCGACATCACCTATCCAAGCCTGGGTAACATGAAAGTTCAGGGCCAACTGACCCTGG"
    "ACTCCCCGACCCAGTTCAAGTTCGATGGTACCACCAGCGACGGCTCCAAACTGACCGGTACTTTACAAC"
    "GCCAAGAGCTCGAGCACCACCACCACCACCACTGAGATCCGGCTGCTAACATCCCGGCATCCGCTTACAGA"
)

client = TestClient(app)


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def alerts(page: str) -> list[str]:
    return [" ".join(m.split()) for m in
            re.findall(r'<div class="alert [^"]*">(.*?)</div>', page, re.S)]


def main() -> int:
    sequence = parse_vector_genbank(GENBANK)["sequence"]

    print("reading the anchors out of the file:")
    found = detect_anchors(GENBANK, sequence)
    check("a cassette was identified", found is not None)
    check("it is the annotated CDS, not the resistance marker",
          "CDS" in found.explanation and "2607" in found.explanation,
          found.explanation)
    check("the start anchor begins at the start codon",
          found.orf_anchor.startswith("ATGGGCAGCAGCCATCATCATCAT"),
          found.orf_anchor)
    check("it is unique in the vector", sequence.count(found.orf_anchor) == 1)
    check("the end anchor sits after the stop codon",
          sequence.count(found.orf_end_anchor) == 1, found.orf_end_anchor)
    check("the cassette protein looks right",
          found.protein.startswith("MGSSHHHHHHSSGENLYFQ"), found.protein[:25])

    print("uploading the vector with nothing typed:")
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "tst", "name": "Test"})
    r = client.post("/vectors",
                    files={"genbank_file": ("lab-vector.gb", GENBANK.encode(),
                                            "text/plain")},
                    data={"method": "gibson", "cleavage": ["tev_n"]},
                    follow_redirects=False)
    check("accepted", r.status_code == 303)

    session = SessionLocal()
    vector = session.scalar(
        select(Vector).where(Vector.name == LOCUS_NAME))
    check("the name came from the file", vector is not None,
          f"nothing registered as {LOCUS_NAME!r}")
    check("the start anchor was filled in automatically",
          vector.orf_anchor == found.orf_anchor)
    check("the end anchor too", vector.orf_end_anchor == found.orf_end_anchor)
    check("the cleavage checkbox was stored",
          [s["name"] for s in vector.processing] == ["TEV"])
    vector_id = vector.id
    session.close()

    print("an anchor typed by hand still wins:")
    custom = "ATGGCTAGCATGACTGGTGGACAGCAAATGGGTCGCGG"
    r = client.post("/vectors",
                    files={"genbank_file": ("copy.gb", GENBANK.encode(),
                                            "text/plain")},
                    data={"name": f"{LOCUS_NAME}-manual",
                          "method": "gibson",
                          "orf_anchor": custom},
                    follow_redirects=False)
    check("accepted", r.status_code == 303)
    session = SessionLocal()
    manual = session.scalar(
        select(Vector).where(Vector.name == f"{LOCUS_NAME}-manual"))
    check("the typed anchor was kept", manual.orf_anchor == custom)
    session.close()

    print("re-reading from the file on demand:")
    r = client.post(f"/vectors/{vector_id}/detect", follow_redirects=False)
    check("accepted", r.status_code == 303)
    check("it reports what it used",
          "annotated+CDS" in r.headers.get("location", ""),
          r.headers.get("location", "")[:90])

    print("a vector registered from a pasted sequence has nothing to read:")
    r = client.post("/vectors", data={"name": "pasted-only",
                                      "sequence": sequence, "method": "gibson"},
                    follow_redirects=False)
    check("accepted", r.status_code == 303)
    session = SessionLocal()
    pasted = session.scalar(select(Vector).where(Vector.name == "pasted-only"))
    pasted_id = pasted.id
    check("no anchor was invented for it", pasted.orf_anchor == "")
    session.close()
    r = client.post(f"/vectors/{pasted_id}/detect", follow_redirects=False)
    check("detection says so rather than guessing",
          "no+annotations" in r.headers.get("location", "").replace("%20", "+")
          or "pasted+sequence" in r.headers.get("location", ""),
          r.headers.get("location", "")[:110])

    print("the misplaced-insert case is caught, with the real reason:")
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "arms at the origin",
        "insert_sequence": MISPLACED_INSERT, "vector_ids": [str(vector_id)],
    }, follow_redirects=False)
    check("the construct is still saved", r.status_code == 303)
    page = client.get("/constructs/TST-0001").text
    found_alerts = alerts(page)
    check("flagged rather than accepted quietly", "pill warning" in page
          or "pill error" in page)
    check("the duplicate leader is named as the cause",
          any("contains the vector" in a and "cassette leader" in a
              for a in found_alerts),
          found_alerts[-1][:110] if found_alerts else "no alerts")
    check("and the advice points at the homology arms",
          any("homology arms" in a for a in found_alerts))

    print()
    print("all anchor tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

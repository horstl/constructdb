"""Entering a whole synthesis order from the vendor's own file.

The two real order files in tests/orders/ are the ones the lab actually
received, with the sequences left exactly as the vendors wrote them. They
are here because a parser tested only against files it was written from is
a parser tested against itself.
"""

import json
import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-batch-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402
from sqlalchemy import select                   # noqa: E402

from app import orders                          # noqa: E402
from app.db import SessionLocal                 # noqa: E402
from app.main import app                         # noqa: E402
from app.models import Construct                 # noqa: E402
from tests import lab_fixtures                   # noqa: E402
from tests.build_fixtures import (               # noqa: E402
    END_ANCHOR_GG, OH2, PAYLOAD_CDS, build_golden_gate_fixture,
)

ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
ORDERS = ROOT / "tests" / "orders"

client = TestClient(app)


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def preview(data: bytes, filename: str, **extra):
    payload = {"project_id": "1", "vector_ids": ["1"]}
    payload.update(extra)
    return client.post("/constructs/batch",
                       files={"order_file": (filename, data, "text/plain")},
                       data=payload)


def names_in(html: str) -> list[str]:
    return re.findall(r'data-name="([^"]+)"', html)


def main() -> int:
    # Every order file this suite parses is one the lab actually sent to
    # a vendor, with designed sequences in it. They are not in the public
    # repository, and a synthetic stand-in would only agree with the
    # parser that wrote it.
    if not lab_fixtures.have("orders/lab_order.txt",
                             "orders/lab_order.csv"):
        lab_fixtures.skip_suite("orders/lab_order.txt",
                                "orders/lab_order.csv")

    gg_vector, gg_insert, _ = build_golden_gate_fixture()
    second = second_insert()
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "bat", "name": "Batch"})
    client.post("/vectors", data={
        "name": "pGG08", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG})

    print("the two real order files parse:")
    genscript = (ORDERS / "lab_order.txt").read_bytes()
    twist = (ORDERS / "lab_order.csv").read_bytes()

    # What the files say, read here by hand rather than written out as
    # literals. Two reasons: the construct names are the lab's and do not
    # belong in a public repository, and comparing the parser against an
    # independent reading of the same file is a stronger check than
    # comparing it against a list somebody typed once and never revisited.
    import csv as _csv
    import io as _io
    import re as _re

    gs_names = _re.findall(r"^Name:\s*_?(.*?)_?\s*,?\s*$",
                           genscript.decode("utf-8", "replace"),
                           _re.MULTILINE)
    _rows = list(_csv.reader(_io.StringIO(twist.decode("utf-8", "replace"))))
    _name_col = _rows[0].index("Name")
    tw_names = [r[_name_col] for r in _rows[1:] if r]

    order = orders.parse(genscript, "lab_order.txt")
    check("the GenScript file is recognised", order.format == "GenScript order")
    check("every item in the file is read", len(order.items) == len(gs_names),
          f"{len(order.items)} parsed, {len(gs_names)} in the file")
    check("the names come from the file, not the item numbers",
          [i.name for i in order.items] == gs_names,
          "a key: value parser that steps over the newline gets these "
          "shifted by one, which is why this compares against the file "
          "rather than against a list typed here")
    check("every stated length matches the sequence carried",
          all(i.stated_length == i.length for i in order.items))
    check("nothing is flagged in a clean file",
          all(not i.notes for i in order.items),
          "; ".join(n for i in order.items for n in i.notes))

    order = orders.parse(twist, "lab_order.csv")
    check("the Twist CSV is recognised", order.format == "CSV")
    check("every row is read", len(order.items) == len(tw_names),
          f"{len(order.items)} parsed, {len(tw_names)} rows in the file")
    check("the names come from the Name column",
          [i.name for i in order.items] == tw_names)
    check("the sequence column is found by its header",
          all(set(i.sequence) <= set("ACGT") for i in order.items))
    check("and the stated lengths match",
          all(i.stated_length == i.length for i in order.items))

    print("FASTA, in the shapes a FASTA file actually arrives in:")
    plain = b">design_one\nATGAAAGGG\n>design_two\nATGCCCTTT\n"
    order = orders.parse(plain, "designs.fasta")
    check("read as FASTA", order.format == "FASTA")
    check("both records", [i.name for i in order.items]
          == ["design_one", "design_two"])

    spaced = (b">design_one\n\nATG AAA\nggg\n\n\n"
              b">design_two\nATGCCCTTT\n\n")
    order = orders.parse(spaced, "designs.fasta")
    check("blank lines between the records are ignored",
          [i.name for i in order.items] == ["design_one", "design_two"],
          "they are what most editors leave behind")
    check("and inside them, with the case and the spaces cleaned up",
          order.items[0].sequence == "ATGAAAGGG",
          order.items[0].sequence)

    order = orders.parse(b"; exported 2026-11-12\n>a\nATGAAAGGG\n",
                         "designs.fasta")
    check("an old-style comment line does not sink the file",
          [i.name for i in order.items] == ["a"])

    order = orders.parse(b"round 3 designs\n\n>a\nATGAAAGGG\n",
                         "designs.fasta")
    check("nor does a note typed above the first record",
          [i.name for i in order.items] == ["a"])
    check("though it is reported rather than swallowed",
          any("before the first record" in w for w in order.warnings),
          str(order.warnings))

    order = orders.parse(b">a\nATGAAAGGG\n>empty\n\n>c\nATGCCCTTT\n",
                         "designs.fasta")
    check("a header with no sequence is left out",
          [i.name for i in order.items] == ["a", "c"],
          "a 0 bp construct is worse than a missing one")
    check("and named, so it is clear which",
          any("empty" in w for w in order.warnings), str(order.warnings))

    order = orders.parse(b">a\nMKVLATTWQ\n", "designs.fasta")
    check("a protein sequence is read but flagged",
          "Not DNA" in " ".join(order.items[0].notes),
          str(order.items[0].notes))

    check("a CSV that happens to contain a > is still a CSV",
          orders.parse(b"name,sequence\nx>y,ATGAAA\n", "t.csv").format
          == "CSV")

    # end to end, through the form
    r = client.post("/constructs/batch", files={
        "order_file": ("designs.fasta",
                       b"\n>first_design\n" + gg_insert.encode()
                       + b"\n\n>second_design\n" + second.encode() + b"\n\n",
                       "text/plain")},
        data={"project_id": "1", "vector_ids": ["1"]})
    check("the upload form takes a FASTA file", r.status_code == 200,
          str(r.status_code))
    check("and previews both designs",
          names_in(r.text) == ["first_design", "second_design"],
          str(names_in(r.text)))
    check("the format is named on the preview", "FASTA" in r.text)

    print("flanking underscores come off the names:")
    padded = orders.parse(
        b"Item >1\nName:_Demo_wt_,\nSequence Length:8,\nSequence:\nACGTACGT\n",
        "x.txt")
    check("a padded name is tidied",
          padded.items[0].name == "Demo_wt", padded.items[0].name)
    check("underscores inside the name are left alone",
          orders.parse(b">ABCD_PROSS_opt\nACGT\n", "x.fa").items[0].name
          == "ABCD_PROSS_opt")

    print("the preview says what would happen, and writes nothing:")
    r = preview(genscript, "lab_order.txt", ordered_from="GenScript")
    check("the file is read", r.status_code == 200)
    check("every sequence is listed", names_in(r.text) == gs_names,
          f"{names_in(r.text)} shown, {len(gs_names)} in the file")
    check("it says how many constructs this would be",
          f"<strong>{len(gs_names)} construct(s)</strong>" in r.text)
    check("nothing was written",
          count_constructs() == 0,
          "the preview must not create anything")

    print("a fragment that cannot go into the chosen vector is called out:")
    check("the mismatch is reported per sequence",
          "overhangs do not match" in r.text or "Insert overhangs are" in r.text,
          "these were ordered for a different backbone than the fixture")
    check("and the one with no Golden Gate sites at all is distinguished",
          "not flanked by two BsaI sites" in r.text,
          "one of these carries no BsaI site at all, which is worth "
          "knowing before it is entered")

    print("sites of other enzymes are noted:")
    r2 = preview(twist, "lab_order.csv")
    check("an internal SapI site is reported",
          "SapI/LguI ×1" in r2.text,
          "one of these carries one, which rules it out of a second step "
          "with SapI")
    check("and the BsaI flanks are not mistaken for a problem",
          "the flanks" in r2.text)

    print("entering an order that does assemble:")
    made = order_file_of([("design one", gg_insert), ("design two", second)])
    r = preview(made, "mine.csv", created_by="HL", designed="1",
                box="batch box 3", ordered_from="Twist")
    check("both assemble", r.text.count(">ok</span>") == 2, "dry run")
    payload = re.search(r'name="payload" value="([^"]*)"', r.text).group(1)
    items = json.loads(payload.replace("&#34;", '"').replace("&amp;", "&"))
    check("the preview carries the sequences forward", len(items) == 2)

    check("the preview carries the file name forward too",
          'name="source_file" value="mine.csv"' in r.text,
          "it is the provenance of what was ordered")
    r = client.post("/constructs/batch/create", data={
        "payload": json.dumps(items), "project_id": "1", "vector_ids": ["1"],
        "created_by": "HL", "designed": "1", "box": "batch box 3",
        "source_file": "mine.csv",
        "ordered_from": "Twist"}, follow_redirects=False)
    check("the order is entered", r.status_code == 303,
          r.headers.get("location", r.text[:120]))
    check("one construct per sequence", count_constructs() == 2)

    session = SessionLocal()
    made_rows = session.scalars(select(Construct).order_by(Construct.id)).all()
    first = made_rows[0]
    check("named from the file", first.name == "design one")
    check("assembled", bool(first.assembled_sequence) and first.status == "ok",
          first.status)
    check("the shared fields are on every one",
          all(c.box == "batch box 3" and c.created_by == "HL"
              and c.protein_origin == "designed" and c.ordered_from == "Twist"
              for c in made_rows))
    check("each has its own identifier",
          len({c.identifier for c in made_rows}) == 2,
          ", ".join(c.identifier for c in made_rows))
    check("and the protein was worked out",
          all(c.mature_protein for c in made_rows))
    session.close()

    print("what was ordered is kept apart from the working copy:")
    session = SessionLocal()
    row = session.scalars(select(Construct).order_by(Construct.id)).all()[0]
    ordered = row.ordered_sequence
    check("the order file's sequence is stored as it came",
          ordered == items[0]["sequence"], f"{len(ordered)} bp")
    check("under the name the file gave it",
          row.ordered_name == "design one")
    check("and it says which file",
          row.ordered_source == "mine.csv", row.ordered_source)
    ident = row.identifier
    session.close()
    page = client.get(f"/constructs/{ident}").text
    check("the page offers it as its own flip-out",
          "As ordered" in page and ordered in page)
    check("and the coding sequence is labelled as the tagged one",
          "with the vector&#39;s tag and leader" in page
          or "with the vector's tag and leader" in page,
          "the three sequences differ by a tag and a pair of flanks, so "
          "the label has to say which is which")
    r = client.get(f"/constructs/{ident}/fasta?what=ordered")
    check("it downloads as FASTA", r.status_code == 200
          and ordered[:40] in r.text.replace("\n", ""))

    # a correction replaces the insert; what was bought does not change
    r = client.post(f"/constructs/{ident}/correct", data={
        "insert_sequence": second, "vector_id": "1",
        "reason": "wrong sequence entered", "by": "HL"},
        follow_redirects=False)
    check("the construct can be corrected", r.status_code == 303,
          r.headers.get("location", r.text[:120]))
    session = SessionLocal()
    row = session.scalar(select(Construct)
                         .where(Construct.identifier == ident))
    check("the insert is the corrected one",
          row.insert_sequence == second.strip().upper())
    check("but the ordered sequence is still what was ordered",
          row.ordered_sequence == ordered,
          "otherwise there is no record of what was actually bought")
    session.close()
    page = client.get(f"/constructs/{ident}").text
    check("and the page says the two differ now",
          "corrected or cleaned up since" in page)

    print("leaving one out:")
    r = client.post("/constructs/batch/create", data={
        "payload": json.dumps([{"name": "keep me", "sequence": gg_insert},
                               {"name": "not this one", "sequence": second}]),
        "project_id": "1", "vector_ids": ["1"], "skip": ["not this one"],
    }, follow_redirects=False)
    check("accepted", r.status_code == 303)
    check("only the kept one was created", count_constructs() == 3)
    check("and it is the right one", latest_name() == "keep me", latest_name())

    print("one order into two vectors:")
    client.post("/vectors", data={
        "name": "pGG08-b", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG})
    before = count_constructs()
    r = preview(made, "mine.csv", vector_ids=["1", "2"])
    check("the preview counts both vectors",
          "<strong>4 construct(s)</strong>" in r.text,
          "two sequences into two vectors")
    r = client.post("/constructs/batch/create", data={
        "payload": json.dumps([{"name": "both ways", "sequence": gg_insert}]),
        "project_id": "1", "vector_ids": ["1", "2"]}, follow_redirects=False)
    check("one sequence into two vectors gives two constructs",
          count_constructs() == before + 2)
    session = SessionLocal()
    pair = session.scalars(select(Construct).where(
        Construct.name == "both ways")).all()
    check("and they are linked as the same protein",
          pair[0].design_id is not None
          and pair[0].design_id == pair[1].design_id,
          "the same insert in two backbones is one protein")
    session.close()

    print("files that are not orders:")
    r = preview(b"nothing useful here at all", "notes.txt")
    check("a file with no sequences is refused", r.status_code == 400)
    r = preview(b"Name,Comment\na,b\n", "no_sequence.csv")
    check("a table with no sequence column says so",
          r.status_code == 400 and "sequence column" in r.text)
    r = preview(b"Name,Sequence\nx,MKVLAAGIVGL\n", "protein.csv")
    check("a protein sequence is flagged rather than entered as DNA",
          r.status_code == 200 and "Is this a protein sequence?" in r.text)
    r = preview(b"Name,Sequence,Length\nx,ACGTACGTAC,500\n", "short.csv")
    check("a length that disagrees with the sequence is flagged",
          "says 500 bp but carries 10" in r.text,
          "this is what a half-copied sequence looks like")

    print("no vector, no project:")
    r = client.post("/constructs/batch",
                    files={"order_file": ("x.csv", twist, "text/csv")},
                    data={"project_id": "1"})
    check("a vector has to be chosen", r.status_code == 400
          and "at least one vector" in r.text)

    print()
    print("all batch tests passed")
    return 0


def second_insert() -> str:
    """A second insert for the same vector: same flanks, a different protein.

    Built the way the fixture builds its own, with a stretch of the payload
    replaced by alanine codons, so it is the same length and the same frame
    but a different sequence — which is what a batch of designs for one
    backbone looks like.
    """
    body = PAYLOAD_CDS[:60] + "GCT" * ((len(PAYLOAD_CDS) - 60) // 3)
    assert len(body) == len(PAYLOAD_CDS)
    assert "GGTCTC" not in body and "GAGACC" not in body
    return "TTGAAG" + "GGTCTC" + "A" + body + OH2 + "T" + "GAGACC" + "CTTCAA"


def order_file_of(pairs: list[tuple[str, str]]) -> bytes:
    rows = ["Name,Insert Length,Insert Sequence"]
    rows += [f"{name},{len(seq)},{seq}" for name, seq in pairs]
    return ("\n".join(rows) + "\n").encode()


def count_constructs() -> int:
    session = SessionLocal()
    n = len(session.scalars(select(Construct)).all())
    session.close()
    return n


def latest_name() -> str:
    session = SessionLocal()
    row = session.scalars(
        select(Construct).order_by(Construct.id.desc())).first()
    name = row.name
    session.close()
    return name


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

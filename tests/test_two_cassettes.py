"""One plasmid, two genes, one reaction.

A vector with a BsaI cassette and a SapI cassette takes two different
inserts in a single Golden Gate reaction, each going to the site its own
overhangs fit. The construct that comes out is one plasmid in one tube
with one identifier — and two proteins, which everything downstream has to
cope with: the properties page, the map, the sequencing verdict and the
structure check.

The fixture is built backwards from the intended plasmid, so these tests
assert the engine reproduces exactly what was designed rather than merely
producing something circular.
"""

import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-duo-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402
from sqlalchemy import select                   # noqa: E402

from app.assembly import AssemblyError, golden_gate   # noqa: E402
from app.db import SessionLocal                 # noqa: E402
from app.main import app                         # noqa: E402
from app.models import Construct                 # noqa: E402
from tests.build_ab1 import build, read_of       # noqa: E402
from tests.build_fixtures import (               # noqa: E402
    PARTNER_PROTEIN, PAYLOAD_PROTEIN, build_two_site_fixture,
    find_substitution,
)

TEV = '[{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]'

client = TestClient(app)
F = build_two_site_fixture()


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def load(identifier="DUO-0001"):
    session = SessionLocal()
    c = session.scalar(select(Construct).where(
        Construct.identifier == identifier))
    out = {
        "status": c.status,
        "plasmid": c.assembled_sequence,
        "messages": (c.messages_json or {}).get("messages", []),
        "notes": (c.messages_json or {}).get("notes", []),
        "cassettes": [{
            "position": k.position, "label": k.label, "enzyme": k.enzyme,
            "mature": k.mature_protein, "full": k.full_protein,
            "cds": k.cds, "design": k.design.id if k.design else None,
        } for k in c.cassettes],
        "multi": c.is_multi_cassette,
        "proteins": c.proteins,
    }
    session.close()
    return out


def verification(identifier="DUO-0001") -> dict:
    session = SessionLocal()
    c = session.scalar(select(Construct).where(
        Construct.identifier == identifier))
    out = c.verification or {}
    session.close()
    return out


def read_ids(identifier="DUO-0001") -> list[int]:
    session = SessionLocal()
    c = session.scalar(select(Construct).where(
        Construct.identifier == identifier))
    out = [r.id for r in c.reads]
    session.close()
    return out


def main() -> int:
    print("the engine, before anything else:")
    r = golden_gate(F.vector, [F.insert_a, F.insert_b], ["BsaI", "SapI"])
    check("both inserts go in, in one reaction",
          r.sequence == F.expected,
          f"{len(r.sequence)} bp, exactly the designed plasmid")
    check("each insert is placed", len(r.insert_spans) == 2)
    check("and the order they are given in does not matter",
          golden_gate(F.vector, [F.insert_b, F.insert_a],
                      ["SapI", "BsaI"]).sequence == F.expected,
          "each fragment goes where its overhangs fit, not where it is listed")
    check("no recognition site survives",
          not any(s in r.sequence for s in
                  ("GGTCTC", "GAGACC", "GCTCTTC", "GAAGAGC")),
          "a site left behind would simply be cut again")

    print("what the engine refuses:")
    for label, args, expected in [
        ("one insert when both sites are open",
         ([F.insert_a], ["BsaI", "SapI"]), "No circular product"),
        ("two inserts but only one enzyme",
         ([F.insert_a, F.insert_b], ["BsaI"]), "needs 4 cut sites"),
        ("the same insert twice",
         ([F.insert_a, F.insert_a], ["BsaI", "SapI"]), "No circular product"),
    ]:
        try:
            golden_gate(F.vector, *args)
            check(label, False, "it was accepted")
        except AssemblyError as exc:
            check(label, expected in str(exc), str(exc)[:80])

    print("a vector with two sites:")
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "duo", "name": "Two cassettes"})
    r = client.post("/vectors", data={
        "name": "pDual", "sequence": F.vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": F.anchor_a,
        "orf_end_anchor": F.end_anchor_a, "processing": TEV,
        "enzyme2": "SapI", "label2": "partner",
        "orf_anchor2": F.anchor_b, "orf_end_anchor2": F.end_anchor_b,
    })
    check("it is accepted", r.status_code == 200)
    page = client.get("/vectors").text
    check("both sites are listed",
          "cassette 1 (BsaI)" in page and "partner (SapI)" in page, )
    check("the new-construct form offers a second insert",
          'name="insert_sequence2"' in client.get("/constructs/new").text)

    print("entering both inserts at once:")
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "pair one", "vector_ids": ["1"],
        "insert_sequence": F.insert_a, "insert_sequence2": F.insert_b,
    }, follow_redirects=False)
    check("accepted", r.status_code == 303, r.headers.get("location"))
    got = load()
    check("the plasmid is the designed one",
          got["plasmid"] == F.expected, f"{len(got['plasmid'])} bp")
    check("nothing is flagged", got["status"] == "ok",
          "; ".join(got["messages"]))
    check("it is recorded as a one-pot reaction",
          any("one reaction" in n for n in got["notes"]),
          "; ".join(got["notes"]))
    check("two cassettes", got["multi"] and len(got["cassettes"]) == 2)

    first, second = got["cassettes"]
    check("the first cassette expresses the payload",
          first["mature"] == PAYLOAD_PROTEIN,
          f"{len(first['mature'])} aa after TEV")
    check("the second expresses the partner",
          PARTNER_PROTEIN in second["mature"],
          f"{len(second['mature'])} aa")
    check("the second keeps its own leader, having no cleavable tag",
          second["mature"] == second["full"]
          and second["mature"] != PARTNER_PROTEIN,
          "its 14-residue leader is part of the mature protein")
    check("each cassette knows which enzyme put it there",
          (first["enzyme"], second["enzyme"]) == ("BsaI", "SapI"))
    check("and they are two different designs",
          first["design"] != second["design"]
          and None not in (first["design"], second["design"]))

    print("the construct page:")
    page = client.get("/constructs/DUO-0001").text
    check("there are tabs under the headline",
          'class="cassette-tabs"' in page
          and page.index("cassette-tabs") < page.index("Protein properties"),
          "the first thing to establish is which protein you are reading about")
    check("one tab per cassette",
          len(re.findall(r'data-cassette-tab="\d+"', page)) == 2)
    check("both proteins are on the page",
          PAYLOAD_PROTEIN in page and PARTNER_PROTEIN in page)
    check("each in its own section",
          len(re.findall(r'<section class="cassette"', page)) == 4,
          "two per cassette: the properties, and the sequences that sit "
          "below the map")
    check("both sections of a cassette carry the same tab value",
          sorted(re.findall(r'<section class="cassette" data-cassette="(\d+)"',
                            page)) == ["1", "1", "2", "2"],
          "cassettes.js switches every section with the value, so the "
          "sequences follow the tab even though they are further down")
    check("the sequences sit below the map",
          page.index("<h2>Map</h2>") < page.index("<h2>Sequences"))
    check("the script that switches them is loaded",
          "/static/cassettes.js" in page)
    check("the plasmid sequence is shown once, not twice",
          page.count("Assembled plasmid,") == 1,
          "the two cassettes share one plasmid")

    print("the exported map carries both genes:")
    gb = client.get("/constructs/DUO-0001/genbank").text
    check("the file is produced", gb.startswith("LOCUS"))
    check("both reading frames are annotated",
          gb.count("(expressed)") == 2, f"{gb.count('(expressed)')} CDS")
    check("and they are named apart",
          "pair one partner (expressed)" in gb
          and "pair one cassette 1 (expressed)" in gb)
    check("the mature payload is marked",
          "pair one cassette 1 (mature)" in gb)
    check("both inserts are marked on the map",
          gb.count("insert 1") >= 1 and gb.count("insert 2") >= 1)

    print("searching finds either protein:")
    hits = client.get(f"/constructs?q={PARTNER_PROTEIN[20:40]}").text
    check("a search for the second protein finds the construct",
          "DUO-0001" in hits,
          "it is as much a part of this plasmid as the first")

    print("FASTA, per cassette:")
    one = client.get("/constructs/DUO-0001/fasta?what=mature&cassette=1").text
    two = client.get("/constructs/DUO-0001/fasta?what=mature&cassette=2").text
    flat = lambda text: "".join(text.splitlines()[1:])
    check("each cassette downloads its own protein",
          flat(one) == PAYLOAD_PROTEIN and PARTNER_PROTEIN in flat(two),
          f"{len(flat(one))} aa and {len(flat(two))} aa")
    check("and the headers say which is which",
          "partner" in two.splitlines()[0])

    print("filling only the first site:")
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "payload alone", "vector_ids": ["1"],
        "insert_sequence": F.insert_a,
    }, follow_redirects=False)
    check("accepted", r.status_code == 303)
    got = load("DUO-0002")
    check("it assembles with the second stuffer left in place",
          got["status"] == "ok" and len(got["plasmid"]) > 0,
          f"{len(got['plasmid'])} bp, against {len(F.expected)} for both")
    check("and carries one cassette", not got["multi"])
    page = client.get("/constructs/DUO-0002").text
    check("so no tabs are shown", 'class="cassette-tabs"' not in page)

    print("a second insert where the vector has one site:")
    client.post("/vectors", data={
        "name": "pSingle", "sequence": F.vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": F.anchor_a, "processing": TEV})
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "no second site", "vector_ids": ["2"],
        "insert_sequence": F.insert_a, "insert_sequence2": F.insert_b,
    })
    check("is refused, with the reason",
          r.status_code == 400 and "only one cloning site" in r.text,
          "rather than silently ignoring the second insert")

    print("a read covering only one of the two genes:")
    # Half a verdict on a two-gene plasmid is worse than none: a read that
    # covers the first cassette perfectly says nothing about the second.
    session = SessionLocal()
    c = session.scalar(select(Construct).where(
        Construct.identifier == "DUO-0001"))
    plasmid = c.assembled_sequence
    first_cds = c.cassettes[0].cds
    second_cds = c.cassettes[1].cds
    session.close()
    start = plasmid.find(first_cds[:45])

    read, quality = read_of(plasmid, start=start - 40, length=800,
                            tail_from=720)
    r = client.post("/constructs/DUO-0001/reads",
                    files={"read_files": ("gene1.ab1",
                                          build(read, quality, "T7"),
                                          "application/octet-stream")},
                    data={"primer": "T7"}, follow_redirects=False)
    check("the read is accepted", r.status_code == 303)
    state = verification()
    check("the construct is not confirmed on one gene alone",
          state["state"] == "partial", state["explanation"][:90])
    check("coverage is counted over both coding sequences",
          state["covered_pct"] < 100,
          f"{state['covered_pct']}% of {len(first_cds) + len(second_cds)} bp")
    check("and it says which cassette is still missing",
          any(e["label"] == "partner" and e["covered_pct"] < 50
              for e in state.get("cassettes", [])),
          str(state.get("cassettes")))

    print("a mutation in the second gene:")
    second_start = plasmid.find(second_cds[:45])
    # deliberately a change that alters the amino acid: a synonymous one
    # is reported as "confirmed, silent mutation" and would not test the
    # mismatch path at all
    position, swap = find_substitution(plasmid, second_start, silent=False)
    read, quality = read_of(plasmid, start=second_start - 40, length=700,
                            tail_from=640,
                            mutations={position - (second_start - 40): swap})
    client.post("/constructs/DUO-0001/reads",
                files={"read_files": ("gene2.ab1", build(read, quality, "T7t"),
                                      "application/octet-stream")},
                data={"primer": "T7term"})
    page = client.get("/constructs/DUO-0001").text
    check("it is reported against the second cassette, not the first",
          "in partner" in page,
          "a codon number alone would point at the wrong protein")
    check("and the construct reads as mismatched",
          verification()["state"] == "mismatch")
    for read_id in read_ids():
        client.post(f"/constructs/DUO-0001/reads/{read_id}/delete")

    print("correcting a two-cassette construct:")
    r = client.post("/constructs/DUO-0001/correct", data={
        "insert_sequence": F.insert_a, "insert_sequence2": "",
        "vector_id": "1", "name": "pair one", "changed_by": "HL",
        "why": "the partner was not in this prep after all",
    }, follow_redirects=False)
    check("the second insert can be removed", r.status_code == 303)
    got = load()
    check("the construct is back to one cassette", not got["multi"])
    check("and the removal is in the history",
          "second insert removed" in client.get("/constructs/DUO-0001").text)

    r = client.post("/constructs/DUO-0001/correct", data={
        "insert_sequence": F.insert_a, "insert_sequence2": F.insert_b,
        "vector_id": "1", "name": "pair one", "changed_by": "HL",
        "why": "it was there",
    }, follow_redirects=False)
    check("and put back", r.status_code == 303 and load()["multi"])
    check("rebuilding gives the same plasmid",
          load()["plasmid"] == F.expected,
          "a correction must not leave a different molecule behind")

    print()
    print("all two-cassette tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

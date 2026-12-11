"""Uploading a finished plasmid, and the cleavage checkboxes.

An uploaded plasmid has to end up with exactly the same record as one
assembled here: an identifier, a translated protein, a mature protein and
the full set of properties. The difference is only where the sequence came
from.
"""

import io
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-plasmid-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from Bio import SeqIO                           # noqa: E402
from Bio.Seq import Seq                          # noqa: E402
from Bio.SeqFeature import FeatureLocation, SeqFeature  # noqa: E402
from Bio.SeqRecord import SeqRecord              # noqa: E402
from fastapi.testclient import TestClient        # noqa: E402
from sqlalchemy import select                     # noqa: E402

from app.assembly import golden_gate             # noqa: E402
from app import service                           # noqa: E402
from app.db import SessionLocal                   # noqa: E402
from app.models import Construct                  # noqa: E402
from app.main import app                          # noqa: E402
from app.models import Vector                     # noqa: E402
from app.processing import build_recipe, recipe_keys  # noqa: E402
from tests import lab_fixtures               # noqa: E402
from tests.build_fixtures import (                # noqa: E402
    END_ANCHOR_GG, PAYLOAD_PROTEIN, build_golden_gate_fixture,
)

ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
client = TestClient(app)


def vector_id(name: str) -> int:
    session = SessionLocal()
    found = session.scalars(select(Vector).where(Vector.name == name)).first()
    out = found.id
    session.close()
    return out


def rand_backbone() -> str:
    """A plasmid-sized sequence sharing nothing with the fixture vector."""
    import random

    rng = random.Random(99)
    return "".join(rng.choice("ACGT") for _ in range(3000))


def state(identifier: str) -> dict:
    session = SessionLocal()
    c = session.scalar(select(Construct).where(
        Construct.identifier == identifier))
    out = {"status": c.status, "orf_start": c.orf_start,
           "full": c.full_protein, "mature": c.mature_protein,
           "messages": (c.messages_json or {}).get("messages", []),
           "notes": (c.messages_json or {}).get("notes", [])}
    session.close()
    return out


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def as_genbank(sequence: str, cds_start: int, cds_end: int,
               label: str = "expression cassette") -> str:
    record = SeqRecord(Seq(sequence), id="pTEST", name="pTEST",
                       description="test plasmid")
    record.annotations.update({"molecule_type": "DNA", "topology": "circular"})
    record.features.append(
        SeqFeature(FeatureLocation(cds_start, cds_end, strand=1), type="CDS",
                   qualifiers={"label": [label]})
    )
    out = io.StringIO()
    SeqIO.write(record, out, "genbank")
    return out.getvalue()


def main() -> int:
    gg_vector, gg_insert, _ = build_golden_gate_fixture()
    plasmid = golden_gate(gg_vector, gg_insert, "BsaI").sequence

    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pls", "name": "Uploaded plasmids"})

    print("the upload page:")
    page = client.get("/constructs/upload").text
    check("offered", "Upload a finished plasmid" in page)
    check("cleavage checkboxes present", 'name="cleavage"' in page
          and 'value="tev_n"' in page)
    new_page = client.get("/constructs/new").text
    check("offered as a button on the New page",
          "/constructs/upload" in new_page and "Upload a plasmid" in new_page)
    check("and not as a separate item in the navigation",
          "Upload plasmid</a>" not in new_page)
    check("the New page explains both routes",
          "Assemble an ordered insert" in new_page
          and "Upload a finished plasmid" in new_page)

    print("uploading a GenBank plasmid with an annotated CDS:")
    # the cassette as the assembly engine built it
    from app.processing import locate_orf, translate_orf
    start = locate_orf(plasmid, ORF_ANCHOR, True)
    cds, protein, _ = translate_orf(plasmid, start, True)
    gb = as_genbank(plasmid, start, start + len(cds))

    r = client.post("/constructs/upload", files={
        "plasmid_file": ("pTEST.gb", gb.encode(), "chemical/seq-na-genbank")},
        data={"project_id": "1", "name": "uploaded cutinase",
              "cleavage": ["tev_n"], "box": "Freezer 1, box 3",
              "created_by": "HL"},
        follow_redirects=False)
    check("accepted", r.status_code == 303, r.text[:160])
    check("given an identifier",
          r.headers["location"].endswith("/constructs/PLS-0001"),
          r.headers["location"])

    page = client.get("/constructs/PLS-0001").text
    check("no warnings", 'pill ok">ok' in page, "same bar as an assembly")
    check("shown as an uploaded plasmid", "uploaded plasmid" in page)
    check("the annotated CDS was used, not the longest frame",
          PAYLOAD_PROTEIN[:25] in page)
    check("the TEV step was applied",
          "after TEV (N-terminal, −124 aa)" in page)
    check("properties computed", "Instability index" in page
          and "A<sub>280</sub>" in page)
    check("the box was recorded",
          "Freezer 1, box 3" in client.get("/constructs").text)

    print("the data matches an assembled construct exactly:")
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "cleavage": ["tev_n"]})
    client.post("/constructs/new", data={
        "project_id": "1", "name": "assembled cutinase",
        "insert_sequence": gg_insert, "vector_ids": ["2"]})

    from sqlalchemy import select

    from app.db import SessionLocal
    from app.models import Construct
    session = SessionLocal()
    up = session.scalar(select(Construct).where(Construct.identifier == "PLS-0001"))
    asm = session.scalar(select(Construct).where(Construct.identifier == "PLS-0002"))
    check("same plasmid sequence length",
          len(up.assembled_sequence) == len(asm.assembled_sequence))
    check("same translated protein", up.full_protein == asm.full_protein,
          f"{len(up.full_protein)} vs {len(asm.full_protein)} aa")
    check("same mature protein", up.mature_protein == asm.mature_protein)
    check("same molecular weight",
          up.properties["mature"]["mw"] == asm.properties["mature"]["mw"],
          f"{up.properties['mature']['mw']} Da")
    check("same pI", up.properties["mature"]["pi"] == asm.properties["mature"]["pi"])
    check("linked as the same protein", asm.identifier in
          [s.identifier for s in up.siblings],
          "an upload and an assembly of the same protein find each other")
    session.close()

    print("a real expression plasmid, with a dozen annotated CDS features:")
    if lab_fixtures.have("lab-plasmid.gb"):
        # A pET-style plasmid from the lab: lacI (360 aa), KanR (271 aa),
        # rop, two
        # copies of the gene of interest (249 aa) and the tag features. The
        # first version of this picked the longest annotated CDS, which is
        # lacI — it starts with GTG and has no TEV site, so the construct came
        # up with two warnings and the wrong protein.
        real = (ROOT / "tests" / "lab-plasmid.gb").read_bytes()
        # The gene's name is read out of the file rather than written
        # here: it is the lab's, and this suite is public. Taking it from
        # the annotation also means the checks below follow the fixture
        # if it is ever swapped for a different plasmid.
        from Bio import SeqIO as _SeqIO
        _rec = _SeqIO.read(ROOT / "tests" / "lab-plasmid.gb", "genbank")
        goi = next(lab for f in _rec.features if f.type == "CDS"
                   and int(f.location.start) == 2606
                   for lab in f.qualifiers.get("label", []))
        r = client.post("/constructs/upload",
                        files={"plasmid_file": ("lab-plasmid.gb", real, "text/plain")},
                        data={"project_id": "1", "name": goi,
                              "cleavage": ["tev_n"]},
                        follow_redirects=False)
        check("it is accepted", r.status_code == 303,
              r.headers.get("location", r.text[:150]))
        identifier = r.headers["location"].rsplit("/", 1)[-1]
        got = state(identifier)
        check("the gene of interest is chosen, not lacI",
              got["orf_start"] == 2606,
              f"reading frame at {got['orf_start']}, "
              f"{'right' if got['orf_start'] == 2606 else 'wrong'}")
        check("so there are no warnings at all", got["status"] == "ok",
              "; ".join(got["messages"]))
        check("the fusion is the one on the map",
              got["full"].startswith("MGSSHHHHHHSSGENLYFQGSHMSVAPLPEG"),
              got["full"][:40])
        check("and TEV cleavage leaves the mature protein",
              got["mature"].startswith("GSHMSVAPLPEG")
              and len(got["mature"]) == 230,
              f"{len(got['mature'])} aa")
        check("the page says which annotation the frame came from",
              f"annotated as {goi}" in
              client.get(f"/constructs/{identifier}").text,
              "on a plasmid with a dozen CDS features, knowing which one was "
              "taken is the difference between trusting the protein and "
              "checking it by hand")
    else:
        lab_fixtures.skipped("a real pET-style plasmid", "lab-plasmid.gb")


    print("saying which of the lab's vectors it is built on:")
    # The uploaded plasmid is pET28-GG-shaped here only if we say so,
    # so the check has to be against a backbone it genuinely contains.
    # Upload the fixture vector's own product as a finished plasmid.
    assembled = golden_gate(gg_vector, gg_insert, "BsaI").sequence
    # look the vector up rather than assuming an id: the placeholder row
    # is created by the first upload and may well have come first
    pet = vector_id("pET28-GG")
    r = client.post("/constructs/upload",
                    files={"plasmid_file": ("prep.gb",
                                            as_genbank(assembled, 0, 3,
                                                       "prep").encode(),
                                            "text/plain")},
                    data={"project_id": "1", "name": "a prep from the freezer",
                          "backbone_id": str(pet), "use_vector_recipe": "1"},
                    follow_redirects=False)
    check("it is accepted", r.status_code == 303, r.text[:120])
    filed = r.headers["location"].rsplit("/", 1)[-1]
    page = client.get(f"/constructs/{filed}").text
    check("the construct is labelled with that vector",
          "pET28-GG" in page.split("</h1>")[1].split("</p>")[0],
          "rather than showing as an anonymous uploaded plasmid")
    check("it still says the plasmid was uploaded whole",
          "uploaded as a finished plasmid" in page)
    got = state(filed)
    check("and the backbone is confirmed against the sequence",
          any("backbone matches pET28-GG" in n for n in got["notes"]),
          "; ".join(got["notes"]))
    check("the cleavage steps came from the vector",
          "TEV" in page and got["mature"] != got["full"],
          "the vector's recipe, not the empty checkbox list")

    print("claiming the wrong backbone:")
    client.post("/vectors", data={
        "name": "pUnrelated", "sequence": rand_backbone(),
        "method": "golden_gate", "enzyme": "BsaI"})
    other = vector_id("pUnrelated")
    r = client.post("/constructs/upload",
                    files={"plasmid_file": ("prep2.gb",
                                            as_genbank(assembled, 0, 3,
                                                       "prep2").encode(),
                                            "text/plain")},
                    data={"project_id": "1", "name": "mislabelled",
                          "backbone_id": str(other)},
                    follow_redirects=False)
    wrong = r.headers["location"].rsplit("/", 1)[-1]
    got = state(wrong)
    check("the mistake is caught rather than taken on trust",
          any("does not look like pUnrelated" in m for m in got["messages"]),
          "; ".join(got["messages"])[:120])
    check("and the construct is flagged", got["status"] == "warning")

    print("changing the backbone afterwards:")
    r = client.post(f"/constructs/{wrong}/cassette",
                    data={"backbone_id": str(pet)}, follow_redirects=False)
    check("accepted", r.status_code == 303)
    got = state(wrong)
    check("the warning clears", not any("does not look like" in m
                                        for m in got["messages"]),
          "; ".join(got["messages"]))
    page = client.get(f"/constructs/{wrong}").text
    check("and the change is in the history",
          "backbone changed from pUnrelated to pET28-GG" in page)
    r = client.post(f"/constructs/{wrong}/cassette",
                    data={"backbone_id": "0"}, follow_redirects=False)
    check("it can be set back to none",
          "uploaded plasmid" in client.get(f"/constructs/{wrong}").text)

    if lab_fixtures.have("lab-plasmid.gb"):
        print("a construct entered before the ranking was fixed:")
        # Its stored reading frame is whatever it was given then, and a
        # rebuild must not silently change someone's choice. What it can do is
        # point at the one that now looks right.
        session = SessionLocal()
        stale = session.scalar(select(Construct).where(
            Construct.identifier == identifier))
        stale.orf_start, stale.orf_strand = 2132, -1      # lacI
        session.commit()
        service.rebuild(stale, session)
        session.commit()
        session.close()
        got = state(identifier)
        check("the stored frame is left alone", got["orf_start"] == 2132,
              "a rebuild must not overrule a choice somebody made")
        check("but the better candidate is named",
              any(f"annotated as {goi} at 2607" in m
                  for m in got["messages"]),
              "; ".join(got["messages"])[:120])
        check("and it says where to change it",
              any("Expression cassette" in m for m in got["messages"]))
        # put it back
        session = SessionLocal()
        fixed = session.scalar(select(Construct).where(
            Construct.identifier == identifier))
        fixed.orf_start, fixed.orf_strand = 2606, 1
        service.rebuild(fixed, session)
        session.commit()
        session.close()
        check("choosing it clears the warnings", state(identifier)["status"] == "ok")

        print("and the same file with its annotation stripped:")
        bare = real.decode().split("FEATURES")[0] + "ORIGIN\n" + \
            real.decode().split("ORIGIN")[1]
        r = client.post("/constructs/upload",
                        files={"plasmid_file": ("bare.gb", bare.encode(),
                                                "text/plain")},
                        data={"project_id": "1",
                              "name": f"{goi} unannotated",
                              "cleavage": ["tev_n"]},
                        follow_redirects=False)
        bare_id = r.headers["location"].rsplit("/", 1)[-1]
        got = state(bare_id)
        check("the tagged reading frame is still found, by its His tag",
              got["orf_start"] == 2606,
              "the longest open reading frame here is on the other strand and "
              "is not the gene")
        check("with no warnings", got["status"] == "ok",
              "; ".join(got["messages"]))
    else:
        lab_fixtures.skipped("reading frames on a real plasmid", "lab-plasmid.gb")


    print("its GenBank, and therefore its map:")
    # Both the download and the plasmid map ask for this file. It used to
    # be built by re-running the assembly, which an uploaded plasmid does
    # not have, so both answered 400 on every uploaded construct.
    r = client.get("/constructs/PLS-0001/genbank")
    check("the annotated GenBank is produced", r.status_code == 200,
          r.text[:120])
    text = r.text
    check("it carries the plasmid itself",
          f"{len(plasmid)} bp" in text.split("\n")[0], text.split("\n")[0])
    check("it says where the construct came from",
          "uploaded plasmid" in text and "golden_gate" not in text)
    check("the features from the uploaded file are kept",
          "expression cassette" in text)
    check("and the construct's own reading frame is annotated on top",
          "(expressed)" in text and "(mature)" in text)
    assembled = client.get("/constructs/PLS-0002/genbank")
    check("an assembled construct still works too",
          assembled.status_code == 200 and "pET28-GG" in assembled.text)
    page = client.get("/constructs/PLS-0001").text
    check("the map panel is on the page and points at that file",
          'class="plasmid-map"' in page
          and "/constructs/PLS-0001/genbank" in page)

    print("choosing a different reading frame:")
    page = client.get("/constructs/PLS-0001").text
    check("the cassette panel is offered", "Expression cassette" in page)
    check("candidate frames are listed", 'name="orf"' in page)
    check("the annotated one is named", "expression cassette" in page)

    import re
    options = re.findall(r'name="orf" value="([^"]+)"', page)
    check("more than one candidate found", len(options) > 1, f"{len(options)}")
    other = next(o for o in options if o != f"{up.orf_start}:1")
    r = client.post("/constructs/PLS-0001/cassette",
                    data={"orf": other, "cleavage": []},
                    follow_redirects=False)
    check("a different frame can be chosen", r.status_code == 303)
    session = SessionLocal()
    changed = session.scalar(select(Construct).where(Construct.identifier == "PLS-0001"))
    check("the protein changed with it", changed.full_protein != protein)
    check("with no cleavage ticked, mature equals translated",
          changed.mature_protein == changed.full_protein)
    session.close()

    r = client.post("/constructs/PLS-0001/cassette",
                    data={"orf": f"{start}:1", "cleavage": ["tev_n"]},
                    follow_redirects=False)
    check("and can be set back", r.status_code == 303)
    page = client.get("/constructs/PLS-0001").text
    check("back to the right protein", PAYLOAD_PROTEIN[:25] in page)

    print("a FASTA upload, with no annotation to go on:")
    fasta = ">pTEST plain\n" + "\n".join(
        plasmid[i:i + 70] for i in range(0, len(plasmid), 70))
    r = client.post("/constructs/upload", files={
        "plasmid_file": ("plain.fasta", fasta.encode(), "text/plain")},
        data={"project_id": "1", "name": "from fasta", "cleavage": ["tev_n"]},
        follow_redirects=False)
    check("accepted", r.status_code == 303)
    page = client.get("/constructs/PLS-0003").text
    check("a frame was chosen automatically", 'name="orf"' in page)
    check("and the panel is open so it gets checked",
          "Expression cassette" in page)

    print("pasted sequence, no file at all:")
    r = client.post("/constructs/upload", data={
        "project_id": "1", "name": "pasted", "sequence": plasmid,
        "cleavage": []}, follow_redirects=False)
    check("accepted", r.status_code == 303)

    r = client.post("/constructs/upload", data={
        "project_id": "1", "name": "nothing", "sequence": ""})
    check("an empty upload is refused", r.status_code == 400)
    r = client.post("/constructs/upload", data={
        "project_id": "1", "name": "junk", "sequence": "not dna!!"})
    check("a non-DNA sequence is refused", r.status_code == 400)

    print("the placeholder vector stays out of the way:")
    vectors_page = client.get("/vectors").text
    check("not listed on the vectors page",
          "(uploaded plasmid)" not in vectors_page)
    new_page = client.get("/constructs/new").text
    check("not offered as a cloning destination",
          "(uploaded plasmid)" not in new_page)

    print("cleavage checkboxes on the vector form:")
    r = client.post("/vectors", data={
        "name": "pPICZalpha-like", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "cleavage": ["kex2", "ste13", "tev_c"]})
    check("accepted", r.status_code in (200, 303))
    session = SessionLocal()
    from app.models import Vector
    v = session.scalar(select(Vector).where(Vector.name == "pPICZalpha-like"))
    names = [s["name"] for s in v.processing]
    check("steps stored in the order they happen",
          names == ["Kex2", "Ste13", "TEV"], str(names))
    check("the C-terminal TEV kept its terminus",
          v.processing[-1]["terminus"] == "C")
    check("the checkboxes round-trip",
          recipe_keys(v.processing) == {"kex2", "ste13", "tev_c"})
    check("recognised as expressible by the checkboxes", v.recipe_is_standard)
    session.close()

    print("the advanced JSON field still wins when used:")
    custom = '[{"name": "Sortase A", "motif": "LPXTG", "cut_after": 4, "terminus": "N"}]'
    r = client.post("/vectors", data={
        "name": "custom-protease", "sequence": gg_vector,
        "method": "golden_gate", "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "cleavage": ["tev_n"], "processing": custom})
    check("accepted", r.status_code in (200, 303))
    session = SessionLocal()
    v = session.scalar(select(Vector).where(Vector.name == "custom-protease"))
    check("the JSON replaced the checkboxes",
          [s["name"] for s in v.processing] == ["Sortase A"])
    check("and is flagged as not expressible by the boxes",
          not v.recipe_is_standard)
    session.close()

    r = client.post("/vectors", data={
        "name": "bad-json", "sequence": gg_vector, "orf_anchor": ORF_ANCHOR,
        "processing": "{oops"})
    check("invalid advanced JSON is refused", r.status_code == 400)

    print("replacing the plasmid when the annotation was wrong:")
    # the record as it stands, with a read judged against it
    from app.db import SessionLocal
    from app.models import Construct as C
    from sqlalchemy import select as _select
    from tests.build_ab1 import build as build_ab1, read_of

    with SessionLocal() as s2:
        before = s2.scalar(_select(C).where(C.identifier == "PLS-0001"))
        old_plasmid = before.assembled_sequence
        old_protein = before.mature_protein
        old_frame = before.orf_start
    seq, qual = read_of(old_plasmid, start=max(old_frame - 40, 0),
                        length=700, tail_from=640)
    client.post("/constructs/PLS-0001/reads",
                files={"read_files": ("r1.ab1", build_ab1(seq, qual, "r1"),
                                      "application/octet-stream")},
                data={"primer": "T7"})
    with SessionLocal() as s2:
        c0 = s2.scalar(_select(C).where(C.identifier == "PLS-0001"))
        check("a read is on record and judged", len(c0.reads) == 1
              and c0.reads[0].report.get("aligned"))
        n_reads, n_structures = len(c0.reads), len(c0.structures)

    page = client.get("/constructs/PLS-0001").text
    check("the page offers to replace the plasmid",
          "Replace this plasmid" in page
          and "/constructs/PLS-0001/replace" in page)
    check("and does not offer the assembly correction instead",
          "Correct this construct" not in page,
          "that form asks for an insert and a vector, which this has not")

    # the same plasmid, annotated on the wrong strand the first time
    fixed = as_genbank(old_plasmid, old_frame, old_frame + len(cds),
                       label="corrected cassette")
    r = client.post("/constructs/PLS-0001/replace", files={
        "plasmid_file": ("pTEST_fixed.gb", fixed.encode(),
                         "chemical/seq-na-genbank")},
        data={"changed_by": "HL", "why": "CDS was annotated wrongly"},
        follow_redirects=False)
    check("the replacement is accepted", r.status_code == 303,
          r.text[:200])

    with SessionLocal() as s2:
        after = s2.scalar(_select(C).where(C.identifier == "PLS-0001"))
        check("the identifier is unchanged", after.identifier == "PLS-0001")
        check("the reads are kept", len(after.reads) == n_reads)
        check("the structures are kept",
              len(after.structures) == n_structures)
        check("the protein still derives from the plasmid",
              after.mature_protein == old_protein, "same sequence, same file")
        check("the reason is in the history",
              any("annotated wrongly" in h.get("why", "")
                  for h in after.history))
        check("and the read was judged again, not left stale",
              any("judged again" in h.get("what", "") for h in after.history),
              [h.get("what") for h in after.history][-2:])

    print("the old plasmid can actually be put back:")
    # a genuinely different sequence, so a restore has something to undo
    longer = old_plasmid + "GGATCCAAGCTTGAATTC"
    r = client.post("/constructs/PLS-0001/replace",
                    data={"sequence": longer, "changed_by": "HL",
                          "why": "wrong version of the file"},
                    follow_redirects=False)
    check("a different sequence replaces the old one", r.status_code == 303)
    with SessionLocal() as s2:
        now = s2.scalar(_select(C).where(C.identifier == "PLS-0001"))
        check("the construct carries the new sequence",
              len(now.assembled_sequence) == len(longer),
              f"{len(now.assembled_sequence)} bp")

    page = client.get("/constructs/PLS-0001/history").text
    check("the versions page names the change",
          "plasmid sequence" in page, "an input here, so a version holds it")
    import re as _re
    # restoring is a two-step: the list links to a confirm view, which
    # shows what would change before anything is written
    ids = _re.findall(r"confirm=(\d+)", page)
    check("there is a version to go back to", len(ids) >= 1, str(ids))
    confirm = client.get(f"/constructs/PLS-0001/history?confirm={ids[0]}").text
    check("the confirm view says the sequence would change",
          "plasmid sequence" in confirm, confirm[:0] or "")
    client.post(f"/constructs/PLS-0001/history/{ids[0]}/restore",
                data={"changed_by": "HL"})
    with SessionLocal() as s2:
        back = s2.scalar(_select(C).where(C.identifier == "PLS-0001"))
        check("restoring brings the plasmid sequence back",
              back.assembled_sequence == old_plasmid,
              f"{len(back.assembled_sequence)} bp, wanted {len(old_plasmid)}")
        check("and the protein with it",
              back.mature_protein == old_protein)

    print("what replacing refuses:")
    r = client.post("/constructs/PLS-0001/replace",
                    data={"sequence": old_plasmid}, follow_redirects=False)
    check("the same sequence again changes nothing", r.status_code == 400,
          r.text[:120])
    r = client.post("/constructs/PLS-0001/replace", data={},
                    follow_redirects=False)
    check("no file and no sequence is refused", r.status_code == 400)

    print()
    print("all plasmid upload tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

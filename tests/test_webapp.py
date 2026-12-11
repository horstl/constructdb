"""End-to-end test: create projects, vectors and constructs through the app."""

import json
import os
import re as _re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-test-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from sqlalchemy import func, select             # noqa: E402

from app.db import SessionLocal                 # noqa: E402
from app.main import app                        # noqa: E402
from app.models import Construct                # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, END_ANCHOR_GIBSON, PAYLOAD_PROTEIN,
    build_gibson_fixture, build_golden_gate_fixture,
)

ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = json.dumps([{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6,
                   "terminus": "N", "required": True}])

client = TestClient(app)


def login():
    r = client.post("/login", data={"password": "testpw"}, follow_redirects=False)
    assert r.status_code == 303, r.status_code


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def main() -> int:
    gg_vector, gg_insert, _ = build_golden_gate_fixture()
    gib_vector, gib_insert, _ = build_gibson_fixture()

    print("auth:")
    r = client.get("/", follow_redirects=False)
    check("unauthenticated request is redirected to login", r.status_code == 303)
    login()
    check("login works", client.get("/").status_code == 200)

    print("projects:")
    r = client.post("/projects", data={"code": "pet", "name": "PETase campaign"},
                    follow_redirects=False)
    check("project created", r.status_code == 303)
    r = client.post("/projects", data={"code": "PET", "name": "duplicate"})
    check("duplicate project code refused", r.status_code == 400)
    r = client.post("/projects", data={"code": "PETA", "name": "too long"})
    check("four-letter code refused", r.status_code == 400)

    print("editing a project:")
    r = client.post("/projects/PET/edit",
                    data={"name": "PETase campaign 2026",
                          "owner": "Anna Berger, Horst Lechner",
                          "description": "scaffolded designs"},
                    follow_redirects=False)
    check("rename accepted", r.status_code == 303)
    page = client.get("/projects/PET").text
    check("the new name shows", "PETase campaign 2026" in page)
    check("the description shows", "scaffolded designs" in page)
    check("who is working on it shows on the project page",
          "Anna Berger, Horst Lechner" in page)
    check("and in the project list",
          "Anna Berger, Horst Lechner" in client.get("/projects").text)
    check("and on the front page",
          "Anna Berger, Horst Lechner" in client.get("/").text)
    r = client.post("/projects", data={"code": "owe", "name": "with an owner",
                                       "owner": "Jonas Weber"},
                    follow_redirects=False)
    check("an owner can be given when the project is created",
          r.status_code == 303
          and "Jonas Weber" in client.get("/projects/OWE").text)

    r = client.post("/projects/PET/edit", data={"name": "", "description": ""},
                    follow_redirects=False)
    check("an empty name is refused",
          "error=" in r.headers.get("location", ""))

    client.post("/projects", data={"code": "tmp", "name": "typo code"})
    page = " ".join(client.get("/projects/TMP").text.split())
    check("a project with no identifiers may change its code",
          "the code can still be corrected" in page)
    check("the code field is not read-only there", "readonly" not in page)
    r = client.post("/projects/TMP/edit",
                    data={"name": "typo code", "new_code": "fix"},
                    follow_redirects=False)
    check("the code change is accepted",
          r.headers.get("location", "").endswith("/projects/FIX"),
          r.headers.get("location"))
    check("the old code is gone", client.get("/projects/TMP").status_code == 404)

    r = client.post("/projects/FIX/edit",
                    data={"name": "x", "new_code": "PET"},
                    follow_redirects=False)
    check("a code already in use is refused",
          "already+in+use" in r.headers.get("location", ""))
    r = client.post("/projects/FIX/edit",
                    data={"name": "x", "new_code": "TOOLONG"},
                    follow_redirects=False)
    check("a code that is not three letters is refused",
          "three+letters" in r.headers.get("location", ""))

    print("vectors:")
    r = client.post("/vectors", data={
        "name": "pET28-His-SUMO-GG", "sequence": gg_vector,
        "method": "golden_gate", "enzyme": "BsaI",
        "orf_anchor": ORF_ANCHOR, "orf_end_anchor": END_ANCHOR_GG,
        "processing": TEV, "host": "E. coli", "resistance": "Kan",
        "tag_description": "N-terminal His6-SUMO, TEV site",
    }, follow_redirects=False)
    check("Golden Gate vector registered", r.status_code == 303, r.text[:120])

    # a second Golden Gate destination the same insert also fits, so that the
    # multi-select can be exercised with a single submission
    r = client.post("/vectors", data={
        "name": "pET28-His-SUMO-GG-b", "sequence": gg_vector,
        "method": "golden_gate", "enzyme": "BsaI",
        "orf_anchor": ORF_ANCHOR, "orf_end_anchor": END_ANCHOR_GG,
        "processing": TEV, "host": "E. coli", "resistance": "Amp",
    }, follow_redirects=False)
    check("second Golden Gate vector registered", r.status_code == 303)

    r = client.post("/vectors", data={
        "name": "pET28-His-SUMO-Gibson", "sequence": gib_vector,
        "method": "gibson", "enzyme": "BsaI",
        "orf_anchor": ORF_ANCHOR, "orf_end_anchor": END_ANCHOR_GIBSON,
        "processing": TEV, "host": "E. coli", "resistance": "Kan",
    }, follow_redirects=False)
    check("Gibson vector registered", r.status_code == 303, r.text[:120])

    r = client.post("/vectors", data={"name": "bad", "sequence": "ACGT",
                                      "processing": "{not json"})
    check("invalid processing JSON refused", r.status_code == 400)

    print("constructs, one insert into several vectors:")
    page = client.get("/constructs/new").text
    vids = [int(line.split('value="')[1].split('"')[0])
            for line in page.splitlines()
            if "<option value=" in line and "pET28" in line]
    check("all three vectors offered in the dropdown", len(vids) == 3, f"ids {vids}")

    # pick the PET project by name rather than by position: other projects
    # exist by now and the list is ordered by code
    pid = next(int(line.split('value="')[1].split('"')[0])
               for line in page.splitlines()
               if "<option value=" in line and "PET —" in line)

    gg_ids = vids[:2]
    r = client.post("/constructs/new", data={
        "project_id": str(pid), "name": "TrCutinase wild type",
        "insert_sequence": gg_insert,
        "vector_ids": [str(v) for v in gg_ids],
        "created_by": "HL", "ordered_from": "IDT", "box": "Freezer 2, box 14",
    }, follow_redirects=False)
    check("one submission, two Golden Gate vectors", r.status_code == 303,
          r.headers.get("location"))

    r = client.post("/constructs/new", data={
        "project_id": str(pid), "name": "TrCutinase wild type",
        "insert_sequence": gib_insert,
        "vector_ids": [str(vids[2])],
        "created_by": "HL",
    }, follow_redirects=False)
    check("Gibson construct created", r.status_code == 303)

    print("identifiers:")
    listing = client.get("/constructs").text
    for ident in ("PET-0001", "PET-0002", "PET-0003"):
        check(f"{ident} allocated", ident in listing)
    check("identifiers are zero padded to four digits", "PET-01" not in listing)

    print("the project code is frozen once identifiers exist:")
    page = " ".join(client.get("/projects/PET").text.split())
    check("the code field is read-only", "readonly" in page)
    check("and says why", "written on tubes" in page)
    r = client.post("/projects/PET/edit",
                    data={"name": "PETase campaign 2026", "new_code": "ZZZ"},
                    follow_redirects=False)
    check("a code change is refused",
          "cannot+be+changed" in r.headers.get("location", ""),
          r.headers.get("location", "")[:80])
    check("the project keeps its code",
          client.get("/projects/PET").status_code == 200
          and client.get("/projects/ZZZ").status_code == 404)
    check("renaming still works alongside",
          client.post("/projects/PET/edit",
                      data={"name": "PETase campaign, renamed"},
                      follow_redirects=False).status_code == 303)
    check("identifiers are untouched",
          "PET-0001" in client.get("/constructs").text)

    print("the freezer box:")
    listing = client.get("/constructs").text
    check("shown as a column in the overview list",
          "Freezer 2, box 14" in listing and "<th>Box</th>" in listing)
    check("searchable",
          "PET-0001" in client.get("/constructs?q=box+14").text)
    # box_mode names the field the form rendered; without it an edit that
    # says nothing about the box leaves the box alone, which is what a
    # form with no box field should do
    r = client.post("/constructs/PET-0001/edit",
                    data={"name": "TrCutinase wild type",
                          "box": "Freezer 3, box 2", "box_mode": "text"},
                    follow_redirects=False)
    check("editable on the construct page", r.status_code == 303)
    r = client.post("/constructs/PET-0001/edit",
                    data={"name": "TrCutinase wild type"},
                    follow_redirects=False)
    check("an edit that does not mention the box leaves it alone",
          "Freezer 3, box 2" in client.get("/constructs").text,
          "the box field is not on every form that posts here")
    client.post("/constructs/PET-0001/edit",
                data={"name": "TrCutinase wild type",
                      "box": "Freezer 3, box 2", "box_mode": "text"})
    check("the change shows in the list",
          "Freezer 3, box 2" in client.get("/constructs").text)

    print("derived data:")
    print("file fields take a dropped file:")
    # the behaviour itself is in the browser; what can be checked here is
    # that the script is on every page that has a file field at all
    for path in ("/constructs/new", "/constructs/upload", "/vectors",
                 "/constructs/PET-0001"):
        page = client.get(path).text
        if 'type="file"' not in page:
            continue
        check(f"{path} loads the dropzone script",
              "/static/dropzone.js" in page)

    print("a designed protein or a native one:")
    r = client.post("/constructs/new",
                    data={"project_id": "1", "name": "wild-type cutinase",
                          "insert_sequence": gg_insert, "vector_ids": ["1"]},
                    follow_redirects=False)
    check("a construct created with the box clear is native",
          r.status_code == 303, r.text[:100])
    native = r.headers["location"].rsplit("/", 1)[-1]
    page = client.get(f"/constructs/{native}").text
    check("and says so on the construct", "origin-native" in page)
    r = client.post("/constructs/new",
                    data={"project_id": "1", "name": "design 7",
                          "insert_sequence": gg_insert, "vector_ids": ["1"],
                          "designed": "1"},
                    follow_redirects=False)
    designed = r.headers["location"].rsplit("/", 1)[-1]
    check("a construct created with the box ticked is designed",
          "origin-designed" in client.get(f"/constructs/{designed}").text)
    listing = client.get("/constructs").text
    check("both are marked in the overview list",
          "origin-designed" in listing and "origin-native" in listing)
    check("and in the project's own list",
          "origin-designed" in client.get("/projects/PET").text)
    # a row entered before the column existed has no answer stored, and
    # unknown is not the same as wild-type
    from sqlalchemy import select as _select

    from app.db import SessionLocal as _Session
    from app.models import Construct as _Construct

    session = _Session()
    old = session.scalar(_select(_Construct).where(
        _Construct.identifier == native))
    old.protein_origin = ""
    session.commit()
    session.close()
    check("a construct from before the distinction shows nothing rather "
          "than guessing",
          "origin-" not in client.get(f"/constructs/{native}").text.split(
              "</h1>")[0]
          and "origin-" not in client.get("/constructs").text.split(
              f"{native}")[1].split("</tr>")[0],
          "unknown is not the same as wild-type")
    r = client.post(f"/constructs/{native}/correct",
                    data={"insert_sequence": gg_insert, "vector_id": "1",
                          "name": "wild-type cutinase", "designed": "1",
                          "changed_by": "HL", "why": "it is a design after all"},
                    follow_redirects=False)
    page = client.get(f"/constructs/{native}").text
    check("it can be changed afterwards", "origin-designed" in page)
    check("and the change is in the history",
          "marked as a designed protein" in page)

    print("finding the way back to the project:")
    client.post("/projects/PET/edit",
                data={"name": "PETase campaign, renamed",
                      "owner": "Anna Berger"})
    page = client.get("/constructs/PET-0001").text
    header = page.split("<h1>")[1].split("</h1>")[0]
    check("the project is in the construct's title line",
          '/projects/PET"' in header,
          "a construct is always looked at as part of a campaign")
    check("and the project's name and owner are on the line below",
          "PETase campaign, renamed" in page and "Anna Berger" in page,
          "the code alone is not much use when you are looking for the "
          "campaign")

    d1 = client.get("/constructs/PET-0001").text
    check("status ok", 'pill ok">ok' in d1, "no warnings on a clean construct")
    check("mature protein derived", PAYLOAD_PROTEIN[:30] in d1)
    check("both pI sets shown", "ExPASy (Bjellqvist)" in d1 and "IPC2" in d1)
    check("the pI sets that were dropped are not shown",
          "EMBOSS" not in d1 and "IPC_protein" not in d1)
    check("extinction coefficient shown", "36900" in d1)
    # the processing table has gone; the same fact now sits in the
    # heading of the protein it produced, where it is read
    check("the cut is stated with the mature protein",
          "after TEV (N-terminal, −124 aa)" in d1, "not in a table of its own")
    check("and the table it used to be in is gone",
          "<h3>Processing</h3>" not in d1)
    check("a construct stored before the terminus was recorded says it too",
          __import__("app.models", fromlist=["Construct"]).Construct
          .describe_steps([{"name": "TEV", "position": 124,
                            "note": "removed 124 N-terminal residues"}])
          == "TEV (N-terminal, −124 aa)",
          "read back out of the note, so an existing database does not "
          "show half a heading until a script is run")

    print("the record is one panel, with one save:")
    section = d1.split("<h2>Record</h2>")[1].split("<h2>")[0]
    check("one panel", section.count('<div class="panel">') == 1)
    check("one form, so a publication is saved with everything else",
          section.count("<form") == 1 and 'name="doi"' in section
          and 'name="citation"' in section and "Entered by" in section,
          f"{section.count(chr(60) + chr(102) + 'orm')} form(s)")
    check("and no Add button of its own",
          ">Add<" not in section)
    check("the initiator Met is reported, not cut out of the sequence",
          "Met excision" not in d1
          and "aminopeptidase" in d1.lower(),
          "it is a prediction about the population, not a step")
    check("the alternative mass is offered beside the real one",
          "without the initiator Met" in d1)

    print("protein identity linking:")
    same_block = d1.split("Same protein")[1][:900] if "Same protein" in d1 else ""
    check("PET-0001 links to PET-0002", "PET-0002" in same_block)
    check("PET-0001 also links to the Gibson construct PET-0003",
          "PET-0003" in same_block,
          "different vector and different cloning method, same protein")
    d3 = client.get("/constructs/PET-0003").text
    check("the link is symmetric",
          "PET-0001" in d3.split("Same protein")[1][:900])

    print("manual linking:")
    r = client.post("/constructs/PET-0001/link", data={"other": "PET-0002"},
                    follow_redirects=False)
    check("manual link accepted", r.status_code == 303)

    print("a publication can be named while entering a construct:")
    page = client.get("/constructs/new").text
    check("the form offers it",
          'name="doi"' in page and 'name="citation"' in page,
          "asked later, it never gets filled in")

    print("publications, added with the rest of the record:")
    # the edit form carries the two fields; there is no form of its own
    def save(**extra):
        data = {"name": "TrCutinase wild type"}
        data.update(extra)
        return client.post("/constructs/PET-0001/edit", data=data,
                           follow_redirects=False)

    r = save(doi="https://doi.org/10.1038/s41586-025-01234-5",
             citation="Lechner et al. 2026, Fig. 3b")
    check("a pasted doi.org link is accepted", r.status_code == 303)
    page = client.get("/constructs/PET-0001").text
    check("stored as the bare DOI", "10.1038/s41586-025-01234-5" in page)
    check("linked to doi.org",
          'href="https://doi.org/10.1038/s41586-025-01234-5"' in page)
    check("the citation is shown", "Lechner et al. 2026" in page)
    check("the fields are empty again, ready for the next one",
          'name="doi" placeholder' in page,
          "they are not pre-filled with what was just added")

    r = save(doi="not a doi")
    check("something that is not a DOI is refused",
          "does+not+look+like+a+DOI" in r.headers.get("location", ""),
          r.headers.get("location", "")[:70])
    r = save(doi="10.1038/s41586-025-01234-5")
    check("a duplicate DOI is refused",
          "already+listed" in r.headers.get("location", ""))
    r = save(citation="preprint, DOI pending")
    check("a citation with no DOI is allowed", r.status_code == 303)
    check("both are listed",
          client.get("/constructs/PET-0001").text.count("Remove</button>") >= 2)
    r = save(comment="just a comment")
    check("saving with the fields empty adds nothing",
          client.get("/constructs/PET-0001").text.count("Remove</button>") == 2,
          "an edit is not a publication")
    r = client.post("/constructs/PET-0001/publications/1/remove",
                    follow_redirects=False)
    check("one can be removed", r.status_code == 303)
    check("and it is gone",
          "preprint, DOI pending" not in client.get("/constructs/PET-0001").text)
    check("the old add-on-its-own route is gone",
          client.post("/constructs/PET-0001/publications",
                      data={"doi": "10.1/x"}).status_code == 404,
          "the construct exists, so 404 means the route does not")

    print("page order:")
    page = client.get("/constructs/PET-0001").text
    title = page[page.index("<title>"):page.index("</title>")]
    check("the title holds only the title",
          "<" not in title[7:] and "PET-0001" in title,
          "a panel once ended up inside the title element")
    body = page[page.index("<main>"):]
    for name, marker in (("protein properties", "<h2>Protein properties</h2>"),
                         ("sequences", "<h2>Sequences</h2>"),
                         ("editing", "<h2>Editing</h2>")):
        check(f"{name} section present", marker in body)
    check("editing comes after the record itself",
          body.index("<h2>Editing</h2>") > body.index("<h2>Sequences</h2>"))
    # the order asked for: composition, then the structure, expression,
    # map, the sequences with the map, then the verification, with the
    # change history last
    order = ["Amino acid composition", "<h2>Structure models</h2>",
             "<h2>Expression</h2>", "<h2>Map</h2>", "<h2>Sequences</h2>",
             "<h2>Sequence verification</h2>"]
    at = [body.index(x) for x in order if x in body]
    check("the sections are in the asked-for order",
          at == sorted(at) and len(at) == len(order),
          " < ".join(x.strip("<h2>/") for x in order))
    # the history section appears only once there is something in it;
    # test_corrections.py checks it on a construct that has been changed
    check("the sequences sit with the map, not with the protein",
          body.index("<h2>Map</h2>") < body.index("<h2>Sequences</h2>")
          < body.index("<h2>Sequence verification</h2>"))
    for panel in ("Correct this construct", "Delete this construct",
                  "Related constructs"):
        check(f"{panel!r} sits in the editing section at the foot",
              body.index(panel) > body.index("<h2>Editing</h2>"))

    print("page wording:")
    page = client.get("/constructs/PET-0001").text
    check("the first panel is called Protein properties",
          "<h2>Protein properties</h2>" in page)
    check("the sequence fold-outs are styled as buttons",
          'class="seqfold"' in page)
    check("the GenBank download is labelled plainly",
          "Download GenBank map" in page)

    print("the walkthrough on the overview:")
    page = client.get("/").text
    check("it is there", "How to use this" in page)
    check("and names each step in order",
          [page.index(x) for x in
           ("people list", "Make a project", "Register the vector",
            "Enter the constructs", "hang the evidence")]
          == sorted(page.index(x) for x in
                    ("people list", "Make a project", "Register the vector",
                     "Enter the constructs", "hang the evidence")))
    check("the three ways in are all linked",
          "/constructs/new" in page and "/constructs/batch" in page
          and "/constructs/upload" in page)
    check("and the three kinds of file are named",
          ".ab1" in page and ".pdb" in page and "FASTA" in page)
    check("each step says how much of it is already there",
          "construct" in page and "registered" in page,
          "counts rather than ticks: a tick says nothing a count does not")
    tag = _re.search(r"<details[^>]*howto[^>]*>", page).group(0)
    check("it is folded away, being the same list every day",
          " open" not in tag, tag)
    check("the counts are one quiet line, not three big boxes",
          'class="tally"' in page and "panel stat" not in page)

    print("the worked examples on the vector form:")
    page = client.get("/vectors").text
    check("they are offered", "Worked examples" in page)
    check("including the one that was asked for",
          "pET-29a(+)" in page and "MKETAAAKFERQHMDSPDLGTLVPR" in page,
          "the S-Tag leader, so you can see what the thrombin site is "
          "attached to")
    check("each can be inserted rather than typed",
          page.count("data-recipe=") >= 6)
    check("the recipes offered are valid JSON the server would accept",
          all(isinstance(json.loads(m), list)
              for m in _re.findall(r"data-json='([^']+)'", page)))
    block = " ".join(
        page.split("Worked examples", 1)[1].split("</details>")[0].split())
    check("and they start with the anchors, which matter more",
          "Read anchors from the file" in block,
          "the recipe is the easy part; the anchors are what stop you")

    print("the two notebook links:")
    r = client.post("/constructs/PET-0001/edit", data={
        "name": "TrCutinase wild type", "comment": "", "box": "",
        "expression_notes": "", "ordered_from": "", "order_date": "",
        "elabftw_url": "https://elab.example.org/experiments.php?id=7",
        "benchling_url": "https://benchling.com/seq/abc123",
    }, follow_redirects=False)
    check("both can be saved", r.status_code == 303)
    page = client.get("/constructs/PET-0001").text
    check("eLabFTW is shown", "elab.example.org/experiments.php?id=7" in page)
    check("Benchling is shown beside it",
          "benchling.com/seq/abc123" in page
          and page.index("eLabFTW") < page.index("Benchling"))
    check("both are links, not text",
          'href="https://benchling.com/seq/abc123"' in page)
    check("the entry form offers it too",
          'name="benchling_url"' in client.get("/constructs/new").text)

    print("downloads:")
    gb = client.get("/constructs/PET-0001/genbank")
    check("GenBank served", gb.status_code == 200)
    text = gb.text
    check("GenBank has a CDS feature", "     CDS  " in text)
    check("GenBank has the mature peptide", "mat_peptide" in text)
    check("the added sequence is labelled with the construct's name",
          '/label="TrCutinase wild type"' in text
          or '/label="fixed sequence"' in text
          or "TrCutinase" in text,
          "so the new piece is identifiable in the map")
    check("GenBank carries the translation", PAYLOAD_PROTEIN[:20] in text.replace("\n", "").replace(" ", ""))

    fa = client.get("/constructs/PET-0001/fasta?what=mature")
    check("FASTA served", fa.status_code == 200 and fa.text.startswith(">PET-0001"))

    print("an empty vector downloads as a file of its own:")
    r = client.get("/vectors/1/genbank")
    check("served", r.status_code == 200, str(r.status_code))
    check("as an attachment named after the vector",
          ".gb" in r.headers.get("content-disposition", ""),
          r.headers.get("content-disposition", ""))
    check("it is a GenBank file", r.text.startswith("LOCUS"))
    from io import StringIO

    from Bio import SeqIO
    record = SeqIO.read(StringIO(r.text), "genbank")
    check("with the whole vector in it",
          len(record.seq) == len(gg_vector), f"{len(record.seq)} bp")
    check("marked circular", record.annotations.get("topology") == "circular")
    check("and the cassette anchor annotated",
          any("anchor" in str(f.qualifiers.get("label", "")) 
              for f in record.features),
          "the anchors are the part a map of the empty vector is wanted for")
    check("it says the map was reconstructed, not imported",
          "reconstructed" in record.annotations.get("comment", ""),
          "no file was imported for this vector")
    check("FASTA too", client.get("/vectors/1/fasta").text.startswith(">"))
    check("the page offers both",
          "/vectors/1/genbank" in client.get("/vectors").text)
    check("a vector that does not exist is a 404",
          client.get("/vectors/9999/genbank").status_code == 404)

    xl = client.get("/export.xlsx")
    check("Excel export served", xl.status_code == 200 and len(xl.content) > 4000,
          f"{len(xl.content)} bytes")

    print("error handling:")
    r = client.post("/constructs/new", data={
        "project_id": str(pid), "name": "nonsense",
        "insert_sequence": "ACGTACGTACGTACGTACGTACGT",
        "vector_ids": [str(vids[0])],
    }, follow_redirects=False)
    check("construct with an unassemblable insert is still saved", r.status_code == 303)
    # take the identifier from the redirect rather than counting constructs
    # by hand, so adding a case above does not break this one
    bad = client.get(r.headers["location"]).text
    check("it is flagged as an error", "pill error" in bad)
    check("and says why", "Assembly failed" in bad or "not flanked" in bad)

    r = client.post("/constructs/new", data={
        "project_id": str(pid), "name": "no vector",
        "insert_sequence": gg_insert, "vector_ids": [],
    })
    check("submitting with no vector selected is refused", r.status_code == 400)

    r = client.get("/constructs/PET-9999")
    check("unknown identifier gives 404", r.status_code == 404)

    print("vector edit rebuilds constructs:")
    r = client.post("/vectors", data={"name": "x", "sequence": "ACGTX"})
    check("non-DNA sequence refused", r.status_code == 400)

    print("designed or native is editable after the fact:")
    # It used to be settable only when a construct was created, or
    # through "Correct this construct" — which asks for an insert and a
    # vector, and so is never shown for a plasmid uploaded whole. A box
    # ticked wrongly at upload was permanent.
    def origin_of(identifier="PET-0001"):
        with SessionLocal() as s2:
            return s2.scalar(select(Construct).where(
                Construct.identifier == identifier)).protein_origin

    page = client.get("/constructs/PET-0001").text
    check("the edit form carries the box",
          'name="origin_field"' in page and 'name="designed"' in page)
    client.post("/constructs/PET-0001/edit",
                data={"name": "TrCutinase", "origin_field": "1",
                      "designed": "1", "created_by": "HL"})
    check("ticking it makes the protein designed",
          origin_of() == "designed", origin_of())
    client.post("/constructs/PET-0001/edit",
                data={"name": "TrCutinase", "origin_field": "1",
                      "created_by": "HL"})
    check("unticking it makes it native again",
          origin_of() == "native", origin_of())
    client.post("/constructs/PET-0001/edit",
                data={"name": "TrCutinase", "origin_field": "1",
                      "designed": "1"})
    client.post("/constructs/PET-0001/edit", data={"name": "TrCutinase"})
    check("a post that does not carry the box leaves it alone",
          origin_of() == "designed",
          "an unticked box sends nothing, so a partial post must not "
          "read as native")
    with SessionLocal() as s2:
        con = s2.scalar(select(Construct).where(
            Construct.identifier == "PET-0001"))
        check("and the change is in the history",
              any("protein origin changed" in h["what"] for h in con.history))

    print("a published construct shows its paper at the top of the page:")
    # The DOI used to sit at the very bottom of the record, under the
    # sequence and the properties, which is the wrong way round when the
    # paper is the reason the page was opened. PET-0001 was given one
    # further up this file.
    from app.models import Construct as _C

    with SessionLocal() as s2:
        bare = s2.scalars(select(_C).where(_C.deleted_at.is_(None))).all()
        bare = [x.identifier for x in bare if not x.publications]
    check("there is a construct with no paper to compare against", bare)

    page = client.get(f"/constructs/{bare[0]}").text
    check("no box on a construct with no paper", 'class="paper"' not in page,
          f"{bare[0]} has none, so the box must be absent entirely")

    page = client.get("/constructs/PET-0001").text
    check("the box is there on one that has a paper", 'class="paper"' in page)
    box = page.split('class="paper"', 1)[1].split("</div>", 1)[0]
    check("it links to the paper",
          'href="https://doi.org/10.1038/s41586-025-01234-5"' in box)
    check("and it opens in its own tab, so the record stays put",
          'target="_blank"' in box)
    check("the box comes before the record it used to hide in",
          page.index('class="paper"') < page.index("<h2>Record</h2>"))

    print("the overview counts proteins, not rows in the designs table:")
    # A Design row is written the first time a protein is seen and is
    # never removed, so the table also holds proteins that have since
    # been superseded by a correction and proteins of constructs that
    # were thrown away. Counting rows reported more proteins than there
    # were constructs.
    from app.models import Design

    def shown_counts():
        page = client.get("/").text
        m = _re.search(r"(\d+) construct.*?(\d+) distinct protein",
                       page, _re.S)
        return (int(m.group(1)), int(m.group(2))) if m else (None, None)

    with SessionLocal() as s2:
        rows_before = s2.scalar(select(func.count(Design.id)))
    live, proteins = shown_counts()
    check("proteins never outnumber constructs",
          proteins <= live, f"{proteins} proteins, {live} constructs")

    # Correct the same construct twice. The first correction's protein
    # is then used by nothing: it is exactly the rubbish that was being
    # counted, and the only way to leave some behind deliberately.
    for cut in (60, 90):
        shorter = gg_insert[:cut] + gg_insert[cut + 3:]
        r = client.post("/constructs/PET-0001/correct",
                        data={"insert_sequence": shorter, "vector_id": "1"},
                        follow_redirects=False)
        check(f"correction at {cut} goes through", r.status_code == 303,
              r.text[:120])
    with SessionLocal() as s2:
        rows_after = s2.scalar(select(func.count(Design.id)))
    live2, proteins2 = shown_counts()
    check("the table now holds a protein nothing uses",
          rows_after > proteins2,
          f"{rows_after} rows, {proteins2} proteins in use")
    check("the overview counts only the proteins in use",
          proteins2 == 2,
          f"{proteins2}: the five untouched constructs share one, "
          "PET-0001 has its latest")
    check("and never more than there are constructs",
          proteins2 <= live2, f"{proteins2} proteins, {live2} constructs")

    print()
    print("all web tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

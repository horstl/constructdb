"""The people list, and what it is for.

Not a login: the password stays shared. What this buys is that "whose
construct is this" and "what is she working on" have answers that survive
the person leaving, and that one name spelled two ways is one person
rather than two.
"""

import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-people-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/people.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app.main import app                        # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture,
)

VECTOR, INSERT, _ = build_golden_gate_fixture()
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
client = TestClient(app)
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def listed(url):
    """The identifiers in the ID column of a construct table.

    Not a substring search over the page: the "same protein as" column
    names other constructs too, so a plain `in page` says yes to a
    construct that is only mentioned by a row, not listed as one.
    """
    import re
    return set(re.findall(r"<code>([A-Z]{3}-\d{4})</code>",
                          client.get(url).text))


def person_id(name):
    """The id of a person, read off the list page."""
    page = client.get("/people").text
    import re
    for m in re.finditer(r'href="[^"]*/people/(\d+)">([^<]+)</a>', page):
        if m.group(2).strip() == name:
            return int(m.group(1))
    return None


def main() -> int:
    client.post("/login", data={"password": "testpw"})

    print("adding people:")
    page = client.get("/people").text
    check("the page is reachable from the top bar",
          "People" in client.get("/constructs").text
          and "Nobody yet" in page)
    r = client.post("/people", data={
        "full_name": "Maria Huber", "position": "PhD student",
        "start_year": "2023", "end_year": ""}, follow_redirects=False)
    check("a person can be added", r.status_code == 303)
    client.post("/people", data={
        "full_name": "Jonas Berger", "position": "master's student",
        "start_year": "2024", "end_year": "2025"})
    client.post("/people", data={
        "full_name": "Horst Lechner", "position": "group leader",
        "start_year": "2021"})
    page = client.get("/people").text
    check("all three are listed", page.count("<tr") >= 4)
    check("the position and the years are shown",
          "PhD student" in page and "2024–2025" in page
          and "since 2021" in page)
    check("someone who has left is marked",
          ">left<" in page, "Jonas has an end year")

    r = client.post("/people", data={"full_name": "  maria huber "},
                    follow_redirects=False)
    check("the same name twice is refused",
          "already+in+the+list" in (r.headers.get("location") or ""),
          "the whole point is that one person is one row")
    r = client.post("/people", data={"full_name": "  "},
                    follow_redirects=False)
    check("a nameless entry is refused",
          "needs+a+full+name" in (r.headers.get("location") or ""))
    r = client.post("/people", data={"full_name": "Odd Years",
                                     "start_year": "nineteen",
                                     "end_year": "3000"})
    check("a year that is not a year is dropped, not stored",
          "nineteen" not in client.get("/people").text
          and "3000" not in client.get("/people").text)

    maria = person_id("Maria Huber")
    jonas = person_id("Jonas Berger")
    horst = person_id("Horst Lechner")
    check("each has a page of their own", all((maria, jonas, horst)))

    print("projects can have several owners:")
    r = client.post("/projects", data={
        "code": "pet", "name": "PETase campaign",
        "owner_ids": [str(maria), str(horst)]}, follow_redirects=False)
    check("a project takes two owners at once", r.status_code == 303)
    page = client.get("/projects").text
    check("both are shown on the list",
          "Maria Huber" in page and "Horst Lechner" in page)
    check("and each name links to their page",
          f'/people/{maria}"' in page and f'/people/{horst}"' in page)
    check("the landing page shows them too, linked",
          "Maria Huber" in client.get("/").text
          and f'/people/{maria}"' in client.get("/").text,
          "it reads the linked people, not the old free-text field")
    page = client.get("/projects/PET").text
    check("the project page lists them too",
          "Maria Huber" in page and "Horst Lechner" in page)
    check("the dropdown preselects the current owners",
          page.count("selected") >= 2)

    r = client.post("/projects/PET/edit", data={
        "name": "PETase campaign", "owner_ids": [str(jonas)],
        "description": ""}, follow_redirects=False)
    check("the owners can be changed", r.status_code == 303)
    # the dropdown lists everybody, so only the lead paragraph says who
    # the owners are
    lead = client.get("/projects/PET").text.split("</p>")[0]
    check("the new owner replaces the old",
          "Jonas Berger" in lead and "Maria Huber" not in lead)
    client.post("/projects/PET/edit", data={
        "name": "PETase campaign", "description": "",
        "owner_ids": [str(maria), str(horst)]})

    print("a construct carries the person who made it:")
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": VECTOR, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": "[]"})
    page = client.get("/constructs/new").text
    check("the form offers the people rather than a text box",
          'name="person_id"' in page and 'name="created_by"' not in page)
    check("the dropdown says who is who",
          "Maria Huber (PhD student · since 2023)" in page)
    r = client.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase", "vector_ids": ["1"],
        "insert_sequence": INSERT, "person_id": str(maria),
    }, follow_redirects=False)
    check("it is accepted", r.status_code == 303, r.headers.get("location"))
    page = client.get("/constructs/PET-0001").text
    check("the construct page names her and links to her",
          f'/people/{maria}"' in page and "Maria Huber" in page)
    check("her name is the one preselected in the dropdown",
          f'<option value="{maria}"\n    selected' in page
          or f'value="{maria}"' in page)

    print("the overview can be filtered by person:")
    # a second construct by someone else, in a project neither owns
    client.post("/projects", data={"code": "oth", "name": "Something else"})
    client.post("/constructs/new", data={
        "project_id": "2", "name": "Other", "vector_ids": ["1"],
        "insert_sequence": INSERT, "person_id": str(jonas)})
    check("the filter is offered",
          'name="person"' in client.get("/constructs").text)
    check("both constructs are listed without it",
          listed("/constructs") == {"PET-0001", "OTH-0001"})
    check("hers alone when she is picked",
          listed(f"/constructs?person={maria}") == {"PET-0001"})
    check("a project owner sees the project's constructs, not only his own",
          listed(f"/constructs?person={horst}") == {"PET-0001"},
          "he entered nothing, but PET is his project")
    check("the student's own construct is found even in someone "
          "else's project",
          listed(f"/constructs?person={jonas}") == {"OTH-0001"},
          "and not PET, which he no longer owns")
    check("a person who does not exist filters nothing away",
          listed("/constructs?person=999") == {"PET-0001", "OTH-0001"})
    check("rubbish in the filter is ignored rather than a 500",
          client.get("/constructs?person=abc").status_code == 200)

    print("a person's page gathers their work:")
    page = client.get(f"/people/{maria}").text
    check("her projects are listed", "PETase campaign" in page)
    check("her constructs are listed", "PET-0001" in page)
    check("and it links into the filtered overview",
          f"/constructs?person={maria}" in page)
    page = client.get(f"/people/{jonas}").text
    check("a project he only worked in is shown apart from the ones he owns",
          "Has made constructs in" in page and "OTH" in page)

    print("leaving:")
    r = client.post(f"/people/{maria}/edit", data={
        "full_name": "Maria Huber", "position": "PhD student",
        "start_year": "2023", "end_year": "2026"}, follow_redirects=False)
    check("an end year can be set", r.status_code == 303)
    page = client.get(f"/people/{maria}").text
    check("the page says so", "left the group" in page)
    check("her constructs are still hers", "PET-0001" in page)
    r = client.post(f"/people/{maria}/delete", follow_redirects=False)
    check("deleting someone with constructs is refused",
          "end+year+instead" in (r.headers.get("location") or ""),
          "a tube with no owner is worse than a name that has gone")
    client.post("/people", data={"full_name": "Typo Person"})
    typo = person_id("Typo Person")
    r = client.post(f"/people/{typo}/delete", follow_redirects=False)
    check("someone nothing points at can be deleted", r.status_code == 303)
    check("and is gone", person_id("Typo Person") is None)

    print("what was typed before the list existed is kept:")
    from sqlalchemy import select

    from app.db import SessionLocal
    from app.models import Construct, Project
    with SessionLocal() as session:
        old = session.scalar(select(Construct)
                             .where(Construct.identifier == "OTH-0001"))
        old.person = None
        old.created_by = "someone, typed by hand"
        p = session.scalar(select(Project).where(Project.code == "OTH"))
        p.owner = "an old free-text owner"
        session.commit()
    check("a construct with no person still shows its typed name",
          "someone, typed by hand" in client.get("/constructs").text)
    check("and so does a project",
          "an old free-text owner" in client.get("/projects").text)
    check("on the landing page as well",
          "an old free-text owner" in client.get("/").text)

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all people tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

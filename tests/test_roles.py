"""Two passwords: one that can change things and one that cannot.

The viewer role is only worth having if it cannot be got around, so the
test that matters is not "the button is hidden" but "the request is
refused". Hiding the button is a courtesy; the gate is the middleware,
and this goes at it directly with the URLs the buttons would have
posted to.
"""

import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-roles-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/roles.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "editor-pw"
os.environ["CONSTRUCTDB_VIEWER_PASSWORD"] = "viewer-pw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app.main import app                        # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture,
)

VECTOR, INSERT, _ = build_golden_gate_fixture()
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
editor = TestClient(app)
viewer = TestClient(app)
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def setup():
    editor.post("/login", data={"password": "editor-pw"})
    editor.post("/projects", data={"code": "pet", "name": "PETase"})
    editor.post("/boxes", data={"name": "box 3", "location": "freezer A"})
    editor.post("/people", data={"full_name": "Horst Lechner"})
    editor.post("/vectors", data={
        "name": "pGGO08", "sequence": VECTOR, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": "[]"})
    editor.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase", "vector_ids": ["1"],
        "insert_sequence": INSERT})


def main() -> int:
    setup()

    print("signing in:")
    r = viewer.post("/login", data={"password": "viewer-pw"},
                    follow_redirects=False)
    check("the viewing password gets in", r.status_code == 303)
    r = TestClient(app).post("/login", data={"password": "nonsense"})
    check("a wrong one does not", r.status_code == 401)
    check("the password decides the role, with nothing to pick",
          'name="role"' not in viewer.get("/login").text
          and "viewing only" in viewer.get("/").text)

    print("a viewer can read everything:")
    for url in ["/", "/constructs", "/constructs/PET-0001", "/projects",
                "/projects/PET", "/vectors", "/people", "/boxes", "/trash",
                "/export.xlsx", "/constructs/PET-0001/genbank",
                "/vectors/1/genbank"]:
        check(f"GET {url}", viewer.get(url).status_code == 200)

    print("and can change nothing:")
    # the URLs the hidden buttons would have posted to, gone at directly
    attempts = [
        ("/constructs/new", {"project_id": "1", "name": "sneaked in",
                             "vector_ids": ["1"],
                             "insert_sequence": INSERT}),
        ("/constructs/PET-0001/edit", {"name": "renamed by a viewer"}),
        ("/constructs/PET-0001/correct", {"insert_sequence": INSERT,
                                          "vector_id": "1"}),
        ("/constructs/PET-0001/delete", {"by": "x", "reason": "x"}),
        ("/constructs/PET-0001/identifier", {"identifier": "PET-9999"}),
        ("/projects", {"code": "new", "name": "a new project"}),
        ("/projects/PET/edit", {"name": "renamed"}),
        ("/vectors", {"name": "v2", "sequence": VECTOR,
                      "method": "gibson"}),
        ("/people", {"full_name": "an intruder"}),
        ("/boxes", {"name": "a new box"}),
        ("/boxes/1/edit", {"name": "renamed box"}),
        ("/constructs/PET-0001/expression", {"host": "E. coli"}),
    ]
    for url, data in attempts:
        r = viewer.post(url, data=data, follow_redirects=False)
        check(f"POST {url} refused", r.status_code == 403, str(r.status_code))
    check("and the refusal says what to do about it",
          "editor password" in viewer.post(
              "/constructs/PET-0001/edit", data={"name": "x"}).text)

    print("nothing of it took effect:")
    page = viewer.get("/constructs").text
    check("no construct was added",
          "sneaked in" not in page and page.count("<code>PET-") == 1)
    check("nothing was renamed", "renamed by a viewer" not in page)
    check("no project appeared",
          "a new project" not in viewer.get("/projects").text)
    check("no person appeared",
          "an intruder" not in viewer.get("/people").text)
    check("no box appeared", "a new box" not in viewer.get("/boxes").text)

    print("the editing furniture is not shown to them either:")
    page = viewer.get("/constructs/PET-0001").text
    check("no edit forms on the construct page",
          "Move to trash" not in page and "Save and reassemble" not in page)
    check("no new-construct link in the bar", "+ New construct" not in page)
    check("but the record is all there",
          "TrCutinase" in page and "Mature protein" in page)
    check("the new-construct form itself is still refused on POST",
          viewer.post("/constructs/new", data={"project_id": "1"},
                      follow_redirects=False).status_code == 403,
          "hiding the link is a courtesy, not the gate")

    print("the editor is unaffected:")
    r = editor.post("/constructs/PET-0001/edit",
                    data={"name": "TrCutinase wild type"},
                    follow_redirects=False)
    check("still saves", r.status_code == 303)
    check("and the change is there",
          "TrCutinase wild type" in editor.get("/constructs").text)
    check("the editor sees no viewing badge",
          "viewing only" not in editor.get("/").text)

    print("logging out:")
    r = viewer.post("/logout", follow_redirects=False)
    check("a viewer may log out, which changes no data",
          r.status_code in (303, 405))
    viewer.get("/logout")
    check("and is then asked to log in",
          viewer.get("/constructs", follow_redirects=False).status_code
          == 303)

    print("without a viewer password configured:")
    import importlib

    os.environ["CONSTRUCTDB_VIEWER_PASSWORD"] = ""
    for name in [m for m in list(sys.modules) if m.startswith("app")]:
        del sys.modules[name]
    plain = importlib.import_module("app.main")
    lone = TestClient(plain.app)
    check("an empty password does not get in",
          lone.post("/login", data={"password": ""}).status_code == 401,
          "the one way this could go badly wrong")
    check("and the old viewing password stops working",
          lone.post("/login", data={"password": "viewer-pw"}).status_code
          == 401)

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all role tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

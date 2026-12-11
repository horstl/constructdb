"""Verify the app works when served under a path prefix by a proxy.

Apache strips the prefix before proxying, so the application receives
/constructs while the browser is at /constructdb/constructs. uvicorn is
told the public prefix with --root-path, which arrives as
scope["root_path"]. Every link, form action and redirect the app generates
must then carry that prefix, or the browser leaves the prefix and lands on
whatever else is served at the root of that host.

This test drives the app with root_path set, the same way uvicorn does.
"""

import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-subpath-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app.main import app                        # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture,
)

PREFIX = "/constructdb"
ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = '[{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]'

# root_path is what uvicorn --root-path /constructdb sets
client = TestClient(app, root_path=PREFIX)


def check_scope_normalisation() -> None:
    """Guard the path comparison the auth middleware does.

    uvicorn --root-path prepends the prefix to scope["path"], so a request
    Apache delivers as /login arrives as /constructdb/login. The test
    client does not do this, so a check written only against the test
    client passes while the real deployment redirect-loops on its own
    login page. This exercises app_path directly against both shapes.
    """
    from starlette.requests import Request

    from app.main import app_path

    def make(path: str, root: str) -> Request:
        return Request({"type": "http", "method": "GET", "path": path,
                        "root_path": root, "headers": [],
                        "query_string": b"", "scheme": "http",
                        "server": ("test", 80)})

    cases = [
        ("/constructdb/login", "/constructdb", "/login"),
        ("/login", "/constructdb", "/login"),
        ("/constructdb", "/constructdb", "/"),
        ("/constructdb/static/style.css", "/constructdb", "/static/style.css"),
        ("/login", "", "/login"),
        ("/constructdbsomething", "/constructdb", "/constructdbsomething"),
    ]
    for path, root, expected in cases:
        got = app_path(make(path, root))
        check(f"app_path({path!r}, root={root!r}) -> {expected!r}",
              got == expected, f"got {got!r}")


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def main() -> int:
    gg_vector, gg_insert, _ = build_golden_gate_fixture()

    print("path normalisation (what the test client cannot reproduce):")
    check_scope_normalisation()

    print("redirects keep the prefix:")
    r = client.get("/", follow_redirects=False)
    check("unauthenticated redirect goes inside the prefix",
          r.headers["location"] == f"{PREFIX}/login", r.headers["location"])

    r = client.post("/login", data={"password": "testpw"}, follow_redirects=False)
    check("login redirect goes inside the prefix",
          r.headers["location"] == f"{PREFIX}/", r.headers["location"])

    print("generated links keep the prefix:")
    page = client.get("/").text
    check("the stylesheet link is prefixed",
          f'href="{PREFIX}/static/style.css?v=' in page,
          "static URLs carry a version token so an upgrade is never served "
          "from the browser cache")
    check("navigation links are prefixed",
          f'href="{PREFIX}/constructs"' in page)
    check("no link escapes the prefix",
          'href="/constructs' not in page and 'href="/static' not in page,
          "an unprefixed link would be served by the wiki at the host root")

    print("working through the app under the prefix:")
    r = client.post("/projects", data={"code": "pet", "name": "PETase"},
                    follow_redirects=False)
    check("project created, redirect prefixed",
          r.headers["location"] == f"{PREFIX}/projects")

    r = client.post("/vectors", data={
        "name": "pET28-GG", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV,
    }, follow_redirects=False)
    check("vector registered, redirect prefixed",
          r.headers["location"] == f"{PREFIX}/vectors")

    page = client.get("/constructs/new").text
    check("the new-construct form posts inside the prefix",
          f'action="{PREFIX}/constructs/new"' in page)
    pid = int(page.split('<option value="')[2].split('"')[0])
    vid = int([l for l in page.splitlines()
               if "<option value=" in l and "pET28" in l][0]
              .split('value="')[1].split('"')[0])

    r = client.post("/constructs/new", data={
        "project_id": str(pid), "name": "TrCutinase",
        "insert_sequence": gg_insert, "vector_ids": [str(vid)],
    }, follow_redirects=False)
    check("construct created, redirect prefixed",
          r.headers["location"] == f"{PREFIX}/constructs/PET-0001",
          r.headers["location"])

    detail = client.get("/constructs/PET-0001").text
    check("the GenBank download link is prefixed",
          f'href="{PREFIX}/constructs/PET-0001/genbank"' in detail)
    check("the rebuild form posts inside the prefix",
          f'action="{PREFIX}/constructs/PET-0001/rebuild"' in detail)
    check("the construct still assembles correctly under a prefix",
          'pill ok">ok' in detail)

    r = client.post("/constructs/PET-0001/rebuild", follow_redirects=False)
    check("rebuild redirect prefixed",
          r.headers["location"] == f"{PREFIX}/constructs/PET-0001")

    print("no page leaks an unprefixed URL:")
    leaks = []
    for path in ("/", "/constructs", "/constructs/new", "/vectors",
                 "/projects", "/constructs/PET-0001", "/login"):
        body = client.get(path).text
        for attr in ('href="/', 'action="/'):
            idx = 0
            while (idx := body.find(attr, idx)) != -1:
                tail = body[idx + len(attr) - 1: idx + len(attr) + 40]
                if not tail.startswith(PREFIX):
                    leaks.append(f"{path}: {attr}{tail[:30]}")
                idx += 1
    check("every page keeps all its URLs inside the prefix", not leaks,
          f"{len(leaks)} leak(s)" if leaks else "checked 7 pages")
    if leaks:
        for leak in leaks[:10]:
            print(f"       {leak}")

    print()
    print("all subpath tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

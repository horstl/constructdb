"""Opening a database written by an older version of the application.

The live database is never recreated: it is the one from the first
deployment, carried forward. Every test other than this one starts from
an empty file, where create_all() makes each table with every column it
currently has — which is exactly why a broken migration passed the whole
suite and still returned a 500 on the server. This test does the
opposite: it writes a database with columns missing, then opens it.
"""

import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-migrate-")
DB = f"{TMP}/old.sqlite3"
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{DB}"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

import sqlite3                                  # noqa: E402

from sqlalchemy import inspect                  # noqa: E402


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


# Columns that did not exist in an earlier release, one per table that has
# grown since, chosen to cover the tables a page actually joins across.
DROPPED = {
    "constructs": ["protein_origin", "history_json", "box",
                   "verification_json", "manual_confirmed",
                   "ordered_sequence", "ordered_source", "person_id",
                   "benchling_url"],
    "structure_files": ["sap_json", "propka_json"],
    "vectors": ["sites_json", "is_placeholder"],
    "projects": ["owner"],
    "cassettes": ["ordered_sequence"],
    "sequencing_reads": ["report_json", "status"],
}

#: Tables that did not exist at all in an earlier release. A new feature
#: usually arrives as a whole table rather than a column, and the two go
#: down different paths — create_all() makes a missing table, the
#: column-by-column comparison never looks at one.
ABSENT = ["revisions"]


def build_old_database() -> dict[str, list[str]]:
    """Create the schema as it was, with the listed columns never added.

    The tables are rebuilt from today's models minus those columns rather
    than created whole and cut down afterwards: SQLite will not drop a
    column that a foreign key names, which is exactly the kind of column
    worth testing. Keeping a copy of last year's schema in the repository
    would be the other way, and it would rot.
    """
    from sqlalchemy import Column, ForeignKey, MetaData, Table, create_engine

    from app.models import Base

    old = MetaData()
    for table in Base.metadata.tables.values():
        if table.name in ABSENT:
            continue
        skip = set(DROPPED.get(table.name, ()))
        columns = []
        for c in table.columns:
            if c.name in skip:
                continue
            columns.append(Column(
                c.name, c.type,
                *[ForeignKey(fk.target_fullname) for fk in c.foreign_keys],
                primary_key=c.primary_key, nullable=c.nullable,
                index=c.index, unique=c.unique, default=c.default))
        Table(table.name, old, *columns)

    engine = create_engine(f"sqlite:///{DB}")
    old.create_all(engine)
    engine.dispose()

    con = sqlite3.connect(DB)
    present = {}
    for table in DROPPED:
        present[table] = {r[1] for r in
                          con.execute(f"PRAGMA table_info({table})")}
    con.close()
    return {t: [c for c in cs if c not in present.get(t, ())]
            for t, cs in DROPPED.items()}


def main() -> int:
    removed = build_old_database()
    check("the old database really is missing columns",
          sum(len(v) for v in removed.values()) >= 8,
          ", ".join(f"{t}.{c}" for t, cs in removed.items() for c in cs))

    # a fresh engine, as a restart of the service would make
    for module in [m for m in list(sys.modules) if m.startswith("app")]:
        del sys.modules[module]
    from app.db import engine, init_db
    from app.models import Base

    init_db()

    print("a table that did not exist at all:")
    tables = set(inspect(engine).get_table_names())
    for name in ABSENT:
        check(f"{name} was created", name in tables)

    print("every column the models declare is present again:")
    inspector = inspect(engine)
    missing = []
    for name, table in Base.metadata.tables.items():
        have = {c["name"] for c in inspector.get_columns(name)}
        for column in table.columns:
            if column.name not in have:
                missing.append(f"{name}.{column.name}")
    check("none missing", not missing, ", ".join(missing) or "all present")
    for table, columns in removed.items():
        have = {c["name"] for c in inspector.get_columns(table)}
        check(f"{table}: {', '.join(columns)}",
              all(c in have for c in columns))

    print("running it twice changes nothing:")
    init_db()
    check("no error on a second start", True)

    print("the pages that query those tables still render:")
    from fastapi.testclient import TestClient

    from app.main import app
    from tests.build_fixtures import (
        END_ANCHOR_GG, build_golden_gate_fixture,
    )
    from tests.build_structures import build

    client = TestClient(app)
    client.post("/login", data={"password": "testpw"})
    vector, insert, _ = build_golden_gate_fixture()
    client.post("/projects", data={"code": "pet", "name": "PETase",
                                   "owner": "HL"})
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": vector, "method": "golden_gate",
        "enzyme": "BsaI",
        "orf_anchor": "ATGGGTTCTTCTCACCACCACCACCACCAC",
        "orf_end_anchor": END_ANCHOR_GG,
        "processing": '[{"name": "TEV", "motif": "ENLYFQ", '
                      '"cut_after": 6, "terminus": "N"}]',
    })
    client.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase",
        "insert_sequence": insert, "vector_ids": ["1"],
    })
    from tests.build_fixtures import PAYLOAD_PROTEIN

    r = client.post(
        "/constructs/PET-0001/structures",
        files={"structure_file": ("model.pdb",
                                  build(PAYLOAD_PROTEIN, ligand=True).encode(),
                                  "chemical/x-pdb")},
        data={"label": "AF3"}, follow_redirects=False)
    check("a structure uploads", r.status_code == 303, r.text[:160])
    r = client.post("/constructs/PET-0001/structures/1/sap",
                    follow_redirects=False)
    check("SAP runs — the column that was missing", r.status_code == 303)

    for url in ["/", "/constructs", "/projects", "/vectors",
                "/constructs/PET-0001", "/constructs/PET-0001/history",
                "/similar?source=PET-0001", "/trash"]:
        r = client.get(url)
        check(f"GET {url}", r.status_code == 200, str(r.status_code))

    print()
    print("all migration tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

#!/usr/bin/env python3
"""Import existing constructs from a spreadsheet.

Every lab spreadsheet has its own columns, so the mapping below is meant
to be edited once to match yours. Run with --dry-run first: it reports
what would be imported and, importantly, which rows would fail to
assemble, without writing anything.

Rows that do not assemble are still imported, flagged as errors, so that
nothing silently disappears during the migration. Fix them in the
interface afterwards.

    python scripts/import_constructs.py old_constructs.xlsx --dry-run
    python scripts/import_constructs.py old_constructs.xlsx
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from openpyxl import load_workbook              # noqa: E402
from sqlalchemy import select                   # noqa: E402

from app import service                          # noqa: E402
from app.db import SessionLocal, init_db         # noqa: E402
from app.models import Project, Vector           # noqa: E402

# --- edit this to match your spreadsheet ---------------------------------
# Left: the field used here. Right: the exact column header in the sheet.
MAPPING = {
    "name": "Construct name",
    "project": "Project",          # the three-letter code, or the project name
    "vector": "Vector",            # must match a vector name already registered
    "insert_sequence": "Insert sequence",
    "comment": "Comment",
    "created_by": "Cloned by",
    "ordered_from": "Supplier",
    "order_date": "Order date",
    "elabftw_url": "eLabFTW",
}
# -------------------------------------------------------------------------


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("--sheet", default=None)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    wb = load_workbook(args.workbook, data_only=True)
    ws = wb[args.sheet] if args.sheet else wb.active

    header_row = next(ws.iter_rows(min_row=1, max_row=1, values_only=True))
    headers = {str(h).strip(): i for i, h in enumerate(header_row) if h}

    missing = [col for key, col in MAPPING.items()
               if col not in headers and key in ("project", "vector", "insert_sequence")]
    if missing:
        print(f"These required columns are not in the sheet: {missing}")
        print(f"Columns found: {sorted(headers)}")
        print("Edit MAPPING at the top of this script to match.")
        return 1

    init_db()
    session = SessionLocal()

    projects = {p.code: p for p in session.scalars(select(Project))}
    projects.update({p.name.lower(): p for p in projects.values()})
    vectors = {v.name.lower(): v for v in session.scalars(select(Vector))}

    def cell(row, key, default=""):
        col = MAPPING.get(key)
        if col is None or col not in headers:
            return default
        value = row[headers[col]]
        return str(value).strip() if value is not None else default

    ok = problems = skipped = 0
    for n, row in enumerate(ws.iter_rows(min_row=2, values_only=True), start=2):
        if not any(row):
            continue

        project_key = cell(row, "project")
        project = projects.get(project_key.upper()) or projects.get(project_key.lower())
        vector = vectors.get(cell(row, "vector").lower())
        insert = cell(row, "insert_sequence")

        if project is None:
            print(f"  row {n}: unknown project {project_key!r}, skipped")
            skipped += 1
            continue
        if vector is None:
            print(f"  row {n}: unknown vector {cell(row, 'vector')!r}, skipped")
            skipped += 1
            continue
        if not insert:
            print(f"  row {n}: no insert sequence, skipped")
            skipped += 1
            continue

        created = service.create_constructs(
            session, project, [vector], insert, cell(row, "name"),
            comment=cell(row, "comment"), created_by=cell(row, "created_by"),
            ordered_from=cell(row, "ordered_from"),
            order_date=cell(row, "order_date"),
            elabftw_url=cell(row, "elabftw_url"),
        )
        for construct in created:
            if construct.status == "error":
                problems += 1
                print(f"  row {n}: {construct.identifier} imported but did not "
                      f"assemble: {construct.messages[0] if construct.messages else ''}")
            else:
                ok += 1
                print(f"  row {n}: {construct.identifier} {construct.name}")

    if args.dry_run:
        session.rollback()
        print("\nDry run, nothing written.")
    else:
        session.commit()
    session.close()

    print(f"\n{ok} assembled cleanly, {problems} imported with errors, "
          f"{skipped} skipped.")
    if problems:
        print("The flagged ones are usually a vector whose ORF anchor is not set "
              "yet, or an insert stored without its overhangs. Filter the "
              "construct list by status to work through them.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

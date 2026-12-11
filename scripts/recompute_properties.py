#!/usr/bin/env python3
"""Recompute the protein properties of every construct.

Run this after an upgrade that changes how a protein or its properties
are derived. Nothing is recomputed on its own: a construct keeps the
numbers it was given when it was entered, so a construct made under an
older version keeps that version's numbers until something touches it.

It does not recompute the properties from the stored protein sequences.
It derives the sequences again too — the translation, the processing
chain, the mature protein — and then the properties from those, which is
the same path a construct takes when it is first entered. That matters
when the change was to the protein rather than to a number: recomputing
the properties of a stored sequence that is itself out of date would
produce new numbers for the wrong protein.

What it does not touch: identifiers, names, comments, the change
history, the trash, sequencing reads, structure files, expression
records. A construct that was broken stays broken in the same way.

    .venv/bin/python scripts/recompute_properties.py --dry-run
    .venv/bin/python scripts/recompute_properties.py
    .venv/bin/python scripts/recompute_properties.py PET-0001 PET-0002
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import _target                                         # noqa: E402

#: The properties worth reporting a change in. The rest move with them.
WATCHED = [("mw", "MW", "{:.1f} Da"),
           ("pi", "pI", "{}"),
           ("ext_reduced", "e280", "{}"),
           ("length", "length", "{} aa")]


def snapshot(construct) -> dict:
    """What this script might change, before and after."""
    props = construct.properties or {}
    return {
        "mature": construct.mature_protein,
        "full": construct.full_protein,
        "status": construct.status,
        "mature_props": dict(props.get("mature") or {}),
        "full_props": dict(props.get("full") or {}),
    }


def differences(before: dict, after: dict) -> list[str]:
    out = []
    if before["full"] != after["full"]:
        out.append(f"translated {len(before['full'])} → "
                   f"{len(after['full'])} aa")
    if before["mature"] != after["mature"]:
        out.append(f"mature {len(before['mature'])} → "
                   f"{len(after['mature'])} aa")
    for which in ("mature_props", "full_props"):
        a, b = before[which], after[which]
        label = "mature" if which == "mature_props" else "fusion"
        for key, name, fmt in WATCHED:
            if key in a and key in b and a[key] != b[key]:
                try:
                    out.append(f"{label} {name} {fmt.format(a[key])} → "
                               f"{fmt.format(b[key])}")
                except (TypeError, ValueError):
                    out.append(f"{label} {name} changed")
    if before["status"] != after["status"]:
        out.append(f"status {before['status']} → {after['status']}")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Recompute every construct's protein and properties.")
    parser.add_argument("identifiers", nargs="*",
                        help="only these; the default is all of them")
    parser.add_argument("--dry-run", action="store_true",
                        help="report what would change and write nothing")
    parser.add_argument("--include-deleted", action="store_true",
                        help="the trash as well")
    parser.add_argument("--quiet", action="store_true",
                        help="only the summary")
    parser.add_argument("--data-dir", metavar="PATH",
                        help="the service's data directory, e.g. "
                             "/var/lib/constructdb. Without it the copy "
                             "beside this script is used, which is "
                             "probably not the live one.")
    args = parser.parse_args()

    # Before importing anything from app: that resolves, and creates, the
    # data directory, so an empty database would exist by the time we
    # could notice it was the wrong one.
    # --quiet here drops the per-construct lines, not the line naming
    # the database: this is run by hand on a database somebody cares
    # about, and which one it was is the first thing to be sure of.
    _target.resolve(args.data_dir, writing=not args.dry_run)

    from sqlalchemy import select
    from app import service
    from app.db import SessionLocal, init_db
    from app.models import Construct

    init_db()
    changed = warned = 0

    with SessionLocal() as session:
        stmt = select(Construct).order_by(Construct.identifier)
        if not args.include_deleted:
            stmt = stmt.where(Construct.deleted_at.is_(None))
        constructs = list(session.scalars(stmt).all())

        if args.identifiers:
            wanted = {i.upper() for i in args.identifiers}
            constructs = [c for c in constructs
                          if c.identifier.upper() in wanted]
            for name in sorted(wanted - {c.identifier.upper()
                                         for c in constructs}):
                print(f"  ?  {name} is not in the database")

        print(f"{len(constructs)} construct(s)"
              + (" (dry run)" if args.dry_run else ""))

        for construct in constructs:
            before = snapshot(construct)
            try:
                service.rebuild(construct, session)
            except Exception as exc:          # noqa: BLE001
                # rebuild() is meant never to raise; if it ever does, one
                # bad construct must not stop the other nine hundred
                print(f"  !  {construct.identifier}: "
                      f"{type(exc).__name__}: {exc}")
                session.rollback()
                continue
            after = snapshot(construct)

            diff = differences(before, after)
            if diff:
                changed += 1
                if not args.quiet:
                    print(f"  ~  {construct.identifier}  " + ", ".join(diff))
            if construct.status != "ok":
                warned += 1

        if args.dry_run:
            session.rollback()
        else:
            session.commit()

    print()
    print(f"{changed} changed"
          + (", nothing written" if args.dry_run else "")
          + f"; {warned} construct(s) carry warnings")
    if warned and not args.quiet:
        print("Warnings are not necessarily new — a construct that already "
              "had one still has it. The constructs page lists them.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Re-check every stored sequencing read against its construct.

A read is judged once, when it is uploaded, and the verdict is stored.
That is what makes the pages fast, and it means a change to how reads
are judged does not reach the reads already in the database: they keep
the verdict the version that uploaded them gave. This runs the current
rules over the stored .ab1 files again.

Run it after an upgrade that changes the judging — a new quality rule, a
new kind of difference, a change to what counts as a mismatch. The
release notes say when.

It re-reads the files from disk and runs them through the same code path
an upload takes, rather than recomputing from the stored report. The
stored report is the old version's opinion; re-deriving it from the
trace is the only way to get the new one.

What it does not touch: the files themselves, identifiers, names, the
change history, the trash, structures, expression records, protein
properties. For those see `recompute_properties.py`.

    .venv/bin/python scripts/recheck_reads.py --dry-run
    .venv/bin/python scripts/recheck_reads.py --data-dir /var/lib/constructdb
    .venv/bin/python scripts/recheck_reads.py PET-0001 PET-0002
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import _target                                         # noqa: E402


def read_summary(report: dict) -> dict:
    """The parts of a read's report this script might change."""
    differences = report.get("differences") or []
    return {
        "aligned": bool(report.get("aligned")),
        "n": len(differences),
        "n_uncertain": sum(1 for d in differences if d.get("uncertain")),
        "n_silent": sum(1 for d in differences if d.get("silent")),
        "positions": sorted(d.get("plasmid_position") for d in differences),
    }


def read_differences(before: dict, after: dict) -> list[str]:
    out = []
    if before["aligned"] != after["aligned"]:
        out.append("aligned" if after["aligned"] else "no longer aligns")
    if before["positions"] != after["positions"]:
        out.append(f"{before['n']} → {after['n']} difference(s)")
    if before["n_uncertain"] != after["n_uncertain"]:
        out.append(f"{before['n_uncertain']} → {after['n_uncertain']} "
                   "uncertain")
    if before["n_silent"] != after["n_silent"]:
        out.append(f"{before['n_silent']} → {after['n_silent']} silent")
    return out


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Re-judge every stored sequencing read under the "
                    "current rules.")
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
    # could notice it was the wrong one. --quiet drops the per-read
    # lines, not the line naming the database: this is run by hand on a
    # database somebody cares about, and which one it was is the first
    # thing to be sure of.
    _target.resolve(args.data_dir, writing=not args.dry_run)

    from sqlalchemy import select

    from app import sequencing
    from app.db import SessionLocal, init_db
    # from app.main, not reimplemented here: this script is only correct
    # while it judges reads exactly the way an upload does, and two
    # copies of "which reading frames does this plasmid have" would
    # eventually disagree.
    from app.main import _coding_regions, _recompute_verification
    from app.models import Construct

    init_db()
    reads_changed = states_changed = missing = failed = 0

    with SessionLocal() as session:
        stmt = select(Construct).order_by(Construct.identifier)
        if not args.include_deleted:
            stmt = stmt.where(Construct.deleted_at.is_(None))
        constructs = [c for c in session.scalars(stmt).all() if c.reads]

        if args.identifiers:
            wanted = {i.upper() for i in args.identifiers}
            constructs = [c for c in constructs
                          if c.identifier.upper() in wanted]
            for name in sorted(wanted - {c.identifier.upper()
                                         for c in constructs}):
                print(f"  ?  {name} is not in the database, or has no reads")

        total_reads = sum(len(c.reads) for c in constructs)
        print(f"{len(constructs)} construct(s), {total_reads} read(s)"
              + (" (dry run)" if args.dry_run else ""))

        for construct in constructs:
            was_state = construct.verification.get("state", "not_sequenced")
            notes: list[str] = []

            for record in construct.reads:
                path = Path(record.stored_path)
                if not path.exists():
                    missing += 1
                    notes.append(f"{record.filename}: file is gone from disk, "
                                 "verdict left as it was")
                    continue

                before = read_summary(record.report or {})
                try:
                    result = sequencing.check_read(
                        path.read_bytes(), record.filename,
                        construct.assembled_sequence,
                        circular=bool(construct.is_circular),
                        regions=_coding_regions(construct))
                except Exception as exc:          # noqa: BLE001
                    # one unreadable trace must not stop the rest
                    failed += 1
                    notes.append(f"{record.filename}: could not be re-read "
                                 f"({type(exc).__name__}: {exc})")
                    continue

                record.report_json = result.as_dict()
                record.status = ("ok" if result.aligned
                                 and not result.differences
                                 else "warning" if result.aligned else "error")
                after = read_summary(record.report_json)
                diff = read_differences(before, after)
                if diff:
                    reads_changed += 1
                    notes.append(f"{record.filename}: " + ", ".join(diff))

            _recompute_verification(construct)
            now_state = construct.verification.get("state", "not_sequenced")
            if now_state != was_state:
                states_changed += 1
                notes.append(f"verdict {was_state} → {now_state}")

            if notes and not args.quiet:
                print(f"  ~  {construct.identifier}")
                for note in notes:
                    print(f"       {note}")

        if args.dry_run:
            session.rollback()
        else:
            session.commit()

    print()
    print(f"{reads_changed} read(s) changed, {states_changed} verdict(s) "
          "changed" + (", nothing written" if args.dry_run else ""))
    if missing:
        print(f"{missing} read(s) have no file on disk and were left alone. "
              "Their stored verdict is whatever the version that uploaded "
              "them decided.")
    if failed:
        print(f"{failed} read(s) could not be re-read. The file is there but "
              "unreadable; the stored verdict was kept.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

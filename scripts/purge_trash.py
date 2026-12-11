#!/usr/bin/env python3
"""Remove what has passed its retention period: trashed constructs, the
saved versions of constructs that are older than the window, and designs
no construct points at any more.

Nothing is removed by the application itself, so a deletion stays
reversible, and a construct can be put back to how it was, until this
runs. Intended for cron, monthly:

    5 4 1 * *  constructdb  /opt/constructdb/.venv/bin/python \\
        /opt/constructdb/scripts/purge_trash.py --quiet

Always run it once with --dry-run first on a database you care about.

The most recent version of each construct is kept however old it is, so
a construct nobody has touched in a year still has a recorded state.

Before deleting anything it writes each construct to a GenBank file in an
archive directory, so that even a purge leaves a record of what the
sequence was. Orphaned designs go to a FASTA file in the same place. That file is the last resort if something turns out to have
been deleted in error after the retention period; keep the directory in
your backups.
"""

from __future__ import annotations

import argparse
import datetime as dt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import _target                                     # noqa: E402

# The application is imported inside main(), after the database has been
# resolved: importing app.config creates the data directory, and a script
# that deletes things must never be allowed to create an empty database
# and report cheerfully that there was nothing in the trash.


def archive(construct, directory: Path, service, AssemblyError) -> Path | None:
    """Write the construct to GenBank before it is removed."""
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / f"{construct.identifier}.gb"
    try:
        target.write_text(service.genbank_for(construct))
        return target
    except (AssemblyError, ValueError, OSError) as exc:
        # A construct that never assembled has no plasmid to write. Keep
        # what there is rather than losing the record entirely.
        fallback = directory / f"{construct.identifier}.txt"
        try:
            fallback.write_text(
                f"identifier: {construct.identifier}\n"
                f"name: {construct.name}\n"
                f"project: {construct.project.code}\n"
                f"vector: {construct.vector.name}\n"
                f"status: {construct.status}\n"
                f"deleted_at: {construct.deleted_at}\n"
                f"deleted_by: {construct.deleted_by}\n"
                f"reason: {construct.delete_reason}\n"
                f"comment: {construct.comment}\n"
                f"could not write GenBank: {exc}\n\n"
                f"insert sequence:\n{construct.insert_sequence}\n"
            )
            return fallback
        except OSError:
            return None


def sweep_designs(session, directory: Path, dry_run: bool) -> int:
    """Delete designs that nothing points at any more.

    A design row is written the first time a protein is seen and was
    never removed, so the table collected a row for every protein that
    had since been superseded by a correction, a replaced plasmid or a
    changed reading frame, and for every construct that was purged.

    Trashed constructs keep theirs: a construct in the trash can still
    be restored, and it would come back without its protein. Saved
    versions hold no design id at all, so a restore cannot be broken by
    this — it rewrites the sequence, and the protein is linked again
    from scratch.
    """
    from sqlalchemy import select
    from app.models import Cassette, Construct, Design

    used = select(Construct.design_id).where(Construct.design_id.is_not(None))
    used_too = select(Cassette.design_id).where(Cassette.design_id.is_not(None))
    orphans = list(session.scalars(
        select(Design)
        .where(Design.id.not_in(used), Design.id.not_in(used_too))
        .order_by(Design.id)))
    if not orphans:
        return 0

    if not dry_run:
        directory.mkdir(parents=True, exist_ok=True)
        stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
        try:
            (directory / f"orphaned-designs-{stamp}.fasta").write_text(
                "".join(f">design{d.id} {d.label or ''} "
                        f"{d.protein_sha256[:12]}\n{d.protein}\n"
                        for d in orphans))
        except OSError as exc:
            print(f"  WARNING: could not archive the designs: {exc}")
        for design in orphans:
            session.delete(design)
    return len(orphans)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--days", type=int, default=None,
                        help="retention period; the configured one by default")
    parser.add_argument("--version-days", type=int, default=None,
                        help="how far back saved versions are kept; the "
                             "configured one by default")
    parser.add_argument("--keep-designs", action="store_true",
                        help="leave orphaned designs in place")
    parser.add_argument("--versions-only", action="store_true",
                        help="prune old versions and leave the trash alone")
    parser.add_argument("--archive-dir", type=Path, default=None,
                        help="where GenBank copies are written before removal")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--quiet", action="store_true",
                        help="print nothing when there is nothing to do, "
                             "so cron stays silent")
    parser.add_argument("--data-dir", metavar="PATH",
                        help="the service's data directory, e.g. "
                             "/var/lib/constructdb")
    args = parser.parse_args()

    _target.resolve(args.data_dir, writing=not args.dry_run,
                    quiet=args.quiet)

    from sqlalchemy import select
    from app import revisions, service
    from app.assembly import AssemblyError
    from app.config import DATA_DIR, TRASH_RETENTION_DAYS
    from app.db import SessionLocal, init_db
    from app.models import Construct, utcnow

    if args.days is None:
        args.days = TRASH_RETENTION_DAYS
    if args.version_days is None:
        args.version_days = revisions.KEEP_DAYS
    if args.archive_dir is None:
        args.archive_dir = DATA_DIR / "purged"

    init_db()
    session = SessionLocal()

    stale = revisions.prune(session, args.version_days)
    if stale and not args.dry_run:
        session.commit()
    if stale or not args.quiet:
        print(f"{stale} saved version(s) older than {args.version_days} "
              f"days removed" + (" [dry run]" if args.dry_run else ""))
    if args.dry_run:
        session.rollback()
    if args.versions_only:
        session.close()
        return 0

    cutoff = utcnow() - dt.timedelta(days=args.days)
    due = [c for c in session.scalars(
        select(Construct).where(Construct.deleted_at.is_not(None))
        .order_by(Construct.identifier)
    ) if _deleted_before(c, cutoff)]

    if not due and not args.quiet:
        print(f"Nothing in the trash is older than {args.days} days.")
    elif due:
        print(f"{len(due)} construct(s) deleted before "
              f"{cutoff.strftime('%Y-%m-%d')} and due for removal:")

    removed = 0
    for construct in due:
        age = (utcnow() - _aware(construct.deleted_at)).days
        line = (f"  {construct.identifier}  {construct.name or '(unnamed)':<40.40} "
                f"in trash {age} days")
        # A dry run deletes too, and rolls it all back at the end. It has
        # to: removing a construct orphans its design, and a dry run that
        # skipped the deletion would report fewer designs than the real
        # run then removes. Only the archive file is held back, since
        # that is the one part a rollback cannot undo.
        if args.dry_run:
            session.delete(construct)
            removed += 1
            print(line + "  [dry run]")
            continue

        written = archive(construct, args.archive_dir,
                          service, AssemblyError)
        session.delete(construct)
        removed += 1
        print(line + (f"  archived to {written.name}" if written
                      else "  WARNING: could not archive"))

    # after the deletions above, which orphan the designs of every
    # construct they remove, so one run settles both
    designs = 0
    if not args.keep_designs:
        session.flush()
        designs = sweep_designs(session, args.archive_dir, args.dry_run)
        if designs or not args.quiet:
            print(f"{designs} design(s) no construct points at removed"
                  + (" [dry run]" if args.dry_run else ""))

    if args.dry_run:
        session.rollback()
        if due or designs:
            print("\nDry run, nothing removed.")
    else:
        session.commit()
        if removed:
            print(f"\n{removed} construct(s) removed. "
                  f"GenBank copies are in {args.archive_dir}")
    session.close()
    return 0


def _aware(value: dt.datetime) -> dt.datetime:
    return value.replace(tzinfo=dt.timezone.utc) if value.tzinfo is None else value


def _deleted_before(construct, cutoff: dt.datetime) -> bool:
    return _aware(construct.deleted_at) < cutoff


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Register every GenBank file in a directory as a vector.

The sequence and features are read from the file. The ORF anchors and the
processing recipe cannot be guessed reliably and are left empty, so after
importing go to the Vectors page and fill them in for each vector. Until
the ORF anchor is set, constructs in that vector get no protein.

    python scripts/import_vectors.py ~/vectors --method golden_gate --enzyme BsaI
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from sqlalchemy import select                    # noqa: E402

from app.db import SessionLocal, init_db         # noqa: E402
from app.genbank_io import parse_vector_genbank  # noqa: E402
from app.models import Vector                    # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--method", default="golden_gate",
                        choices=["golden_gate", "gibson"])
    parser.add_argument("--enzyme", default="BsaI")
    parser.add_argument("--host", default="")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    files = sorted(
        p for p in args.directory.iterdir()
        if p.suffix.lower() in {".gb", ".gbk", ".genbank", ".ape"}
    )
    if not files:
        print(f"No GenBank files in {args.directory}")
        return 1

    init_db()
    session = SessionLocal()
    added = skipped = failed = 0

    for path in files:
        try:
            parsed = parse_vector_genbank(path.read_text(errors="replace"))
        except (ValueError, OSError) as exc:
            print(f"  skip  {path.name}: {exc}")
            failed += 1
            continue

        name = parsed["name"]
        if session.scalar(select(Vector).where(Vector.name == name)):
            print(f"  skip  {name}: already registered")
            skipped += 1
            continue

        print(f"  add   {name}: {len(parsed['sequence'])} bp, "
              f"{parsed['n_features']} features")
        if not args.dry_run:
            session.add(Vector(
                name=name, sequence=parsed["sequence"],
                is_circular=parsed["is_circular"], method=args.method,
                enzyme=args.enzyme, host=args.host, genbank=parsed["genbank"],
                notes=f"Imported from {path.name}",
            ))
        added += 1

    if not args.dry_run:
        session.commit()
    session.close()

    print(f"\n{added} added, {skipped} already present, {failed} unreadable.")
    if added:
        print("Now open the Vectors page and set the ORF start anchor, the ORF "
              "end anchor and the processing recipe for each one. No protein "
              "is derived until the start anchor is filled in.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

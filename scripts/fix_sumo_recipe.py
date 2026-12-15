#!/usr/bin/env python3
"""Replace the old SUMO protease definition on vectors that carry it.

The SUMO preset used to say: motif ``GG``, take the *last* copy. The
intent was the diglycine that ends the SUMO domain. The effect was the
last pair of glycines anywhere in the protein, and an insert with a
GS linker holds a dozen — so for those constructs the cut landed inside
the protein and the "mature" sequence was a short C-terminal remnant.

That is a quiet failure. Nothing looks broken: a mature protein is
reported, and its mass, extinction coefficient and A280 are computed
from it, so the numbers used to read a concentration off a chromatogram
are simply wrong by whatever factor the remnant differs by.

The preset now matches the last five residues of the SUMO domain
instead, which covers yeast Smt3 and human SUMO1-3. A vector entered
before that change still holds the old recipe in the database, because
a stored recipe is the vector's own and is never rewritten behind the
user's back. This script rewrites it, for the vectors that have exactly
the old definition and nothing else.

It changes vectors only. Afterwards run recompute_properties.py, which
derives the protein chain again and reports what moved:

    .venv/bin/python scripts/fix_sumo_recipe.py --dry-run
    .venv/bin/python scripts/fix_sumo_recipe.py
    .venv/bin/python scripts/recompute_properties.py --dry-run
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import _target                                         # noqa: E402

#: The definition being replaced. Matched on all of these fields, so a
#: recipe someone has tuned by hand is left alone.
OLD = {"motif": "GG", "cut_after": 2, "terminus": "N",
       "occurrence": "last"}


def is_old_sumo(step: dict) -> bool:
    if "sumo" not in str(step.get("name", "")).lower():
        return False
    return all(step.get(key) == value for key, value in OLD.items())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", default=None)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()

    _target.resolve(args.data_dir, writing=not args.dry_run,
                    quiet=args.quiet)

    from sqlalchemy import select

    from app.db import SessionLocal, init_db
    from app.models import Vector
    from app.processing import PRESETS_BY_KEY

    init_db()
    new_step = dict(PRESETS_BY_KEY["sumo"]["step"])

    session = SessionLocal()
    changed = 0
    for vector in session.scalars(select(Vector).order_by(Vector.id)):
        recipe = list(vector.processing or [])
        if not any(is_old_sumo(step) for step in recipe):
            continue
        updated = [dict(new_step) if is_old_sumo(step) else step
                   for step in recipe]
        print(f"  {vector.name}")
        print(f"      was: motif {OLD['motif']!r}, "
              f"occurrence {OLD['occurrence']!r}, cut_after {OLD['cut_after']}")
        print(f"      now: motif {new_step['motif']!r}, "
              f"cut_after {new_step['cut_after']!r}")
        if not args.dry_run:
            vector.processing = updated
        changed += 1

    if not changed:
        if not args.quiet:
            print("No vector carries the old SUMO definition.")
        session.close()
        return 0

    if args.dry_run:
        session.rollback()
        print(f"\n{changed} vector(s) would change. Dry run, nothing written.")
    else:
        session.commit()
        print(f"\n{changed} vector(s) updated. The constructs built on them "
              "still hold the protein they were given: run\n"
              "    .venv/bin/python scripts/recompute_properties.py --dry-run\n"
              "to see what moves, then without --dry-run to apply it.")
    session.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

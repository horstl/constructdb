"""Real plasmids and synthesis orders from the lab, kept out of git.

`tests/` holds five files that are not fixtures anyone invented:

    lab-vector.gb              the lab's expression vector
    lab-construct.gb             a construct assembled from it
    lab-plasmid.gb                 an unspecific peroxygenase construct
    orders/lab_order.txt
    orders/lab_order.csv  synthesis orders, with designed sequences

They are the reason several tests are worth anything: a synthetic
plasmid is built by the same code that parses it, so it agrees with
itself, while a SnapGene export with duplicate `/label` qualifiers and a
feature spanning the origin is the thing that actually broke the parser.

The repository is public, and these are unpublished lab sequences, so
they are listed in `.gitignore` and a clone will not have them. The
file names are deliberately generic, and no construct, gene or design
name is written into the tests: what the suites need, they read out of
the files at run time. The
suites that use them check here first and skip just that section, with a
line saying so, rather than failing. A clone runs everything else.

To run the full suite anywhere else, drop in your own equivalents under
those names and nothing else needs doing: names, item counts and the
gene label are taken from whatever you supply, not hard-coded.
"""

from __future__ import annotations

from pathlib import Path

HERE = Path(__file__).resolve().parent


def path(name: str) -> Path:
    """Where a lab fixture lives, whether or not it is there."""
    return HERE / name


def have(*names: str) -> bool:
    """True when every named fixture is present."""
    return all(path(n).exists() for n in names)


def skipped(what: str, *names: str) -> None:
    """Say that a section was skipped, and why. Not a failure."""
    missing = ", ".join(n for n in names if not path(n).exists())
    print(f"  --   {what}: skipped, needs {missing} "
          f"(lab data, not in the public repository)")


def skip_suite(*names: str) -> None:
    """End the whole suite cleanly when it is nothing but lab data."""
    missing = ", ".join(n for n in names if not path(n).exists())
    print(f"skipped: this suite needs {missing}, which is lab data kept "
          f"out of the public repository. See tests/lab_fixtures.py")
    raise SystemExit(0)

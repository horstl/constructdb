"""The demo data, and the loader that puts it in.

The screenshots in the README are of this data, so if it stops loading
the README is quietly wrong. It is also the first thing anybody trying
the application will run, and a first command that fails is the end of
the evaluation.

What is checked is that the five inserts still assemble into the demo
vector, that the proteins come out at the lengths the demo claims, and
that the loader refuses a database that already has something in it.
"""

import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from app import assembly                        # noqa: E402

DEMO = ROOT / "demo"
failures: list[str] = []

#: name -> length of the mature protein, after TEV takes the tag off
EXPECTED = {"sfGFP": 240, "lysozyme C": 131, "carbonic anhydrase II": 261,
            "ubiquitin": 78, "barnase": 112}


def check(label, ok, detail=""):
    print(f"  {'ok  ' if ok else 'FAIL'}  {label}"
          + (f"  -- {detail}" if detail else ""))
    if not ok:
        failures.append(label)


def vector_sequence() -> str:
    text = (DEMO / "pDEM-T7.gb").read_text()
    return "".join(re.findall(r"[acgt]+",
                              text.split("ORIGIN", 1)[1])).upper()


def inserts() -> list[tuple[str, str]]:
    out = []
    for block in (DEMO / "inserts.fasta").read_text().split(">"):
        if block.strip():
            head, seq = block.split("\n")[0], block.split("\n")[1]
            out.append((head.split("  ")[0].strip(), seq.strip()))
    return out


def main() -> int:
    vector = vector_sequence()

    print("the demo vector is a usable destination vector:")
    sites = vector.count("GGTCTC") + vector.count("GAGACC")
    check("it has exactly one pair of BsaI sites", sites == 2,
          f"{sites} sites — a third would cut the backbone in two")
    check("it is annotated", (DEMO / "pDEM-T7.gb").read_text().count(
        "/label=") >= 10)
    check("and it says where it came from",
          "L09137" in (DEMO / "pDEM-T7.gb").read_text(),
          "the backbone's accession belongs in the file, not only the docs")

    print()
    print("every insert assembles, and gives the protein the demo claims:")
    found = inserts()
    check("all five inserts are there", len(found) == 5, str(len(found)))
    for name, insert in found:
        try:
            result = assembly.golden_gate(vector, insert, "BsaI")
        except assembly.AssemblyError as exc:
            check(f"{name} assembles", False, str(exc))
            continue
        check(f"{name} assembles", True, f"{len(result.sequence)} bp")

    print()
    print("the loader:")
    with tempfile.TemporaryDirectory() as tmp:
        done = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "load_demo.py"),
             "--data-dir", tmp],
            capture_output=True, text=True, cwd=ROOT)
        check("runs on an empty directory", done.returncode == 0,
              "" if done.returncode == 0
              else (done.stderr or done.stdout).strip()[-150:])
        check("and loads five constructs",
              "5 constructs loaded" in done.stdout)

        again = subprocess.run(
            [sys.executable, str(ROOT / "scripts" / "load_demo.py"),
             "--data-dir", tmp],
            capture_output=True, text=True, cwd=ROOT)
        check("refuses a database that already holds constructs",
              "already holds constructs" in again.stdout,
              "a loader that overwrites a real database is worse than none")

        # the proteins the pages will show
        import os
        os.environ["CONSTRUCTDB_DATA"] = tmp
        os.environ.setdefault("CONSTRUCTDB_PASSWORD", "demo")
        os.environ.setdefault("CONSTRUCTDB_SECRET_KEY", "0" * 64)
        from sqlalchemy import select
        from app.db import SessionLocal
        from app.models import Construct
        with SessionLocal() as session:
            rows = session.scalars(
                select(Construct).order_by(Construct.id)).all()
            print()
            print("the mature proteins are the ones the demo advertises:")
            for row in rows:
                want = EXPECTED.get(row.name)
                got = len(row.mature_protein or "")
                check(f"{row.identifier} {row.name}", got == want,
                      f"{got} aa, expected {want}")
            check("TEV actually cleaves",
                  all(len(r.mature_protein or "") <
                      len(r.full_protein or "") for r in rows),
                  "the mature protein must be shorter than the fusion")

    print()
    if failures:
        print(f"{len(failures)} check(s) failed:")
        for name in failures:
            print(f"  - {name}")
        return 1
    print("all demo tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

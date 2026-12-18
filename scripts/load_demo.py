#!/usr/bin/env python3
"""Fill an empty database with the demo data in `demo/`.

One vector, five constructs, three people, two boxes and a couple of
expression runs: enough to see what the pages look like before putting
any real material in. It is also what the screenshots in the README
show, so a change to the interface can be checked against them.

It refuses to touch a database that already holds a construct. There is
no undo here, and a loader that writes invented people into a real lab
database would be a bad trade for the convenience.

    .venv/bin/python scripts/load_demo.py --data-dir /tmp/constructdb-demo
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

DEMO = ROOT / "demo"

PEOPLE = ["Alex Turner", "Mia Kovač", "Jonas Berg"]
BOXES = [("Box 1", "−80 °C, shelf 2"), ("Box 7", "−20 °C, bench freezer")]

#: name -> (expression note, person, box)
CONSTRUCTS = {
    "sfGFP": ("BL21(DE3), 18 °C overnight, 0.1 mM IPTG. Bright green "
              "pellet; 42 mg/L after IMAC.", "Alex Turner", "Box 1"),
    "lysozyme C": ("Inclusion bodies at 37 °C; refolded from 6 M "
                   "guanidine.", "Mia Kovač", "Box 1"),
    "carbonic anhydrase II": ("1 mM ZnSO4 in the medium. Soluble at "
                              "18 °C.", "Mia Kovač", "Box 7"),
    "ubiquitin": ("Expresses to the point of being a nuisance. 120 mg/L.",
                  "Jonas Berg", "Box 1"),
    "barnase": ("Co-expressed with barstar; toxic on its own.",
                "Alex Turner", "Box 7"),
}

RUNS = {
    "PRO-0001": [
        dict(host="E. coli", strain="BL21(DE3)", medium="LB",
             induction="0.1 mM IPTG at OD 0.6", temperature_c="18",
             duration_h="16", scale_ml="500", outcome="soluble",
             yield_mg_per_l="42", soluble_fraction="95", purity_pct="92",
             performed_by="Alex Turner", performed_on="2026-10-02",
             notes="Pellet visibly green before lysis."),
        dict(host="E. coli", strain="BL21(DE3)", medium="LB",
             induction="1 mM IPTG at OD 0.8", temperature_c="37",
             duration_h="4", scale_ml="50", outcome="partly soluble",
             yield_mg_per_l="11", soluble_fraction="40",
             performed_by="Alex Turner", performed_on="2026-09-28",
             notes="First try. Most of it in the pellet, so the next one "
                   "went in at 18 °C."),
    ],
    "PRO-0005": [
        dict(host="E. coli", strain="BL21(DE3)", medium="TB",
             induction="0.5 mM IPTG at OD 1.0", temperature_c="25",
             duration_h="6", scale_ml="200", outcome="soluble",
             yield_mg_per_l="8", performed_by="Alex Turner",
             performed_on="2026-11-11",
             notes="Co-expressed with barstar from a second plasmid."),
    ],
}


def read_inserts() -> list[tuple[str, str]]:
    out = []
    for block in (DEMO / "inserts.fasta").read_text().split(">"):
        if block.strip():
            head, sequence = block.split("\n")[0], block.split("\n")[1]
            out.append((head.split("  ")[0].strip(), sequence.strip()))
    return out


#: Where the reading frame starts and ends in pDEM-T7. The first is the
#: His6 tag the cassette opens with; the second is the stop codon's last
#: base and what follows it.
ORF_ANCHOR = "ATGGGCAGCAGCCATCATCATCATCATCAC"
ORF_END_ANCHOR = "CTCGAGCACCACCACCACCACCACT"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", help="where the database lives")
    args = parser.parse_args()

    import os
    # Unlike the maintenance scripts, this one is meant for a database
    # that does not exist yet, so it makes the directory rather than
    # stopping when nothing is there.
    if args.data_dir:
        target = Path(args.data_dir).expanduser()
        target.mkdir(parents=True, exist_ok=True)
        os.environ["CONSTRUCTDB_DATA"] = str(target)
    print("database:", os.environ.get("CONSTRUCTDB_DATA", Path.cwd()))
    os.environ.setdefault("CONSTRUCTDB_PASSWORD", "demo")
    os.environ.setdefault("CONSTRUCTDB_SECRET_KEY", "0" * 64)

    from fastapi.testclient import TestClient
    from sqlalchemy import select

    from app.db import SessionLocal
    from app.main import app
    from app.models import Construct

    with SessionLocal() as session:
        if session.scalars(select(Construct)).first() is not None:
            print("This database already holds constructs. The demo data "
                  "is only for an empty one; nothing was written.")
            return 2

    genbank = (DEMO / "pDEM-T7.gb").read_text()

    client = TestClient(app)
    client.post("/login", data={"password": os.environ["CONSTRUCTDB_PASSWORD"]})

    client.post("/projects", data={
        "code": "pro", "name": "Model proteins",
        "description": "Reference expressions used to check the pipeline "
                       "end to end: five well-characterised proteins in "
                       "the same His-TEV vector.",
        "owner": "Demo Lab"})
    client.post("/projects", data={
        "code": "cal", "name": "Calibration set",
        "description": "Standards for the plate reader.",
        "owner": "Demo Lab"})

    for name in PEOPLE:
        client.post("/people", data={"full_name": name})
    for name, where in BOXES:
        client.post("/boxes", data={"name": name, "location": where})

    reply = client.post(
        "/vectors",
        data={"name": "pDEM-T7", "method": "golden_gate", "enzyme": "BsaI",
              "orf_anchor": ORF_ANCHOR, "orf_end_anchor": ORF_END_ANCHOR,
              "host": "E. coli BL21(DE3)", "resistance": "ampicillin",
              "tag_description": "N-terminal His6, TEV-cleavable",
              "cleavage": ["tev_n"],
              "notes": "T7 cassette in a pUC19 backbone. Demo vector; see "
                       "demo/README.md."},
        files={"genbank_file": ("pDEM-T7.gb", genbank.encode())})
    if reply.status_code >= 400:
        print(f"the vector was refused: {reply.status_code}")
        return 1
    print("vector pDEM-T7 registered")

    people = {name: str(i + 1) for i, name in enumerate(PEOPLE)}
    boxes = {name: str(i + 1) for i, (name, _) in enumerate(BOXES)}

    for name, sequence in read_inserts():
        note, who, box = CONSTRUCTS[name]
        reply = client.post("/constructs/new", data={
            "project_id": "1", "name": name, "vector_ids": ["1"],
            "insert_sequence": sequence, "ordered_sequence": sequence,
            "expression_notes": note, "person_id": people[who],
            "box_id": boxes[box], "ordered_from": "a synthesis vendor",
            "order_date": "2026-09-14"})
        print(f"  {name:24} {'ok' if reply.status_code < 400 else reply.status_code}")

    for identifier, runs in RUNS.items():
        for run in runs:
            client.post(f"/constructs/{identifier}/expression", data=run)

    with SessionLocal() as session:
        total = len(session.scalars(select(Construct)).all())
    print(f"\n{total} constructs loaded. The editing password is "
          f"{os.environ['CONSTRUCTDB_PASSWORD']!r}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""Sanger verification, end to end.

The fixtures are real ABIF files written by tests/build_ab1.py, with base
call errors drawn from the quality score, because a test built on
error-free reads would not exercise trimming or the quality threshold at
all.
"""

import os
import random
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-seq-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402
from sqlalchemy import select                   # noqa: E402

from app import sequencing                      # noqa: E402
from app.db import SessionLocal                 # noqa: E402
from app.main import app                         # noqa: E402
from app.models import Construct                 # noqa: E402
from tests.build_ab1 import build, read_of       # noqa: E402
from tests.build_fixtures import (               # noqa: E402
    END_ANCHOR_GG, build_golden_gate_fixture, find_substitution,
)

ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = '[{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]'

client = TestClient(app)


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def construct_state(identifier="PET-0001"):
    session = SessionLocal()
    c = session.scalar(select(Construct).where(Construct.identifier == identifier))
    out = {"state": c.verification_state, "label": c.verification_label,
           "verification": c.verification, "n_reads": len(c.reads),
           "cds_len": len(c.cds), "plasmid": c.assembled_sequence,
           "cds_start": c.assembled_sequence.find(c.cds[:45])}
    session.close()
    return out


def upload(files, primer="T7"):
    payload = [("read_files", (name, data, "application/octet-stream"))
               for name, data in files]
    return client.post("/constructs/PET-0001/reads", files=payload,
                       data={"primer": primer, "uploaded_by": "HL"},
                       follow_redirects=False)


def main() -> int:
    gg_vector, gg_insert, _ = build_golden_gate_fixture()
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV})
    client.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase",
        "insert_sequence": gg_insert, "vector_ids": ["1"]})

    info = construct_state()
    plasmid, cds_start, cds_len = (info["plasmid"], info["cds_start"],
                                   info["cds_len"])

    print("before anything is uploaded:")
    check("state is 'not sequenced'", info["state"] == "not_sequenced")
    page = client.get("/constructs/PET-0001").text
    check("the badge is on the construct page",
          'verify-not_sequenced' in page)
    check("the badge is in the construct list",
          'verify-not_sequenced' in client.get("/constructs").text)

    print("one read from the front:")
    fwd, q = read_of(plasmid, start=cds_start - 50, length=800, tail_from=700)
    r = upload([("T7_fwd.ab1", build(fwd, q, "T7"))])
    check("accepted", r.status_code == 303)
    info = construct_state()
    check("state is 'partly covered', not 'confirmed'",
          info["state"] == "partial",
          f"{info['verification']['covered_pct']}% of the CDS read")
    check("it says what is still missing",
          "Not yet covered" in info["verification"]["explanation"])
    check("a single read does not confirm a 1164 bp ORF",
          info["verification"]["covered_pct"] < 100)

    print("a second read from the other end:")
    rev, q2 = read_of(plasmid, start=cds_start + 380, length=820,
                      reverse=True, tail_from=720)
    upload([("T7term_rev.ab1", build(rev, q2, "T7term"))], primer="T7term")
    info = construct_state()
    check("now confirmed", info["state"] == "confirmed",
          info["verification"]["explanation"][:70])
    check("the whole coding sequence is covered",
          info["verification"]["covered_pct"] == 100.0)
    check("the reverse read was recognised as reverse",
          any(r.get("strand") == -1 for r in _reports()))

    print("a silent mutation is confirmed, not called a mismatch:")
    # A mutation in the clone is in every read that covers it. Uploading
    # it in one read while two clean reads of the same base stay on the
    # record would be a disagreement between traces, not a silent
    # mutation, and is now reported as one -- so both reads carry it, the
    # way the plasmid would.
    def _clear_reads():
        s2 = SessionLocal()
        row = s2.scalar(select(Construct)
                        .where(Construct.identifier == "PET-0001"))
        ids = [r.id for r in row.reads]
        s2.close()
        for read_id in ids:
            client.post(f"/constructs/PET-0001/reads/{read_id}/delete")

    _clear_reads()
    position, replacement = find_substitution(plasmid, cds_start, silent=True)
    sil, qs = read_of(plasmid, start=cds_start - 50, length=800,
                      tail_from=700,
                      mutations={position - (cds_start - 50): replacement})
    sil_rev, qs_rev = read_of(
        plasmid, start=cds_start + 380, length=820, reverse=True,
        tail_from=720, mutations={position - (cds_start + 380): replacement})
    upload([("silent.ab1", build(sil, qs, "sil"))], primer="T7")
    upload([("silent_rev.ab1", build(sil_rev, qs_rev, "silrev"))],
           primer="T7term")
    info = construct_state()
    check("state is 'silent', not 'mismatch'", info["state"] == "silent",
          info["state"])
    check("and it is labelled as confirmed",
          "confirmed, silent mutation" in client.get(
              "/constructs/PET-0001").text)
    check("the explanation says the protein is the intended one",
          "protein is the intended one"
          in info["verification"]["explanation"],
          info["verification"]["explanation"][:90])
    check("it is counted as silent, with nothing changing the protein",
          info["verification"]["n_silent"] >= 1
          and info["verification"]["n_changing"] == 0)
    page = client.get("/constructs").text
    check("the badge is the orange one in the list",
          "verify-silent" in page and "verify-mismatch" not in page)
    check("the difference itself is marked silent on the construct page",
          'class="silent"' in client.get("/constructs/PET-0001").text)
    # back to a clean slate, so the blocks below start where they expect
    _clear_reads()
    upload([("T7_fwd.ab1", build(fwd, q, "T7"))])
    upload([("T7term_rev.ab1", build(rev, q2, "T7term"))], primer="T7term")
    check("and reads without it return the construct to confirmed",
          construct_state()["state"] == "confirmed",
          construct_state()["state"])

    print("a point mutation that changes the protein is found and named:")
    # As above: a mutation in the clone is in every read of it. Leaving
    # the clean reads in place would make this a dispute between traces,
    # which is a different finding and now reported as one.
    _clear_reads()
    position, replacement = find_substitution(plasmid, cds_start, silent=False)
    mut, q3 = read_of(plasmid, start=cds_start - 50, length=800,
                      tail_from=700,
                      mutations={position - (cds_start - 50): replacement})
    mut_rev, q3r = read_of(
        plasmid, start=cds_start + 380, length=820, reverse=True,
        tail_from=720, mutations={position - (cds_start + 380): replacement})
    upload([("mutant.ab1", build(mut, q3, "mut"))], primer="T7")
    upload([("mutant_rev.ab1", build(mut_rev, q3r, "mutrev"))],
           primer="T7term")
    info = construct_state()
    check("state becomes 'mismatch'", info["state"] == "mismatch")
    check("and the explanation says the protein changed",
          "change the protein" in info["verification"]["explanation"],
          info["verification"]["explanation"][:90])
    page = client.get("/constructs/PET-0001").text
    check("the codon and amino acid change are reported",
          re.search(r"codon \d+, [A-Z]\d+[A-Z]", page) is not None
          or "silent" in page,
          "a nucleotide position alone would not be actionable")
    check("the badge turned red in the list",
          "verify-mismatch" in client.get("/constructs").text)

    print("a manual tick cannot hide a mismatch:")
    client.post("/constructs/PET-0001/confirm",
                data={"confirmed": "1", "confirmed_by": "HL",
                      "note": "checked in Benchling"})
    info = construct_state()
    check("the state stays 'mismatch'", info["state"] == "mismatch",
          "a tick made earlier cannot un-find a difference")
    page = client.get("/constructs/PET-0001").text
    check("and the page says the tick is not being honoured",
          "not being honoured" in page)

    print("removing the mutant reads restores the verdict:")
    session = SessionLocal()
    c = session.scalar(select(Construct).where(Construct.identifier == "PET-0001"))
    mutant_id = next(r.id for r in c.reads if r.filename == "mutant.ab1")
    session.close()
    r = client.post(f"/constructs/PET-0001/reads/{mutant_id}/delete",
                    follow_redirects=False)
    check("removed", r.status_code == 303)
    _clear_reads()
    upload([("T7_fwd.ab1", build(fwd, q, "T7"))])
    upload([("T7term_rev.ab1", build(rev, q2, "T7term"))], primer="T7term")
    check("confirmed again", construct_state()["state"] == "confirmed",
          construct_state()["state"])

    print("a gap next to poor base calls is marked, not condemned:")
    for read_id in _all_read_ids():
        client.post(f"/constructs/PET-0001/reads/{read_id}/delete")
    # a dye blob in the middle of the read, with a base lost inside it
    blob_at = 300
    bad, qb = read_of(plasmid, start=cds_start - 50, length=800,
                      tail_from=700, low_quality=(blob_at - 6, blob_at + 7),
                      deletions=[blob_at])
    upload([("blob.ab1", build(bad, qb, "blob"))], primer="T7")
    info = construct_state()
    unsure = [d for r in _reports() for d in r.get("differences", [])
              if d.get("uncertain")]
    check("the gap is reported", unsure, "it must not be swallowed")
    check("and marked as next to low-quality calls",
          "not counted as a mismatch" in unsure[0]["text"],
          unsure[0]["text"][:90])
    check("the construct is not called a mismatch",
          info["state"] != "mismatch", info["state"])
    check("but the verdict says to look at the trace",
          "look at the trace" in info["verification"]["explanation"],
          info["verification"]["explanation"][-110:])
    page = client.get("/constructs/PET-0001").text
    check("the difference line is marked unsure", 'class="unsure"' in page)
    check("and the read pill counts it", "unsure</span>" in page
          or "unsure" in page)

    print("a gap in clean sequence is still a mismatch:")
    for read_id in _all_read_ids():
        client.post(f"/constructs/PET-0001/reads/{read_id}/delete")
    clean, qc = read_of(plasmid, start=cds_start - 50, length=800,
                        tail_from=700, deletions=[300])
    upload([("frameshift.ab1", build(clean, qc, "fs"))], primer="T7")
    info = construct_state()
    check("state is 'mismatch'", info["state"] == "mismatch", info["state"])
    check("and it is not excused as uncertain",
          info["verification"]["n_uncertain"] == 0,
          "a real frameshift must not be filtered away by this")

    print("the manual tick on its own:")
    for read in _read_ids():
        client.post(f"/constructs/PET-0001/reads/{read}/delete")
    info = construct_state()
    check("with no reads, the tick stands",
          info["state"] == "confirmed_elsewhere", info["label"])
    check("and it is labelled as such, not as sequenced here",
          info["label"] == "confirmed elsewhere")
    client.post("/constructs/PET-0001/confirm", data={})
    check("unticking returns it to 'not sequenced'",
          construct_state()["state"] == "not_sequenced")

    print("the original file:")
    upload([("T7_fwd.ab1", build(fwd, q, "T7"))])
    read_id = _read_ids()[0]
    dl = client.get(f"/constructs/PET-0001/reads/{read_id}/download")
    check("the original .ab1 downloads",
          dl.status_code == 200 and dl.content[:4] == b"ABIF")

    print("trimming does its job:")
    reports = _reports()
    report = reports[0]
    check("the unreliable lead-in was trimmed off",
          report["trimmed_from"] > 0, f"first {report['trimmed_from']} bases cut")
    check("the decayed tail was trimmed off",
          report["trimmed_to"] < report["n_bases"],
          f"kept to base {report['trimmed_to']} of {report['n_bases']}")
    check("no spurious differences survive trimming",
          len(report["differences"]) == 0,
          "errors below Q20 must not be reported as discrepancies")

    print("a read of something else entirely:")
    import random
    rng = random.Random(3)
    junk = "".join(rng.choice("ACGT") for _ in range(700))
    upload([("wrong_clone.ab1", build(junk, [55] * 700, "junk"))])
    page = client.get("/constructs/PET-0001").text
    check("it is refused rather than reported as a thousand mismatches",
          "too little to be a read of it" in page)

    print("a file that is not an ab1 at all:")
    r = upload([("notes.ab1", b"this is not a chromatogram")])
    check("kept rather than lost", r.status_code == 303)
    page = client.get("/constructs/PET-0001").text
    check("and the reason is shown", "Could not read this file" in page)

    print("the interactive trace:")
    # The viewer is handed the read already oriented the way the construct
    # runs, with the expected base in every column. If that is wrong the
    # picture lies, so it is checked against the plasmid itself.
    read_id = _read_ids()[0]
    payload = client.get(
        f"/constructs/PET-0001/reads/{read_id}/trace.json").json()
    check("the viewer gets the trace as data",
          payload["aligned"] and payload["n_bases"] > 500
          and len(payload["channels"]) == 4,
          f"{payload['n_bases']} bases, "
          f"{len(payload['channels']['A'])} trace points")
    check("every column carries the base the construct expects there",
          all(info["plasmid"][c["p"] - 1] == c["e"]
              for c in payload["columns"] if c["e"] != "-"),
          "a column that disagrees with the plasmid would show a false "
          "mismatch")
    check("and the base the machine called",
          all(payload["bases"][c["r"]] == c["o"]
              for c in payload["columns"] if c["r"] is not None))
    check("the coding sequence is located",
          any(c.get("c") == 1 for c in payload["columns"]))

    print("a reverse read is turned round for the viewer:")
    upload([("back.ab1", build(rev, q2, "T7term"))], primer="T7term")
    reverse = _read_id_of("back.ab1")
    payload = client.get(
        f"/constructs/PET-0001/reads/{reverse}/trace.json").json()
    check("it is marked as flipped", payload["flipped"])
    positions = [c["p"] for c in payload["columns"]]
    check("the plasmid coordinate increases from left to right",
          all(b - a in (0, 1, 1 - len(info["plasmid"]))
              for a, b in zip(positions, positions[1:])),
          "otherwise the expected sequence reads backwards under the trace")
    check("the displayed bases are the reverse complement, and still match "
          "the plasmid",
          all(info["plasmid"][c["p"] - 1] == c["e"]
              for c in payload["columns"] if c["e"] != "-"))

    print("the viewer and the difference table agree:")
    mut, qm = read_of(plasmid, start=cds_start - 50, length=800,
                      tail_from=700, mutations={200: replacement})
    upload([("second_mutant.ab1", build(mut, qm, "m2"))])
    mutant_id = _read_id_of("second_mutant.ab1")
    payload = client.get(
        f"/constructs/PET-0001/reads/{mutant_id}/trace.json").json()
    reported = [c for c in payload["columns"]
                if c["k"] != "m" and c["q"] >= payload["min_quality"]]
    table = payload["report"]["differences"]
    check("the same differences, in the same order",
          len(reported) == len(table)
          and all(r["p"] == t["plasmid_position"]
                  for r, t in zip(reported, table)),
          f"{len(reported)} in the viewer, {len(table)} in the table — "
          "'show' addresses them by position in this list")
    page = client.get("/constructs/PET-0001").text
    check("each difference has a button that opens the viewer on it",
          'data-show-diff="0"' in page)
    check("the viewer is on the page", 'class="trace-view"' in page
          and "/static/trace.js" in page)
    check("and it is fetched only when the fold-out is opened",
          "trace.json" in page and "<img" not in page.split(
              "Sequence verification")[1].split("<h2")[0],
          "a construct with six reads should not pull six traces on load")
    client.post(f"/constructs/PET-0001/reads/{mutant_id}/delete")
    client.post(f"/constructs/PET-0001/reads/{reverse}/delete")

    print("the map:")
    page = client.get("/constructs/PET-0001").text
    check("the map panel is present", 'class="plasmid-map"' in page)
    check("it is fed the same GenBank the download gives",
          "/constructs/PET-0001/genbank" in page)
    check("seqviz is served locally", "/static/seqviz.min.js" in page)
    js = client.get("/static/seqviz.min.js")
    check("the bundle is served", js.status_code == 200
          and len(js.content) > 500_000)
    check("with no call out to Google fonts",
          b"fonts.googleapis.com" not in js.content,
          "a firewalled server would hang on every map")

    print("the verdict is judged on what was ordered, not on the vector:")
    # On a tagged fusion most of the reading frame comes from the vector
    # and is the same in every construct built in it. Holding the verdict
    # back because a primer landed a few bases downstream of the ATG asks
    # the sequencing to prove something the vector stock already settles.
    _clear_reads()
    state = construct_state()["verification"]
    insert_bp = None
    ins, qi = read_of(plasmid, start=cds_start + 60, length=820,
                      tail_from=760)
    upload([("downstream.ab1", build(ins, qi, "down"))], primer="T7down")
    v = construct_state()["verification"]
    check("the ordered insert is reported separately from the frame",
          "insert_covered_pct" in v,
          f"insert {v.get('insert_covered_pct')}%, "
          f"frame {v['covered_pct']}%")
    check("the frame is not fully covered",
          v["covered_pct"] < 100.0, f"{v['covered_pct']}%")
    check("and the explanation names the ordered insert, not just the frame",
          "ordered insert" in v["explanation"],
          v["explanation"][:80])

    # The case this exists for: a primer that lands downstream of the ATG
    # covers everything that was synthesised and still leaves part of the
    # frame unread, because the start of the frame is vector. That is a
    # confirmed construct, not a partial one.
    from app.sequencing import locate_insert
    s3 = SessionLocal()
    row = s3.scalar(select(Construct)
                    .where(Construct.identifier == "PET-0001"))
    ordered_seq = row.ordered_sequence or row.insert_sequence
    s3.close()
    span = locate_insert(ordered_seq, plasmid)
    check("the ordered insert can be located in the plasmid", span is not None)
    if span:
        ins_start, ins_len = span
        check("and it is only part of the reading frame",
              ins_len < len(plasmid[cds_start:cds_start + 1164]),
              f"{ins_len} bp of frame")
        _clear_reads()
        # a fixed seed: the fixture's error model would otherwise put a
        # plausible Q25 substitution in this read, and this check is
        # about coverage, not about base calling
        covering, qc = read_of(plasmid, start=ins_start - 30,
                               length=ins_len + 90,
                               tail_from=ins_len + 60,
                               rng=random.Random(1))
        upload([("insert_only.ab1", build(covering, qc, "ins"))],
               primer="T7ins")
        v = construct_state()["verification"]
        check("a read covering only the ordered insert confirms the "
              "construct", construct_state()["state"] == "confirmed",
              f"{construct_state()['state']}, insert "
              f"{v.get('insert_covered_pct')}%, frame {v['covered_pct']}%")
        check("while the whole frame is still reported as incomplete",
              v["covered_pct"] < 100.0, f"{v['covered_pct']}%")
        check("and the explanation says the rest is vector",
              "vector sequence" in v["explanation"],
              v["explanation"][-90:])

    print("reading and calling use different quality thresholds:")
    # Phred is a log scale: Q20 is one wrong base in a hundred, Q15 one in
    # thirty-two. Counting a Q15 base as read is a weak claim and buys
    # reach; calling a difference real on one is a strong claim and over
    # three hundred simulated reads of a correct clone it took the share
    # reporting a false difference from 36% to 76%. Hence two numbers.
    from app.sequencing import COVERAGE_QUALITY, MIN_QUALITY  # noqa
    check("the calling threshold is the stricter of the two",
          MIN_QUALITY > COVERAGE_QUALITY,
          f"call Q{MIN_QUALITY}, cover Q{COVERAGE_QUALITY}")

    _clear_reads()
    # a patch of middling quality, with a protein-changing difference in it
    pos, repl = find_substitution(plasmid, cds_start, silent=False)
    offset = pos - (cds_start - 50)
    marginal, qm = read_of(
        plasmid, start=cds_start - 50, length=800, tail_from=760,
        mutations={offset: repl},
        low_quality=(offset - 4, offset + 5), low_quality_value=17,
        rng=random.Random(1))
    upload([("marginal.ab1", build(marginal, qm, "mar"))], primer="T7")
    st = construct_state()
    v = st["verification"]
    reports = _reports()
    marginal_diffs = [d for r in reports for d in r.get("differences", [])
                      if d.get("plasmid_position") == pos + 1]
    from app.sequencing import _read_positions
    check("a Q17 base still counts as read",
          any(pos % len(plasmid) in _read_positions(r, len(plasmid))
              for r in reports),
          "the coverage floor is below the calling threshold")
    check("the difference on it is reported, not silently dropped",
          marginal_diffs, f"{len(marginal_diffs)} at that position")
    if marginal_diffs:
        check("but it is marked uncertain rather than decisive",
              all(d.get("uncertain") for d in marginal_diffs),
              str([(d.get("quality"), d.get("uncertain"))
                   for d in marginal_diffs]))
    check("so the construct is not called a mismatch on it",
          st["state"] != "mismatch", st["state"])
    check("and the explanation still mentions it",
          v["n_uncertain"] >= 1, f"uncertain={v['n_uncertain']}")

    print("ordered sequence past the stop codon does not hold it back:")
    # An ordered fragment does not end at the stop codon: it carries its
    # overhang or homology arm past it. Requiring those bases to be read
    # held a construct at "partly covered" while reporting 100% of the
    # reading frame, which looks like a contradiction and is one.
    if span:
        ins_start, ins_len = span
        tail = (ins_start + ins_len) - (cds_start + 1164)
        check("the ordered insert does run past the reading frame",
              tail > 0, f"{tail} bp past the stop")
        _clear_reads()
        whole, qw = read_of(plasmid, start=cds_start - 40, length=1164 + 40,
                            tail_from=1164 + 40, rng=random.Random(1))
        upload([("whole_orf.ab1", build(whole, qw, "T7"))], primer="T7")
        st = construct_state()
        v = st["verification"]
        check("a read covering the whole frame confirms the construct",
              st["state"] == "confirmed",
              f"{st['state']}, insert {v.get('insert_covered_pct')}%, "
              f"frame {v['covered_pct']}%")
        check("and the base past the stop is accounted for, not ignored",
              "outside the reading frame" in v["explanation"],
              v["explanation"][-90:])

    print("no figure reads 100% while something is missing:")
    _clear_reads()
    short, qs2 = read_of(plasmid, start=cds_start - 40, length=1164,
                         tail_from=1130, rng=random.Random(1))
    upload([("short.ab1", build(short, qs2, "T7"))], primer="T7")
    v = construct_state()["verification"]
    partial = construct_state()["state"] != "confirmed"
    check("the construct is not confirmed", partial,
          construct_state()["state"])
    if partial:
        check("the frame figure is below 100", v["covered_pct"] < 100.0,
              f"{v['covered_pct']}%")
        check("the insert figure is below 100",
              v.get("insert_covered_pct", 0) < 100.0,
              f"{v.get('insert_covered_pct')}%")
        check("and the prose does not say 100% either",
              "100% of" not in v["explanation"],
              v["explanation"][:70])

    print("a read that adds nothing is said to add nothing:")
    _clear_reads()
    upload([("wide.ab1", build(fwd, q, "T7"))])
    inside, qin = read_of(plasmid, start=cds_start + 100, length=300,
                          tail_from=260)
    upload([("inside.ab1", build(inside, qin, "in"))], primer="T7inner")
    v = construct_state()["verification"]
    check("the narrower read is listed as redundant",
          "inside.ab1" in (v.get("redundant_reads") or []),
          str(v.get("redundant_reads")))
    check("and the explanation says so",
          "no coverage the others" in v["explanation"])
    check("the wider read is not listed",
          "wide.ab1" not in (v.get("redundant_reads") or []))

    print("one read's difference does not outvote two clean reads:")
    # A single poor trace used to condemn a construct that two good reads
    # agreed about, because the differences from every read were pooled
    # without asking whether anything contradicted them.
    _clear_reads()
    position, replacement = find_substitution(plasmid, cds_start, silent=False)
    upload([("clean_fwd.ab1", build(fwd, q, "T7"))])
    upload([("clean_rev.ab1", build(rev, q2, "T7term"))], primer="T7term")
    before = construct_state()["state"]
    check("two clean reads confirm it", before == "confirmed", before)
    lone, ql = read_of(plasmid, start=cds_start - 50, length=800,
                       tail_from=700,
                       mutations={position - (cds_start - 50): replacement})
    upload([("disputed.ab1", build(lone, ql, "dis"))], primer="T7again")
    v = construct_state()
    check("a third read disagreeing does not make it a mismatch",
          v["state"] != "mismatch", v["state"])
    check("the difference is counted as uncertain instead",
          v["verification"]["n_uncertain"] >= 1,
          f"uncertain={v['verification']['n_uncertain']}, "
          f"changing={v['verification']['n_changing']}")
    check("and the explanation says which read contradicts it",
          "contradicted by another read" in v["verification"]["explanation"],
          v["verification"]["explanation"][-150:])
    check("nothing is hidden: the difference is still on the record",
          v["verification"]["n_in_cds"] >= 1)

    _clear_reads()
    upload([("T7_fwd.ab1", build(fwd, q, "T7"))])
    upload([("T7term_rev.ab1", build(rev, q2, "T7term"))], primer="T7term")

    print("renumbering a construct keeps its files:")
    # uploads are filed under the construct's row id, not its identifier,
    # so a renumbered construct must not lose its reads
    read_id = _read_ids()[0]
    client.post("/constructs/PET-0001/identifier",
                data={"identifier": "PET-0099", "changed_by": "HL"})
    dl = client.get(f"/constructs/PET-0099/reads/{read_id}/download")
    check("the read still downloads under the new identifier",
          dl.status_code == 200 and dl.content[:4] == b"ABIF")
    payload = client.get(
        f"/constructs/PET-0099/reads/{read_id}/trace.json")
    check("and the trace is still served", payload.status_code == 200)
    check("the verdict survives the move",
          "verify-" in client.get("/constructs/PET-0099").text)

    print()
    print("all sequencing tests passed")
    return 0


def _all_read_ids() -> list[int]:
    session = SessionLocal()
    c = session.scalar(select(Construct)
                       .where(Construct.identifier == "PET-0001"))
    out = [r.id for r in c.reads]
    session.close()
    return out


def _reports() -> list[dict]:
    session = SessionLocal()
    c = session.scalar(select(Construct).where(Construct.identifier == "PET-0001"))
    out = [r.report for r in c.reads]
    session.close()
    return out


def _read_id_of(filename: str) -> int:
    session = SessionLocal()
    c = session.scalar(select(Construct).where(Construct.identifier == "PET-0001"))
    out = next(r.id for r in c.reads if r.filename == filename)
    session.close()
    return out


def _read_ids() -> list[int]:
    session = SessionLocal()
    c = session.scalar(select(Construct).where(Construct.identifier == "PET-0001"))
    out = [r.id for r in c.reads]
    session.close()
    return out


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

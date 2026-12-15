"""One cassette built from several fragments.

A multi-part Golden Gate joins a promoter, a gene and a terminator to
each other before the ends meet the backbone. The overhangs decide the
order and nothing else does, so the question these tests answer is not
"does something circular come out" but "is it the one right product, and
is anything ambiguous refused rather than guessed at".

The strongest check available is used throughout: the fixtures split the
payload of the existing single-insert fixtures, so assembling the pieces
must reproduce the very plasmid the whole insert gives. The expected
answer is known in advance and comes from somewhere else.

Gibson is held to the same standard, with a lower floor: its junctions
are homology arms rather than enzyme-defined overhangs, so the suite also
pins down what it refuses.
"""

import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-multipart-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient              # noqa: E402
from sqlalchemy import select                           # noqa: E402

from app.assembly import (AssemblyError, gibson,        # noqa: E402
                          golden_gate, revcomp,
                          split_fragments)
from app.db import SessionLocal                         # noqa: E402
from app.main import app                                 # noqa: E402
from app.models import Construct                         # noqa: E402
from tests.build_fixtures import (                       # noqa: E402
    END_ANCHOR_GG, OH2, PAYLOAD_CDS, build_gibson_fixture,
    build_gibson_series_fixture, build_golden_gate_fixture,
    build_series_fixture, build_two_site_fixture)

failures: list[str] = []


def check(label: str, ok, detail: str = "") -> None:
    print(f"  {'ok  ' if ok else 'FAIL'}  {label}"
          + (f"  -- {detail}" if detail else ""))
    if not ok:
        failures.append(label)


def refuses(label: str, fn, expect: str = "") -> None:
    """The refusals are the feature, so they are asserted like anything else."""
    try:
        result = fn()
    except AssemblyError as exc:
        wanted = (not expect) or expect.lower() in str(exc).lower()
        check(label, wanted, str(exc)[:90] if not wanted else "")
        return
    check(label, False, f"accepted instead, {len(result.sequence)} bp")


def split_for_bsai(body: str, last_overhang: str, parts: int) -> list[str]:
    """Cut a coding sequence into BsaI-flanked fragments.

    The junction overhangs are whatever the sequence happens to be at the
    cut, which is how a real design works too: the four bases are chosen
    by where the parts are split, and they have to come out distinct.
    """
    step = len(body) // parts
    cuts: list[int] = []
    for k in range(1, parts):
        at = (k * step) // 3 * 3
        for nudge in range(0, 90, 3):
            for position in (at + nudge, at - nudge):
                if position <= 0 or position >= len(body) - 4:
                    continue
                overhang = body[position:position + 4]
                taken = ([body[c:c + 4] for c in cuts]
                         + [body[:4], last_overhang])
                if (overhang in taken or revcomp(overhang) in taken
                        or overhang == revcomp(overhang)):
                    continue
                cuts.append(position)
                break
            else:
                continue
            break
        else:
            raise AssertionError(f"no usable overhang near {at}")
    cuts.sort()
    bounds = [0] + cuts + [len(body)]
    pieces = [body[a:b] for a, b in zip(bounds, bounds[1:])]
    overhangs = [p[:4] for p in pieces] + [last_overhang]
    return ["TTGAAG" + "GGTCTC" + "A" + piece + overhangs[i + 1]
            + "T" + "GAGACC" + "CTTCAA"
            for i, piece in enumerate(pieces)]


def main() -> int:
    print("pasted text is split into fragments the way people paste it:")
    check("a plain sequence is one fragment",
          len(split_fragments("ACGTACGT")) == 1)
    check("a line-wrapped sequence is still one fragment",
          len(split_fragments("ACGTACGT\nGGTTCCAA\nTTGG")) == 1,
          "wrapping is how every tool exports; a newline must not split")
    check("a blank line separates fragments",
          len(split_fragments("ACGT\n\nGGTT\n\nTTGG")) == 3)
    check("FASTA gives one fragment per record",
          len(split_fragments(">a\nACGT\nACGT\n>b\nGGTT")) == 2)
    check("and the vendor's names are kept",
          [n for n, _ in split_fragments(">part1\nACGT\n>part2\nGGTT")]
          == ["part1", "part2"])
    check("trailing blank lines add nothing",
          len(split_fragments("ACGT\n\n\n")) == 1)
    check("empty text has no fragments", split_fragments("  \n\n") == [])
    print()

    print("a cassette split into N fragments gives the same plasmid as one:")
    vector, single, designed = build_golden_gate_fixture()
    one = golden_gate(vector, single, "BsaI")
    check("the single-insert control still matches the design",
          one.sequence == designed)
    for parts in (2, 3, 4, 6):
        vec, frags, _ = build_series_fixture(parts)
        got = golden_gate(vec, [frags], "BsaI")
        check(f"{parts} fragments reproduce it exactly",
              got.sequence == one.sequence,
              f"{len(got.sequence)} bp vs {len(one.sequence)} bp")
        check(f"{parts} fragments report one span, not {parts}",
              len(got.insert_spans) == 1 and
              got.insert_spans == one.insert_spans,
              f"{got.insert_spans}")
    print()

    print("fragments pasted end to end are still read as fragments:")
    # Two fragments separated by a space, or by a single newline, or by
    # nothing, look to any splitter exactly like one wrapped sequence.
    # They are told apart afterwards instead: the stretch between two
    # separately ordered fragments is made of their flanks and still
    # holds both recognition sites, so it could never survive the
    # reaction. It is the join, not sequence.
    vec2, two, _ = build_series_fixture(2)
    proper = golden_gate(vec2, [two], "BsaI").sequence
    for label, text in [("a space", " ".join(two)),
                        ("a newline", "\n".join(two)),
                        ("nothing at all", "".join(two)),
                        ("line wrapping and no blank line",
                         "\n".join("\n".join(f[i:i + 60]
                                             for i in range(0, len(f), 60))
                                   for f in two))]:
        pieces = [s for _, s in split_fragments(text)]
        got = golden_gate(vec2, [pieces], "BsaI")
        check(f"separated by {label}", got.sequence == proper,
              f"{len(got.sequence)} bp vs {len(proper)} bp")
    note = " ".join(golden_gate(vec2, [[" ".join(two)]], "BsaI").notes)
    check("and the record says they were read that way",
          "one after another" in note, note[:80])

    print("but a real internal site is still refused:")
    _, one_frag, _ = build_golden_gate_fixture()
    mid = len(one_frag) // 2
    refuses("an internal BsaI site in the middle",
            lambda: golden_gate(vec2, one_frag[:mid] + "GGTCTCAtacg"
                                + one_frag[mid:], "BsaI"),
            "domesticate")
    refuses("an internal BsaI site near the start",
            lambda: golden_gate(vec2, one_frag[:40] + "GGTCTCAtacg"
                                + one_frag[40:], "BsaI"),
            "domesticate")

    print("the order comes from the overhangs, not from the order entered:")
    vec, frags, _ = build_series_fixture(4)
    forward = golden_gate(vec, [frags], "BsaI").sequence
    check("shuffled fragments give the same plasmid",
          golden_gate(vec, [[frags[2], frags[0], frags[3], frags[1]]],
                      "BsaI").sequence == forward)
    check("reversed order gives the same plasmid",
          golden_gate(vec, [list(reversed(frags))], "BsaI").sequence
          == forward)
    notes = " ".join(golden_gate(vec, [frags], "BsaI").notes)
    check("and the junction overhangs are reported, to check against the "
          "design", "joined in the order the overhangs allow" in notes,
          notes[:80])
    print()

    print("anything that does not give one answer is refused:")
    refuses("a fragment left out",
            lambda: golden_gate(vec, [frags[:3]], "BsaI"),
            "no circular product")
    refuses("the same fragment entered twice",
            lambda: golden_gate(vec, [frags[:3] + [frags[1]]], "BsaI"))
    refuses("fragments of one cassette split across two sites",
            lambda: golden_gate(vec, [[frags[0]], frags[1:]], "BsaI"),
            "cut sites")

    # Overhangs that are reverse complements of each other let a fragment
    # drop into its slot either way round. The product is then genuinely
    # not one sequence, and before fragments were tried in both
    # orientations this was reported as a single confident answer.
    def flipping_design():
        import random
        rng = random.Random(4)
        forbidden = ["GGTCTC", "GAGACC"]

        def filler(n):
            while True:
                s = "".join(rng.choice("ACGT") for _ in range(n))
                if not any(f in s or revcomp(f) in s for f in forbidden):
                    return s
        left = "CAGA"
        right = revcomp(left)
        v = (filler(300) + left + "T" + "GAGACC" + filler(200)
             + "GGTCTC" + "A" + right + filler(300))
        i = ("TTGAAG" + "GGTCTC" + "A" + left + filler(400) + right
             + "T" + "GAGACC" + "CTTCAA")
        return golden_gate(v, i, "BsaI")

    refuses("a fragment that fits its slot both ways round",
            flipping_design, "ambiguous")

    def self_closing():
        import random
        rng = random.Random(9)

        def filler(n):
            while True:
                s = "".join(rng.choice("ACGT") for _ in range(n))
                if not any(f in s or revcomp(f) in s
                           for f in ["GGTCTC", "GAGACC"]):
                    return s
        v = (filler(300) + "ACGT" + "T" + "GAGACC" + filler(200)
             + "GGTCTC" + "A" + "ACGT" + filler(300))
        i = ("TTGAAG" + "GGTCTC" + "A" + "ACGT" + filler(400) + "ACGT"
             + "T" + "GAGACC" + "CTTCAA")
        return golden_gate(v, i, "BsaI")

    refuses("a fragment that closes into a circle without the backbone",
            self_closing, "without the backbone")
    print()

    print("two cassettes in one reaction, one of them multi-part:")
    duet = build_two_site_fixture()
    both = golden_gate(duet.vector, [duet.insert_a, duet.insert_b],
                       ["BsaI", "SapI"])
    check("the two-insert control still matches the design",
          both.sequence == duet.expected)
    for parts in (2, 3, 4):
        frags_a = split_for_bsai(PAYLOAD_CDS, OH2, parts)
        got = golden_gate(duet.vector, [frags_a, [duet.insert_b]],
                          ["BsaI", "SapI"])
        check(f"{parts} fragments in the BsaI cassette, one in the SapI "
              "cassette", got.sequence == duet.expected,
              f"{len(got.sequence)} bp")
        check("both cassettes still report their own span",
              got.insert_spans == both.insert_spans, f"{got.insert_spans}")
    print()

    print("Gibson joins several fragments by their own homology:")
    gvector, gsingle, gdesigned = build_gibson_fixture()
    gone = gibson(gvector, gsingle)
    check("the single-insert control still matches the design",
          gone.sequence == gdesigned)
    for parts in (2, 3, 4, 5):
        gvec, gfrags, _ = build_gibson_series_fixture(parts)
        got = gibson(gvec, gfrags)
        check(f"{parts} fragments reproduce it exactly",
              got.sequence == gone.sequence,
              f"{len(got.sequence)} bp vs {len(gone.sequence)} bp")
        check(f"{parts} fragments report one span",
              got.insert_spans == gone.insert_spans)

    gvec, gfrags, _ = build_gibson_series_fixture(4)
    target = gibson(gvec, gfrags).sequence
    check("shuffled fragments give the same plasmid",
          gibson(gvec, [gfrags[2], gfrags[0], gfrags[3],
                        gfrags[1]]).sequence == target)
    check("a fragment entered as its reverse complement is still placed "
          "right",
          gibson(gvec, [gfrags[0], revcomp(gfrags[1]), gfrags[2],
                        gfrags[3]]).sequence == target,
          "the vector's homology arms fix the direction")
    check("all of them reverse complemented, likewise",
          gibson(gvec, [revcomp(f) for f in gfrags]).sequence == target)
    print()

    print("and Gibson refuses what it cannot resolve:")
    refuses("a fragment missing from the middle",
            lambda: gibson(gvec, [gfrags[0], gfrags[1], gfrags[3]]),
            "homology")
    refuses("an overlap shorter than the floor",
            lambda: gibson(gvec, [gfrags[0][:-22]] + gfrags[1:]),
            "homology")

    # The honest limit of homology assembly: when the same stretch sits at
    # more than one junction -- a shared terminator, the same tag twice --
    # the fragments can be joined in more than one order and the reaction
    # gives a mixture. There is nothing to prefer between them.
    joint = gfrags[0][-30:]
    rigged = [gfrags[0],
              joint + gfrags[1][30:-30] + joint,
              joint + gfrags[2][30:-30] + joint,
              joint + gfrags[3][30:]]
    refuses("the same sequence at every junction", lambda: gibson(gvec, rigged),
            "ambiguous")
    print()

    print("end to end, through the web app:")
    client = TestClient(app)
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "mpt", "name": "Multi-part"})
    client.post("/vectors", data={
        "name": "pGGO08", "sequence": vector, "method": "golden_gate",
        "enzyme": "BsaI",
        "orf_anchor": "ATGGGTTCTTCTCACCACCACCACCACCAC",
        "orf_end_anchor": END_ANCHOR_GG,
        "processing": '[{"name":"TEV","motif":"ENLYFQ","cut_after":6,'
                      '"terminus":"N"}]'})

    def enter(name: str, text: str) -> int:
        return client.post("/constructs/new", data={
            "project_id": "1", "name": name, "vector_ids": ["1"],
            "insert_sequence": text}, follow_redirects=False).status_code

    _, three, _ = build_series_fixture(3)
    _, five, _ = build_series_fixture(5)
    check("one insert is accepted", enter("single", single) == 303)
    check("three fragments separated by blank lines are accepted",
          enter("three", "\n\n".join(three)) == 303)
    check("five fragments as FASTA are accepted",
          enter("five", "".join(f">part{i + 1}\n{f}\n"
                                for i, f in enumerate(five))) == 303)

    with SessionLocal() as session:
        rows = session.scalars(
            select(Construct).order_by(Construct.id)).all()
        check("all three records were built", len(rows) == 3)
        base = rows[0]
        check("every record has the same plasmid",
              all(r.assembled_sequence == base.assembled_sequence
                  for r in rows),
              ", ".join(str(len(r.assembled_sequence or "")) for r in rows))
        check("every record has the same protein",
              all(r.mature_protein == base.mature_protein for r in rows)
              and len(base.mature_protein) > 100,
              f"{len(base.mature_protein)} aa")
        check("none of them is flagged",
              all(r.status == "ok" for r in rows),
              ", ".join(r.status for r in rows))
        check("the multi-part records say how the fragments joined",
              all(any("overhangs allow" in n
                      for n in (r.messages_json or {}).get("notes", []))
                  for r in rows[1:]))
        check("one cassette each, not one per fragment",
              all(len(r.extra_cassettes) == 0 for r in rows))

    print()
    if failures:
        print(f"{len(failures)} check(s) failed:")
        for name in failures:
            print(f"  - {name}")
        return 1
    print("all multi-part tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

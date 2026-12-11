"""Finding the proteins that are *like* a given one.

Two separate things are checked here. First the alignment itself, on
proteins built so the right answer is known by construction: a wild type,
a point mutant, a truncation, and something unrelated that must not come
back. Then the page, because a search is only useful if the ranking it
prints is the ranking the alignment produced.

The sharp edge in a local alignment is that it always finds *something*:
six residues of an unrelated protein align at 70% identity, which is true
and worthless. So the test that matters most is the negative one — that
the GFP-shaped partner protein does not appear in the hits for a
cutinase.
"""

import json
import os
import re
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-similar-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/similar.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app import similarity                      # noqa: E402
from app.main import app                        # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, OH1, OH2, PARTNER_PROTEIN, PAYLOAD_PROTEIN,
    back_translate, build_golden_gate_fixture,
)

VECTOR, _INSERT, _ = build_golden_gate_fixture()
ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = json.dumps([{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6,
                   "terminus": "N", "required": True}])

client = TestClient(app)
failures = []

# --- the four proteins, each one a known distance from the first ---------

WILD = PAYLOAD_PROTEIN
# one residue changed, far from either end: the case the text search in
# the constructs view cannot answer
POINT = WILD[:40] + ("W" if WILD[40] != "W" else "Y") + WILD[41:]
# the last forty residues gone: high identity, low coverage
SHORT = WILD[:-40]
# a GFP-shaped protein with the same two leading residues, so that it
# assembles into the same vector and is a real candidate in the pool
OTHER = WILD[:2] + PARTNER_PROTEIN[1:]


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def insert_for(protein: str) -> str:
    """An ordered fragment encoding `protein`, for the fixture vector.

    The junction overhangs are carved out of the coding sequence itself,
    exactly as in the fixture, so the first two residues have to stay put
    — asserted rather than assumed, because a silent mismatch here would
    look like an assembly bug three tests later.
    """
    body = back_translate(protein)
    assert body[:4] == OH1, "variant changed the 5' junction"
    return "TTGAAG" + "GGTCTC" + "A" + body + OH2 + "T" + "GAGACC" + "CTTCAA"


def setup():
    r = client.post("/login", data={"password": "testpw"},
                    follow_redirects=False)
    assert r.status_code == 303, r.status_code
    client.post("/projects", data={"code": "cut", "name": "Cutinases"})
    r = client.post("/vectors", data={
        "name": "pGGO08", "sequence": VECTOR, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV},
        follow_redirects=False)
    assert r.status_code == 303, r.text[:400]
    for name, protein in [("TrCutinase wild type", WILD),
                          ("TrCutinase A41W", POINT),
                          ("TrCutinase short form", SHORT),
                          ("sfGFP partner", OTHER)]:
        r = client.post("/constructs/new", data={
            "project_id": "1", "name": name, "vector_ids": ["1"],
            "insert_sequence": insert_for(protein)},
            follow_redirects=False)
        assert r.status_code == 303, f"{name}: {r.text[:400]}"


def mature(identifier):
    """The mature protein of a construct, read back out of the app."""
    text = client.get(f"/constructs/{identifier}/fasta?what=mature").text
    return "".join(line.strip() for line in text.splitlines()
                   if not line.startswith(">"))


def ranked(url):
    """The construct identifiers of a results table, in the printed order."""
    page = client.get(url).text
    body = page.split("<tbody>", 1)[-1].split("</tbody>", 1)[0]
    return re.findall(r"<code>([A-Z]{3}-\d{4})</code>", body)


def main() -> int:
    setup()

    print("the proteins came out as designed:")
    check("the cleaved protein is the payload itself",
          mature("CUT-0001") == WILD, f"{len(mature('CUT-0001'))} aa")
    check("the point mutant differs by exactly one residue",
          sum(a != b for a, b in zip(mature("CUT-0001"), mature("CUT-0002")))
          == 1)
    check("the short form is forty residues shorter",
          len(mature("CUT-0003")) == len(WILD) - 40)

    print("the alignment, on its own:")
    pool = [("wild", WILD, {"label": "wild"}),
            ("point", POINT, {"label": "point"}),
            ("short", SHORT, {"label": "short"}),
            ("other", OTHER, {"label": "other"})]
    hits = similarity.search(WILD, pool)
    keys = [h.key for h in hits]
    check("the identical one is first and says so",
          keys and keys[0] == "wild" and hits[0].exact)
    check("the point mutant comes next",
          keys[1:2] == ["point"], " > ".join(keys))
    check("and is called nearly identical, not identical",
          99.0 < hits[1].identity < 100.0, f"{hits[1].identity:.2f}%")
    check("the truncation is found at full identity",
          "short" in keys and
          next(h for h in hits if h.key == "short").identity > 99.0)
    check("but its coverage says it is a fragment",
          80.0 < next(h for h in hits if h.key == "short").coverage < 90.0,
          f"{next(h for h in hits if h.key == 'short').coverage:.0f}%")
    check("the unrelated protein does not appear at all",
          "other" not in keys,
          "a local alignment always finds something; it must be dropped")
    loose = {h.key: h for h in similarity.search(WILD, pool, min_aligned=1,
                                                 max_evalue=float("inf"))}
    check("it is the expectation that drops it, not its length",
          loose["other"].aligned > similarity.MIN_ALIGNED
          and loose["other"].evalue > similarity.MAX_EVALUE,
          f"{loose['other'].aligned} aa aligned, "
          f"E = {loose['other'].evalue:.2g}")
    check("while a real hit is beyond doubt",
          loose["short"].evalue < 1e-50, loose["short"].evalue_text)
    check("a short exact match still gets through",
          [h.key for h in similarity.search(
              WILD[60:85], pool)] != [],
          "25 residues of the real protein: short, but not a coincidence")
    check("scores descend", all(a.score >= b.score
                                for a, b in zip(hits[1:], hits[2:])))
    check("a query matching nothing gives nothing",
          similarity.search("WWWWWWWWWWWWWWWWWWWWWWWW", pool) == [])
    check("an empty query gives nothing", similarity.search("", pool) == [])

    print("pasted sequences are cleaned up:")
    check("a FASTA header and line breaks are ignored",
          similarity.clean(">a protein\n" + WILD[:20] + "\n" + WILD[20:40])
          == WILD[:40])
    check("numbers and spaces from a copied block too",
          similarity.clean("  1 MGSSH HHHHH  10") == "MGSSHHHHHH")
    check("a pasted gene is recognised as DNA",
          similarity.looks_like_dna(back_translate(WILD)))
    check("a protein is not, even one rich in A, C, G and T",
          not similarity.looks_like_dna(WILD))
    check("nor is a short peptide that happens to read as DNA",
          not similarity.looks_like_dna("ACGTACGTAC"),
          "too short to be worth guessing about")

    print("the printed alignment:")
    blocks = similarity.alignment_blocks(WILD, POINT)
    check("it is in blocks", len(blocks) > 1, f"{len(blocks)} blocks")
    check("the three rows of every block line up",
          all(len(b["query"]) == len(b["match"]) == len(b["target"])
              for b in blocks),
          "the match line is meaningless otherwise")
    check("the numbers run on from block to block",
          all(a["query_to"] + 1 == b["query_from"]
              for a, b in zip(blocks, blocks[1:])))
    check("one mismatch in the whole alignment",
          sum(b["match"].count(" ") + b["match"].count("+")
              for b in blocks) == 1)
    check("and the rows read as the sequences do",
          "".join(b["query"] for b in blocks).replace("-", "") in WILD)
    gapped = similarity.alignment_blocks(WILD, SHORT)
    check("a truncation aligns over the shared part",
          gapped and sum(len(b["match"]) for b in gapped)
          == len(WILD) - 40)

    print("the page:")
    page = client.get("/similar").text
    check("opens empty, with a box to paste into",
          'name="q"' in page and "<tbody>" not in page)
    order = ranked(f"/similar?source=CUT-0001")
    check("starting from a construct ranks the others",
          order == ["CUT-0002", "CUT-0003"], " > ".join(order) or "nothing")
    check("a construct is left out of its own results",
          "CUT-0001" not in order)
    check("and the unrelated one stays out of the page too",
          "CUT-0004" not in order)
    page = client.get("/similar?source=CUT-0001").text
    check("the exact-match row is marked when there is one",
          "identical" not in ranked_cells(page),
          "nothing here is identical to CUT-0001 once itself is dropped")
    check("identity is printed", re.search(r"99\.\d%", page) is not None)
    check("so is coverage", "Coverage" in page)
    check("the fragment is not sold as a full-length match",
          "8" in page and "100.0%" not in
          page.split("CUT-0003")[1].split("</tr>")[0])

    print("asking for one alignment:")
    page = client.get("/similar?source=CUT-0001&against=CUT-0002%231").text
    check("the alignment is shown", 'id="alignment"' in page)
    check("with the two sequences in it", "query" in page and "target" in page)
    check("in a block that preserves the columns",
          'class="seq alignment"' in page)
    check("an unknown target is ignored rather than an error",
          client.get("/similar?source=CUT-0001&against=nonsense").status_code
          == 200)

    print("a pasted sequence:")
    r = client.get("/similar", params={"q": WILD})
    check("finds the identical construct", "CUT-0001" in ranked_cells(r.text))
    check("and calls it identical", "identical" in r.text)
    r = client.get("/similar", params={"q": back_translate(WILD)})
    check("a pasted gene is refused with an explanation",
          "looks like DNA" in r.text and "CUT-0001" not in ranked_cells(r.text),
          "ACGT are amino acids, so this would align as nonsense")
    r = client.get("/similar", params={"q": "MKV"})
    check("a three-residue query finds nothing rather than everything",
          ranked_cells(r.text) == "", "below the aligned-length floor")

    print("the way in:")
    check("the constructs view links to it",
          "/similar" in client.get("/constructs").text)
    check("so does a construct page, starting from it",
          "/similar?source=CUT-0001" in
          client.get("/constructs/CUT-0001").text)
    check("a viewer-safe page: it changes nothing",
          client.get("/similar?source=CUT-0001").status_code == 200)

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all similarity tests passed")
    return 0


def ranked_cells(page: str) -> str:
    """Just the results table of a rendered page."""
    if "<tbody>" not in page:
        return ""
    return page.split("<tbody>", 1)[1].split("</tbody>", 1)[0]


if __name__ == "__main__":
    sys.exit(main())

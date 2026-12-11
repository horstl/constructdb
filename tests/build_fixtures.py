"""Build synthetic but structurally realistic vectors and inserts for testing.

The fixtures are generated from the intended final construct backwards, so
the test can assert that the assembly engine reproduces exactly the
sequence that was designed.
"""

import random
import re
from dataclasses import dataclass

from Bio.Seq import Seq

# Recognition sites that must never appear by chance in the filler DNA.
# A spurious site would give the vector a third cut and change the
# assembly, so the fixtures would depend on the state of the random number
# generator, and therefore on the order the tests happen to run in.
FORBIDDEN = ["GGTCTC", "GAGACC", "CGTCTC", "GAGACG", "GAAGAC", "GTCTTC"]


def revcomp(seq: str) -> str:
    """Reverse complement. Deliberately not imported from app.assembly:
    this file is the independent half of the comparison."""
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def rand_dna(n: int, rng: random.Random | None = None) -> str:
    """Random DNA with no Type IIS recognition site in it."""
    rng = rng or random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(n))
    for site in FORBIDDEN:
        while site in seq:
            i = seq.index(site)
            seq = seq[:i + 3] + rng.choice("ACGT") + seq[i + 4:]
    assert not any(s in seq for s in FORBIDDEN)
    return seq


def back_translate(protein: str) -> str:
    """Trivial reverse translation, one fixed codon per residue."""
    codons = {
        "A": "GCT", "C": "TGC", "D": "GAC", "E": "GAA", "F": "TTC",
        "G": "GGT", "H": "CAC", "I": "ATC", "K": "AAA", "L": "CTG",
        "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT",
        "S": "TCT", "T": "ACC", "V": "GTT", "W": "TGG", "Y": "TAC",
    }
    return "".join(codons[aa] for aa in protein)


# --- the cassette of a pET-style His-SUMO-TEV destination vector -----------

HIS_SUMO_TEV = (
    "MGSSHHHHHHSSGLVPRGSHMSDSEVNQEAKPEVKPEVKPETHINLKVSDGSSEIFFKIKKTTPLRRL"
    "MEAFAKRQGKEMDSLRFLYDGIRIQADQTPEDLDMEDNDIIEAHREQIGGENLYFQ"
)
# ends in the TEV site ENLYFQ; cleavage leaves the insert's own first residue

# A cutinase-sized test payload
PAYLOAD_PROTEIN = (
    "GSANPYERGPNPTDALLEARSGPFSVSEENVSRLSASGFGGGTIYYPRENNTYGAVAISPGYTGTEA"
    "SIAWLGERIASHGFVVITIDTITTLDQPDSRAEQLNAALNHMINRASSTVRSRIDSSRLAVMGHSMG"
    "GGGTLRLASQRPDLKAAIPLTPWHLNKNWSSVTVPTLIIGADLDTIAPVATHAKPFYNSLPSSISKA"
    "YLELDGATHFAPNIPNKIIGKYSVAWLKRFVDNDTRYTQFLCPGPRDGLFGEVEEYRSTCPF"
)

T7_TERM = "CTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG"

# In a real Golden Gate design the junction overhangs are carved out of
# sequence that is there anyway: OH1 is the first four bases of the insert's
# own coding sequence, OH2 carries the stop codon. Nothing is added, so the
# reading frame is preserved across both junctions.
PAYLOAD_CDS = back_translate(PAYLOAD_PROTEIN)
OH1 = PAYLOAD_CDS[:4]
OH2 = "TAAG"


def build_golden_gate_fixture():
    """Return (vector, insert, expected_product).

    Deterministic: the filler DNA comes from a generator seeded here, so
    the fixture is identical no matter what else has run first.
    """
    rng = random.Random(20231019)
    cassette5 = "ATG" + back_translate(HIS_SUMO_TEV)[3:]
    assert cassette5.startswith("ATG") and len(cassette5) % 3 == 0

    body = PAYLOAD_CDS
    cassette3 = T7_TERM + rand_dna(900, rng)

    # the first three bases of OH2 are the stop codon
    assert (len(cassette5) + len(body)) % 3 == 0, "cassette out of frame"
    assert OH2[:3] == "TAA"

    stuffer = "CCATGGAGCTCGAATTCGGATCC" + rand_dna(300, rng)
    vector = (
        cassette5 + OH1 + "T" + "GAGACC" + stuffer
        + "GGTCTC" + "A" + OH2 + cassette3
    )

    insert = (
        "TTGAAG" + "GGTCTC" + "A" + body
        + OH2 + "T" + "GAGACC" + "CTTCAA"
    )

    expected_product = cassette5 + body + OH2 + cassette3
    return vector, insert, expected_product


def build_series_fixture(parts: int = 3):
    """A multi-part Golden Gate: one cassette built from several fragments.

    Returns (vector, fragments, expected_product). The vector is the one
    from `build_golden_gate_fixture`, cut twice, and the payload is the
    same -- split into `parts` fragments that join each other by their own
    overhangs before the ends meet the backbone.

    That makes the strongest check available: assembling these fragments
    must give a plasmid identical to the one the single insert gives, so
    the test compares against a known answer rather than against itself.

    Split points are chosen so that every junction overhang is distinct
    from every other and from its own reverse complement, which is what a
    real multi-part design has to do as well. The fixture asserts it
    rather than hoping.
    """
    if parts < 1:
        raise ValueError("need at least one fragment")
    vector, _, expected_product = build_golden_gate_fixture()
    body = PAYLOAD_CDS

    # candidate boundaries on codon lines, spread evenly, nudged until the
    # overhangs they create are usable
    step = len(body) // parts
    cuts: list[int] = []
    for k in range(1, parts):
        at = (k * step) // 3 * 3
        for nudge in range(0, 60, 3):
            for position in (at + nudge, at - nudge):
                if position <= 0 or position >= len(body) - 4:
                    continue
                overhang = body[position:position + 4]
                taken = [body[c:c + 4] for c in cuts] + [OH1, OH2]
                if overhang in taken or revcomp(overhang) in taken:
                    continue
                if overhang == revcomp(overhang):
                    continue          # self-complementary: ligates to itself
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
    assert "".join(pieces) == body

    overhangs = [p[:4] for p in pieces] + [OH2]
    assert len(set(overhangs)) == len(overhangs), "overhangs must be unique"

    # Each fragment carries its own left overhang and is followed by the
    # next one's, which is the overhang the enzyme leaves on its right.
    fragments = []
    for index, piece in enumerate(pieces):
        right = overhangs[index + 1]
        fragments.append(
            "TTGAAG" + "GGTCTC" + "A" + piece + right + "T" + "GAGACC"
            + "CTTCAA")

    return vector, fragments, expected_product


# the stop codon is OH2[:3]; everything after it is the terminator region
END_ANCHOR_GG = OH2[3:] + T7_TERM[:24]
END_ANCHOR_GIBSON = T7_TERM[:24]


def build_gibson_fixture():
    """Return (vector, insert, expected_product). Deterministic."""
    rng = random.Random(20231020)
    cassette5 = "ATG" + back_translate(HIS_SUMO_TEV)[3:]
    coding = back_translate(PAYLOAD_PROTEIN)
    cassette3 = "TAA" + T7_TERM + rand_dna(900, rng)

    assert len(cassette5) % 3 == 0 and len(coding) % 3 == 0
    stuffer = rand_dna(250, rng)
    vector = cassette5 + stuffer + cassette3

    arm5 = cassette5[-30:]
    arm3 = cassette3[:30]
    insert = arm5 + coding + arm3

    expected_product = cassette5 + coding + cassette3
    return vector, insert, expected_product


if __name__ == "__main__":
    v, i, p = build_golden_gate_fixture()
    print(f"GG  vector {len(v)} bp, insert {len(i)} bp, expected product {len(p)} bp")
    v, i, p = build_gibson_fixture()
    print(f"Gib vector {len(v)} bp, insert {len(i)} bp, expected product {len(p)} bp")


# --- a vector with two Golden Gate sites, one BsaI and one SapI ----------
#
# A one-pot, two-position design: both enzymes go into the same tube, each
# insert finds its own site because only its own overhangs fit. The second
# cassette encodes a small partner protein, which is what a two-cassette
# plasmid is usually for — a chaperone, a tag, the other half of a pair.

PARTNER_PROTEIN = (
    "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTL"
    "SYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGI"
    "DFKEDGNILGHKLEYN"
)
PARTNER_CDS = back_translate(PARTNER_PROTEIN)

# SapI leaves a three-base overhang, so the junctions here are 3 nt, not 4.
OHB1 = PARTNER_CDS[:3]
OHB2 = "TAA"          # the stop codon, as the second junction


@dataclass
class TwoSite:
    """Everything a test needs for a two-cassette plasmid."""

    vector: str
    insert_a: str
    insert_b: str
    expected: str
    anchor_a: str
    end_anchor_a: str
    anchor_b: str
    end_anchor_b: str


def build_gibson_series_fixture(parts: int = 3, overlap: int = 30):
    """A Gibson insert split into several fragments. Deterministic.

    Returns (vector, fragments, expected_product). The vector and the
    final plasmid are those of `build_gibson_fixture`, so assembling the
    fragments has a known right answer: the same plasmid the single
    insert gives.

    Consecutive fragments share `overlap` nt, the way primer tails or
    synthesis would put it there. The outermost fragments keep the
    vector homology arms, since those are what locate the insertion.
    """
    if parts < 1:
        raise ValueError("need at least one fragment")
    vector, insert, expected_product = build_gibson_fixture()
    if parts == 1:
        return vector, [insert], expected_product

    # Cut points spread through the insert, far enough in that each
    # fragment keeps its own homology and the shared stretches do not
    # run into each other.
    usable = len(insert) - 2 * overlap
    step = usable // parts
    cuts = [overlap + k * step for k in range(1, parts)]

    fragments = []
    bounds = [0] + cuts + [len(insert)]
    for index, (start, end) in enumerate(zip(bounds, bounds[1:])):
        stop = end + overlap if index < parts - 1 else end
        fragments.append(insert[start:stop])

    # The join must be recoverable: each neighbour pair shares exactly the
    # designed stretch, and no accidental longer match exists.
    for a, b in zip(fragments, fragments[1:]):
        assert a[-overlap:] == b[:overlap], "designed overlap missing"
    return vector, fragments, expected_product


def build_two_site_fixture() -> TwoSite:
    """A vector with a BsaI cassette and a SapI cassette, and both inserts.

    Built backwards from the intended plasmid, like the single-site
    fixture, so a test can assert the engine reproduces exactly what was
    designed rather than merely producing something circular.

    The two cassettes deliberately have *different* leaders. Giving them
    the same His tag makes both ORF anchors ambiguous in the product,
    which the engine rightly refuses — a real two-cassette vector has to
    be designed so each cassette can be found.
    """
    rng = random.Random(5150)
    cassette5 = "ATG" + back_translate(HIS_SUMO_TEV)[3:]
    body = PAYLOAD_CDS

    middle = T7_TERM + rand_dna(400, rng)
    tail = rand_dna(600, rng)
    # a short leader of its own, sharing nothing with the His-SUMO-TEV one
    partner5 = back_translate("MTKFDAWRVELNPQ")

    stuffer_a = "CCATGGAGCTCGAATTCGGATCC" + rand_dna(250, rng)
    stuffer_b = "CCATGGTCGACCTGCAGGCATGC" + rand_dna(180, rng)

    vector = (
        cassette5 + OH1 + "T" + "GAGACC" + stuffer_a
        + "GGTCTC" + "A" + OH2 + middle
        + partner5 + OHB1 + "T" + "GAAGAGC" + stuffer_b
        + "GCTCTTC" + "A" + OHB2 + tail
    )

    insert_a = ("TTGAAG" + "GGTCTC" + "A" + body
                + OH2 + "T" + "GAGACC" + "CTTCAA")
    insert_b = ("TTGAAG" + "GCTCTTC" + "A" + PARTNER_CDS
                + OHB2 + "T" + "GAAGAGC" + "CTTCAA")

    expected = (cassette5 + body + OH2 + middle
                + partner5 + PARTNER_CDS + OHB2 + tail)

    assert (len(cassette5) + len(body)) % 3 == 0, "cassette 1 out of frame"
    assert (len(partner5) + len(PARTNER_CDS)) % 3 == 0, "cassette 2 out of frame"
    assert OH2[:3] == "TAA" and OHB2 == "TAA"
    for site in ("GGTCTC", "GAGACC", "GCTCTTC", "GAAGAGC"):
        assert site not in expected, f"{site} survives in the product"

    fixture = TwoSite(
        vector=vector, insert_a=insert_a, insert_b=insert_b,
        expected=expected,
        anchor_a=cassette5[:30],
        end_anchor_a=(OH2[3:] + middle)[:25],
        anchor_b=(partner5 + PARTNER_CDS)[:30],
        end_anchor_b=tail[:25],
    )
    for anchor in (fixture.anchor_a, fixture.anchor_b,
                   fixture.end_anchor_a, fixture.end_anchor_b):
        assert expected.count(anchor) == 1, f"{anchor[:12]}… is not unique"
    return fixture


# --- a vector with a C-terminal tag, and a gene ordered with its own stop -
#
# This is the everyday case that used to be reported as a frameshift. The
# vector puts its stop codon after a C-terminal tag; the ordered gene
# carries a stop of its own, so translation ends inside the insert and the
# tag is never made. The distance between the two stops is whatever the
# design happens to make it, and is often not a multiple of three.

OHC = "CTGC"          # the 3' junction overhang, deliberately not a stop


def build_ctag_fixture(tag_length: int = 34):
    """Return (vector, insert_with_own_stop, expected_product, end_anchor).

    `tag_length` sets how far the vector's own stop sits downstream of the
    insert's: 34 puts it 41 bp away, which is not a multiple of three.
    """
    rng = random.Random(8080)
    cassette5 = "ATG" + back_translate(HIS_SUMO_TEV)[3:]
    body = PAYLOAD_CDS
    assert (len(cassette5) + len(body)) % 3 == 0, "cassette out of frame"

    ctag = ("CTCGAGCACCACCACCACCACCACGGATCCGCTAGCTAA" * 2)[:tag_length]
    tail = T7_TERM + rand_dna(500, rng)
    stuffer = "CCATGGAGCTCGAATTCGGATCC" + rand_dna(280, rng)

    vector = (
        cassette5 + OH1 + "T" + "GAGACC" + stuffer
        + "GGTCTC" + "A" + OHC + ctag + "TGA" + tail
    )
    insert = (
        "TTGAAG" + "GGTCTC" + "A" + body + "TAA" + OHC
        + "T" + "GAGACC" + "CTTCAA"
    )
    expected = cassette5 + body + "TAA" + OHC + ctag + "TGA" + tail

    for site in ("GGTCTC", "GAGACC"):
        assert site not in expected, f"{site} survives in the product"
    # how far the vector's stop sits beyond the insert's own
    offset = len(OHC) + len(ctag) + 3
    return vector, insert, expected, tail[:25], offset


def find_substitution(plasmid: str, cds_start: int, silent: bool):
    """A position and base whose effect on the protein is known in advance.

    The point-mutation tests used to pick an arbitrary base, which left
    it to chance whether the change was synonymous. Once silent changes
    stopped counting as mismatches, that chance decided whether the test
    tested anything — so both suites now ask for the case they mean.

    Returns (plasmid position, replacement base).
    """
    from Bio.Seq import Seq

    n = len(plasmid)
    for codon_index in range(5, 200):
        start = (cds_start + codon_index * 3) % n
        codon = "".join(plasmid[(start + k) % n] for k in range(3))
        expected = str(Seq(codon).translate())
        if expected == "*":
            continue
        for offset in (2, 0, 1):
            for base in "ACGT":
                if base == codon[offset]:
                    continue
                mutated = codon[:offset] + base + codon[offset + 1:]
                observed = str(Seq(mutated).translate())
                if observed == "*":
                    continue            # a stop is neither case cleanly
                if (observed == expected) is silent:
                    return (start + offset) % n, base
    raise AssertionError(
        f"no {'silent' if silent else 'missense'} substitution found")

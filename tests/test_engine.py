"""Round-trip tests for the assembly, translation and property engines."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from app import protparam                                    # noqa: E402
from app.assembly import AssemblyError, golden_gate, gibson   # noqa: E402
from app.processing import process_construct                  # noqa: E402
from tests.build_fixtures import (                            # noqa: E402
    build_golden_gate_fixture,
    build_gibson_fixture,
    END_ANCHOR_GG,
    PAYLOAD_PROTEIN,
)

ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"  # start of the His-SUMO cassette

TEV_RECIPE = [
    {"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N",
     "required": True},
]


def rotations_match(a: str, b: str) -> bool:
    """True if two circular sequences are the same up to rotation."""
    return len(a) == len(b) and a in (b + b)


def test_golden_gate_roundtrip():
    vector, insert, expected = build_golden_gate_fixture()
    res = golden_gate(vector, insert, "BsaI")
    assert rotations_match(res.sequence, expected), (
        f"product {len(res.sequence)} bp does not match the designed "
        f"construct {len(expected)} bp"
    )
    assert "GGTCTC" not in res.sequence and "GAGACC" not in res.sequence, \
        "BsaI sites survived the assembly"
    print(f"  Golden Gate: {len(res.sequence)} bp, matches design, no BsaI sites left")


def test_golden_gate_rejects_wrong_overhang():
    vector, insert, _ = build_golden_gate_fixture()
    broken = insert.replace("GGTCTCA", "GGTCTCAG", 1)  # shifts the overhang
    try:
        golden_gate(vector, broken, "BsaI")
    except AssemblyError as exc:
        print(f"  Mismatched overhang correctly refused: {str(exc)[:70]}...")
    else:
        raise AssertionError("a mismatched overhang was silently assembled")


def test_golden_gate_rejects_internal_site():
    vector, insert, _ = build_golden_gate_fixture()
    # plant an extra BsaI site in the middle of the payload
    mid = len(insert) // 2
    bad = insert[:mid] + "GGTCTCA" + insert[mid:]
    try:
        golden_gate(vector, bad, "BsaI")
    except AssemblyError as exc:
        assert "domesticate" in str(exc).lower()
        print(f"  Internal BsaI site correctly refused: {str(exc)[:70]}...")
    else:
        raise AssertionError("an undomesticated internal site was accepted")


def test_gibson_roundtrip():
    vector, insert, expected = build_gibson_fixture()
    res = gibson(vector, insert)
    assert rotations_match(res.sequence, expected), (
        f"product {len(res.sequence)} bp does not match the designed "
        f"construct {len(expected)} bp"
    )
    print(f"  Gibson: {len(res.sequence)} bp, matches design. {res.notes[0]}")


def test_gibson_rejects_short_homology():
    vector, insert, _ = build_gibson_fixture()
    stripped = insert[25:]  # leaves only 5 nt of the 5' arm
    try:
        gibson(vector, stripped)
    except AssemblyError as exc:
        print(f"  Insufficient homology correctly refused: {str(exc)[:70]}...")
    else:
        raise AssertionError("an insert without a homology arm was accepted")


def test_translation_and_cleavage():
    vector, insert, _ = build_golden_gate_fixture()
    res = golden_gate(vector, insert, "BsaI")
    tr = process_construct(res.sequence, ORF_ANCHOR, TEV_RECIPE, circular=True,
                           orf_end_anchor=END_ANCHOR_GG)

    assert not any("Premature stop" in w for w in tr.warnings), tr.warnings
    assert tr.full_protein.startswith("MGSSHHHHHH"), tr.full_protein[:20]
    assert "ENLYFQ" in tr.full_protein, "TEV site missing from the fusion"
    assert len(tr.mature_protein) < len(tr.full_protein)
    assert tr.mature_protein.startswith(PAYLOAD_PROTEIN[:20]), (
        f"mature protein starts {tr.mature_protein[:20]!r}, "
        f"expected {PAYLOAD_PROTEIN[:20]!r}"
    )
    print(f"  Full fusion {len(tr.full_protein)} aa -> "
          f"mature {len(tr.mature_protein)} aa after TEV "
          f"({tr.steps[0].note})")
    if tr.warnings:
        print(f"    warnings: {tr.warnings}")


def test_out_of_frame_is_caught():
    vector, insert, _ = build_golden_gate_fixture()
    res = golden_gate(vector, insert, "BsaI")
    # delete one base inside the payload to throw the C-terminal part out of frame
    seq = res.sequence
    cut = seq.index("ATGGGTTCTTCT") + 400
    broken = seq[:cut] + seq[cut + 1:]
    tr = process_construct(broken, ORF_ANCHOR, TEV_RECIPE, circular=True,
                           orf_end_anchor=END_ANCHOR_GG)
    assert any("out of frame" in w.lower() for w in tr.warnings), \
        f"frameshift not detected, warnings were {tr.warnings}"
    print(f"  Frameshift detected: {tr.warnings[-1][:90]}...")


def test_clean_assembly_has_no_frame_warning():
    vector, insert, _ = build_golden_gate_fixture()
    res = golden_gate(vector, insert, "BsaI")
    tr = process_construct(res.sequence, ORF_ANCHOR, TEV_RECIPE, circular=True,
                           orf_end_anchor=END_ANCHOR_GG)
    assert not tr.warnings, f"clean construct produced warnings: {tr.warnings}"
    print("  Clean construct: stop codon lands exactly where the vector expects it")


def test_properties():
    props = protparam.analyse(PAYLOAD_PROTEIN)
    d = props.as_dict()
    assert 25000 < d["mw"] < 32000, d["mw"]
    spread = max(d["pi"].values()) - min(d["pi"].values())
    print(f"  {d['length']} aa, MW {d['mw']} Da, "
          f"e280(red) {d['ext_reduced']} M-1cm-1, "
          f"A280 0.1% {d['a280_reduced']}")
    print(f"    pI by set: " +
          ", ".join(f"{k} {v}" for k, v in d["pi"].items()) +
          f"  (spread {spread:.2f} pH units)")
    print(f"    GRAVY {d['gravy']}, instability {d['instability_index']}, "
          f"charge at pH 7 {d['charge_at_ph7']}, Cys {d['n_cys']}")
    assert d["ext_reduced"] > 0


def test_secretion_vector_recipe():
    """A pPICZalpha-style vector: signal processing, then a C-terminal tag.

    This is the case the simple N-terminal His-SUMO-TEV model does not
    cover, and the one documented in the README.
    """
    from app.processing import apply_processing

    alpha = ("MRFPSIFTAVLFAASSALAAPVNTTTEDETAQIPAEAVIGYSDLEGDFDVAVLPFSNSTNN"
             "GLLFINTTIASIAAKEEGVSLEKR")
    payload = "ANPYERGPNPTDALLEARSGPFSVSEENVSRLSASGFGGG"
    fusion = alpha + "EAEA" + payload + "GGSGGENLYFQGHHHHHH"

    recipe = [
        {"name": "Kex2", "motif": "KR", "cut_after": 2, "terminus": "N"},
        {"name": "Ste13", "motif": "^(EA)+", "cut_after": "end",
         "terminus": "N", "required": False},
        {"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "C"},
    ]
    product, steps, warnings = apply_processing(fusion, recipe)

    expected = payload + "GGSGGENLYFQ"
    assert product == expected, f"got {product!r}"
    assert len(steps) == 3, [s.name for s in steps]
    assert not warnings, warnings
    print(f"  Kex2 -> Ste13 -> TEV: {len(fusion)} aa fusion to "
          f"{len(product)} aa mature, ENLYFQ scar retained, no warnings")


def test_feature_transfer_across_the_vector_origin():
    """Vector annotations must survive a backbone that wraps the origin.

    The retained backbone of a destination vector normally crosses the
    vector's own numbering origin, because the cassette sits between the
    two cut sites and the piece kept is the long way round. Mapped as a
    single contiguous span, every feature before the origin is silently
    lost, which for a pET-style vector means the promoter, the operator
    and the tags.
    """
    from types import SimpleNamespace

    from Bio.SeqFeature import FeatureLocation, SeqFeature

    from app import genbank_io

    vector, insert, _ = build_golden_gate_fixture()
    res = golden_gate(vector, insert, "BsaI")

    spans = res.backbone_spans
    assert spans, "no backbone spans recorded"
    total = sum(length for _, _, length in spans)
    insert_length = res.insert_span[1] - res.insert_span[0]
    expected = len(res.sequence) - insert_length
    # the product is rotated to start where the vector started, so the
    # backbone is no longer simply the part before the insert; what must
    # hold is that the spans account for all of it
    assert total == expected, (
        f"spans cover {total} bp but the backbone is {expected} bp"
    )

    # one feature early in the vector and one late, both outside the insert
    early = SeqFeature(FeatureLocation(5, 40), type="promoter",
                       qualifiers={"label": ["early"]})
    late_start = len(vector) - 300
    late = SeqFeature(FeatureLocation(late_start, late_start + 100),
                      type="rep_origin", qualifiers={"label": ["late"]})
    # a key no editor should have written, but some do
    odd = SeqFeature(FeatureLocation(10, 30), type="protease cle...",
                     qualifiers={"label": ["odd key"]})

    moved = genbank_io._transfer([early, late, odd], res, len(vector))
    labels = {f.qualifiers["label"][0] for f in moved}
    assert "late" in labels, "feature after the origin was lost"
    assert "early" in labels, (
        "feature before the origin was lost: the wrapping backbone is being "
        "mapped as one span"
    )

    for f in moved:
        seg = res.sequence[int(f.location.start):int(f.location.end)]
        src_seg = vector[int(
            {"early": 5, "late": late_start, "odd key": 10}[
                f.qualifiers["label"][0]]
        ):][:len(seg)]
        assert seg == src_seg, (
            f"{f.qualifiers['label'][0]} maps to the wrong place: "
            f"{seg[:20]!r} != {src_seg[:20]!r}"
        )

    keys = {f.qualifiers["label"][0]: f.type for f in moved}
    assert keys["odd key"] == "protease_cle", keys["odd key"]
    print(f"  {len(moved)}/3 features transferred across {len(spans)} span(s), "
          f"coordinates verified, illegal key normalised to "
          f"{keys['odd key']!r}")


def test_insert_with_its_own_stop_codon():
    """A gene ordered with its own stop is not a frameshift.

    The vector puts its stop after a C-terminal tag; the ordered gene
    carries one of its own, so translation ends inside the insert and the
    tag is never made. The gap between the two stops is whatever the
    design makes it — here 41 bp, which is not a multiple of three — and
    reading that as a frameshift is both wrong and alarming.
    """
    from app.processing import process_construct
    from tests.build_fixtures import (
        HIS_SUMO_TEV, PAYLOAD_PROTEIN, back_translate, build_ctag_fixture,
    )

    anchor = ("ATG" + back_translate(HIS_SUMO_TEV)[3:])[:30]
    TEV = [{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]

    for tag_length, multiple in ((34, False), (35, True)):
        vector, insert, expected, end_anchor, offset = build_ctag_fixture(tag_length)
        result = golden_gate(vector, insert, "BsaI")
        assert result.sequence == expected
        assert (offset % 3 == 0) is multiple

        span = result.insert_spans[0]
        translated = process_construct(
            result.sequence, anchor, TEV, circular=True,
            orf_end_anchor=end_anchor, insert_span=span)

        assert not translated.warnings, (
            f"a gene with its own stop codon {offset} bp before the "
            f"vector's should not warn: {translated.warnings}")
        assert any("carries its own stop codon" in n for n in translated.notes), (
            f"it should be reported as what it is: {translated.notes}")
        assert "not part of this protein" in " ".join(translated.notes)

        # and the protein really is the gene, ending where the insert says
        assert translated.mature_protein == PAYLOAD_PROTEIN, (
            "the protein should be exactly the ordered gene after TEV")
        assert "HHHHHH" not in translated.full_protein[-20:], (
            "the vector's C-terminal tag must not appear in the protein")

    print("  41 bp and 42 bp gaps both read as the insert's own stop, "
          "with no frameshift claimed")


def test_premature_stop_is_still_caught():
    """Dropping bases inside the gene is still a frameshift, and says so."""
    from app.processing import process_construct
    from tests.build_fixtures import (
        END_ANCHOR_GG, HIS_SUMO_TEV, back_translate, build_golden_gate_fixture,
    )

    vector, insert, _ = build_golden_gate_fixture()
    shifted = insert[:60] + insert[80:]          # 20 bp out of the payload
    anchor = ("ATG" + back_translate(HIS_SUMO_TEV)[3:])[:30]
    result = golden_gate(vector, shifted, "BsaI")
    translated = process_construct(
        result.sequence, anchor, [], circular=True,
        orf_end_anchor=END_ANCHOR_GG, insert_span=result.insert_spans[0])

    joined = " ".join(translated.warnings)
    assert translated.warnings, "a frameshifted junction must still warn"
    assert "out of frame" in joined, joined
    assert "before its 3' end" in joined, (
        "it should say how far from the end the stop is, so a stop at the "
        "very end can be told from one in the middle of the gene")
    print(f"  still caught: {joined[:90]}…")


def test_real_gibson_construct_with_its_own_stop():
    """A real construct from the lab, rebuilt from its own files.

    A real construct from the lab, assembled by Gibson. The ordered gene
    ends with a Strep tag and its own stop codon, and because Gibson's
    insert span excludes the homology arms, the junction falls *inside*
    that stop codon — two of its bases are in the insert and the third is
    not. The distance from the stop to the end of the insert is therefore
    minus one, and taking it modulo the plasmid length reported the stop
    as "5697 bp before its 3' end" on a 5698 bp plasmid, with a
    frameshift to go with it.
    """
    from Bio import SeqIO

    from app.processing import process_construct
    from tests import lab_fixtures

    if not lab_fixtures.have("lab-construct.gb", "lab-vector.gb"):
        lab_fixtures.skipped("the real Gibson construct",
                             "lab-construct.gb", "lab-vector.gb")
        return

    here = Path(__file__).resolve().parent
    expected = str(SeqIO.read(here / "lab-construct.gb", "genbank").seq).upper()
    vector_gb = (here / "lab-vector.gb").read_text()
    vector = str(SeqIO.read(here / "lab-vector.gb", "genbank").seq).upper()

    # the arms its own COMMENT records: 41 nt at the 5' end, 45 at the 3'
    insert = expected[2676 - 41:3070 + 45]

    result = gibson(vector, insert)
    assert result.sequence == expected, (
        f"rebuilt {len(result.sequence)} bp, file has {len(expected)} bp")

    span = result.insert_spans[0]
    anchor = expected[2606:2606 + 30]
    end_anchor = expected[3098:3098 + 25]
    TEV = [{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]
    translated = process_construct(result.sequence, anchor, TEV, circular=True,
                                   orf_end_anchor=end_anchor, insert_span=span)

    assert not translated.warnings, (
        f"this construct is fine and must not warn: {translated.warnings}")
    assert any("carries its own stop codon" in n for n in translated.notes), (
        translated.notes)
    assert translated.full_protein.endswith("WSHPQFEK"), (
        "the insert's own Strep tag ends the protein")
    assert "HHHHHH" not in translated.full_protein[-20:], (
        "the vector's C-terminal His tag is downstream of the insert's "
        "stop and must not be translated")
    print(f"  {len(expected)} bp rebuilt exactly; the stop straddles the "
          f"junction and is read as the insert's own")


def test_initiator_methionine():
    """The host takes the initiator Met off when the second residue is small.

    Frottin et al., Mol. Cell. Proteomics 5 (2006) 2336: methionine
    aminopeptidase cleaves when the penultimate residue is one of
    A, C, G, P, S, T, V, and not otherwise. It is worth 131 Da on the
    mass, which is the whole reason to get it right.
    """
    from app.processing import met_excision

    for second in "ACGPSTV":
        excised, note = met_excision("M" + second + "KLWQRE")
        assert excised, f"{second} should allow cleavage"
        assert "aminopeptidase" in note

    for second in "DEFHIKLMNQRWY":
        excised, note = met_excision("M" + second + "KLWQRE")
        assert not excised, f"{second} should block cleavage"
        assert "stays on" in note, note

    # the two that are reported as incomplete say so rather than
    # pretending the whole population is cleaved
    for second, share in (("T", "69%"), ("V", "64%")):
        assert share in met_excision("M" + second + "KLWQRE")[1]

    # nothing to say
    assert met_excision("") == (False, "")
    assert met_excision("SKVLA") == (False, ""), "no initiator Met"
    assert met_excision("M") == (False, ""), "one residue is not a protein"

    print("  7 cleaved, 13 kept, and the partial ones say so")


def test_met_excision_is_reported_not_applied():
    """The sequences stay as the gene and the proteases leave them.

    The excision is a prediction about which species dominates, not a
    step anybody performs, and it is worth 131 Da and nothing else. So it
    rides along with the mass instead of silently shortening every
    sequence on the page — which would also leave the translated protein
    disagreeing with the gene it was translated from.
    """
    from tests.build_fixtures import build_golden_gate_fixture, END_ANCHOR_GG
    from app.processing import process_construct
    from app.assembly import golden_gate
    from app.protparam import analyse

    vector, insert, _ = build_golden_gate_fixture()
    built = golden_gate(vector, insert, "BsaI")
    TEV = [{"name": "TEV", "motif": "ENLY[FY]Q", "cut_after": 6,
            "terminus": "N", "required": True}]
    out = process_construct(built.sequence,
                            "ATGGGTTCTTCTCACCACCACCACCACCAC", TEV,
                            circular=True, orf_end_anchor=END_ANCHOR_GG)

    assert out.full_protein.startswith("M"), (
        "the translated protein is what the gene says, Met and all")
    assert "Met" not in [s.name for s in out.steps], (
        f"no excision step: {[s.name for s in out.steps]}")

    props = analyse(out.full_protein)
    assert props.mw_met_removed is not None, (
        "the His tag starts MG, so the host takes the Met off")
    delta = props.mw - props.mw_met_removed
    assert 131.0 < delta < 131.4, delta
    assert 131.0 < props.mw_monoisotopic - props.mw_monoisotopic_met_removed \
        < 131.1
    assert "aminopeptidase" in props.met_note

    # and nothing else is quietly recomputed from a different sequence
    cut = analyse(out.full_protein[1:])
    assert props.ext_reduced == cut.ext_reduced, "Met does not absorb at 280"
    assert abs(props.charge_at_ph7 - cut.charge_at_ph7) < 0.01

    print(f"  sequences untouched; {delta:.2f} Da reported beside the mass")


def test_same_protein_is_the_insert_not_the_scar():
    """What "the same protein as" groups on.

    The ordered fragment, translated, with everything the vector
    contributes stripped off. Two backbones whose cleavages leave
    different scars — GSHM after thrombin, G after TEV — hold the same
    protein by any useful definition, and grouping on the mature protein
    would put them in different groups.
    """
    from app.processing import process_construct
    from app.assembly import golden_gate
    from app.service import insert_encoded_protein
    from tests.build_fixtures import build_golden_gate_fixture, END_ANCHOR_GG

    vector, insert, _ = build_golden_gate_fixture()
    built = golden_gate(vector, insert, "BsaI")
    anchor = "ATGGGTTCTTCTCACCACCACCACCACCAC"

    def run(cut_after):
        recipe = [{"name": "TEV", "motif": "ENLY[FY]Q",
                   "cut_after": cut_after, "terminus": "N",
                   "required": True}]
        out = process_construct(built.sequence, anchor, recipe, circular=True,
                                orf_end_anchor=END_ANCHOR_GG)
        return out, insert_encoded_protein(built.sequence, out,
                                           built.insert_span)

    clean, from_insert = run(6)        # TEV, leaves nothing
    scarred, scarred_insert = run(4)   # cut earlier, leaves a two-residue scar

    assert clean.mature_protein != scarred.mature_protein, (
        "the two backbones must differ, or this proves nothing")
    assert len(scarred.mature_protein) == len(clean.mature_protein) + 2
    assert from_insert == scarred_insert, (
        f"{from_insert[:20]} vs {scarred_insert[:20]}")
    assert from_insert and from_insert in clean.mature_protein

    # and the vector's own leader is not in it
    assert not from_insert.startswith("MGSSHHHHHH")
    assert "HHHHHH" not in from_insert

    # nothing to go on: an uploaded plasmid has no insert span
    assert insert_encoded_protein(built.sequence, clean, None) == ""
    assert insert_encoded_protein(built.sequence, None,
                                  built.insert_span) == ""
    print(f"  {len(from_insert)} aa from the insert, the same in both "
          f"backbones ({len(clean.mature_protein)} and "
          f"{len(scarred.mature_protein)} aa mature)")


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for fn in tests:
        print(f"{fn.__name__}:")
        try:
            fn()
        except Exception as exc:  # noqa: BLE001
            failed += 1
            print(f"  FAILED: {type(exc).__name__}: {exc}")
    print()
    print(f"{len(tests) - failed}/{len(tests)} passed")
    sys.exit(1 if failed else 0)

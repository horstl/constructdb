"""GenBank import for vectors and annotated GenBank export for constructs.

Vector features are carried over to the product by mapping their
coordinates through the backbone spans returned by the assembly engine. A
feature that falls partly outside the retained backbone is dropped rather
than truncated, because a half-transferred feature is worse than none.
"""

from __future__ import annotations

import datetime as dt
import io
import re

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from .assembly import AssemblyResult


def parse_vector_genbank(text: str) -> dict:
    """Read a GenBank file exported from Benchling or SnapGene."""
    handle = io.StringIO(text)
    try:
        record = next(SeqIO.parse(handle, "genbank"))
    except StopIteration:
        raise ValueError("The file contains no GenBank record.") from None

    topology = record.annotations.get("topology", "").lower()
    return {
        "name": record.name or record.id or "unnamed",
        "sequence": str(record.seq).upper(),
        "is_circular": 0 if topology == "linear" else 1,
        "description": record.description or "",
        "genbank": text,
        "n_features": len(record.features),
    }


def _vector_features(vector_genbank: str) -> list[SeqFeature]:
    if not vector_genbank.strip():
        return []
    try:
        record = next(SeqIO.parse(io.StringIO(vector_genbank), "genbank"))
    except (StopIteration, ValueError):
        return []
    return [f for f in record.features if f.type != "source"]


def _safe_key(feature_type: str) -> str:
    """Return a feature key that is legal in a GenBank file.

    Editors are not strict about this. ApE, for example, writes keys with
    spaces and an ellipsis where it has truncated a long name, such as
    "protease cle..." for a protease cleavage site. A key like that makes
    the exported file invalid, and strict parsers reject the whole record,
    so it is normalised here and the original is kept as a note.
    """
    key = re.sub(r"[^A-Za-z0-9_-]", "_", feature_type.strip())
    key = re.sub(r"_+", "_", key).strip("_")[:15]
    return key or "misc_feature"


def _transfer(features: list[SeqFeature], result: AssemblyResult,
              vector_length: int) -> list[SeqFeature]:
    """Map vector features into product coordinates.

    A feature is only carried over when it lies wholly inside one retained
    backbone span. One that straddles a junction is dropped rather than
    truncated, because a feature silently shortened to fit is worse than
    an absent one.
    """
    out: list[SeqFeature] = []
    for feat in features:
        try:
            v_start = int(feat.location.start)
            v_end = int(feat.location.end)
        except TypeError:
            continue
        if v_end <= v_start:
            continue

        for prod_start, vec_start, length in result.backbone_spans:
            vec_end = vec_start + length
            if v_start >= vec_start and v_end <= vec_end:
                shift = prod_start - vec_start
                qualifiers = dict(feat.qualifiers)
                key = _safe_key(feat.type)
                if key != feat.type:
                    notes = list(qualifiers.get("note", []))
                    notes.append(f"original feature key: {feat.type}")
                    qualifiers["note"] = notes
                new = SeqFeature(
                    FeatureLocation(v_start + shift, v_end + shift,
                                    strand=feat.location.strand),
                    type=key,
                    qualifiers=qualifiers,
                )
                out.append(new)
                break
    return out


def _provenance(construct, result: AssemblyResult, vector) -> str:
    if result.method == "uploaded":
        backbone = getattr(construct, "backbone", None)
        return (f"{backbone.name}, uploaded plasmid" if backbone
                else "uploaded plasmid")
    return f"{vector.name}, {result.method}"


def build_record(construct, result: AssemblyResult, translation,
                 vector, source_genbank: str | None = None,
                 cassettes=None) -> SeqRecord:
    """Assemble an annotated SeqRecord for a finished construct.

    `source_genbank` is the annotated file the features are carried over
    from. It defaults to the vector's, which is right for an assembly; a
    plasmid uploaded whole passes its own file instead, since it has no
    vector of its own.

    `cassettes` is a list of (translation, label) for a plasmid that
    carries more than one gene, so that both reading frames are annotated
    and the map shows which is which. It defaults to the single
    `translation` given.
    """
    seq = result.sequence
    record = SeqRecord(
        Seq(seq),
        id=construct.identifier,
        name=re.sub(r"[^A-Za-z0-9_]", "_", construct.identifier)[:16],
        # "[pGG08, golden_gate]", or just "[uploaded plasmid]" for one that
        # was not assembled here and has no vector of its own
        description=f"{construct.name or construct.identifier} "
                    f"[{_provenance(construct, result, vector)}]",
    )
    record.annotations.update({
        "molecule_type": "DNA",
        "topology": "circular",
        "data_file_division": "SYN",
        "date": dt.date.today().strftime("%d-%b-%Y").upper(),
        "accessions": [construct.identifier],
        "keywords": [_provenance(construct, result, vector)],
        "comment": "Assembled in silico by ConstructDB. "
                   + " ".join(result.notes),
    })

    record.features.append(
        SeqFeature(FeatureLocation(0, len(seq)), type="source",
                   qualifiers={"organism": ["synthetic DNA construct"],
                               "mol_type": ["other DNA"]})
    )

    features_from = (vector.genbank if source_genbank is None
                     else source_genbank)
    record.features.extend(_transfer(_vector_features(features_from),
                                     result, len(vector.sequence)))

    spans = result.insert_spans or []
    for index, (start, end) in enumerate(spans, start=1):
        # labelled with the construct's own name, so the new piece is
        # identifiable in the map rather than being a generic "insert"
        suffix = "" if len(spans) == 1 else f" insert {index}"
        qualifiers = {
            "label": [(construct.name or construct.identifier) + suffix],
            "note": [f"{construct.identifier}: sequence added to this "
                     "construct, homology arms excluded"],
        }
        if end <= len(seq):
            location = FeatureLocation(start, end)
        else:
            # the insert runs across the origin, which a GenBank file
            # expresses as a join rather than an out-of-range end
            location = CompoundLocation([
                FeatureLocation(start, len(seq)),
                FeatureLocation(0, end - len(seq)),
            ])
        record.features.append(
            SeqFeature(location, type="misc_feature", qualifiers=qualifiers)
        )

    entries = cassettes if cassettes is not None else [(translation, "")]
    for translated, label in entries:
        _annotate_cassette(record, construct, seq, translated, label)

    return record


def _annotate_cassette(record, construct, seq, translation, label) -> None:
    """Mark one cassette's reading frame and mature peptide on the map."""
    if translation is None or not translation.cds:
        return

    base = construct.name or construct.identifier
    named = f"{base} {label}".strip() if label else base

    cstart = translation.cds_start
    cend = cstart + len(translation.cds)
    if cend <= len(seq):
        loc = FeatureLocation(cstart, cend, strand=1)
    else:  # the ORF crosses the origin
        loc = FeatureLocation(cstart, len(seq), strand=1)
    record.features.append(
        SeqFeature(loc, type="CDS", qualifiers={
            "label": [f"{named} (expressed)"],
            "translation": [translation.full_protein],
            "codon_start": ["1"],
            "product": [named],
            "note": [f"{construct.identifier}, as translated before "
                     "processing"],
        })
    )

    # mark the mature protein, counting back from the full fusion
    if translation.mature_protein and \
            translation.mature_protein != translation.full_protein:
        offset = translation.full_protein.find(translation.mature_protein)
        if offset >= 0:
            m_start = cstart + offset * 3
            m_end = m_start + len(translation.mature_protein) * 3
            if m_end <= len(seq):
                record.features.append(
                    SeqFeature(FeatureLocation(m_start, m_end, strand=1),
                               type="mat_peptide", qualifiers={
                                   "label": [f"{named} (mature)"],
                                   "product": [named],
                                   "note": ["after " + ", ".join(
                                       s.name for s in translation.steps)],
                               })
                )


def build_vector_record(vector) -> SeqRecord:
    """A GenBank record for an empty vector.

    Only used when the vector was typed in rather than imported: if its
    own file is stored, that file is handed back untouched instead, since
    it carries annotations no reconstruction could recover.

    What can be written down is where this installation believes the
    cassette is, which is the part a map of the empty plasmid is actually
    wanted for — the anchors are the only thing that decides what a
    construct built here will translate to.
    """
    seq = (vector.sequence or "").upper()
    record = SeqRecord(
        Seq(seq),
        id=vector.name[:16] or "vector",
        name=re.sub(r"[^A-Za-z0-9_]", "_", vector.name)[:16] or "vector",
        description=f"{vector.name}, empty vector",
        annotations={
            "molecule_type": "ds-DNA",
            "topology": "circular" if vector.is_circular else "linear",
            "date": dt.date.today().strftime("%d-%b-%Y").upper(),
            "accessions": [],
            "comment": "\n".join(filter(None, [
                f"Empty vector {vector.name} from the construct database.",
                f"Cloning method: {vector.method}.",
                f"Host: {vector.host}." if vector.host else "",
                f"Resistance: {vector.resistance}." if vector.resistance else "",
                f"Tag: {vector.tag_description}." if vector.tag_description else "",
                "No GenBank file was imported for this vector, so this map "
                "was reconstructed from the stored sequence and carries "
                "only the cassette anchors.",
            ])),
        },
    )
    record.features.append(SeqFeature(
        FeatureLocation(0, len(seq)), type="source",
        qualifiers={"mol_type": ["other DNA"], "note": [vector.name]}))

    # The anchors, each where it actually occurs. A site whose anchor is
    # not in the sequence is skipped rather than guessed at.
    for site in (vector.sites or []):
        for anchor, kind, label in (
            (site.orf_anchor, "CDS", f"{site.label or 'cassette'} start anchor"),
            (site.orf_end_anchor, "misc_feature",
             f"{site.label or 'cassette'} end anchor"),
        ):
            if not anchor:
                continue
            at = seq.find(anchor.upper())
            if at < 0:
                continue
            record.features.append(SeqFeature(
                FeatureLocation(at, at + len(anchor)), type=kind,
                qualifiers={"label": [label], "note": [
                    f"anchor for {site.enzyme or vector.method}"]}))
    return record


def to_genbank(record: SeqRecord) -> str:
    out = io.StringIO()
    SeqIO.write(record, out, "genbank")
    return out.getvalue()


def to_fasta(header: str, sequence: str, width: int = 70) -> str:
    body = "\n".join(sequence[i:i + width] for i in range(0, len(sequence), width))
    return f">{header}\n{body}\n"

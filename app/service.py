"""The one place where a construct is built from its inputs.

Every derived value on a construct is produced here and nowhere else, so
that a construct can always be rebuilt from its insert sequence and its
vector. Nothing derived is ever accepted from a form.
"""

from __future__ import annotations

from sqlalchemy import select
from sqlalchemy.orm import Session

from . import genbank_io, protparam
from .assembly import (AssemblyError, AssemblyResult, assemble,
                       clean_sequence, fragment_sequences, revcomp)
from .models import (Cassette, Construct, Design, Project, Vector,
                     protein_hash)
from .processing import (
    TranslationResult, apply_processing, flag_internal_sites,
    orf_candidates, process_construct, translate_at,
)


class BuildResult:
    def __init__(self, ok: bool, messages: list[str]):
        self.ok = ok
        self.messages = messages


def rebuild(construct: Construct, session: Session) -> BuildResult:
    """Recompute everything derived on a construct. Never raises."""
    if construct.source == "plasmid":
        return _rebuild_plasmid(construct, session)
    return _rebuild_assembly(construct, session)


def _rebuild_plasmid(construct: Construct, session: Session) -> BuildResult:
    """Derive everything for a plasmid that was uploaded whole.

    The plasmid sequence is the input rather than an output here, so there
    is no assembly step; everything else, from the translation onwards, is
    the same as for an assembled construct, which is the point.
    """
    notes: list[str] = []
    messages: list[str] = []

    sequence = construct.assembled_sequence or ""
    if not sequence:
        return _fail(construct, ["No plasmid sequence is stored for this "
                                 "construct."])

    construct.cds = ""
    construct.full_protein = ""
    construct.mature_protein = ""
    construct.properties_json = {}
    construct.processing_json = {}

    if construct.orf_start is None:
        messages.append(
            "No expression cassette has been chosen yet. Pick the reading "
            "frame below and save, and the protein and its properties follow."
        )
        construct.status = "warning"
        construct.messages_json = {"messages": messages, "notes": notes}
        return BuildResult(True, messages)

    # Say which annotation the reading frame came from. On a plasmid with
    # a dozen CDS features, knowing it took the gene of interest rather
    # than lacI is the difference between trusting the protein and having
    # to check it by hand.
    backbone = construct.backbone
    if backbone is not None and backbone.sequence:
        found, total = backbone_match(backbone.sequence, sequence,
                                      bool(construct.is_circular))
        if total and found >= max(total - 2, 1):
            notes.append(
                f"The backbone matches {backbone.name}: {found} of {total} "
                "probes taken from that vector are present in this plasmid.")
        elif total:
            messages.append(
                f"This plasmid does not look like {backbone.name}: only "
                f"{found} of {total} probes taken from that vector are "
                "present. Check the backbone it is filed under.")

    candidates = orf_candidates(sequence, construct.plasmid_genbank or "",
                                bool(construct.is_circular))
    chosen = next(
        (o for o in candidates
         if o.start == construct.orf_start
         and o.strand == construct.orf_strand), None)
    if chosen is not None and chosen.label:
        notes.append(
            f"The reading frame is the CDS annotated as {chosen.label} in "
            "the uploaded file.")
    elif chosen is not None:
        notes.append(
            f"The reading frame was detected, not annotated: the "
            f"{chosen.length_aa} aa open reading frame at "
            f"{construct.orf_start + 1}.")

    circular = bool(construct.is_circular)
    cds, full, warnings = translate_at(sequence, construct.orf_start,
                                       construct.orf_strand, circular)
    construct.cds = cds
    construct.full_protein = full
    messages.extend(warnings)

    recipe = construct.recipe
    mature, steps, more = apply_processing(full, recipe)
    construct.mature_protein = mature
    messages.extend(more)

    # If this frame is giving trouble and a different one now looks more
    # like the expression cassette, say so. A construct entered before the
    # ranking was fixed keeps whatever frame it was given, and the warnings
    # alone do not tell anyone what to do about it.
    if messages and candidates and chosen is not candidates[0]:
        best = candidates[0]
        named = (f"The CDS annotated as {best.label}" if best.label
                 else f"The {best.length_aa} aa reading frame")
        messages.append(
            f"{named} at {best.start + 1}"
            f"{' on the reverse strand' if best.strand == -1 else ''} "
            f"looks more like the expression cassette than the one in use. "
            "Pick it under Expression cassette below if this one is wrong.")

    internal = flag_internal_sites(mature, recipe)
    construct.processing_json = {
        "steps": [{"name": s.name, "position": s.position, "note": s.note,
                   "terminus": s.terminus, "removed": s.removed,
                   "length": len(s.product)} for s in steps],
        "internal_sites": [{"protease": n, "residue": p} for n, p in internal],
    }
    if internal:
        listed = ", ".join(f"{n} at residue {p}" for n, p in internal)
        messages.append(
            f"Unintended protease site(s) inside the mature protein: {listed}. "
            "Tag removal will also cut here."
        )

    props: dict = {}
    for label, seq in (("full", full), ("mature", mature)):
        if seq:
            try:
                props[label] = protparam.analyse(seq).as_dict()
            except ValueError as exc:
                messages.append(f"Properties for the {label} protein: {exc}")
    construct.properties_json = props

    _link_design(construct, session, mature, construct.name or "")

    construct.status = "warning" if messages else "ok"
    construct.messages_json = {"messages": messages, "notes": notes}
    return BuildResult(True, messages)


def _rebuild_assembly(construct: Construct, session: Session) -> BuildResult:
    vector = construct.vector
    notes: list[str] = []
    messages: list[str] = []

    _clear_derived(construct)

    try:
        filled = _filled_sites(construct)
    except AssemblyError as exc:
        return _fail(construct, [str(exc)])

    if not filled:
        return _fail(construct, ["No insert sequence to assemble."])

    enzymes = list(dict.fromkeys(site.enzyme for site, _, _ in filled))
    try:
        # One list of fragments per site, so the engine knows which
        # pieces belong together even when their overhangs would allow
        # another arrangement.
        result = assemble(vector.sequence, [frags for _, frags, _ in filled],
                          vector.method, enzymes)
    except AssemblyError as exc:
        return _fail(construct, [f"Assembly failed: {exc}"])

    construct.assembled_sequence = result.sequence
    notes.extend(result.notes)
    messages.extend(result.warnings)

    circular = bool(vector.is_circular)
    for index, (site, fragments, row) in enumerate(filled):
        # Downstream wants "the insert" for messages and for the anchor
        # check. With several fragments there is no single ordered piece,
        # so they are concatenated for that purpose only -- never for
        # assembly, which goes by overhangs above.
        insert = "".join(fragments)
        span = (result.insert_spans[index]
                if index < len(result.insert_spans) else None)
        where = "" if len(filled) == 1 else f"{site.label}: "
        translation = _translate_cassette(
            construct, row, site, result.sequence, insert, circular,
            messages, notes, where, span)
        _store_cassette(construct, row, site, translation, session,
                        messages, where, notes,
                        insert_encoded_protein(result.sequence, translation,
                                               span, circular))
        if translation is not None and span is not None:
            _check_insert_is_expressed(
                result.sequence, span, translation, messages, where)

    # Informational notes never change the status: a status that every
    # Gibson assembly trips would tell nobody anything.
    construct.status = "warning" if messages else "ok"
    construct.messages_json = {"messages": messages, "notes": notes}
    return BuildResult(True, messages)


def backbone_match(vector_sequence: str, plasmid: str, circular: bool = True,
                   probes: int = 8, probe_length: int = 60) -> tuple[int, int]:
    """How much of a vector can be found in an uploaded plasmid.

    Saying "this plasmid is pGG08" and being wrong is worse than not
    saying it at all, so the claim is checked rather than taken on trust.
    Short probes are taken from around the vector and looked for in the
    plasmid, on both strands and across the origin: a plasmid that really
    is that backbone matches nearly all of them wherever its numbering
    starts, and one that is not matches almost none. A probe or two will
    always miss, because the cassette is exactly the part that differs.
    """
    vector_sequence = (vector_sequence or "").upper()
    plasmid = (plasmid or "").upper()
    if len(vector_sequence) < probe_length or not plasmid:
        return 0, 0

    haystack = (plasmid + plasmid) if circular else plasmid
    both = haystack + "\n" + revcomp(haystack)

    step = max(1, (len(vector_sequence) - probe_length) // max(probes - 1, 1))
    found = total = 0
    for index in range(probes):
        at = min(index * step, len(vector_sequence) - probe_length)
        probe = vector_sequence[at:at + probe_length]
        if set(probe) - set("ACGT"):
            continue
        total += 1
        if probe in both:
            found += 1
    return found, total


def _filled_sites(construct: Construct) -> list[tuple[object, list, object]]:
    """The cloning sites that have an insert, with the fragments for each.

    A one-pot reaction only uses the enzymes of the cassettes actually
    being filled: leave the second site empty and its stuffer stays where
    it is, which is a perfectly good way to use a two-site vector.

    One site can be filled by more than one fragment. A cassette built
    from a promoter, a gene and a terminator is three ordered pieces that
    join each other before the ends meet the backbone, and it is still
    one cassette making one protein -- so what is returned per site is a
    list of fragments, not a sequence, and everything downstream still
    sees one cassette per site.
    """
    sites = construct.vector.sites
    filled: list[tuple[object, list, object]] = []
    if construct.insert_sequence.strip():
        filled.append(
            (sites[0], fragment_sequences(construct.insert_sequence), None))
    for extra in construct.extra_cassettes:
        if not extra.insert_sequence.strip():
            continue
        site = next((s for s in sites if s.position == extra.position),
                    sites[0])
        filled.append((site, fragment_sequences(extra.insert_sequence),
                       extra))
    return [(site, frags, row) for site, frags, row in filled if frags]


def _clear_derived(construct: Construct) -> None:
    construct.assembled_sequence = ""
    construct.cds = ""
    construct.full_protein = ""
    construct.mature_protein = ""
    construct.properties_json = {}
    construct.processing_json = {}
    for extra in construct.extra_cassettes:
        extra.cds = ""
        extra.full_protein = ""
        extra.mature_protein = ""
        extra.properties_json = {}
        extra.processing_json = {}


def _translate_cassette(construct, row, site, sequence, insert, circular,
                        messages, notes, where, span=None):
    """Find and translate one cassette's reading frame."""
    chosen = row.orf_start if row is not None else construct.orf_start
    strand = row.orf_strand if row is not None else construct.orf_strand

    if chosen is not None:
        # A reading frame chosen by hand overrides the site's anchor. It
        # is how a design the anchor cannot resolve gets dealt with: an
        # insert that carries its own tag and start codon leaves two
        # cassettes in the product, and no anchor can be unique then.
        cds, full, warnings = translate_at(sequence, chosen, strand, circular)
        mature, steps, more = apply_processing(full, site.processing)
        notes.append(
            f"{where}the reading frame was chosen by hand rather than found "
            "with this vector's anchor.")
        return TranslationResult(
            cds=cds, cds_start=chosen, full_protein=full,
            mature_protein=mature, steps=steps, warnings=warnings + more,
            internal_sites=flag_internal_sites(mature, site.processing),
        )

    try:
        return process_construct(
            sequence, site.orf_anchor, site.processing, circular=circular,
            orf_end_anchor=site.orf_end_anchor, insert_span=span)
    except AssemblyError as exc:
        messages.append(f"{where}translation failed: {exc}")
        # The commonest reason the anchor stops being unique is that the
        # insert carries its own copy of the vector's leader, which says
        # something specific about the design and is worth spelling out
        # rather than leaving as advice to lengthen the anchor.
        anchor = (site.orf_anchor or "").upper()
        if anchor and "occurs" in str(exc) and anchor in insert:
            messages.append(
                "The insert itself contains the vector's cassette leader "
                f"({anchor[:24]}…), which is why the anchor is no longer "
                "unique. Either the ordered fragment carries its own tag and "
                "start codon, in which case the vector should be one without "
                "a cassette, or the homology arms have placed it somewhere "
                "other than the cassette it was meant to replace. Check where "
                "the arms match in the vector."
            )
        return None


def _store_cassette(construct, row, site, translation, session, messages,
                    where, notes=None, insert_protein="") -> None:
    """Write a cassette's protein and properties to wherever it lives."""
    if translation is None:
        return
    target = row if row is not None else construct

    target.cds = translation.cds
    target.full_protein = translation.full_protein
    target.mature_protein = translation.mature_protein
    messages.extend(f"{where}{m}" if where else m
                    for m in translation.warnings)
    if notes is not None:
        notes.extend(f"{where}{n}" if where else n for n in translation.notes)

    steps = [{"name": s.name, "position": s.position, "note": s.note,
              "terminus": s.terminus, "removed": s.removed,
              "length": len(s.product)} for s in translation.steps]
    target.processing_json = {
        "steps": steps,
        "internal_sites": [{"protease": n, "residue": p}
                           for n, p in translation.internal_sites],
    }
    if translation.internal_sites:
        listed = ", ".join(f"{n} at residue {p}"
                           for n, p in translation.internal_sites)
        messages.append(
            f"{where}unintended protease site(s) inside the mature protein: "
            f"{listed}. Tag removal will also cut here.")

    props: dict = {}
    for label, seq in (("full", translation.full_protein),
                       ("mature", translation.mature_protein)):
        if seq:
            try:
                props[label] = protparam.analyse(seq).as_dict()
            except ValueError as exc:
                messages.append(
                    f"{where}properties for the {label} protein: {exc}")
    for step in translation.steps:
        if step.product and step.product != translation.mature_protein:
            try:
                props[f"after_{step.name}"] = protparam.analyse(
                    step.product).as_dict()
            except ValueError:
                pass
    target.properties_json = props

    # Two constructs are "the same protein" when the fragment that was
    # ordered encodes the same thing, whatever backbone it ended up in.
    # Grouping on the mature protein instead would separate the same gene
    # in two vectors whenever their cleavages leave different scars
    # (GSHM after thrombin, G after TEV), which is not a difference
    # anybody means by "the same protein".
    target.insert_protein = insert_protein or ""
    _link_design(target, session, insert_protein or translation.mature_protein,
                 construct.name or "")


def insert_encoded_protein(sequence: str, translation, insert_span,
                           circular: bool = True) -> str:
    """The part of the protein the ordered insert itself encodes.

    Everything the vector contributes is dropped: the tag, the leader,
    and the scar a cleavage leaves behind. What is left is what the
    synthesised fragment codes for, which is the thing that is the same
    across two backbones when the same gene is put into both.

    Worked out from coordinates rather than by comparing sequences. A
    codon belongs to the insert when its middle base lies inside the
    insert's span in the finished plasmid — the middle base, because the
    codons at each junction straddle the boundary, their overhang bases
    being shared between vector and insert, and the middle base is the
    one that settles which side a codon is really on.

    Returns "" when there is nothing to go on: an uploaded plasmid with
    no insert, a reading frame chosen by hand, or a reverse-strand
    cassette, where the caller falls back to the mature protein.
    """
    if translation is None or not insert_span:
        return ""
    protein = translation.full_protein
    start = translation.cds_start
    if not protein or start is None:
        return ""

    n = len(sequence)
    if not n:
        return ""
    low, high = insert_span
    inside_length = (high - low) % n or n

    def inside(position: int) -> bool:
        return ((position - low) % n) < inside_length

    first = last = None
    for index in range(len(protein)):
        middle = (start + index * 3 + 1) % n
        if inside(middle):
            first = index if first is None else first
            last = index
    if first is None:
        return ""
    # A contiguous run: a gene interrupted by vector sequence in the
    # middle of its own reading frame is not something to paper over.
    if last - first + 1 != sum(
            1 for index in range(first, last + 1)
            if inside((start + index * 3 + 1) % n)):
        return ""
    return protein[first:last + 1]


def _spans_overlap(a: tuple[int, int], b: tuple[int, int], n: int) -> bool:
    """Do two half-open intervals overlap on a circle of length n?"""
    def cells(span: tuple[int, int]) -> set[int]:
        start, end = span
        length = (end - start) % n or n
        return {(start + k) % n for k in range(length)}

    return bool(cells(a) & cells(b))


def _check_insert_is_expressed(sequence, insert_span, translation,
                               messages: list[str], where: str = "") -> None:
    """Warn when the ordered insert is not inside the expression cassette.

    An assembly can be perfectly valid and still put the insert somewhere
    the promoter will never reach: homology arms copied from the wrong part
    of the vector produce exactly this, and the result looks healthy
    because the vector's own cassette still translates. The protein on the
    page is then the vector's stuffer rather than anything that was
    ordered, which is the worst kind of wrong answer, so it is checked.
    """
    if translation is None or not translation.cds or not insert_span:
        return
    n = len(sequence)
    cds_span = (translation.cds_start % n,
                (translation.cds_start + len(translation.cds)) % n)
    if _spans_overlap(insert_span, cds_span, n):
        return

    messages.append(
        f"{where}the insert is not inside the expression cassette. The assembly "
        "worked, but the reading frame this vector expresses lies elsewhere "
        "in the product, so the protein shown below comes from the vector "
        "and not from the sequence that was ordered. For a Gibson assembly "
        "this usually means the homology arms were taken from the wrong part "
        "of the vector."
    )


def _fail(construct: Construct, messages: list[str]) -> BuildResult:
    construct.status = "error"
    construct.messages_json = {"messages": messages, "notes": []}
    return BuildResult(False, messages)


def _link_design(target, session: Session, protein: str,
                 label: str = "") -> None:
    """Attach a construct or a cassette to the Design for this protein.

    Both kinds of row carry a design, so the same protein in two
    backbones links up whether it sits in the first cassette of one
    construct and the second of another.
    """
    if not protein:
        target.design = None
        return

    digest = protein_hash(protein)
    design = session.scalar(select(Design).where(Design.protein_sha256 == digest))
    if design is None:
        design = Design(
            protein_sha256=digest,
            protein=protein,
            length=len(protein),
            label=label,
        )
        session.add(design)
    elif not design.label and label:
        design.label = label
    target.design = design


def dry_run(vector: Vector, insert_sequence: str) -> tuple[bool, str, int]:
    """Would this insert assemble into this vector, and how big would it be?

    For the batch preview: a whole order is checked before anything is
    written, so a file with one bad sequence in it can be fixed before it
    becomes eight constructs flagged as errors. It runs the same assembly
    the real thing does, so what the preview says is what will happen.
    """
    try:
        insert = clean_sequence(insert_sequence)
    except AssemblyError as exc:
        return False, str(exc), 0
    try:
        result = assemble(vector.sequence, insert, vector.method, vector.enzyme)
    except AssemblyError as exc:
        return False, str(exc), 0
    return True, "; ".join(result.warnings), len(result.sequence)


def create_constructs(session: Session, project: Project, vectors: list[Vector],
                      insert_sequence: str, name: str,
                      second_insert: str = "",
                      second_ordered: tuple[str, str, str] | None = None,
                      **fields) -> list[Construct]:
    """Create one construct per selected vector. Each gets its own identifier.

    `second_insert` fills a two-site vector's other cassette in the same
    reaction, which gives one plasmid carrying two proteins.
    """
    created: list[Construct] = []
    for vector in vectors:
        construct = Construct(
            identifier=project.next_identifier(),
            name=name,
            project=project,
            vector=vector,
            insert_sequence=insert_sequence,
            **fields,
        )
        session.add(construct)
        if second_insert.strip():
            set_cassette(construct, 2, second_insert, vector,
                         ordered=second_ordered)
        session.flush()
        rebuild(construct, session)
        created.append(construct)
    return created


def set_cassette(construct: Construct, position: int, insert: str,
                 vector: Vector | None = None,
                 ordered: tuple[str, str, str] | None = None) -> Cassette | None:
    """Put an insert in one of a construct's cassettes beyond the first.

    An empty insert removes the cassette, which is how a two-insert
    construct is corrected back to a single one.
    """
    vector = vector or construct.vector
    existing = next((c for c in construct.extra_cassettes
                     if c.position == position), None)
    if not insert.strip():
        if existing is not None:
            construct.extra_cassettes.remove(existing)
        return None

    site = next((s for s in vector.sites if s.position == position), None)
    if existing is None:
        # appending to the relationship is what attaches it; passing
        # construct= as well would add the same row twice
        existing = Cassette(position=position)
        construct.extra_cassettes.append(existing)
    existing.insert_sequence = insert.strip()
    existing.label = site.label if site else f"cassette {position}"
    existing.enzyme = site.enzyme if site else ""
    # (sequence, name, source) as ordered, recorded once at creation and
    # left alone by a correction, which is the point of keeping it apart
    # from insert_sequence
    if ordered is not None and not existing.ordered_sequence:
        existing.ordered_sequence, existing.ordered_name, \
            existing.ordered_source = ordered
    return existing


def genbank_for(construct: Construct) -> str:
    """The annotated GenBank for a construct, however it was created."""
    if construct.source == "plasmid":
        return _genbank_for_plasmid(construct)
    return _genbank_for_assembly(construct)


def _genbank_for_plasmid(construct: Construct) -> str:
    """Annotate a plasmid that was uploaded whole.

    There is no assembly to re-run here, so the features come from the file
    that was uploaded, carried over position for position, and the
    construct's own reading frame is annotated on top of them. The result
    has the same shape as an assembled construct's file, which is what both
    the download and the plasmid map expect; before this existed, both
    asked for a GenBank and got a 400.
    """
    sequence = construct.assembled_sequence
    if not sequence:
        raise AssemblyError("This construct has no plasmid sequence.")

    result = AssemblyResult(
        sequence=sequence,
        method="uploaded",
        notes=["Uploaded as a finished plasmid, not assembled here."],
        # the whole plasmid is one unbroken span of the uploaded file, so
        # every feature in it transfers unmoved
        backbone_spans=[(0, 0, len(sequence))],
    )

    translation = None
    if construct.orf_start is not None:
        cds, full, warnings = translate_at(
            sequence, construct.orf_start, construct.orf_strand,
            bool(construct.is_circular))
        mature, steps, _ = apply_processing(full, construct.recipe)
        translation = TranslationResult(
            cds=cds, cds_start=construct.orf_start, full_protein=full,
            mature_protein=mature, steps=steps, warnings=warnings,
        )

    record = genbank_io.build_record(
        construct, result, translation, construct.vector,
        source_genbank=construct.plasmid_genbank)
    return genbank_io.to_genbank(record)


def _genbank_for_assembly(construct: Construct) -> str:
    """Re-run the assembly purely to recover the spans needed for annotation.

    Every cassette is annotated, so a plasmid that carries two genes
    exports a map with both reading frames and both mature peptides marked
    and named.
    """
    vector = construct.vector
    filled = _filled_sites(construct)
    if not filled:
        raise AssemblyError("This construct has no insert sequence.")

    enzymes = list(dict.fromkeys(site.enzyme for site, _, _ in filled))
    result = assemble(vector.sequence, [seq for _, seq, _ in filled],
                      vector.method, enzymes)

    cassettes = []
    for site, _insert, row in filled:
        chosen = row.orf_start if row is not None else construct.orf_start
        strand = row.orf_strand if row is not None else construct.orf_strand
        translation = None
        if chosen is not None:
            # the same hand-chosen frame the construct page shows, so the
            # exported map carries the CDS that is actually expressed
            cds, full, warnings = translate_at(
                result.sequence, chosen, strand, bool(vector.is_circular))
            mature, steps, _ = apply_processing(full, site.processing)
            translation = TranslationResult(
                cds=cds, cds_start=chosen, full_protein=full,
                mature_protein=mature, steps=steps, warnings=warnings,
            )
        else:
            try:
                translation = process_construct(
                    result.sequence, site.orf_anchor, site.processing,
                    circular=bool(vector.is_circular),
                    orf_end_anchor=site.orf_end_anchor,
                )
            except AssemblyError:
                pass
        cassettes.append((translation, "" if len(filled) == 1 else site.label))

    record = genbank_io.build_record(
        construct, result, cassettes[0][0], vector, cassettes=cassettes)
    return genbank_io.to_genbank(record)

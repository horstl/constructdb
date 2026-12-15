"""In-silico assembly of Golden Gate and Gibson constructs.

Coordinate model
----------------
Everything is handled in top-strand coordinates. A Type IIS cut is
represented by the position at which its 5' overhang starts on the top
strand. A fragment then runs from the start of its own left overhang up to
(but excluding) the start of the next overhang, so that concatenating
fragments in the correct order reconstructs the assembled sequence exactly,
with every overhang appearing once.

Both assembly functions are deliberately strict: when more than one product
is consistent with the input they raise AssemblyError instead of picking
one. A silent wrong answer in a cloning database is far worse than a
refusal.
"""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass, field

from .enzymes import TypeIIS, get_enzyme

COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn",
                           "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")


class AssemblyError(Exception):
    """Raised when an assembly is impossible or ambiguous."""


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def clean_sequence(seq: str) -> str:
    """Strip whitespace, numbering and FASTA headers; uppercase."""
    lines = [ln for ln in seq.splitlines() if not ln.startswith(">")]
    joined = "".join(lines)
    out = re.sub(r"[^A-Za-z]", "", joined).upper()
    bad = set(out) - set("ACGTRYSWKMBDHVN")
    if bad:
        raise AssemblyError(
            f"Sequence contains non-DNA characters: {''.join(sorted(bad))}"
        )
    return out


def split_fragments(text: str) -> list[tuple[str, str]]:
    """Split pasted text into the fragments it holds, with their names.

    Three shapes, in the order they are tried:

      FASTA          one or more `>name` records
      blocks         sequences separated by a blank line
      one sequence   anything else, however it is wrapped

    Line-wrapped sequence is the ordinary case and must stay one
    fragment, which is why a blank line is the separator and a newline is
    not. Names come from the FASTA headers where there are any, because a
    synthesis order arrives as FASTA and the vendor's name for a fragment
    is the one worth keeping; otherwise they are numbered.

    Returns [] for text with no sequence in it.
    """
    lines = text.splitlines()
    records: list[tuple[str, list[str]]] = []

    if any(ln.startswith(">") for ln in lines):
        current: tuple[str, list[str]] | None = None
        for line in lines:
            if line.startswith(">"):
                current = (line[1:].strip(), [])
                records.append(current)
            elif current is not None:
                current[1].append(line)
            elif line.strip():
                # sequence before the first header: keep it rather than
                # dropping it silently
                current = ("", [line])
                records.append(current)
    else:
        block: list[str] = []
        for line in lines:
            if line.strip():
                block.append(line)
            elif block:
                records.append(("", block))
                block = []
        if block:
            records.append(("", block))

    out: list[tuple[str, str]] = []
    for index, (name, body) in enumerate(records, start=1):
        joined = "".join(body).strip()
        if not re.search(r"[A-Za-z]", joined):
            continue
        out.append((name or f"fragment {len(out) + 1}", joined))
    return out


def fragment_sequences(text: str) -> list[str]:
    """Just the sequences from `split_fragments`, cleaned."""
    return [clean_sequence(seq) for _, seq in split_fragments(text)]


@dataclass
class Fragment:
    """A double-stranded fragment with defined 5' overhangs at both ends."""

    seq: str  # includes its own left overhang, excludes the right one
    left_overhang: str
    right_overhang: str
    source: str = ""
    # Where this fragment begins in the sequence it was cut from. Needed to
    # map the parent's annotations into the assembled product, including
    # when the fragment wraps the origin of a circular parent.
    start: int | None = None

    # True when this is the reverse complement of the piece that came out
    # of the digest. The sequence is already flipped; the flag is kept so
    # annotations from the parent can be flipped with it.
    flipped: bool = False
    # Which source fragment this came from, so the two orientations of one
    # piece are never both used in the same product.
    token: int | None = None

    def __len__(self) -> int:
        return len(self.seq)

    def reversed(self) -> "Fragment":
        """The same molecule, read from the other strand.

        A fragment with overhangs A...B can ligate just as well as
        revcomp(B)...revcomp(A); nothing about the chemistry prefers the
        orientation it happened to be written in. `seq` carries its own
        left overhang and not its right one, so the flip is over
        `seq + right_overhang` -- the full duplex extent -- and the new
        right overhang is then trimmed off the end again.
        """
        whole = revcomp(self.seq + self.right_overhang)
        keep = len(whole) - len(self.left_overhang)
        return Fragment(
            seq=whole[:keep],
            left_overhang=revcomp(self.right_overhang),
            right_overhang=revcomp(self.left_overhang),
            source=self.source,
            start=self.start,
            flipped=not self.flipped,
            token=self.token,
        )


@dataclass
class AssemblyResult:
    sequence: str  # circular product, top strand
    method: str
    # Plain statements of fact about the assembly, always shown but never a
    # cause for concern: how long the homology arms were, how much vector
    # sequence a Gibson insertion replaces. Kept apart from warnings,
    # because a status that every Gibson construct trips is worthless.
    notes: list[str] = field(default_factory=list)
    # Things that may well be mistakes and deserve attention.
    warnings: list[str] = field(default_factory=list)
    # 0-based [start, end) intervals in the product, for annotation transfer.
    # One per insert, in the order the inserts were given, so a two-cassette
    # plasmid can say which stretch came from which fragment.
    insert_spans: list[tuple[int, int]] = field(default_factory=list)
    backbone_spans: list[tuple[int, int, int]] = field(default_factory=list)
    # each backbone span is (product_start, vector_start, length)

    @property
    def insert_span(self) -> tuple[int, int] | None:
        """The first insert's span, for the one-insert case."""
        return self.insert_spans[0] if self.insert_spans else None


# --------------------------------------------------------------------------
# Golden Gate
# --------------------------------------------------------------------------

def find_sites(seq: str, enzyme: TypeIIS, circular: bool) -> list[int]:
    """Return the top-strand overhang start position of every cut.

    Sites on both strands are found. A site whose cut would fall outside a
    linear sequence is ignored, as the enzyme cannot cut there productively.
    """
    search = seq + seq[: len(enzyme.recognition) + enzyme.bottom_offset] if circular else seq
    n = len(seq)
    cuts: list[int] = []

    rec = enzyme.recognition
    for m in re.finditer(f"(?={re.escape(rec)})", search):
        p = m.start()
        if p >= n:
            continue
        # forward orientation: cut downstream of the recognition site
        start = p + len(rec) + enzyme.top_offset
        if not circular and start + enzyme.overhang_length > n:
            continue
        cuts.append(start % n if circular else start)

    rec_rc = revcomp(rec)
    for m in re.finditer(f"(?={re.escape(rec_rc)})", search):
        q = m.start()
        if q >= n:
            continue
        # reverse orientation: cut upstream of the recognition site
        start = q - enzyme.top_offset - enzyme.overhang_length
        if not circular and start < 0:
            continue
        cuts.append(start % n if circular else start)

    return sorted(set(cuts))


def digest(seq: str, enzyme: TypeIIS, circular: bool) -> list[Fragment]:
    """Cut a sequence with one Type IIS enzyme."""
    return digest_many(seq, [enzyme], circular)


def digest_many(seq: str, enzymes: list[TypeIIS],
                circular: bool) -> list[Fragment]:
    """Cut a sequence with several Type IIS enzymes at once.

    One pot, so every enzyme present cuts wherever it can. Each cut
    carries its own overhang length, because the enzymes do not agree on
    one: BsaI leaves four bases and SapI leaves three, and a fragment
    released by both has an overhang of a different length at each end.

    For a linear sequence the two outermost pieces carry one blunt end
    each and are returned with an empty overhang on that side; they are
    normally discarded by the caller.
    """
    # (position of the overhang, its length, which enzyme made the cut)
    cuts: list[tuple[int, int, str]] = []
    for enzyme in enzymes:
        for position in find_sites(seq, enzyme, circular):
            cuts.append((position, enzyme.overhang_length, enzyme.name))
    if not cuts:
        return []

    # Two enzymes cutting at the same position is not a real arrangement;
    # keep one so the fragment list stays well formed.
    seen: dict[int, tuple[int, int, str]] = {}
    for cut in sorted(cuts):
        seen.setdefault(cut[0], cut)
    ordered = [seen[position] for position in sorted(seen)]

    frags: list[Fragment] = []
    if circular:
        for i, (start, ov, enzyme_name) in enumerate(ordered):
            end, end_ov, _ = ordered[(i + 1) % len(ordered)]
            piece = seq[start:end] if end > start else seq[start:] + seq[:end]
            right = (seq[end:end + end_ov] if end + end_ov <= len(seq)
                     else (seq[end:] + seq)[:end_ov])
            frags.append(Fragment(
                seq=piece, left_overhang=piece[:ov], right_overhang=right,
                source=enzyme_name, start=start))
    else:
        positions = [c[0] for c in ordered]
        boundaries = [0] + positions + [len(seq)]
        overhangs = {position: ov for position, ov, _ in ordered}
        for i in range(len(boundaries) - 1):
            start, end = boundaries[i], boundaries[i + 1]
            piece = seq[start:end]
            if not piece:
                continue
            left = piece[:overhangs[start]] if start in overhangs else ""
            right = (seq[end:end + overhangs[end]] if end in overhangs else "")
            frags.append(Fragment(seq=piece, left_overhang=left,
                                  right_overhang=right, start=start))

    return frags


def _as_groups(insert) -> list[list[str]]:
    """Normalise what the caller gave into one list of fragments per site.

    Three shapes are accepted, and they mean different things:

      "ACGT..."                    one fragment, one cassette
      ["ACGT...", "TTGC..."]       one fragment each into two cassettes
      [["ACGT...", "TTGC..."]]     two fragments chained into one cassette

    The middle shape is the pET-Duet case -- two genes, two enzymes, two
    sites in the backbone -- and the last is a multi-part assembly, where
    the fragments join each other before the backbone closes. Both at
    once is a list of lists with more than one group.
    """
    if isinstance(insert, str):
        return [[insert]]
    groups: list[list[str]] = []
    for entry in insert:
        if isinstance(entry, str):
            groups.append([entry])
        else:
            groups.append(list(entry))
    return [g for g in groups if any(f.strip() for f in g)]


def golden_gate(vector: str, insert, enzyme_name) -> AssemblyResult:
    """Assemble one or more fragments into one vector by Golden Gate.

    `insert` is a sequence, a list of them, or a list of lists -- see
    `_as_groups`. `enzyme_name` is one enzyme or a list; every enzyme
    named cuts everything, which is what happens in the tube.

    Each group fills one cloning site in the backbone, so the vector needs
    two cut sites per group however many fragments the group holds: a
    three-part cassette going into a singly-cut backbone still uses two
    sites, because the fragments join each other, not the vector. The
    overhangs decide the order, and nothing else does.

    Exactly one circular product using every fragment, free of every
    recognition site, must be possible; anything else is refused rather
    than guessed at.
    """
    groups = _as_groups(insert)
    names = [enzyme_name] if isinstance(enzyme_name, str) else list(enzyme_name)
    enzymes = [get_enzyme(n) for n in dict.fromkeys(names)]
    if not enzymes:
        raise AssemblyError("Golden Gate needs a Type IIS enzyme.")
    if not groups:
        raise AssemblyError("Golden Gate needs at least one insert.")

    vector = clean_sequence(vector)
    groups = [[clean_sequence(f) for f in g] for g in groups]
    label = ", ".join(e.name for e in enzymes)

    notes: list[str] = []
    warnings: list[str] = []
    counter = itertools.count()

    vec_frags = digest_many(vector, enzymes, circular=True)
    for fragment in vec_frags:
        fragment.token = next(counter)

    # Two sites per cassette, not per fragment: the fragments of one
    # cassette join each other and only the two ends meet the backbone.
    wanted = 2 * len(groups)
    if len(vec_frags) < wanted:
        raise AssemblyError(
            f"The vector is cut {len(vec_frags)} time(s) by {label}. "
            f"Filling {len(groups)} cloning site(s) needs {wanted} cut "
            "sites, two for each.")
    if len(vec_frags) > wanted:
        warnings.append(
            f"The vector carries {len(vec_frags)} {label} sites, not "
            f"{wanted}; the backbone was chosen as the unique arrangement "
            "that gives a clean product.")

    # Each fragment must come out of the digest as exactly one piece with
    # an overhang at both ends. More than one means it has an internal
    # site of an enzyme in the reaction, which in one pot is fatal and is
    # the first thing to check when an assembly will not go.
    pieces: list[Fragment] = []
    owner: dict[int, int] = {}          # token -> which group
    for group_index, group in enumerate(groups):
        for index, sequence in enumerate(group, start=1):
            if len(groups) == 1 and len(group) == 1:
                which = "the insert"
            elif len(group) == 1:
                which = f"insert {group_index + 1}"
            else:
                which = f"fragment {index} of cassette {group_index + 1}"
            cut = [f for f in digest_many(sequence, enzymes, circular=False)
                   if f.left_overhang and f.right_overhang]
            if not cut:
                raise AssemblyError(
                    f"{which.capitalize()} is not flanked by two {label} "
                    "sites in the orientation needed to release a fragment "
                    "with two overhangs.")

            if len(cut) > 1:
                cut = _unjoin(cut, enzymes, which, notes)

            for piece in cut:
                piece.token = next(counter)
                owner[piece.token] = group_index
                pieces.append(piece)

    all_products = _circular_products(vec_frags, pieces, enzymes)

    # A circle made of fragments alone, with no backbone in it, is a real
    # molecule -- it is what happens when a piece has compatible overhangs
    # at both ends -- but it is not the construct, and it carries no
    # origin or marker, so nothing would grow from it. It must not be
    # offered as the product. That it is possible at all is worth saying,
    # because it competes with the assembly in the same tube.
    vector_tokens = {f.token for f in vec_frags}
    arrangements = [a for a in all_products
                    if any(f.token in vector_tokens for f in a)]
    selfish = len(all_products) - len(arrangements)

    if not arrangements:
        if selfish:
            raise AssemblyError(
                "The fragments close into a circle among themselves, "
                "without the backbone. Their outer overhangs are "
                "compatible with each other, so nothing joins the vector. "
                + _explain_overhang_failure(vec_frags, pieces, label,
                                            owner))
        raise AssemblyError(
            "No circular product. " + _explain_overhang_failure(
                vec_frags, pieces, label, owner))
    if selfish:
        warnings.append(
            f"{selfish} product(s) made of the fragments alone, with no "
            "backbone, are also possible with these overhangs. Those "
            "cannot transform, but they consume fragment in the reaction "
            "and are a sign that an outer overhang pairs with another "
            "fragment's.")
    if len(arrangements) > 1:
        raise AssemblyError(
            f"Ambiguous: {len(arrangements)} different circular products "
            "are consistent with these overhangs, so the reaction would "
            "not give one sequence. Check the fragments and the vector for "
            "repeated or self-complementary overhang pairs.")

    order = arrangements[0]

    # The product is a circle, and the walk started wherever the first
    # fragment given happened to sit -- which can be in the middle of a
    # cassette. Rotate so the chain begins at a backbone piece. Then each
    # cassette's fragments are consecutive in the list rather than split
    # across its two ends, and "are these fragments next to each other"
    # becomes a question about neighbours instead of one about the
    # circle. The molecule is unchanged; normalise_origin sets the final
    # numbering from the vector anyway.
    first_backbone = next(
        (i for i, f in enumerate(order) if f.token in vector_tokens), 0)
    order = order[first_backbone:] + order[:first_backbone]

    product = "".join(f.seq for f in order)

    # where each piece ended up, so annotations can be carried across
    offsets: dict[int, int] = {}
    at = 0
    for fragment in order:
        offsets[fragment.token] = at
        at += len(fragment.seq)

    piece_tokens = {p.token for p in pieces}
    placed = {f.token: f for f in order}

    # One span per cassette, covering all of its fragments. Downstream
    # there is one cassette per cloning site, and it does not care how
    # many pieces were ligated to fill it.
    insert_spans: list[tuple[int, int]] = []
    for group_index, group in enumerate(groups):
        tokens = [p.token for p in pieces if owner[p.token] == group_index]
        chain = [(offsets[t], offsets[t] + len(placed[t].seq)) for t in tokens]
        chain.sort()
        # The fragments of one cassette have to end up next to each other;
        # if they do not, the overhangs have interleaved two cassettes and
        # the span would claim backbone as insert.
        for (_, end), (nxt, _) in zip(chain, chain[1:]):
            if end != nxt:
                raise AssemblyError(
                    f"The fragments given for cassette {group_index + 1} did "
                    "not assemble next to each other; their overhangs put "
                    "backbone between them. Check which fragments belong "
                    "to which site.")
        insert_spans.append((chain[0][0], chain[-1][1]))

    backbone_spans: list[tuple[int, int, int]] = []
    lost = 0
    for fragment in order:
        if fragment.token in piece_tokens:
            continue
        mapped = _spans(fragment, len(vector), offsets[fragment.token])
        if not mapped and fragment.flipped:
            lost += 1
        backbone_spans.extend(mapped)
    if lost:
        warnings.append(
            f"{lost} backbone piece(s) are inverted in this product "
            "relative to the vector. The sequence is right, but the "
            "vector's annotations for those stretches are not carried "
            "over, because they would have to be reversed as well.")

    flipped_inserts = [p for p in pieces if placed[p.token].flipped]
    if flipped_inserts:
        notes.append(
            f"{len(flipped_inserts)} fragment(s) assembled in the reverse "
            "orientation to the way they were entered; the overhangs allow "
            "only this arrangement.")

    # For a multi-part cassette, say which overhangs made the internal
    # joins. That is the thing worth checking against the design: the
    # order is derived from these four bases and nothing else, so seeing
    # them is seeing why the fragments went together this way.
    for group_index, group in enumerate(groups):
        if len(group) < 2:
            continue
        tokens = [p.token for p in pieces if owner[p.token] == group_index]
        tokens.sort(key=lambda t: offsets[t])
        joins = [placed[t].right_overhang for t in tokens[:-1]]
        where = "" if len(groups) == 1 else f"cassette {group_index + 1}: "
        notes.append(
            f"{where}{len(group)} fragments joined in the order the "
            "overhangs allow, at " + ", ".join(joins) + ".")
    if len(groups) > 1:
        notes.append(
            f"{len(groups)} cassettes assembled in one reaction with "
            f"{label}; each went to the site its overhangs fit.")

    return normalise_origin(AssemblyResult(
        sequence=product,
        method=f"Golden Gate ({label})",
        notes=notes,
        warnings=warnings,
        insert_spans=insert_spans,
        backbone_spans=backbone_spans,
    ), vector)


def _unjoin(cut: list[Fragment], enzymes: list[TypeIIS], which: str,
            notes: list[str]) -> list[Fragment]:
    """Tell fragments pasted together from one fragment with an internal site.

    Both look the same at first: one sequence that digests into several
    pieces with an overhang at each end. They are told apart by what the
    pieces still carry.

    Two fragments written one after another -- separated by a space, a
    newline, or nothing at all -- leave a short piece between them made of
    their two flanks, and that piece still holds both recognition
    sequences. It could never be part of a product, because the enzyme
    would cut it again; it is not a fragment at all, it is the join. The
    real fragments either side of it are clean and their overhangs meet.

    A genuine internal site leaves its recognition sequence inside a piece
    at one end of the digest, with nothing of the sequence beyond it, and
    the remaining pieces do not meet. That is the case worth refusing,
    and the one the error message was written for.
    """
    sites = [e.recognition for e in enzymes]
    sites += [revcomp(site) for site in sites]

    def bears(fragment: Fragment) -> bool:
        return any(site in fragment.seq for site in sites)

    joins = [i for i, piece in enumerate(cut) if bears(piece)]
    clean = [piece for piece in cut if not bears(piece)]

    spacer_shaped = bool(joins) and all(
        0 < i < len(cut) - 1
        and not bears(cut[i - 1]) and not bears(cut[i + 1])
        and cut[i - 1].right_overhang == cut[i + 1].left_overhang
        for i in joins)

    if spacer_shaped and len(clean) > 1:
        notes.append(
            f"{which.capitalize()} was read as {len(clean)} fragments "
            "written one after another: the stretches between them hold "
            f"both {'/'.join(e.name for e in enzymes)} sites and are the "
            "flanks, not sequence. Separate fragments with a blank line "
            "or paste them as FASTA to be explicit.")
        return clean

    raise AssemblyError(
        f"{which.capitalize()} is cut into {len(cut)} pieces by "
        f"{'/'.join(e.name for e in enzymes)}: it carries an internal site "
        "as well as its flanks. Domesticate the internal site(s) before "
        "ordering. (If this was meant to be several fragments, separate "
        "them with a blank line: pasted end to end they cannot be told "
        "from one fragment that needs domesticating.)")


def _circular_products(vec_frags: list[Fragment], pieces: list[Fragment],
                       enzymes: list[TypeIIS]) -> list[list[Fragment]]:
    """Every way these fragments close into one clean circle.

    A Golden Gate reaction is a cyclic jigsaw: each junction is made by two
    matching overhangs, and the product is a circle that uses every insert
    once, as many backbone pieces as it needs, and ends up with no
    recognition site left in it -- a site that survives would simply be cut
    again.

    Fragments are tried in both orientations. A piece with overhangs
    A...B ligates just as readily as revcomp(B)...revcomp(A), and ignoring
    that does not make the reaction tidier, it only hides the second
    product from the person reading the result. One fragment is pinned in
    one orientation as the start of the cycle: that costs nothing, because
    a circle and its reverse complement are the same molecule, and it
    stops every product being reported twice as its own mirror image, and
    once more for each rotation.

    The search is exhaustive, which is affordable: a reaction has a
    handful of fragments, not a library. Each is identified by a token so
    that the two orientations of one piece can never both be used.
    """
    if not pieces:
        return []
    sites = []
    for enzyme in enzymes:
        sites.append(enzyme.recognition)
        sites.append(revcomp(enzyme.recognition))

    start = pieces[0]
    needed = {p.token for p in pieces[1:]}

    # Both orientations of everything except the pinned fragment. A piece
    # whose flip is indistinguishable from itself is only offered once.
    available: list[Fragment] = []
    for fragment in list(vec_frags) + list(pieces[1:]):
        available.append(fragment)
        flipped = fragment.reversed()
        if (flipped.seq, flipped.left_overhang) != (fragment.seq,
                                                    fragment.left_overhang):
            available.append(flipped)

    found: list[list[Fragment]] = []
    limit = len(vec_frags) + len(pieces)

    def walk(chain: list[Fragment], used: set[int]):
        last = chain[-1]
        if last.right_overhang == start.left_overhang and needed <= used:
            product = "".join(f.seq for f in chain)
            if not any(site in product for site in sites):
                found.append(list(chain))
            return                      # a closed circle is not extended
        if len(chain) > limit:
            return
        for fragment in available:
            if fragment.token in used:
                continue
            if fragment.left_overhang != last.right_overhang:
                continue
            chain.append(fragment)
            used.add(fragment.token)
            walk(chain, used)
            used.discard(fragment.token)
            chain.pop()

    walk([start], {start.token})
    return found


def _spans(backbone: Fragment, vector_length: int,
           product_start: int = 0) -> list[tuple[int, int, int]]:
    """Map a backbone fragment onto the product, in one or two pieces.

    The retained backbone of a circular vector usually crosses the vector's
    origin, because the two cut sites sit either side of the cassette and
    the piece kept is the long way round. Such a fragment is not a
    contiguous substring of the vector, so it needs two spans. Treating it
    as one silently drops every annotation before the origin, which for a
    pET-style vector means the promoter, the operator and the tags.
    """
    if backbone.start is None or backbone.flipped:
        # A flipped piece runs the other way along the vector, so its
        # annotations would need reversing too. The triple format cannot
        # say that, and a wrong map is worse than none: the caller warns.
        return []
    start, length = backbone.start, len(backbone.seq)
    head = vector_length - start          # up to the end of the vector
    if length <= head:
        return [(product_start, start, length)]
    return [(product_start, start, head),
            (product_start + head, 0, length - head)]


def normalise_origin(result: AssemblyResult, vector: str,
                     probe: int = 40) -> AssemblyResult:
    """Rotate a circular product so its numbering starts where the vector's did.

    An assembly is a circle and has no inherent first base, so the product
    comes out starting wherever the backbone happened to be cut. That makes
    the coordinates of every carried-over feature differ from the map the
    lab already has for that vector, for no reason. Rotating the product so
    it begins at the vector's own first base keeps the two comparable, which
    is what someone diffing a new map against the parent expects.

    If the vector's origin was removed by the assembly, or occurs more than
    once, the product is left as it is: a rotation that cannot be pinned
    down unambiguously is worse than none.
    """
    sequence = result.sequence
    n = len(sequence)
    if n == 0 or len(vector) < probe:
        return result

    marker = vector[:probe]
    doubled = sequence + sequence[:probe]
    hits = [i for i in range(n) if doubled.startswith(marker, i)]
    if len(hits) != 1 or hits[0] == 0:
        return result

    shift = hits[0]
    rotated = sequence[shift:] + sequence[:shift]

    def move(position: int) -> int:
        return (position - shift) % n

    insert_spans = []
    for start, end in result.insert_spans:
        length = (end - start) % n or n
        new_start = move(start)
        insert_spans.append((new_start, new_start + length))

    spans = [(move(prod_start), vec_start, length)
             for prod_start, vec_start, length in result.backbone_spans]

    return AssemblyResult(
        sequence=rotated, method=result.method, notes=result.notes,
        warnings=result.warnings, insert_spans=insert_spans,
        backbone_spans=spans,
    )


def _explain_overhang_failure(vec_frags, pieces, label,
                              owner: dict | None = None) -> str:
    """Why nothing closed, in terms of the four bases that decide it.

    Printing the overhangs is the whole of the diagnosis: a multi-part
    assembly fails because one of them is not what the design intended,
    and seeing them next to the vector's is how that is spotted. Every
    fragment is named by the cassette it was given for, since with
    several pieces per cassette "insert 3" would not say where to look.
    """
    vec_ovs = sorted({f.left_overhang for f in vec_frags} |
                     {f.right_overhang for f in vec_frags})
    if len(pieces) == 1:
        ins = pieces[0]
        which = (f"Insert overhangs are "
                 f"{ins.left_overhang}/{ins.right_overhang}")
    else:
        parts = []
        seen: dict[int, int] = {}
        for piece in pieces:
            group = owner.get(piece.token, 0) if owner else 0
            seen[group] = seen.get(group, 0) + 1
            name = (f"cassette {group + 1} fragment {seen[group]}"
                    if owner and len(set(owner.values())) > 1
                    else f"fragment {seen[group]}")
            parts.append(
                f"{name} offers "
                f"{piece.left_overhang}/{piece.right_overhang}")
        which = "; ".join(parts)
    return (
        f"{which}; the digested vector offers {', '.join(vec_ovs)}. "
        "Two overhangs have to be the same string for a junction to form, "
        "so look for the one that is not."
    )


# --------------------------------------------------------------------------
# Gibson
# --------------------------------------------------------------------------

MIN_HOMOLOGY = 15


def _locate_arm(vector: str, arm: str) -> list[int]:
    """Find all occurrences of arm in the circular vector."""
    doubled = vector + vector[: len(arm)]
    return [m.start() for m in re.finditer(f"(?={re.escape(arm)})", doubled)
            if m.start() < len(vector)]


def _best_arm(vector: str, insert: str, from_start: bool,
              max_len: int = 60) -> tuple[int, int]:
    """Return (vector_position, arm_length) for the longest unique arm."""
    best: tuple[int, int] | None = None
    upper = min(max_len, len(insert))
    for length in range(upper, MIN_HOMOLOGY - 1, -1):
        arm = insert[:length] if from_start else insert[-length:]
        hits = _locate_arm(vector, arm)
        if len(hits) == 1:
            best = (hits[0], length)
            break
        if len(hits) > 1:
            raise AssemblyError(
                f"The {'5' if from_start else '3'}' homology arm of {length} nt "
                "matches the vector in more than one place; the junction is ambiguous."
            )
    if best is None:
        raise AssemblyError(
            f"No homology of at least {MIN_HOMOLOGY} nt between the "
            f"{'5' if from_start else '3'}' end of the insert and the vector."
        )
    return best


def _overlap(left: str, right: str, max_len: int = 120) -> int:
    """Length of the longest end-to-end homology between two fragments.

    Gibson joins a 3' end to a 5' end wherever they share sequence, so
    the junction is the longest suffix of `left` that is also a prefix of
    `right`. Unlike a Golden Gate overhang this is not fixed by anything
    in the chemistry: it is however much homology the primers put there,
    which is why the floor matters more here.
    """
    upper = min(max_len, len(left), len(right))
    for length in range(upper, MIN_HOMOLOGY - 1, -1):
        if left[-length:] == right[:length]:
            return length
    return 0


def _chains(fragments: list[str]) -> list[list[tuple[int, bool, str]]]:
    """Every order and orientation in which these fragments join up.

    Each entry is (which fragment, whether it was flipped, its sequence).
    A fragment can go in either orientation -- nothing about Gibson
    prevents it -- so both are tried, and the vector's homology arms are
    what settle the direction later.
    """
    variants: list[tuple[int, bool, str]] = []
    for index, sequence in enumerate(fragments):
        variants.append((index, False, sequence))
        flipped = revcomp(sequence)
        if flipped != sequence:
            variants.append((index, True, flipped))

    found: list[list[tuple[int, bool, str]]] = []

    def walk(chain, used):
        if len(used) == len(fragments):
            found.append(list(chain))
            return
        for variant in variants:
            if variant[0] in used:
                continue
            if not _overlap(chain[-1][2], variant[2]):
                continue
            chain.append(variant)
            used.add(variant[0])
            walk(chain, used)
            used.discard(variant[0])
            chain.pop()

    for variant in variants:
        walk([variant], {variant[0]})
    return found


def _join(chain: list[tuple[int, bool, str]]) -> tuple[str, list[int]]:
    """Merge a chain into one sequence, each shared stretch written once."""
    merged = chain[0][2]
    overlaps: list[int] = []
    for _, _, sequence in chain[1:]:
        length = _overlap(merged, sequence)
        overlaps.append(length)
        merged += sequence[length:]
    return merged, overlaps


def _join_fragments(vector: str, fragments: list[str],
                    notes: list[str]) -> str:
    """One insert from several Gibson fragments, or a refusal.

    Every order and orientation is tried, and the result has to be
    unique: with four fragments and a repeated terminator there can be
    several ways to join them, and a reaction with several answers does
    not have one. The homology to the vector is checked here too, because
    a chain that joins up beautifully but cannot reach the backbone is
    not an assembly.
    """
    chains = _chains(fragments)
    if not chains:
        raise AssemblyError(
            f"These {len(fragments)} fragments do not share at least "
            f"{MIN_HOMOLOGY} nt of end-to-end homology in any order, so "
            "there is no chain that joins them all. Check that each "
            "fragment carries homology to the next one.")

    # Keep the chains that can actually close on the vector, and judge
    # uniqueness on the finished insert rather than on the route to it:
    # two different orders that give the same sequence are one answer.
    usable: dict[str, list[int]] = {}
    for chain in chains:
        merged, overlaps = _join(chain)
        try:
            _best_arm(vector, merged, from_start=True)
            _best_arm(vector, merged, from_start=False)
        except AssemblyError:
            continue
        usable.setdefault(merged, overlaps)

    if not usable:
        raise AssemblyError(
            f"The {len(fragments)} fragments join each other, but no "
            "arrangement has homology to the vector at both ends. The "
            "outermost fragments are the ones that need vector homology.")
    if len(usable) > 1:
        raise AssemblyError(
            f"Ambiguous: these fragments can be joined into "
            f"{len(usable)} different sequences, each of which fits the "
            "vector. Repeated sequence at a junction -- the same "
            "terminator or tag on two fragments -- does this, and the "
            "reaction would give a mixture.")

    merged, overlaps = next(iter(usable.items()))
    notes.append(
        f"{len(fragments)} fragments joined by homology of "
        + ", ".join(f"{o} nt" for o in overlaps)
        + " at the internal junction(s).")
    return merged


def gibson(vector: str, insert) -> AssemblyResult:
    """Assemble one insert into a circular vector by homology at both ends.

    The insert is expected to carry homology arms to the vector at both
    termini, as produced by PCR with overhang primers or by synthesis. The
    vector region between the two arms is replaced by the insert.

    Several fragments may be given for one insertion site: they are
    joined to each other by their own terminal homology first, and the
    joined sequence is then treated exactly as a single insert would be.
    The order has to come out unique or the assembly is refused.
    """
    vector = clean_sequence(vector)
    notes: list[str] = []
    # A flat list means several fragments at this one site, not several
    # sites: Gibson has nothing that tells two insertion points apart, so
    # the Golden Gate reading of a flat list does not carry over here.
    if isinstance(insert, str):
        fragments = [insert]
    elif all(isinstance(entry, str) for entry in insert):
        fragments = list(insert)
    else:
        groups = _as_groups(insert)
        if len(groups) > 1:
            raise AssemblyError(
                f"Gibson assembly fills one insertion site, and "
                f"{len(groups)} were given.")
        fragments = list(groups[0])
    fragments = [clean_sequence(f) for f in fragments if f.strip()]
    if not fragments:
        raise AssemblyError("Gibson assembly needs an insert.")
    if len(fragments) > 1:
        insert = _join_fragments(vector, fragments, notes)
    else:
        insert = fragments[0]

    v1, l1 = _best_arm(vector, insert, from_start=True)
    v2, l2 = _best_arm(vector, insert, from_start=False)

    if l1 + l2 >= len(insert):
        raise AssemblyError(
            "The two homology arms overlap each other within the insert; "
            "there is no payload between them."
        )

    # backbone runs from the end of the 3' arm, forward, to the start of the 5' arm
    bb_start = (v2 + l2) % len(vector)
    bb_end = v1
    if bb_start <= bb_end:
        backbone = vector[bb_start:bb_end]
        spans = [(0, bb_start, len(backbone))]
    else:
        backbone = vector[bb_start:] + vector[:bb_end]
        spans = [(0, bb_start, len(vector) - bb_start),
                 (len(vector) - bb_start, 0, bb_end)]

    deleted = (v2 - (v1 + l1)) % len(vector)
    if deleted:
        notes.append(
            f"{deleted} bp of the vector between the two arms is removed by this assembly."
        )
    else:
        notes.append("Pure insertion; no vector sequence is removed.")
    notes.append(f"Homology arms: {l1} nt at the 5' end, {l2} nt at the 3' end.")

    product = backbone + insert
    # Annotate what was actually added, not the homology arms: those are
    # copies of vector sequence that happen to sit on the ordered fragment,
    # and marking them as insert makes the map misleading at both junctions.
    payload = (len(backbone) + l1, len(backbone) + len(insert) - l2)
    return normalise_origin(AssemblyResult(
        sequence=product,
        method="Gibson",
        notes=notes,
        insert_spans=[payload],
        backbone_spans=spans,
    ), vector)


def assemble(vector: str, insert, method: str,
             enzyme_name=None) -> AssemblyResult:
    """Assemble by whichever method the vector uses.

    `insert` may be one sequence, a list of them, or a list of lists --
    one list per cloning site, holding the fragments that fill it. Golden
    Gate can take several sites; Gibson takes one site with as many
    fragments as it likes, because nothing in a homology reaction tells
    two insertion points apart.
    """
    method = method.lower().replace(" ", "_")
    if method in ("golden_gate", "goldengate", "gg"):
        if not enzyme_name:
            raise AssemblyError("Golden Gate needs a Type IIS enzyme.")
        return golden_gate(vector, insert, enzyme_name)
    if method == "gibson":
        # Only a list of lists can mean several sites; a flat list is
        # several fragments at one site, which gibson() reads itself.
        if not isinstance(insert, str) and not all(
                isinstance(entry, str) for entry in insert):
            groups = _as_groups(insert)
            if len(groups) > 1:
                raise AssemblyError(
                    f"Gibson assembly here fills one insertion site, and "
                    f"{len(groups)} were given. Several fragments at one "
                    "site are fine -- put them in the same cassette. Two "
                    "separate insertion points in one reaction need a "
                    "vector with two Golden Gate sites, where the enzyme "
                    "defines the junctions.")
        return gibson(vector, insert)
    raise AssemblyError(f"Unknown assembly method {method!r}.")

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

    def __len__(self) -> int:
        return len(self.seq)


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


def golden_gate(vector: str, insert, enzyme_name) -> AssemblyResult:
    """Assemble one or more inserts into one vector by Golden Gate.

    `insert` is a sequence or a list of them, and `enzyme_name` one enzyme
    or a list. Every enzyme named cuts everything, which is what happens in
    the tube: a vector carrying a BsaI cassette and a SapI cassette,
    digested with both, gives two backbone pieces and two stuffers, and the
    two inserts go to their own sites because only their own overhangs fit.

    The vector is treated as circular, each insert as linear. Exactly one
    circular product using every insert, free of every recognition site,
    must be possible; anything else is refused rather than guessed at.
    """
    inserts = [insert] if isinstance(insert, str) else list(insert)
    names = [enzyme_name] if isinstance(enzyme_name, str) else list(enzyme_name)
    enzymes = [get_enzyme(n) for n in dict.fromkeys(names)]
    if not enzymes:
        raise AssemblyError("Golden Gate needs a Type IIS enzyme.")
    if not inserts:
        raise AssemblyError("Golden Gate needs at least one insert.")

    vector = clean_sequence(vector)
    inserts = [clean_sequence(i) for i in inserts]
    label = ", ".join(e.name for e in enzymes)

    notes: list[str] = []
    warnings: list[str] = []

    vec_frags = digest_many(vector, enzymes, circular=True)
    wanted = 2 * len(inserts)
    if len(vec_frags) < wanted:
        raise AssemblyError(
            f"The vector is cut {len(vec_frags)} time(s) by {label}. "
            f"Taking {len(inserts)} insert(s) needs {wanted} cut sites, "
            f"two for each.")
    if len(vec_frags) > wanted:
        warnings.append(
            f"The vector carries {len(vec_frags)} {label} sites, not "
            f"{wanted}; the backbone was chosen as the unique arrangement "
            "that gives a clean product.")

    # Each insert must come out of the digest as exactly one piece with an
    # overhang at both ends. More than one means it has an internal site of
    # an enzyme in the reaction, which in one pot is fatal and is the first
    # thing to check when a two-enzyme assembly will not go.
    pieces: list[Fragment] = []
    for index, sequence in enumerate(inserts, start=1):
        which = f"insert {index}" if len(inserts) > 1 else "the insert"
        cut = [f for f in digest_many(sequence, enzymes, circular=False)
               if f.left_overhang and f.right_overhang]
        if not cut:
            raise AssemblyError(
                f"{which.capitalize()} is not flanked by two {label} sites "
                "in the orientation needed to release a fragment with two "
                "overhangs.")
        if len(cut) > 1:
            raise AssemblyError(
                f"{which.capitalize()} is cut into {len(cut)} pieces by "
                f"{label}: it carries an internal site as well as its "
                "flanks. Domesticate the internal site(s) before ordering.")
        pieces.append(cut[0])

    arrangements = _circular_products(vec_frags, pieces, enzymes)
    if not arrangements:
        raise AssemblyError(
            "No circular product. " + _explain_overhang_failure(
                vec_frags, pieces, label))
    if len(arrangements) > 1:
        raise AssemblyError(
            "Ambiguous: more than one circular product is consistent with "
            "these overhangs. Check the vector and the inserts for repeated "
            "overhang pairs.")

    order = arrangements[0]
    product = "".join(f.seq for f in order)

    # where each piece ended up, so annotations can be carried across
    offsets: dict[int, int] = {}
    at = 0
    for fragment in order:
        offsets[id(fragment)] = at
        at += len(fragment.seq)

    insert_spans = [(offsets[id(p)], offsets[id(p)] + len(p.seq))
                    for p in pieces]
    backbone_spans: list[tuple[int, int, int]] = []
    for fragment in order:
        if any(fragment is p for p in pieces):
            continue
        backbone_spans.extend(
            _spans(fragment, len(vector), offsets[id(fragment)]))

    if len(inserts) > 1:
        notes.append(
            f"{len(inserts)} inserts assembled in one reaction with {label}; "
            "each went to the site its overhangs fit.")

    return normalise_origin(AssemblyResult(
        sequence=product,
        method=f"Golden Gate ({label})",
        notes=notes,
        warnings=warnings,
        insert_spans=insert_spans,
        backbone_spans=backbone_spans,
    ), vector)


def _circular_products(vec_frags: list[Fragment], pieces: list[Fragment],
                       enzymes: list[TypeIIS]) -> list[list[Fragment]]:
    """Every way these fragments close into one clean circle.

    A Golden Gate reaction is a cyclic jigsaw: each junction is made by two
    matching overhangs, and the product is a circle that uses every insert
    once, as many backbone pieces as it needs, and ends up with no
    recognition site left in it — a site that survives would simply be cut
    again.

    The first insert is pinned as the start of the cycle, so the same
    circle is not reported several times over as rotations of itself. The
    search is exhaustive, which is affordable: a reaction has a handful of
    fragments, not a library.
    """
    if not pieces:
        return []
    sites = []
    for enzyme in enzymes:
        sites.append(enzyme.recognition)
        sites.append(revcomp(enzyme.recognition))

    start = pieces[0]
    available = [f for f in vec_frags] + [p for p in pieces[1:]]
    needed = {id(p) for p in pieces[1:]}

    found: list[list[Fragment]] = []

    def walk(chain: list[Fragment], used: set[int]):
        last = chain[-1]
        if last.right_overhang == start.left_overhang and needed <= used:
            product = "".join(f.seq for f in chain)
            if not any(site in product for site in sites):
                found.append(list(chain))
            return                      # a closed circle is not extended
        if len(chain) > len(available) + 1:
            return
        for fragment in available:
            if id(fragment) in used:
                continue
            if fragment.left_overhang != last.right_overhang:
                continue
            chain.append(fragment)
            used.add(id(fragment))
            walk(chain, used)
            used.discard(id(fragment))
            chain.pop()

    walk([start], set())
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
    if backbone.start is None:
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


def _explain_overhang_failure(vec_frags, pieces, label) -> str:
    vec_ovs = sorted({f.left_overhang for f in vec_frags} |
                     {f.right_overhang for f in vec_frags})
    if len(pieces) == 1:
        ins = pieces[0]
        which = f"Insert overhangs are {ins.left_overhang}/{ins.right_overhang}"
    else:
        which = "; ".join(
            f"insert {i} offers {p.left_overhang}/{p.right_overhang}"
            for i, p in enumerate(pieces, start=1))
    return (
        f"{which}; the digested vector offers {', '.join(vec_ovs)}. "
        "Either the overhangs do not match or an insert is in the wrong "
        "orientation."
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


def gibson(vector: str, insert: str) -> AssemblyResult:
    """Assemble one insert into a circular vector by homology at both ends.

    The insert is expected to carry homology arms to the vector at both
    termini, as produced by PCR with overhang primers or by synthesis. The
    vector region between the two arms is replaced by the insert.
    """
    vector = clean_sequence(vector)
    insert = clean_sequence(insert)
    notes: list[str] = []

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

    `insert` may be one sequence or a list of them; only Golden Gate can
    take more than one, since a one-pot reaction with two sites is what
    makes that possible.
    """
    method = method.lower().replace(" ", "_")
    if method in ("golden_gate", "goldengate", "gg"):
        if not enzyme_name:
            raise AssemblyError("Golden Gate needs a Type IIS enzyme.")
        return golden_gate(vector, insert, enzyme_name)
    if method == "gibson":
        if not isinstance(insert, str) and len(insert) > 1:
            raise AssemblyError(
                "Gibson assembly here takes a single insert. Two fragments "
                "in one reaction need a vector with two Golden Gate sites.")
        return gibson(vector, insert if isinstance(insert, str) else insert[0])
    raise AssemblyError(f"Unknown assembly method {method!r}.")

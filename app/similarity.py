"""Finding the proteins in the database that look like a given one.

"Same protein as" on a construct is an exact match of the insert's
translated region, which answers *is this the same thing*. This answers
the other question: *what else is like it* — the point mutant somebody
made two years ago, the variant from another project, the design that
got renamed. Those differ by a few residues and an exact match says
nothing about them.

Smith-Waterman with BLOSUM62 through Biopython's `PairwiseAligner`,
which is C underneath: about 4 ms for a pair of 300-residue proteins, so
a search over a few hundred constructs is done while the page renders. A
k-mer prescreen keeps that true if the database grows: above
`PRESCREEN_ABOVE` candidates, only the most promising are aligned in
full, and the rest are dropped without the expensive step.

Local alignment rather than global on purpose. A mature protein and the
fusion it came from differ by a tag at one end; globally they score
poorly, locally the shared part is found, which is what the question was
about.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from Bio import Align
from Bio.Align import substitution_matrices

#: Standard BLAST protein parameters, so the numbers are comparable with
#: what people are used to reading.
GAP_OPEN = -11.0
GAP_EXTEND = -1.0

#: Above this many candidates, prescreen on shared 3-mers rather than
#: aligning everything.
PRESCREEN_ABOVE = 300

#: How many survive the prescreen.
PRESCREEN_KEEP = 150

#: Width of a block in the printed alignment.
BLOCK = 60

#: Karlin-Altschul parameters for BLOSUM62 with gaps of 11/1, the pair
#: BLAST uses for the same matrix and penalties. They turn a raw score
#: into an expectation: how many alignments this good a database of this
#: size would throw up by chance. See Altschul & Gish, *Methods Enzymol.*
#: 266 (1996) 460.
KA_LAMBDA = 0.267
KA_K = 0.041

#: Hits expected to arise by chance more often than this are not shown.
#: BLAST reports down to E = 10, which is right when the question is
#: "is there any homolog anywhere"; here the question is "which of our own
#: constructs is this", and an answer that would turn up by chance is not
#: an answer. Measured on the fixtures: a cutinase against an unrelated
#: GFP scores E ≈ 4, a genuine 85%-coverage truncation E ≈ 1e-130.
MAX_EVALUE = 0.01

_matrix = substitution_matrices.load("BLOSUM62")
_letters = set(_matrix.alphabet)


def _aligner() -> Align.PairwiseAligner:
    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = _matrix
    aligner.open_gap_score = GAP_OPEN
    aligner.extend_gap_score = GAP_EXTEND
    return aligner


def clean(sequence: str) -> str:
    """Letters BLOSUM62 knows, uppercased; everything else dropped.

    FASTA headers, digits, whitespace and stop asterisks all arrive in
    pasted sequences. An unknown letter would make the matrix raise
    rather than score, so X and the ambiguity codes are kept only where
    the matrix has them.

    The header has to go line by line rather than character by
    character: "sfGFP, A41W variant" is made almost entirely of valid
    amino acids, so a filter that only looked at single characters would
    quietly prepend the description to the sequence.
    """
    out = []
    for line in (sequence or "").splitlines():
        if line.lstrip()[:1] in (">", ";"):
            continue
        for char in line.upper():
            if char in _letters and char != "*":
                out.append(char)
    return "".join(out)


def looks_like_dna(sequence: str) -> bool:
    """Whether a pasted sequence is nucleotides rather than protein.

    Worth saying out loud: ACGT are all valid amino acids, so a pasted
    gene aligns against proteins and returns confident nonsense instead
    of an error.
    """
    letters = clean(sequence)
    if len(letters) < 30:
        return False
    return sum(letters.count(base) for base in "ACGTUN") / len(letters) > 0.9


@dataclass
class Hit:
    """One construct that resembles the query."""

    key: str                      # the construct identifier
    label: str                    # its name, for the table
    extra: dict = field(default_factory=dict)
    length: int = 0
    score: float = 0.0
    identity: float = 0.0         # identical columns / aligned columns
    similarity: float = 0.0       # positively-scoring columns / aligned
    coverage: float = 0.0         # aligned query residues / query length
    aligned: int = 0
    gaps: int = 0
    evalue: float = 0.0
    exact: bool = False

    @property
    def summary(self) -> str:
        if self.exact:
            return "identical"
        return f"{self.identity:.0f}% identical over {self.aligned} aa"

    @property
    def evalue_text(self) -> str:
        """The expectation, in the way these are conventionally printed."""
        if self.exact or self.evalue == 0.0:
            return "0"
        if self.evalue < 0.001:
            return f"{self.evalue:.0e}".replace("e-0", "e-")
        return f"{self.evalue:.3g}"


def _kmers(sequence: str, k: int = 3) -> set[str]:
    return {sequence[i:i + k] for i in range(len(sequence) - k + 1)}


def _prescreen(query: str, candidates: list[tuple[str, str, dict]],
               keep: int) -> list[tuple[str, str, dict]]:
    """Cheap shared-3-mer ranking, to avoid aligning the whole database."""
    wanted = _kmers(query)
    if not wanted:
        return candidates[:keep]
    scored = []
    for key, sequence, extra in candidates:
        shared = len(wanted & _kmers(sequence))
        if shared:
            scored.append((shared, key, sequence, extra))
    scored.sort(key=lambda row: -row[0])
    return [(key, sequence, extra) for _, key, sequence, extra
            in scored[:keep]]


#: A local alignment will always find *something*: six residues of a
#: wholly unrelated protein come back as "67% identical", which is true
#: and useless. Hits shorter than this are not shown either, whatever
#: their expectation — a statistic over twelve residues is not worth
#: printing.
MIN_ALIGNED = 20


def evalue(score: float, query_length: int, database_length: int) -> float:
    """How often an alignment this good would arise by chance.

    The Karlin-Altschul expectation: the search space is the query
    against everything in the database, so the same raw score means
    something quite different for a twenty-residue tag than for a
    three-hundred-residue enzyme. This is what separates a real hit from
    the thirty-residue coincidence that a local alignment finds between
    any two proteins.
    """
    if score <= 0 or query_length <= 0 or database_length <= 0:
        return float("inf")
    exponent = -KA_LAMBDA * score
    if exponent < -700:                       # below the float floor
        return 0.0
    return KA_K * query_length * database_length * math.exp(exponent)


def search(query: str, candidates: list[tuple[str, str, dict]],
           limit: int = 25, min_identity: float = 0.0,
           min_aligned: int = MIN_ALIGNED,
           max_evalue: float = MAX_EVALUE) -> list[Hit]:
    """Rank candidates by how much they look like the query.

    `candidates` are (key, protein sequence, extra). The query is matched
    against each and the hits come back best first, identical ones at the
    top. A candidate that shares nothing with the query does not appear
    at all, rather than appearing with a score of zero.
    """
    query = clean(query)
    if not query:
        return []

    pool = [(key, clean(seq), extra) for key, seq, extra in candidates
            if clean(seq)]
    # The search space is the whole database, counted before the
    # prescreen: dropping candidates cheaply must not make the survivors
    # look more significant than they are.
    database_length = sum(len(seq) for _, seq, _ in pool)
    if len(pool) > PRESCREEN_ABOVE:
        pool = _prescreen(query, pool, PRESCREEN_KEEP)

    aligner = _aligner()
    hits: list[Hit] = []
    for key, sequence, extra in pool:
        if sequence == query:
            hits.append(Hit(key=key, label=extra.get("label", key),
                            extra=extra, length=len(sequence),
                            score=float(len(sequence)), identity=100.0,
                            similarity=100.0, coverage=100.0,
                            aligned=len(sequence), evalue=0.0, exact=True))
            continue
        try:
            alignment = aligner.align(query, sequence)[0]
        except (ValueError, IndexError):
            continue
        stats = _stats(alignment, len(query))
        expect = evalue(float(alignment.score), len(query), database_length)
        if stats["identity"] < min_identity \
                or stats["aligned"] < min_aligned \
                or expect > max_evalue:
            continue
        hits.append(Hit(key=key, label=extra.get("label", key), extra=extra,
                        length=len(sequence), score=float(alignment.score),
                        evalue=expect, **stats))

    hits.sort(key=lambda h: (not h.exact, -h.score, -h.identity))
    return hits[:limit]


def _stats(alignment, query_length: int) -> dict:
    """Identity, similarity, coverage and gaps, from the aligned columns."""
    # Walking the aligned blocks rather than parsing the printed form,
    # which is for people to read and not stable to pick apart.
    identical = positive = columns = gaps = covered = 0
    for (qs, qe), (ts, te) in zip(*alignment.aligned):
        covered += qe - qs
        for q, t in zip(alignment.query[ts:te], alignment.target[qs:qe]):
            columns += 1
            if q == t:
                identical += 1
                positive += 1
            elif _matrix[q, t] > 0:
                positive += 1
    # anything between the aligned blocks is a gap in one sequence
    blocks = alignment.aligned[0]
    for before, after in zip(blocks, blocks[1:]):
        gaps += after[0] - before[1]
    blocks = alignment.aligned[1]
    for before, after in zip(blocks, blocks[1:]):
        gaps += after[0] - before[1]

    span = columns + gaps or 1
    return {
        "identity": 100.0 * identical / span,
        "similarity": 100.0 * positive / span,
        "coverage": 100.0 * covered / (query_length or 1),
        "aligned": columns,
        "gaps": gaps,
    }


def alignment_blocks(query: str, target: str) -> list[dict]:
    """The alignment itself, in blocks of 60, for showing on a page.

    Each block carries the two rows and the match line between them —
    `|` for an identical residue, `+` for a conservative substitution
    (positive in BLOSUM62), a space for the rest — with the residue
    numbers each row starts and ends at.
    """
    query, target = clean(query), clean(target)
    if not query or not target:
        return []
    try:
        alignment = _aligner().align(query, target)[0]
    except (ValueError, IndexError):
        return []

    top, middle, bottom = [], [], []
    q_at = t_at = None
    for (qs, qe), (ts, te) in zip(*alignment.aligned):
        if q_at is not None:
            # the unaligned stretch between two blocks, shown as a gap
            # on whichever side it is missing from
            for _ in range(qs - q_at):
                top.append(alignment.target[q_at])
                q_at += 1
                middle.append(" ")
                bottom.append("-")
            for _ in range(ts - t_at):
                top.append("-")
                middle.append(" ")
                bottom.append(alignment.query[t_at])
                t_at += 1
        for q, t in zip(alignment.target[qs:qe], alignment.query[ts:te]):
            top.append(q)
            bottom.append(t)
            if q == t:
                middle.append("|")
            elif _matrix[q, t] > 0:
                middle.append("+")
            else:
                middle.append(" ")
        q_at, t_at = qe, te

    start_q = alignment.aligned[0][0][0]
    start_t = alignment.aligned[1][0][0]
    blocks = []
    q_pos, t_pos = start_q, start_t
    for i in range(0, len(top), BLOCK):
        q_chunk = "".join(top[i:i + BLOCK])
        m_chunk = "".join(middle[i:i + BLOCK])
        t_chunk = "".join(bottom[i:i + BLOCK])
        q_len = len(q_chunk) - q_chunk.count("-")
        t_len = len(t_chunk) - t_chunk.count("-")
        blocks.append({
            "query": q_chunk, "match": m_chunk, "target": t_chunk,
            "query_from": q_pos + 1, "query_to": q_pos + q_len,
            "target_from": t_pos + 1, "target_to": t_pos + t_len,
        })
        q_pos += q_len
        t_pos += t_len
    return blocks

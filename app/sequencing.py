"""Sanger verification: reading .ab1 files and checking them against a construct.

What makes this worth doing carefully is not the alignment, which is
trivial for a plasmid-sized reference, but deciding what counts as
confirmed. A single Sanger read gives roughly 700-900 usable bases, so one
read rarely covers a whole open reading frame. A verdict of "confirmed"
that actually means "no mismatch in the 60% we could read" is worse than
no verdict, because people stop checking it. So coverage and agreement are
tracked separately and the four states are kept apart:

    not_sequenced  nothing uploaded
    partial        reads agree, but part of the ORF was never read
    confirmed      the whole ORF read at good quality, no discrepancies
    silent         the whole ORF read; the DNA differs, the protein does not
    mismatch       a difference, at good quality, that changes the protein

A gap called where the trace is poor is shown but does not reach that
last state. Sanger indels are far more often the basecaller than the
clone, and they cluster in compressions, dye blobs and the decaying end
of a read. Such a gap used to be dropped outright, which is how a real
single-base deletion inside a blob could vanish from the record; it is
now reported and marked, and the verdict says to look at the trace.

A manual tick is a fifth possibility, for a construct confirmed elsewhere;
it is stored separately so it never masks a mismatch found here.
"""

from __future__ import annotations

import io
from dataclasses import dataclass, field

import edlib
from Bio import SeqIO
from Bio.Seq import Seq

# Below this, a base call is not trusted enough to report a difference
# against the expected sequence. Q20 is one error in a hundred.
# Two different questions, and they do not want the same answer.
#
# MIN_QUALITY is what it takes to CALL a difference real. Phred is a log
# scale: Q20 is one wrong base in a hundred, Q15 is one in thirty-two.
# Over three hundred simulated reads of a clone that is actually correct,
# dropping this to 15 took the share of reads reporting a false
# difference from 36% to 76%. A verdict that cries wolf on three reads in
# four is worse than no verdict, so this stays at 20.
#
# COVERAGE_QUALITY is what it takes to say a base was READ. That is a
# much weaker claim and the risk runs the other way: a miscall shows up
# as a disagreement, not as false agreement, so admitting Q15 bases to
# the coverage count buys reach almost for free. On the lab's own weak
# trace it added 69 bases; across simulated reads, about 5%.
#
# What must not happen is a base counted as covered while a disagreement
# at it is thrown away. A substitution between the two thresholds is
# therefore kept and marked uncertain, never silently dropped.
MIN_QUALITY = 20
COVERAGE_QUALITY = 15

# A read must align at least this well to be considered the same construct
# at all, rather than a read of something else entirely.
MIN_IDENTITY = 0.90

# Mott trimming leaves the reliable middle of a read. Anything shorter than
# this is not worth aligning.
MIN_TRIMMED = 40

# How many bases either side of a gap are inspected before believing it.
# An insertion or deletion called by Sanger is far more often a
# basecalling artefact than a real indel, and the artefacts cluster
# where the trace is poor: compressions, dye blobs, and the decaying
# ends of a read. The base a gap is reported against can itself be above
# Q20 while its neighbours are not, so the neighbourhood is what decides
# whether the call is worth acting on.
FLANK = 3


@dataclass
class Difference:
    kind: str                 # "substitution", "insertion" or "deletion"
    plasmid_position: int     # 1-based, in the assembled construct
    expected: str
    observed: str
    quality: int
    read_position: int        # 1-based in the trimmed read
    in_cds: bool = False
    # which cassette the difference falls in, blank when the plasmid has
    # only one
    cassette: str = ""
    codon_number: int | None = None
    aa_expected: str | None = None
    aa_observed: str | None = None
    silent: bool | None = None
    # the worst base call within FLANK of this one, and whether that is
    # poor enough to stop this difference counting as a mismatch
    flank_quality: int | None = None
    uncertain: bool = False

    def describe(self) -> str:
        where = f"position {self.plasmid_position}"
        if self.kind == "substitution":
            change = f"{self.expected}→{self.observed}"
        elif self.kind == "deletion":
            change = f"{self.expected} missing from the read"
        else:
            change = f"extra {self.observed} in the read"
        detail = f"{change} at {where}, Q{self.quality}"
        if self.in_cds and self.codon_number:
            where_in = f" in {self.cassette}" if self.cassette else ""
            if self.silent:
                detail += (f" — codon {self.codon_number}{where_in}, silent "
                           f"({self.aa_expected})")
            elif self.aa_observed is not None:
                detail += (f" — codon {self.codon_number}{where_in}, "
                           f"{self.aa_expected}{self.codon_number}"
                           f"{self.aa_observed}")
        if self.uncertain:
            detail += (f" — next to low-quality base calls (Q"
                       f"{self.flank_quality} within {FLANK} bases), so this "
                       "is probably a basecalling artefact and is not "
                       "counted as a mismatch. Check the trace.")
        return detail


@dataclass
class ReadResult:
    name: str
    n_bases: int
    trimmed_from: int
    trimmed_to: int
    mean_quality: float
    strand: int                        # 1 or -1
    aligned: bool
    identity: float = 0.0
    start: int | None = None           # 0-based start on the plasmid
    end: int | None = None             # exclusive, may exceed length (wraps)
    differences: list[Difference] = field(default_factory=list)
    message: str = ""
    # Plasmid ranges where this read actually has a base call of
    # Q20 or better. The aligned span is not the same thing: a read can
    # span a base and still say nothing useful about it. Needed to tell
    # "another read agrees here" from "another read could not tell".
    confident_spans: list[tuple[int, int]] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "name": self.name, "n_bases": self.n_bases,
            "trimmed_from": self.trimmed_from, "trimmed_to": self.trimmed_to,
            "mean_quality": round(self.mean_quality, 1),
            "strand": self.strand, "aligned": self.aligned,
            "identity": round(100 * self.identity, 2),
            "start": self.start, "end": self.end,
            "message": self.message,
            "confident_spans": [list(span) for span in self.confident_spans],
            "differences": [
                {"kind": d.kind, "plasmid_position": d.plasmid_position,
                 "expected": d.expected, "observed": d.observed,
                 "quality": d.quality, "read_position": d.read_position,
                 "in_cds": d.in_cds, "cassette": d.cassette,
                 "codon_number": d.codon_number,
                 "aa_expected": d.aa_expected, "aa_observed": d.aa_observed,
                 "silent": d.silent, "flank_quality": d.flank_quality,
                 "uncertain": d.uncertain, "text": d.describe()}
                for d in self.differences
            ],
        }


def parse_ab1(data: bytes, filename: str) -> tuple[str, list[int], dict]:
    """Base calls, qualities and the raw tags from an .ab1 file."""
    record = SeqIO.read(io.BytesIO(data), "abi")
    sequence = str(record.seq).upper()
    quality = record.letter_annotations.get("phred_quality", [])
    if len(quality) != len(sequence):
        quality = [0] * len(sequence)
    return sequence, list(quality), record.annotations.get("abif_raw", {})


def mott_trim(sequence: str, quality: list[int],
              cutoff: float = 0.05) -> tuple[int, int]:
    """The reliable stretch of a read, by Mott's algorithm.

    This is the same trimming Biopython's "abi-trim" applies, written out
    here so the boundaries themselves can be reported: a difference inside
    the untrimmed lead-in is not a difference, and saying where the trim
    fell is how someone checks that judgement.
    """
    if len(sequence) <= MIN_TRIMMED:
        return 0, len(sequence)

    scores = [cutoff - (10 ** (-q / 10.0)) for q in quality]
    running = 0.0
    best = 0.0
    best_start = best_end = 0
    start = 0
    for i, score in enumerate(scores):
        running += score
        if running < 0:
            running = 0.0
            start = i + 1
        elif running > best:
            best = running
            best_start, best_end = start, i + 1
    if best_end - best_start < MIN_TRIMMED:
        return 0, len(sequence)
    return best_start, best_end


def _revcomp(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def align_read(read: str, reference: str, circular: bool = True):
    """Place a read on the plasmid, trying both strands.

    The reference is doubled for a circular plasmid so that a read running
    across the origin aligns in one piece instead of being split or
    rejected.
    """
    target = reference + reference if circular else reference
    best = None
    for strand, query in ((1, read), (-1, _revcomp(read))):
        result = edlib.align(query, target, mode="HW", task="path")
        if result["editDistance"] < 0:
            continue
        identity = 1.0 - result["editDistance"] / max(len(query), 1)
        if best is None or identity > best[1]:
            best = (strand, identity, result, query)
    return best


def _columns(nice: dict, start: int, read_quality: list[int],
             strand: int, read_length: int) -> list[dict]:
    """Every column of the alignment, in the order the read was aligned.

    This is the one place the alignment is interpreted. The difference list
    and the interactive viewer are both derived from it, so the table of
    discrepancies and the picture of the trace cannot disagree about what
    the read says.

    `read` is the index of the base call in the aligned read, or None for a
    base the read is missing: a deleted base has no peak to point at, so
    the viewer places it between its neighbours instead.
    """
    q_aligned = nice["query_aligned"]
    t_aligned = nice["target_aligned"]

    out: list[dict] = []
    ref_index = start
    read_index = 0
    for q_char, t_char in zip(q_aligned, t_aligned):
        if q_char == "-":                       # a base missing from the read
            out.append({"kind": "deletion", "ref": ref_index,
                        "expected": t_char, "observed": "-",
                        "read": None, "after": read_index - 1,
                        "quality": _quality_at(read_quality, read_index,
                                               strand, read_length)})
            ref_index += 1
        elif t_char == "-":                     # an extra base in the read
            out.append({"kind": "insertion", "ref": ref_index,
                        "expected": "-", "observed": q_char,
                        "read": read_index, "after": read_index,
                        "quality": _quality_at(read_quality, read_index,
                                               strand, read_length)})
            read_index += 1
        else:
            out.append({
                "kind": "match" if q_char == t_char else "substitution",
                "ref": ref_index, "expected": t_char, "observed": q_char,
                "read": read_index, "after": read_index,
                "quality": _quality_at(read_quality, read_index, strand,
                                       read_length)})
            ref_index += 1
            read_index += 1
    return out


def _walk(nice: dict, start: int, reference: str, read_quality: list[int],
          strand: int, read_length: int) -> list[tuple]:
    """The columns where the read and the construct disagree."""
    # a deleted base has no read position of its own; it is reported against
    # the base that follows the gap, which is where someone looking at the
    # trace would start
    return [(c["kind"], c["ref"], c["expected"], c["observed"],
             c["after"] + 1 if c["read"] is None else c["read"], c["quality"])
            for c in _columns(nice, start, read_quality, strand, read_length)
            if c["kind"] != "match"]


def _quality_at(quality: list[int], index: int, strand: int,
                read_length: int) -> int:
    """Quality of the base that produced this alignment column.

    On the reverse strand the read was complemented before aligning, so
    position i in the aligned query is position (length - 1 - i) in the
    original trace.
    """
    if not quality:
        return 0
    position = index if strand == 1 else read_length - 1 - index
    if 0 <= position < len(quality):
        return quality[position]
    return 0


def _flank_quality(quality: list[int], index: int, strand: int,
                   read_length: int) -> int:
    """The worst base call within FLANK positions of this one.

    Positions that fall outside the trimmed read count as zero: a gap
    called two bases from where trimming stopped is sitting on the edge
    of the region Mott trimming already judged unreliable, and treating
    that as good neighbourhood would defeat the check.
    """
    worst = None
    for offset in range(-FLANK, FLANK + 1):
        position = index + offset
        if strand == 1:
            inside = 0 <= position < read_length
        else:
            inside = 0 <= read_length - 1 - position < read_length
        value = (_quality_at(quality, position, strand, read_length)
                 if inside else 0)
        worst = value if worst is None else min(worst, value)
    return worst if worst is not None else 0


@dataclass
class CodingRegion:
    """A stretch of the plasmid that codes for a protein.

    A plasmid assembled in one pot from two Golden Gate sites has two of
    these, and a read has to be judged against both: a difference in the
    second gene is every bit as real as one in the first, and a construct
    is only confirmed when both have been read.
    """

    start: int
    length: int
    label: str = ""
    # Where the fragment that was actually ordered sits inside this
    # reading frame. On a SUMO or His-tag fusion most of the frame comes
    # from the vector and is the same in every construct made from it;
    # what the sequencing is there to check is the part that was
    # synthesised. None means it is not known, and the whole frame is
    # then treated as the thing to cover, as it always was.
    insert_start: int | None = None
    insert_length: int = 0


def locate_insert(ordered: str, plasmid: str,
                  anchor: int = 25) -> tuple[int, int] | None:
    """Find the ordered fragment inside the finished plasmid.

    What was ordered is not what ends up in the plasmid: a Golden Gate
    fragment loses its flanks and its Type IIS sites to the digest, and a
    Gibson fragment keeps arms that are vector sequence. So the ordered
    sequence is not searched for whole. An exact anchor is found first and
    then grown outwards as far as the two agree, which gives the
    contiguous stretch of plasmid that came from this order however it was
    flanked.

    Returns (start, length) in plasmid coordinates, or None if no anchor
    of `anchor` bases can be placed at all.
    """
    ordered = ordered.upper()
    plasmid = plasmid.upper()
    if len(ordered) < anchor or not plasmid:
        return None

    found = None
    for index in range(len(ordered) - anchor + 1):
        at = plasmid.find(ordered[index:index + anchor])
        if at >= 0 and plasmid.find(ordered[index:index + anchor], at + 1) < 0:
            found = (index, at)          # unique anchor: no repeat to confuse
            break
    if found is None:
        return None

    index, at = found
    low_o, low_p = index, at
    while low_o > 0 and low_p > 0 and ordered[low_o - 1] == plasmid[low_p - 1]:
        low_o -= 1
        low_p -= 1
    high_o, high_p = index + anchor, at + anchor
    while (high_o < len(ordered) and high_p < len(plasmid)
           and ordered[high_o] == plasmid[high_p]):
        high_o += 1
        high_p += 1
    return low_p, high_p - low_p


def _spans_to_set(spans, n: int) -> set[int]:
    out: set[int] = set()
    for start, end in spans or []:
        for k in range(end - start):
            out.add((start + k) % n)
    return out


def _regions_from(regions, cds_start, cds_length) -> list[CodingRegion]:
    if regions:
        return list(regions)
    if cds_start is not None and cds_length:
        return [CodingRegion(cds_start, cds_length)]
    return []


def check_read(data: bytes, filename: str, reference: str,
               cds_start: int | None = None, cds_length: int = 0,
               circular: bool = True, regions=None) -> ReadResult:
    """Everything that can be said about one .ab1 file for this construct."""
    sequence, quality, _ = parse_ab1(data, filename)
    start, end = mott_trim(sequence, quality)
    trimmed = sequence[start:end]
    trimmed_quality = quality[start:end]
    mean_quality = (sum(trimmed_quality) / len(trimmed_quality)
                    if trimmed_quality else 0.0)

    result = ReadResult(
        name=filename, n_bases=len(sequence), trimmed_from=start,
        trimmed_to=end, mean_quality=mean_quality, strand=1, aligned=False,
    )

    if len(trimmed) < MIN_TRIMMED:
        result.message = (
            f"Only {len(trimmed)} bases survive trimming, so there is nothing "
            "worth aligning. The read failed."
        )
        return result

    best = align_read(trimmed, reference, circular)
    if best is None:
        result.message = "This read could not be aligned to the construct."
        return result

    strand, identity, raw, query = best
    result.strand = strand
    result.identity = identity

    if identity < MIN_IDENTITY:
        result.message = (
            f"Only {100 * identity:.0f}% of this read matches the construct, "
            "which is too little to be a read of it. Either the file belongs "
            "to a different construct, or the clone is not the one intended."
        )
        return result

    n = len(reference)
    location = raw["locations"][0]
    align_start = location[0]
    nice = edlib.getNiceAlignment(raw, query, reference + reference
                                  if circular else reference)

    result.aligned = True
    result.start = align_start % n
    result.end = align_start + (location[1] - location[0] + 1)

    coding = _regions_from(regions, cds_start, cds_length)

    # Where this read has a call it can be held to. Matches and
    # substitutions put a base at that position; a deletion means the read
    # has nothing there, and an insertion consumes no reference, so
    # neither counts as having read the position.
    confident: list[int] = sorted({
        column["ref"] % n
        for column in _columns(nice, align_start, trimmed_quality, strand,
                               len(trimmed))
        if column["quality"] >= COVERAGE_QUALITY
        and column["kind"] in ("match", "substitution")})
    for position in confident:
        if (result.confident_spans
                and position == result.confident_spans[-1][1]):
            result.confident_spans[-1] = (result.confident_spans[-1][0],
                                          position + 1)
        else:
            result.confident_spans.append((position, position + 1))

    for kind, ref_index, expected, observed, read_index, qual in _walk(
            nice, align_start, reference, trimmed_quality, strand,
            len(trimmed)):
        # A substitution rests entirely on its own base call, so a poor
        # one is no evidence of anything and is dropped. A gap is
        # different: dropping it silently is how a real single-base
        # deletion inside a dye blob disappears from the record
        # altogether, which is the one failure nobody would notice. Gaps
        # are reported whatever their quality and marked instead.
        # Below the coverage floor the base was never claimed to be read,
        # so a disagreement there says nothing and is dropped. Between the
        # two thresholds the position *is* counted as covered, so the
        # disagreement has to be shown -- marked uncertain below, so it is
        # visible without condemning the clone.
        if qual < COVERAGE_QUALITY and kind == "substitution":
            continue
        position = ref_index % n
        difference = Difference(
            kind=kind, plasmid_position=position + 1, expected=expected,
            observed=observed, quality=qual, read_position=read_index + 1,
        )
        if kind in ("insertion", "deletion"):
            # An indel also depends on the aligner having placed the gap
            # correctly, and that placement is what poor neighbouring
            # calls undermine -- so the flanks are weighed as well as the
            # call itself.
            difference.flank_quality = _flank_quality(
                trimmed_quality, read_index, strand, len(trimmed))
            difference.uncertain = (difference.flank_quality < MIN_QUALITY
                                    or qual < MIN_QUALITY)
        else:
            # A substitution stands on its own base call. Between the
            # coverage floor and the calling threshold the base counts as
            # read but is not firm enough to condemn a clone on: shown and
            # counted, never decisive. Q15 is one wrong base in thirty-two
            # and a 900-base read has plenty of them.
            difference.uncertain = qual < MIN_QUALITY
        for region in coding:
            offset = (position - region.start) % n
            if offset >= region.length:
                continue
            difference.in_cds = True
            difference.cassette = region.label
            difference.codon_number = offset // 3 + 1
            if kind == "substitution":
                codon_start = region.start + (offset // 3) * 3
                codon = "".join(reference[(codon_start + k) % n]
                                for k in range(3))
                mutated = list(codon)
                mutated[offset % 3] = observed
                difference.aa_expected = str(Seq(codon).translate())
                difference.aa_observed = str(Seq("".join(mutated)).translate())
                difference.silent = (difference.aa_expected
                                     == difference.aa_observed)
            break
        result.differences.append(difference)

    # The headline counts what can change the protein. Differences
    # outside the reading frame are mentioned at the end and listed
    # behind a fold on the page: counting them here makes a clean
    # construct read as a faulty one, which on a plasmid with four
    # kilobases of backbone is the common case.
    inside = [d for d in result.differences if d.in_cds]
    outside = len(result.differences) - len(inside)
    if inside:
        unsure = sum(1 for d in inside if d.uncertain)
        result.message = (
            f"{len(inside)} difference(s) in the reading frame at "
            f"Q{COVERAGE_QUALITY} or better"
            + (f", {unsure} of them gap(s) called next to poor base calls "
               "and shown for inspection rather than counted" if unsure
               else "")
        )
    elif outside:
        result.message = "No difference in the reading frame"
    else:
        result.message = "Agrees with the expected sequence over its length."
    if outside:
        result.message += (f"; {outside} further outside it, which cannot "
                           "change the protein")
    if not result.message.endswith("."):
        result.message += "."
    return result


# --------------------------------------------------------------------------
# the verdict for a construct, from all of its reads together
# --------------------------------------------------------------------------

STATES = {
    "not_sequenced": "not sequenced",
    "partial": "partly covered",
    "confirmed": "confirmed",
    # A synonymous change is not a mismatch. The plasmid differs from
    # what was designed and that is worth seeing, but the protein it
    # encodes is the intended one, so the construct is usable and
    # calling it a mismatch sends people back to the cloning bench for
    # nothing. Its own state, between confirmed and mismatch.
    "silent": "confirmed, silent mutation",
    "mismatch": "mismatch",
    "failed": "reads failed",
}


def _read_positions(read: dict, n: int) -> set[int]:
    """The plasmid positions one read can be held to.

    The Q20-or-better calls where the read has them, which is not the same
    as the span it aligns over: a weak read can span 287 bases and have a
    usable call at only 196 of them. Saying it covered the span is how a
    verdict comes to claim a stretch was "read at Q20 or better" when it
    was not.

    Reports stored before confident spans were recorded have none, and
    fall back to the aligned span so that old records keep the numbers
    they were given rather than dropping to zero. Re-running
    scripts/recheck_reads.py brings them onto the honest figure.
    """
    if not read.get("aligned"):
        return set()
    spans = read.get("confident_spans")
    if spans:
        return _spans_to_set(spans, n)
    if "confident_spans" in read:
        return set()                     # recorded, and genuinely empty
    start, end = read.get("start"), read.get("end")
    if start is None or end is None:
        return set()
    return {(start + k) % n for k in range(end - start)}


def _say(value: float) -> str:
    """A percentage as prose, which also must not round up to 100.

    "100% of the ordered insert was read" next to "partly covered" is the
    same contradiction as before, arrived at through string formatting
    instead of through arithmetic.
    """
    if 99.0 < value < 100.0:
        return f"{value:.1f}%"
    return f"{value:.0f}%"


def _pct(done: int, total: int, missing: int) -> float:
    """A percentage that never says 100 while something is missing.

    round(99.96, 1) is 100.0, and a figure of 100% next to a verdict of
    "partly covered" reads as a contradiction rather than as rounding.
    One base short is shown as 99.9, however many thousand there are.
    """
    value = round(100.0 * done / max(total, 1), 1)
    if missing and value >= 100.0:
        return 99.9
    return value


def _covered_positions(reads: list[dict], n: int) -> set[int]:
    covered: set[int] = set()
    for read in reads:
        covered |= _read_positions(read, n)
    return covered


def verdict(reads: list[dict], plasmid_length: int,
            cds_start: int | None = None, cds_length: int = 0,
            regions=None) -> dict:
    """Combine the reads into one state, and say what is still missing.

    Coverage is measured over the coding sequence, not the whole plasmid:
    nobody sequences the whole backbone, and claiming a construct is
    unconfirmed because its origin of replication was not read would make
    the verdict useless.

    A plasmid with two cassettes has two coding sequences and is only
    confirmed when both have been read, since half a verdict on a
    two-gene plasmid is worse than none.
    """
    if not reads:
        return {"state": "not_sequenced", "covered_pct": 0.0,
                "gaps": [], "n_differences": 0,
                "explanation": "No sequencing read has been uploaded."}

    aligned = [r for r in reads if r.get("aligned")]
    if not aligned:
        return {"state": "failed", "covered_pct": 0.0, "gaps": [],
                "n_differences": 0,
                "explanation": "No uploaded read could be placed on this "
                               "construct."}

    differences = [d for r in aligned for d in r.get("differences", [])]

    # A difference that another read contradicts, over the same base and
    # with a call it can be held to, is not evidence that the clone is
    # wrong -- it is evidence that one of the two traces needs looking at.
    # Pooling the differences without checking this is how a single poor
    # read condemns a construct that two good ones agree about.
    for read in aligned:
        others = [o for o in aligned if o is not read]
        for difference in read.get("differences", []):
            position = (difference.get("plasmid_position") or 0) - 1
            if position < 0:
                continue
            agreeing = [
                o for o in others
                if position % plasmid_length in _read_positions(
                    o, plasmid_length)
                and not any((d.get("plasmid_position") or 0) - 1 == position
                            for d in o.get("differences", []))]
            if agreeing:
                difference["uncertain"] = True
                difference["contradicted_by"] = [
                    o.get("name", "another read") for o in agreeing]

    in_cds = [d for d in differences if d.get("in_cds")]

    coding = _regions_from(regions, cds_start, cds_length)
    if not coding:
        covered = _covered_positions(aligned, plasmid_length)
        pct = 100.0 * len(covered) / max(plasmid_length, 1)
        state = "mismatch" if differences else "partial"
        return {
            "state": state, "covered_pct": round(pct, 1), "gaps": [],
            "n_differences": len(differences),
            "explanation": (
                "This construct has no identified reading frame, so coverage "
                "is reported over the whole plasmid and no verdict is given "
                "on the protein."),
        }

    covered = _covered_positions(aligned, plasmid_length)

    # A read whose every position is already read by the others tells you
    # nothing new. That is worth saying: it usually means a primer was
    # repeated, and the reassurance of "two reads" is not there.
    redundant = []
    for read in aligned:
        mine = _read_positions(read, plasmid_length)
        if not mine:
            continue
        theirs = set()
        for other in aligned:
            if other is not read:
                theirs |= _read_positions(other, plasmid_length)
        if mine <= theirs:
            redundant.append(read.get("name", "a read"))

    total = sum(region.length for region in coding)
    missing_total = 0
    insert_total = 0
    insert_missing = 0
    insert_outside_gap = 0
    insert_span_total = 0
    gap_text: list[str] = []
    per_cassette: list[dict] = []

    for region in coding:
        positions = [(region.start + k) % plasmid_length
                     for k in range(region.length)]
        missing = [i for i, p in enumerate(positions) if p not in covered]
        missing_total += len(missing)

        gaps: list[tuple[int, int]] = []
        for index in missing:
            if gaps and index == gaps[-1][1] + 1:
                gaps[-1] = (gaps[-1][0], index)
            else:
                gaps.append((index, index))
        named = region.label + " " if region.label else ""
        gap_text.extend(f"{named}{a + 1}–{b + 1}"
                        for a, b in gaps if b - a >= 2)

        # The part of this frame that was actually ordered. On a tagged
        # fusion the rest came from the vector and is the same in every
        # construct built from it, so holding the verdict back for it
        # asks the sequencing to prove something the vector already
        # settled.
        ins_missing = None
        if region.insert_start is not None and region.insert_length:
            ins_positions = [(region.insert_start + k) % plasmid_length
                             for k in range(region.insert_length)]
            ins_missing = [p for p in ins_positions if p not in covered]

            # What the verdict waits for is the ordered sequence that
            # codes for something. An ordered fragment does not stop at
            # the stop codon -- it carries its overhang or its homology
            # arm past it -- and those few bases are not what anyone is
            # checking. A difference out there is already reported
            # without being called a mismatch, so a gap out there should
            # not hold the verdict back either. It is still counted and
            # still shown; it just does not gate.
            coding_here = {(region.start + k) % plasmid_length
                           for k in range(region.length)}
            gating = [p for p in ins_positions if p in coding_here]
            insert_span_total += region.insert_length
            insert_total += len(gating)
            insert_missing += len([p for p in gating if p not in covered])
            outside_gap = len(ins_missing) - len(
                [p for p in gating if p not in covered])
            if outside_gap:
                insert_outside_gap += outside_gap

        entry = {
            "label": region.label,
            "covered_pct": _pct(region.length - len(missing), region.length,
                                len(missing)),
        }
        if ins_missing is not None:
            short = len([p for p in gating if p not in covered])
            entry["insert_covered_pct"] = _pct(
                len(gating) - short, len(gating), short)
        per_cassette.append(entry)

    cds_length = total
    pct = _pct(total - missing_total, total, missing_total)

    # What has to be covered before the construct counts as read. Where
    # the ordered fragment is known, that is the thing: the rest of the
    # frame is vector, identical in every construct made from it, and if
    # it were wrong the vector stock would be wrong rather than this
    # clone. Where it is not known, the whole frame stands, as before.
    insert_pct = (_pct(insert_total - insert_missing, insert_total,
                       insert_missing) if insert_total else None)
    judged_on_insert = bool(insert_total)
    required_missing = insert_missing if judged_on_insert else missing_total

    def _scope() -> str:
        if not judged_on_insert:
            return f"The whole coding sequence, {cds_length} bp,"
        return (f"The whole of the ordered insert, {insert_total} bp of the "
                f"{cds_length} bp reading frame,")

    def _rest_note() -> str:
        parts = []
        if judged_on_insert and missing_total:
            parts.append(
                f"{_say(pct)} of the whole reading frame is covered; the "
                "remainder is vector sequence, which this construct shares "
                "with every other one built in it.")
        if insert_outside_gap:
            # The ordered fragment runs past the stop codon by its
            # overhang or its homology arm. Those bases are reported but
            # do not hold the verdict back, the same way a difference out
            # there is reported without being called a mismatch.
            parts.append(
                f"{insert_outside_gap} base(s) of the ordered sequence "
                "lying outside the reading frame were not read; nothing "
                "out there changes the protein.")
        return (" " + " ".join(parts)) if parts else ""

    # A difference inside the coding sequence that does not change the
    # amino acid is a different finding from one that does, and only the
    # second means the construct is wrong.
    # A gap called next to poor base calls is almost always the
    # basecaller, not the clone. It is shown and counted, but it does not
    # by itself condemn the construct: the honest statement is "look at
    # this trace", not "this construct is wrong".
    uncertain = [d for d in in_cds if d.get("uncertain")]
    solid = [d for d in in_cds if not d.get("uncertain")]
    silent = [d for d in solid if d.get("silent")]
    changing = [d for d in solid if not d.get("silent")]

    def _outside() -> str:
        # Nothing. A difference outside the reading frame cannot change
        # the protein, so it does not belong in the sentence that says
        # whether the clone is good: it only makes a clean verdict read
        # as though something were wrong. The count goes out in
        # n_outside, and the page keeps the detail behind a fold.
        return ""

    def _silent_note() -> str:
        if not silent:
            return ""
        return (f" {len(silent)} silent (synonymous) change(s): "
                + "; ".join(d["text"] for d in silent[:3])
                + ("…" if len(silent) > 3 else "") + ".")

    def _uncertain_note() -> str:
        if not uncertain:
            return ""
        disputed = [d for d in uncertain if d.get("contradicted_by")]
        blobs = [d for d in uncertain if not d.get("contradicted_by")]
        parts = []
        if blobs:
            parts.append(
                f"{len(blobs)} gap(s) were called next to low-quality base "
                "calls and are not counted as mismatches; look at the trace "
                "before trusting or dismissing them: "
                + "; ".join(f"position {d['plasmid_position']}"
                            for d in blobs[:3])
                + ("…" if len(blobs) > 3 else "") + ".")
        if disputed:
            parts.append(
                f"{len(disputed)} difference(s) are contradicted by another "
                "read of the same base and are not counted as mismatches: "
                + "; ".join(
                    f"position {d['plasmid_position']} "
                    f"(read cleanly by {', '.join(d['contradicted_by'][:2])})"
                    for d in disputed[:3])
                + ("…" if len(disputed) > 3 else "")
                + ". One of the two traces is wrong; look at both.")
        return (" " + " ".join(parts)) if parts else ""

    if changing:
        state = "mismatch"
        explanation = (
            f"{len(changing)} difference(s) inside the coding sequence "
            "change the protein: "
            + "; ".join(d["text"] for d in changing[:4])
            + ("…" if len(changing) > 4 else "")
        ) + _silent_note() + _uncertain_note()
    elif silent and not required_missing:
        state = "silent"
        explanation = (
            f"{_scope()} was read at Q{COVERAGE_QUALITY} or better. The "
            "protein "
            "is the intended one."
            + _silent_note()
            + " The plasmid differs from the designed sequence, but not in "
              "what it encodes." + _rest_note() + _uncertain_note()
            + _outside()
        )
    elif not required_missing:
        state = "confirmed"
        explanation = (
            f"{_scope()} was read at Q{COVERAGE_QUALITY} or better with no "
            "differences."
        )
        explanation += _rest_note() + _uncertain_note()
    else:
        state = "partial"
        shown = insert_pct if judged_on_insert else pct
        explanation = (
            f"{_say(shown)} of "
            + ("the ordered insert" if judged_on_insert
               else "the coding sequence")
            + " was read"
            + (", and the protein is unchanged where it was read."
               + _silent_note() if silent
               else ", with no differences where it was read.")
            + " Not yet covered: "
            + (", ".join(f"bases {g}" for g in gap_text[:4])
               if gap_text else f"{required_missing} scattered bases")
            + ". A second read from the other end usually closes this."
            + _uncertain_note()
        )

    if redundant:
        explanation += (
            f" {'Read' if len(redundant) == 1 else 'Reads'} "
            + ", ".join(redundant)
            + (" adds" if len(redundant) == 1 else " add")
            + " no coverage the others do not already have.")

    out = {"state": state, "covered_pct": round(pct, 1),
           "gaps": gap_text[:8], "n_differences": len(differences),
           "n_in_cds": len(in_cds), "n_silent": len(silent),
           "n_changing": len(changing), "n_uncertain": len(uncertain),
           "explanation": explanation,
           "redundant_reads": redundant,
           "n_outside": len(differences) - len(in_cds),
           "cassettes": per_cassette if len(per_cassette) > 1 else []}
    if insert_pct is not None:
        out["insert_covered_pct"] = round(insert_pct, 1)
        out["insert_length"] = insert_total
    return out


# --------------------------------------------------------------------------
# chromatograms
# --------------------------------------------------------------------------

CHANNEL_COLOURS = {"A": "#2f8f3e", "C": "#2f6bb0", "G": "#1d1c1a",
                   "T": "#b8332a"}

COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def raw_trace(data: bytes) -> dict:
    """Base calls, qualities, peak positions and the four channels."""
    record = SeqIO.read(io.BytesIO(data), "abi")
    raw = record.annotations.get("abif_raw", {})
    order = raw.get("FWO_1", b"GATC")
    if isinstance(order, bytes):
        order = order.decode()

    channels: dict[str, list[int]] = {}
    for index, base in enumerate(order):
        values = raw.get(f"DATA{9 + index}")
        if values:
            channels[base] = [int(v) for v in values]

    locations = [int(p) for p in (raw.get("PLOC2") or raw.get("PLOC1") or [])]
    quality = list(record.letter_annotations.get("phred_quality", []))
    bases = str(record.seq).upper()
    if len(quality) != len(bases):
        quality = [0] * len(bases)
    return {"bases": bases, "quality": quality, "locations": locations,
            "channels": channels}


def _flip_for_display(trace: dict) -> dict:
    """Reverse-complement a trace so it reads in the construct's direction.

    A reverse read is shown reverse-complemented, which is what every
    sequencing viewer does: the point of the picture is to compare the read
    with the expected sequence, and that comparison is unreadable if one of
    them runs backwards. Complementing the sequence means the dye channels
    swap too — what was measured as an A is displayed as a T.
    """
    n_points = max((len(v) for v in trace["channels"].values()), default=0)
    channels = {}
    for base, values in trace["channels"].items():
        channels[COMPLEMENT.get(base, base)] = list(reversed(values))
    n_bases = len(trace["bases"])
    return {
        "bases": _revcomp(trace["bases"]),
        "quality": list(reversed(trace["quality"])),
        "locations": [n_points - 1 - p
                      for p in reversed(trace["locations"])],
        "channels": channels,
        "n_bases": n_bases,
    }


def trace_view(data: bytes, filename: str, reference: str,
               cds_start: int | None = None, cds_length: int = 0,
               circular: bool = True, max_points: int = 60000,
               regions=None) -> dict:
    """Everything the interactive viewer needs for one read, in one call.

    The read is returned in the construct's own direction, with the
    expected sequence beside it column by column, so the browser only has
    to draw what it is given and never has to reason about strands.
    """
    trace = raw_trace(data)
    sequence, quality = trace["bases"], trace["quality"]
    trim_from, trim_to = mott_trim(sequence, quality)

    best = align_read(sequence[trim_from:trim_to], reference, circular) \
        if trim_to - trim_from >= MIN_TRIMMED else None
    strand = best[0] if best else 1
    aligned = bool(best) and best[1] >= MIN_IDENTITY

    display = _flip_for_display(trace) if (aligned and strand == -1) else trace
    n_bases = len(display["bases"])
    if aligned and strand == -1:
        # the trimmed window is measured from the other end once flipped
        display_from, display_to = n_bases - trim_to, n_bases - trim_from
    else:
        display_from, display_to = trim_from, trim_to

    columns: list[dict] = []
    n = len(reference)
    if aligned:
        _, _, result, query = best
        align_start = result["locations"][0][0]
        nice = edlib.getNiceAlignment(
            result, query, reference + reference if circular else reference)
        trimmed_quality = quality[trim_from:trim_to]
        for column in _columns(nice, align_start, trimmed_quality, strand,
                               trim_to - trim_from):
            read_index = column["read"]
            entry = {
                "k": column["kind"][0],          # m, s, i or d
                "p": column["ref"] % n + 1,      # 1-based plasmid position
                "e": column["expected"],
                "o": column["observed"],
                "q": column["quality"],
                # index of the base call in the displayed read
                "r": None if read_index is None else display_from + read_index,
                "a": display_from + column["after"],
            }
            for region in _regions_from(regions, cds_start, cds_length):
                offset = (column["ref"] % n - region.start) % n
                if offset < region.length:
                    entry["c"] = offset // 3 + 1     # codon number
                    if region.label:
                        entry["k"] = entry["k"]       # kind is unchanged
                        entry["g"] = region.label     # which gene
                    break
            columns.append(entry)

    # A channel is a few tens of thousands of points at most, but a long
    # capillary run on an old machine can be longer; thin it rather than
    # send a megabyte, since at that length a single point is far narrower
    # than a screen pixel anyway.
    step = 1
    n_points = max((len(v) for v in display["channels"].values()), default=0)
    if n_points > max_points:
        step = (n_points // max_points) + 1

    return {
        "filename": filename,
        "strand": strand if aligned else 0,
        "flipped": bool(aligned and strand == -1),
        "aligned": aligned,
        "n_bases": n_bases,
        "bases": display["bases"],
        "quality": display["quality"],
        "locations": display["locations"],
        "channels": {base: values[::step]
                     for base, values in display["channels"].items()},
        "point_step": step,
        "trimmed_from": display_from,
        "trimmed_to": display_to,
        "columns": columns,
        "min_quality": MIN_QUALITY,
        "coverage_quality": COVERAGE_QUALITY,
        "colours": CHANNEL_COLOURS,
    }

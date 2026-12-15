"""Locating the expression ORF and deriving the mature protein.

A vector declares two things that drive this module:

  orf_anchor     a short DNA sequence that occurs exactly once in the
                 assembled construct and begins at the start codon of the
                 expression cassette

  processing     an ordered list of cleavage events applied to the
                 translated product, e.g. signal peptidase, Kex2, Ste13,
                 TEV, SUMO protease

Each event is a dict:

  {"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N",
   "required": true}

`cut_after` is the number of residues of the match that stay with the
N-terminal piece. `terminus` says which piece is kept as the mature
protein: "N" keeps everything downstream of the cut (the usual case for an
N-terminal tag), "C" keeps everything upstream (for a C-terminal tag).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from Bio.Seq import Seq

from .assembly import AssemblyError, revcomp

STOP = "*"


# The cleavage steps offered as checkboxes. Order matters twice over: it is
# the order they are listed in, and the order they are applied in, which is
# the order they happen in the cell or the tube. Signal processing comes
# before tag removal; a C-terminal tag is cut last.
#
# Each entry is a complete step for apply_processing, so the recipe built
# from a set of ticked boxes needs no further interpretation.
CLEAVAGE_PRESETS: list[dict] = [
    {
        "key": "kex2",
        "label": "Kex2 (secretion, after the alpha-factor pro-region)",
        "hint": "Cuts after KR. Yeast secretion vectors such as pPICZalpha.",
        "step": {"name": "Kex2", "motif": "KR", "cut_after": 2,
                 "terminus": "N", "required": True},
    },
    {
        "key": "ste13",
        "label": "Ste13 (EA repeat trimming, after Kex2)",
        "hint": "Removes the EAEA spacer. Often incomplete in practice, so "
                "this step is optional and will not fail the construct.",
        "step": {"name": "Ste13", "motif": "^(EA)+", "cut_after": "end",
                 "terminus": "N", "required": False},
    },
    {
        "key": "signal_peptidase",
        "label": "Signal peptidase (own cleavage site, given below)",
        "hint": "For a vector with its own signal peptide: give the last "
                "few residues of the signal in the advanced field.",
        "step": {"name": "Signal peptidase", "motif": "A[AS]A", "cut_after": 3,
                 "terminus": "N", "required": False},
    },
    {
        "key": "sumo",
        "label": "SUMO protease / Ulp1 (N-terminal SUMO tag)",
        "hint": "Cuts after the diglycine that ends the SUMO domain, "
                "leaving no scar. Matches yeast Smt3 (...EQIGG) and human "
                "SUMO1 (...EQTGG), SUMO2 and SUMO3 (...QQTGG).",
        # The motif is the last five residues of the SUMO domain, not the
        # bare diglycine. Ulp1 reads the fold rather than a linear site,
        # so any short stand-in is a compromise -- but "GG" is the wrong
        # one: a GS linker in the insert holds a dozen of them, and
        # whichever copy such a motif picks, it will sometimes be one
        # inside the protein. Cutting there removes most of what was
        # made, and does it quietly, since the mass, extinction
        # coefficient and A280 are all then computed from the remnant.
        #
        # Five residues are enough to be unique in practice and still
        # cover the SUMO proteins people actually fuse to. The C-terminal
        # sequences are from UniProt: Smt3 Q12306 (...DIIEAHREQIGG),
        # SUMO1 P63165 (...DVIEVYQEQTGG), SUMO2 P61956 and SUMO3 P55854
        # (...DTIDVFQQQTGG). For an engineered variant that does not
        # match, put its own C-terminus in the advanced field.
        "step": {"name": "SUMO protease", "motif": "[EQ]Q[IT]GG",
                 "cut_after": "end", "terminus": "N", "required": True},
    },
    {
        "key": "tev_n",
        "label": "TEV, N-terminal tag (ENLYFQ/S or /G)",
        "hint": "Cuts between Q and the next residue, which stays on the "
                "protein. Everything before it is removed.",
        "step": {"name": "TEV", "motif": "ENLY[FY]Q", "cut_after": 6,
                 "terminus": "N", "required": True},
    },
    {
        "key": "tev_c",
        "label": "TEV, C-terminal tag (ENLYFQ before the tag)",
        "hint": "Keeps everything up to and including the ENLYFQ scar and "
                "removes the tag after it.",
        "step": {"name": "TEV", "motif": "ENLY[FY]Q", "cut_after": 6,
                 "terminus": "C", "required": True},
    },
    {
        "key": "hrv3c_n",
        "label": "HRV 3C / PreScission, N-terminal tag (LEVLFQ/GP)",
        "hint": "Cuts between Q and G, leaving GP on the protein.",
        "step": {"name": "HRV 3C", "motif": "LEVLFQ", "cut_after": 6,
                 "terminus": "N", "required": True},
    },
    {
        "key": "hrv3c_c",
        "label": "HRV 3C / PreScission, C-terminal tag",
        "hint": "Removes everything after the LEVLFQ site.",
        "step": {"name": "HRV 3C", "motif": "LEVLFQ", "cut_after": 6,
                 "terminus": "C", "required": True},
    },
    {
        "key": "thrombin",
        "label": "Thrombin (LVPR/GS), N-terminal tag",
        "hint": "Cuts between R and G.",
        "step": {"name": "Thrombin", "motif": "LVPR", "cut_after": 4,
                 "terminus": "N", "required": True},
    },
    {
        "key": "enterokinase",
        "label": "Enterokinase (DDDDK), N-terminal tag",
        "hint": "Cuts after the lysine, leaving no scar.",
        "step": {"name": "Enterokinase", "motif": "DDDDK", "cut_after": 5,
                 "terminus": "N", "required": True},
    },
    {
        "key": "factor_xa",
        "label": "Factor Xa (I[DE]GR), N-terminal tag",
        "hint": "Cuts after the arginine, leaving no scar.",
        "step": {"name": "Factor Xa", "motif": "I[DE]GR", "cut_after": 4,
                 "terminus": "N", "required": True},
    },
]

PRESETS_BY_KEY = {entry["key"]: entry for entry in CLEAVAGE_PRESETS}


def build_recipe(keys) -> list[dict]:
    """Turn a set of ticked checkbox keys into a processing recipe.

    The result is always in the canonical order of CLEAVAGE_PRESETS, not
    the order the form happened to submit them in, because the steps are
    applied in sequence and signal processing has to precede tag removal.
    """
    chosen = {k for k in (keys or []) if k in PRESETS_BY_KEY}
    return [dict(entry["step"]) for entry in CLEAVAGE_PRESETS
            if entry["key"] in chosen]


def recipe_keys(recipe: list[dict]) -> set[str]:
    """Which checkboxes correspond to an existing recipe, for re-display."""
    keys = set()
    for step in recipe or []:
        for entry in CLEAVAGE_PRESETS:
            preset = entry["step"]
            if (step.get("name") == preset["name"]
                    and step.get("motif") == preset["motif"]
                    and step.get("terminus", "N") == preset["terminus"]):
                keys.add(entry["key"])
                break
    return keys


def recipe_is_standard(recipe: list[dict]) -> bool:
    """True when a recipe can be represented exactly by the checkboxes."""
    return build_recipe(recipe_keys(recipe)) == [dict(s) for s in (recipe or [])]


@dataclass
class CleavageStep:
    name: str
    position: int          # residue index in the preceding sequence
    product: str           # sequence after this step
    note: str = ""
    # which end came off, and how much of it. Kept as fields rather than
    # left inside `note` because the construct page states this next to
    # the mature protein and reading it back out of a sentence would be
    # one regex away from wrong.
    terminus: str = "N"
    removed: int = 0


@dataclass
class TranslationResult:
    cds: str                       # DNA of the ORF including the stop codon
    cds_start: int                 # 0-based start in the construct
    full_protein: str              # translated, stop removed
    mature_protein: str            # after all processing steps
    steps: list[CleavageStep] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    # things worth saying that are not problems — an insert that brought
    # its own stop codon, for instance
    notes: list[str] = field(default_factory=list)
    internal_sites: list[tuple[str, int]] = field(default_factory=list)


def locate_orf(construct: str, anchor: str, circular: bool = True) -> int:
    """Return the 0-based start of the ORF, found via the vector's anchor."""
    anchor = anchor.upper().replace(" ", "")
    if not anchor:
        raise AssemblyError("The vector has no ORF anchor defined.")

    search = construct + construct[: len(anchor)] if circular else construct
    hits = [m.start() for m in re.finditer(f"(?={re.escape(anchor)})", search)
            if m.start() < len(construct)]
    rc_hits = [m.start() for m in re.finditer(f"(?={re.escape(revcomp(anchor))})", search)
               if m.start() < len(construct)]

    if not hits and rc_hits:
        raise AssemblyError(
            "The ORF anchor is only found on the reverse strand of the product. "
            "The insert is probably in the wrong orientation."
        )
    if not hits:
        raise AssemblyError(
            "The ORF anchor from the vector is not present in the assembled "
            "product. Either the assembly removed the start codon or the "
            "anchor stored on the vector is wrong."
        )
    if len(hits) > 1:
        raise AssemblyError(
            f"The ORF anchor occurs {len(hits)} times in the product; it must be "
            "unique. Lengthen the anchor stored on the vector."
        )
    return hits[0]


def translate_orf(construct: str, start: int, circular: bool = True,
                  max_aa: int = 20000) -> tuple[str, str, list[str]]:
    """Translate from `start` to the first in-frame stop codon.

    Returns (cds_including_stop, protein, warnings).
    """
    warnings: list[str] = []
    n = len(construct)
    codons: list[str] = []
    i = start
    steps = 0
    while steps < max_aa:
        if circular:
            codon = "".join(construct[(i + k) % n] for k in range(3))
        else:
            if i + 3 > n:
                break
            codon = construct[i:i + 3]
        codons.append(codon)
        if codon in ("TAA", "TAG", "TGA"):
            break
        i += 3
        steps += 1
    else:
        warnings.append("No stop codon found within 20000 codons; translation truncated.")

    cds = "".join(codons)
    protein = str(Seq(cds).translate(to_stop=False))
    if protein.endswith(STOP):
        protein = protein[:-1]
    elif not warnings:
        warnings.append("The open reading frame runs off the end of the sequence.")

    if not cds.startswith("ATG"):
        # Deliberately vague about the remedy: the same translation runs
        # for an assembled construct, where the anchor is at fault, and
        # for an uploaded plasmid, where the reading frame was picked from
        # the file. Naming the wrong one sends people to the wrong screen.
        warnings.append(
            f"The reading frame does not start with ATG (found {cds[:3]}). "
            "Either the wrong cassette was picked, or this gene really does "
            "start with an alternative codon."
        )
    if STOP in protein:
        idx = protein.index(STOP)
        warnings.append(
            f"Premature stop codon at residue {idx + 1}. The insert is very likely "
            "out of frame with the vector cassette."
        )
    return cds, protein, warnings


def _find_matches(protein: str, motif: str) -> list[re.Match]:
    """All matches of a motif, including overlapping ones."""
    return [m.group(1) and m or m
            for m in re.finditer(f"(?=({motif}))", protein)]


def _find_motif(protein: str, motif: str) -> list[int]:
    return [m.start() for m in re.finditer(f"(?={motif})", protein)]


def _match_length(protein: str, motif: str, pos: int) -> int:
    """Length of the motif match starting at pos, for variable-length motifs."""
    m = re.match(motif, protein[pos:])
    return len(m.group(0)) if m else 0


# Methionine aminopeptidase takes the initiator methionine off the nascent
# chain when the second residue is small enough to fit its pocket. The set
# below is from Frottin et al., Mol. Cell. Proteomics 5 (2006) 2336 — Ala,
# Cys, Gly, Pro, Ser, Thr, Val — which is the same rule Hirel et al. (PNAS
# 1989) stated as a side-chain length cutoff. It is not all-or-nothing:
# alanine is cleaved in about 97% of proteins, threonine 69% and valine
# 64%, and about 13% of eligible proteins keep the methionine anyway. So
# this is a prediction about the dominant species, not a certainty, and it
# is worth 131 Da on the mass either way.
#
# MAP is present in every expression host used here, so this does not
# depend on which one a vector names.
MAP_PENULTIMATE = set("ACGPSTV")

#: Residues where cleavage is reported but incomplete, worth saying so.
MAP_PARTIAL = {"T": "69%", "V": "64%"}


def met_excision(protein: str) -> tuple[bool, str]:
    """Whether the host takes the initiator methionine off, and a note.

    This is reported, not applied. Every sequence on the page is the one
    the gene encodes, processed by the proteases the vector declares, and
    the properties are computed from it; the methionine is the one
    modification nobody chooses and nobody can control, it happens only
    partly, and it is worth 131 Da and almost nothing else. So the
    prediction belongs beside the mass rather than inside the sequence —
    the mass with the methionine is a fact about the construct, the mass
    without it is a guess about the population.

    "The methionine stays" is as much a result as "it comes off" when you
    are about to match a spectrum, so there is a note either way.
    """
    if not protein or protein[0] != "M" or len(protein) < 2:
        return False, ""

    second = protein[1]
    if second not in MAP_PENULTIMATE:
        return False, (
            f"The initiator methionine stays on: methionine aminopeptidase "
            f"does not cut when the second residue is {second}.")

    note = (f"Methionine aminopeptidase removes the initiator methionine "
            f"in the host, because the second residue is {second}.")
    partial = MAP_PARTIAL.get(second)
    if partial:
        note += (f" With {second} there, cleavage is reported for about "
                 f"{partial} of proteins, so expect both species.")
    return True, note


def apply_processing(protein: str, recipe: list[dict]) -> tuple[str, list[CleavageStep], list[str]]:
    """Apply the vector's cleavage recipe and return the mature protein."""
    current = protein
    steps: list[CleavageStep] = []
    warnings: list[str] = []

    for event in recipe or []:
        name = event.get("name", "cleavage")
        motif = event.get("motif", "")
        raw_cut = event.get("cut_after", "end")
        terminus = event.get("terminus", "N").upper()
        required = bool(event.get("required", True))
        occurrence = event.get("occurrence", "first")

        if not motif:
            warnings.append(f"{name}: no motif defined, step skipped.")
            continue

        hits = _find_motif(current, motif)
        if not hits:
            msg = f"{name}: site {motif} not found in the sequence."
            if required:
                warnings.append(msg + " Mature protein could not be derived past this step.")
                break
            warnings.append(msg + " Optional step, skipped.")
            continue

        if len(hits) > 1:
            warning = (f"{name}: {len(hits)} copies of {motif} present; "
                       f"using the {occurrence} one.")
            if occurrence != "first" and terminus == "N":
                # The site of an N-terminal tag is near the N-terminus by
                # construction. Taking a later copy cuts into the protein
                # itself, which is how a short motif like GG -- common in a
                # GS linker -- ends up removing most of what was made.
                warning += (" An N-terminal tag is cleaved at the first "
                            "copy; a later one lies inside the protein.")
            else:
                warning += " Check for an unintended internal site."
            warnings.append(warning)
        pos = hits[0] if occurrence == "first" else hits[-1]

        # "end" means cut at the end of whatever the motif matched, which is
        # what a variable-length motif such as the Ste13 (EA) repeat needs.
        if raw_cut == "end":
            cut_after = _match_length(current, motif, pos)
        else:
            try:
                cut_after = int(raw_cut)
            except (TypeError, ValueError):
                warnings.append(f"{name}: cut_after {raw_cut!r} is not a number "
                                "or \"end\"; step skipped.")
                continue
        cut = pos + cut_after

        if terminus == "N":
            product = current[cut:]
            removed = cut
            note = f"removed {cut} N-terminal residues"
        else:
            product = current[:cut]
            removed = len(current) - cut
            note = f"removed {removed} C-terminal residues"

        if not product:
            warnings.append(f"{name}: cleavage leaves an empty product; step skipped.")
            continue

        steps.append(CleavageStep(name=name, position=cut, product=product,
                                  note=note, terminus=terminus,
                                  removed=removed))
        current = product

    return current, steps, warnings


def flag_internal_sites(mature: str, recipe: list[dict]) -> list[tuple[str, int]]:
    """Report protease sites that survive into the mature protein.

    Only the proteases this vector actually applies are checked. Scanning
    for every known protease would flag, for example, a Kex2 motif in a
    protein expressed in E. coli, which never meets Kex2; warnings nobody
    can act on are how real warnings come to be ignored. A site that is
    still present after cleavage, for a protease that is genuinely used, is
    a real problem: the same protease will cut there too.
    """
    found: list[tuple[str, int]] = []
    for event in recipe or []:
        motif = event.get("motif", "")
        if not motif:
            continue
        name = event.get("name", "cleavage")
        for pos in _find_motif(mature, motif):
            found.append((name, pos + 1))
    return sorted(found, key=lambda t: t[1])


# How close to the end of the insert a stop codon has to be before it is
# taken as the stop the gene was ordered with, rather than a premature one.
# A few codons of slack covers a trailing linker or the junction overhang.
OWN_STOP_SLACK = 15


def check_stop_position(construct: str, cds_start: int, cds: str,
                        end_anchor: str, circular: bool = True,
                        insert_span: tuple[int, int] | None = None
                        ) -> tuple[list[str], list[str]]:
    """Verify that the stop codon falls where the vector expects it.

    This is the check that catches a frameshifted junction. A wrong
    overhang or a stray base changes the frame, the ribosome runs into
    some other stop, and the ORF stops at the wrong place. Translating
    alone would not notice: it just returns a shorter protein. Comparing
    the observed stop with a fixed element downstream of the cassette
    makes the error visible.

    There is one perfectly ordinary reason for the stop to come early,
    though, and it is common: **the ordered gene includes its own stop
    codon**. Translation then ends inside the insert, the vector's own
    stop is never reached, and the distance between the two is whatever
    the design happens to make it — frequently not a multiple of three.
    Reading that as a frameshift would be wrong, and alarming. So when the
    stop sits at the end of the insert it is reported as what it is: the
    C-terminal tag the vector would have added is simply not translated.

    Returns (warnings, notes).
    """
    end_anchor = (end_anchor or "").upper().replace(" ", "")
    if not end_anchor:
        return [], []

    n = len(construct)
    search = construct + construct[: len(end_anchor)] if circular else construct
    hits = [m.start() for m in re.finditer(f"(?={re.escape(end_anchor)})", search)
            if m.start() < n]
    if len(hits) != 1:
        return ([f"The ORF end anchor occurs {len(hits)} times in the product; "
                 "expected exactly one, so the stop position could not be "
                 "verified."], [])

    expected = hits[0]
    observed = (cds_start + len(cds)) % n
    if observed == expected:
        return [], []

    # Did the insert bring its own stop codon?
    if insert_span:
        start, end = insert_span[0] % n, insert_span[1] % n
        stop_at = (observed - 3) % n
        inside = ((start <= stop_at < end) if start < end
                  else (stop_at >= start or stop_at < end))
        if inside:
            # How far the stop sits from the insert's 3' end. Signed: a
            # negative value means it finishes just *past* that end, which
            # happens whenever the junction falls inside the stop codon
            # itself — a Gibson insert's span excludes the homology arms,
            # so the boundary lands wherever it lands. Taking this modulo
            # the plasmid length turned a one-base overhang into "5697 bp
            # before its 3' end".
            tail = (end - observed) % n
            if tail > n // 2:
                tail -= n
            if -3 <= tail <= OWN_STOP_SLACK:
                return [], [
                    "The ordered insert carries its own stop codon, so "
                    "translation ends there rather than at the vector's "
                    "stop. Anything the cassette would have added after the "
                    "insert — a C-terminal tag, for instance — is not part "
                    "of this protein."
                ]
            shift = (observed - expected) % n
            if shift > n // 2:
                shift -= n
            frame = (
                " The shift from where this vector puts the stop is not a "
                "multiple of three, so the junction is out of frame; check "
                "the overhangs."
                if abs(shift) % 3 else
                " The frame is intact, so this is a premature stop inside "
                "the gene rather than a frameshift."
            )
            return ([
                f"Translation stops inside the insert, {abs(tail)} bp before "
                "its 3' end — not where a stop codon would have been ordered."
                + frame
            ], [])

    offset = (observed - expected) % n
    if offset > n // 2:
        offset -= n
    detail = (f"The stop codon sits {abs(offset)} bp "
              f"{'downstream' if offset > 0 else 'upstream'} of where this vector "
              "puts it.")
    if abs(offset) % 3:
        detail += (" The shift is not a multiple of three, so the insert is out of "
                   "frame with the cassette. Check the junction overhangs.")
    else:
        detail += (" The frame is intact, so this is a length difference rather "
                   "than a frameshift; confirm it is intended.")
    return [detail], []


def process_construct(construct: str, orf_anchor: str, recipe: list[dict],
                      circular: bool = True, orf_end_anchor: str = "",
                      insert_span: tuple[int, int] | None = None
                      ) -> TranslationResult:
    start = locate_orf(construct, orf_anchor, circular)
    cds, full, warnings = translate_orf(construct, start, circular)
    stop_warnings, notes = check_stop_position(
        construct, start, cds, orf_end_anchor, circular, insert_span)
    warnings += stop_warnings
    mature, steps, more_warnings = apply_processing(full, recipe)
    internal = flag_internal_sites(mature, recipe)
    return TranslationResult(
        cds=cds,
        cds_start=start,
        full_protein=full,
        mature_protein=mature,
        steps=steps,
        warnings=warnings + more_warnings,
        notes=notes,
        internal_sites=internal,
    )


# --------------------------------------------------------------------------
# Finding the expression ORF in a plasmid that was uploaded whole
# --------------------------------------------------------------------------

@dataclass
class OrfCandidate:
    start: int                 # 0-based, in the given top-strand coordinates
    strand: int                # 1 or -1
    length_aa: int
    protein: str
    source: str                # "annotation" or "longest open reading frame"
    label: str = ""
    # where the feature sits, so tags inside it can be recognised
    span: tuple[int, int] | None = None

    @property
    def key(self) -> str:
        return f"{self.start}:{self.strand}"

    def describe(self) -> str:
        where = f"{self.start + 1}, {'forward' if self.strand == 1 else 'reverse'} strand"
        name = f"{self.label} — " if self.label else ""
        return (f"{name}{self.length_aa} aa, starts at {where} "
                f"({self.source})")


def find_orfs(sequence: str, circular: bool = True,
              min_aa: int = 60, limit: int = 12) -> list[OrfCandidate]:
    """Open reading frames in a plasmid, longest first.

    Both strands are searched, and a reading frame is allowed to run across
    the origin of a circular sequence, because a cassette cloned over the
    numbering origin is perfectly ordinary and would otherwise be missed.
    """
    sequence = sequence.upper()
    n = len(sequence)
    found: list[OrfCandidate] = []

    for strand in (1, -1):
        strand_seq = sequence if strand == 1 else revcomp(sequence)
        search = strand_seq + strand_seq[:3] if circular else strand_seq
        for match in re.finditer("(?=ATG)", search):
            start = match.start()
            if start >= n:
                continue
            protein_chars: list[str] = []
            i = start
            steps = 0
            stopped = False
            while steps < n // 3 + 1:
                if circular:
                    codon = "".join(strand_seq[(i + k) % n] for k in range(3))
                else:
                    if i + 3 > n:
                        break
                    codon = strand_seq[i:i + 3]
                if codon in ("TAA", "TAG", "TGA"):
                    stopped = True
                    break
                protein_chars.append(str(Seq(codon).translate()))
                i += 3
                steps += 1
            if not stopped or len(protein_chars) < min_aa:
                continue
            # report the start in the coordinates of the sequence as given
            top_start = start if strand == 1 else (n - 1 - start)
            found.append(OrfCandidate(
                start=top_start, strand=strand,
                length_aa=len(protein_chars),
                protein="".join(protein_chars),
                source="longest open reading frame",
            ))

    # keep the longest frame for each stop codon rather than every internal ATG
    best: dict[tuple[int, int], OrfCandidate] = {}
    for orf in found:
        end_key = (orf.strand, (orf.start + orf.strand * 3 * orf.length_aa) % max(n, 1))
        current = best.get(end_key)
        if current is None or orf.length_aa > current.length_aa:
            best[end_key] = orf

    # Longest first, except that a reading frame carrying a purification
    # tag is the one somebody cloned. On a real plasmid the longest open
    # reading frame is usually lacI or a resistance marker.
    ordered = sorted(best.values(),
                     key=lambda o: (-_tagged_protein(o.protein), -o.length_aa))
    return ordered[:limit]


# What a tagged construct looks like from the protein alone, for a plasmid
# with no usable annotation.
PROTEIN_TAGS = ("HHHHHH", "ENLYFQ", "LEVLFQGP", "DDDDK", "IEGR", "LVPRGS",
                "WSHPQFEK")


def _tagged_protein(protein: str) -> int:
    return 1 if any(tag in protein for tag in PROTEIN_TAGS) else 0


def annotated_cds(genbank_text: str, sequence: str) -> list[OrfCandidate]:
    """CDS features from an uploaded GenBank file, which beat any guess."""
    if not genbank_text.strip():
        return []
    import io

    from Bio import SeqIO

    try:
        record = next(SeqIO.parse(io.StringIO(genbank_text), "genbank"))
    except (StopIteration, ValueError):
        return []

    out: list[OrfCandidate] = []
    for feature in record.features:
        if feature.type != "CDS":
            continue
        try:
            start = int(feature.location.start)
            end = int(feature.location.end)
        except TypeError:
            continue
        strand = -1 if feature.location.strand == -1 else 1
        piece = sequence[start:end]
        if strand == -1:
            piece = revcomp(piece)
        protein = str(Seq(piece).translate(to_stop=True))
        if not protein:
            continue
        label = (feature.qualifiers.get("label")
                 or feature.qualifiers.get("gene")
                 or feature.qualifiers.get("product") or ["CDS"])[0]
        out.append(OrfCandidate(
            start=start if strand == 1 else end - 1,
            strand=strand, length_aa=len(protein), protein=protein,
            source="annotated in the file", label=label,
            span=(start, end),
        ))

    # The same CDS annotated twice — SnapGene and Benchling both do this
    # when a file has been round-tripped — is one candidate, not two.
    unique: dict[tuple, OrfCandidate] = {}
    for candidate in out:
        unique.setdefault((candidate.start, candidate.strand,
                           candidate.length_aa), candidate)
    return sorted(unique.values(),
                  key=lambda o: (-_cassette_score(o, record), -o.length_aa))


# Genes every expression plasmid carries and nobody ever means. The gene of
# interest is routinely shorter than lacI, so ranking candidates by length
# picks the backbone every time.
BACKBONE_GENES = (
    "laci", "lacz", "lac repressor", "kanr", "neor", "ampr", "bla",
    "beta-lactamase", "camr", "cmr", "cat", "tetr", "tetа", "smr", "specr",
    "gentr", "zeor", "hygr", "puror", "rop", "rom", "repa", "rep", "mob",
    "tra", "araC", "ccdb", "sacb", "t0 terminator", "f1 ori", "ori",
    "cer", "par", "sopa", "sopb", "dhfr", "aada",
)


def _cassette_score(candidate: "OrfCandidate", record) -> int:
    """How likely this CDS is to be the expression cassette.

    The gene someone cloned is rarely the longest one on the plasmid —
    lacI alone is 1083 bp — so length is the last thing to go on. What
    marks the cassette is that the tags live inside it: a His tag or a
    protease site annotated within a CDS is that CDS's purification
    handle, and nothing else on a plasmid looks like that.
    """
    score = 0
    label = (candidate.label or "").strip().lower()

    if any(label == gene or label.startswith(gene + " ")
           or gene in label.split() for gene in BACKBONE_GENES):
        score -= 80

    # A CDS annotated as the tag itself — "6xHis", "TEV site" — is part of
    # a cassette, not a candidate for one.
    if any(hint == label or hint in label for hint in CASSETTE_HINTS):
        score -= 60
    if candidate.length_aa < 30:
        score -= 40          # nobody clones a seven-residue gene

    start, end = candidate.span if candidate.span else (0, 0)
    tags = 0
    for feature in getattr(record, "features", []):
        if feature.type not in ("CDS", "misc_feature", "sig_peptide",
                                "mat_peptide", "protein_bind", "domain"):
            continue
        text = " ".join(
            feature.qualifiers.get("label", [])
            + feature.qualifiers.get("product", [])
            + feature.qualifiers.get("note", [])).lower()
        if not any(hint in text for hint in CASSETTE_HINTS):
            continue
        try:
            f_start, f_end = int(feature.location.start), int(feature.location.end)
        except TypeError:
            continue
        if f_end - f_start < 6:
            continue          # a zero- or one-base marker says nothing
        if (f_start, f_end) == (start, end):
            continue          # the tag's own annotation, not a tag inside it
        if end - start < 2 * (f_end - f_start):
            continue          # barely bigger than the tag: it is the tag
        if f_start >= start and f_end <= end:
            tags += 1

    if tags:
        score += 100 + 10 * (tags - 1)
    return score


def orf_candidates(sequence: str, genbank_text: str = "",
                   circular: bool = True) -> list[OrfCandidate]:
    """Everything that could be the expression ORF, best first.

    An annotated CDS is preferred over a detected reading frame: the person
    who drew the map knew which one they meant.
    """
    annotated = annotated_cds(genbank_text, sequence)
    detected = find_orfs(sequence, circular)
    seen = {(o.start, o.strand) for o in annotated}
    return annotated + [o for o in detected if (o.start, o.strand) not in seen]


def translate_at(sequence: str, start: int, strand: int,
                 circular: bool = True) -> tuple[str, str, list[str]]:
    """Translate from a chosen position, on either strand."""
    if strand == -1:
        n = len(sequence)
        flipped = revcomp(sequence)
        return translate_orf(flipped, n - 1 - start, circular)
    return translate_orf(sequence, start, circular)


# --------------------------------------------------------------------------
# Working the anchors out from a vector's own annotations
# --------------------------------------------------------------------------

# Features that mark the expression cassette when no CDS is annotated.
# A His tag or a protease site is always inside the reading frame, so the
# start codon is the nearest ATG upstream of them in the same frame.
CASSETTE_HINTS = ("6xhis", "his6", "his-tag", "his tag", "poly-his", "10xhis",
                  "tev site", "tev", "sumo", "thrombin", "prescission",
                  "hrv 3c", "3c site", "t7 tag", "strep", "mbp", "gst")


@dataclass
class DetectedAnchors:
    orf_anchor: str
    orf_end_anchor: str
    cds_start: int
    cds_end: int
    protein: str
    explanation: str


def detect_anchors(genbank_text: str, sequence: str, anchor_length: int = 30,
                   end_length: int = 25) -> DetectedAnchors | None:
    """Derive a vector's ORF anchors from the features in its GenBank file.

    Typing an anchor by hand means opening the map, finding the start
    codon, and copying thirty bases without going wrong. The file already
    says where the cassette is, so this reads it: a CDS feature if there is
    one, otherwise the reading frame containing the tag and protease
    features that every expression vector annotates.
    """
    import io

    from Bio import SeqIO

    if not genbank_text.strip():
        return None
    try:
        record = next(SeqIO.parse(io.StringIO(genbank_text), "genbank"))
    except (StopIteration, ValueError):
        return None

    n = len(sequence)
    best: tuple[int, int, str] | None = None

    # 1. an annotated CDS on the forward strand is the plain answer
    cds = [f for f in record.features
           if f.type == "CDS" and f.location.strand != -1]
    if cds:
        # the cassette is the one carrying the tags, which in a destination
        # vector is rarely the longest: resistance markers are longer
        def tagged(feature) -> int:
            start, end = int(feature.location.start), int(feature.location.end)
            score = 0
            for other in record.features:
                if other is feature or other.type == "source":
                    continue
                label = " ".join(other.qualifiers.get("label", [""])).lower()
                if not any(h in label for h in CASSETTE_HINTS):
                    continue
                if start <= int(other.location.start) < end:
                    score += 1
            return score

        chosen = max(cds, key=lambda f: (tagged(f), -int(f.location.start)))
        start, end = int(chosen.location.start), int(chosen.location.end)
        label = " ".join(chosen.qualifiers.get("label", [])) or "CDS"
        best = (start, end, f"the annotated CDS ({label}) at {start + 1}..{end}")

    # 2. otherwise, the frame that contains the tag and protease features
    if best is None:
        marks = []
        for feature in record.features:
            label = " ".join(feature.qualifiers.get("label", [""])).lower()
            if any(hint in label for hint in CASSETTE_HINTS):
                marks.append(int(feature.location.start))
        if marks:
            first = min(marks)
            for orf in find_orfs(sequence, circular=True, min_aa=20):
                if orf.strand != 1:
                    continue
                end = orf.start + 3 * (orf.length_aa + 1)
                if orf.start <= first < end:
                    best = (orf.start, end,
                            "the reading frame containing the annotated tag "
                            "and protease features")
                    break

    if best is None:
        return None

    start, end, explanation = best
    anchor = "".join(sequence[(start + k) % n] for k in range(anchor_length))
    end_anchor = "".join(sequence[(end + k) % n] for k in range(end_length))

    protein = str(Seq("".join(sequence[(start + k) % n]
                             for k in range(end - start))).translate())
    protein = protein.rstrip("*")

    # an anchor is useless unless it is unique
    if sequence.count(anchor) != 1:
        explanation += (" — but this anchor is not unique in the vector, so "
                        "it needs lengthening by hand")
    if end_anchor and sequence.count(end_anchor) != 1:
        explanation += (" — the end anchor is not unique either")

    return DetectedAnchors(
        orf_anchor=anchor, orf_end_anchor=end_anchor,
        cds_start=start, cds_end=end, protein=protein,
        explanation=explanation,
    )

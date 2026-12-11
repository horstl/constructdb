"""Type IIS restriction enzymes used for Golden Gate assembly.

Each enzyme is described by its recognition sequence and the offsets of the
two strand cuts, measured from the 3' end of the recognition site on the
top strand:

    top_offset     nucleotides between the recognition site and the top-strand cut
    bottom_offset  nucleotides between the recognition site and the bottom-strand cut

The difference between the two offsets is the length of the 5' overhang.

Example, BsaI (GGTCTC, 1/5):

        GGTCTC N^NNNN
        CCAGAG NNNNN^

produces a 4 nt 5' overhang.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class TypeIIS:
    name: str
    recognition: str
    top_offset: int
    bottom_offset: int

    @property
    def overhang_length(self) -> int:
        return self.bottom_offset - self.top_offset


ENZYMES: dict[str, TypeIIS] = {
    "BsaI": TypeIIS("BsaI", "GGTCTC", 1, 5),
    "BsmBI": TypeIIS("BsmBI", "CGTCTC", 1, 5),
    "Esp3I": TypeIIS("Esp3I", "CGTCTC", 1, 5),
    "BbsI": TypeIIS("BbsI", "GAAGAC", 2, 6),
    "BpiI": TypeIIS("BpiI", "GAAGAC", 2, 6),
    "SapI": TypeIIS("SapI", "GCTCTTC", 1, 4),
    "LguI": TypeIIS("LguI", "GCTCTTC", 1, 4),
    "PaqCI": TypeIIS("PaqCI", "CACCTGC", 4, 8),
    "AarI": TypeIIS("AarI", "CACCTGC", 4, 8),
    "BtgZI": TypeIIS("BtgZI", "GCGATG", 10, 14),
}


def get_enzyme(name: str) -> TypeIIS:
    try:
        return ENZYMES[name]
    except KeyError:
        raise ValueError(
            f"Unknown Type IIS enzyme {name!r}. "
            f"Known enzymes: {', '.join(sorted(ENZYMES))}"
        ) from None


_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def site_census(sequence: str) -> list[tuple[str, int]]:
    """Which Type IIS enzymes cut this sequence, and how often.

    Enzymes that share a recognition sequence are reported together, since
    a site is a site whichever isoschizomer is in the freezer. Used on an
    ordered fragment before it is entered: two sites of the assembly
    enzyme are the flanks and expected, a site of any other enzyme matters
    the moment that enzyme is used for a second cloning step.
    """
    sequence = sequence.upper()
    by_recognition: dict[str, list[str]] = {}
    for enzyme in ENZYMES.values():
        by_recognition.setdefault(enzyme.recognition, []).append(enzyme.name)

    found = []
    for recognition, names in by_recognition.items():
        reverse = recognition.translate(_COMPLEMENT)[::-1]
        count = sequence.count(recognition) + sequence.count(reverse)
        if count:
            found.append(("/".join(names), count))
    return sorted(found, key=lambda pair: (-pair[1], pair[0]))

"""Write minimal but genuine ABIF (.ab1) files, for testing.

Biopython reads .ab1 files and does not write them, and a sequencing
feature cannot be tested against sequences pretending to be reads: the
trimming, the quality handling and the chromatogram all depend on the real
file structure. So the fixtures are real ABIF files, built here.

The format is a 128-byte header whose directory entry points at a table of
28-byte entries, each naming a tag and where its data lives. Only a few
tags matter for reading: the base calls, their quality, the peak positions
and the four trace channels.
"""

from __future__ import annotations

import math
import random
import struct

HEADFMT = ">4sH4sI2H3I"     # with the ABIF marker in front
DIRFMT = ">4sI2H4I"

# element type codes used here
CHAR = 2        # byte string
SHORT = 4       # signed short
PSTRING = 18    # length-prefixed string


def _entry(name: str, number: int, elem_code: int, elem_size: int,
           elem_num: int, data_size: int, data_offset: int) -> bytes:
    return struct.pack(DIRFMT, name.encode(), number, elem_code, elem_size,
                       elem_num, data_size, data_offset, 0)


def _trace(bases: str, peak_spacing: int = 12, noise: float = 0.04,
           rng: random.Random | None = None) -> tuple[dict, list[int]]:
    """Four channels of plausible trace data, one gaussian peak per base.

    The peak of the called base is tall, the other three channels carry
    only noise, which is what a clean Sanger read looks like.
    """
    rng = rng or random.Random(11)
    order = "GATC"
    n_points = (len(bases) + 2) * peak_spacing
    channels = {b: [0] * n_points for b in order}
    locations = []

    for i, base in enumerate(bases):
        centre = (i + 1) * peak_spacing
        locations.append(centre)
        base = base.upper()
        if base not in order:
            base = rng.choice(order)
        for offset in range(-peak_spacing // 2, peak_spacing // 2 + 1):
            x = centre + offset
            if 0 <= x < n_points:
                height = int(1400 * math.exp(-(offset ** 2) / 6.0))
                channels[base][x] += height
    for base in order:
        channels[base] = [max(0, v + int(rng.gauss(0, noise * 400)))
                          for v in channels[base]]
    return channels, locations


def build(sequence: str, qualities: list[int] | None = None,
          sample_name: str = "test_read", peak_spacing: int = 12) -> bytes:
    """Return the bytes of an .ab1 file for this base-called sequence."""
    sequence = sequence.upper()
    if qualities is None:
        qualities = [40] * len(sequence)
    if len(qualities) != len(sequence):
        raise ValueError("one quality value per base, please")

    channels, locations = _trace(sequence, peak_spacing)
    order = "GATC"

    blobs: list[tuple[str, int, int, int, int, bytes]] = []
    # tag name, number, element code, element size, element count, data
    blobs.append(("PBAS", 2, CHAR, 1, len(sequence), sequence.encode()))
    blobs.append(("PCON", 2, CHAR, 1, len(qualities),
                  bytes(min(max(q, 0), 93) for q in qualities)))
    blobs.append(("PLOC", 2, SHORT, 2, len(locations),
                  struct.pack(f">{len(locations)}h", *locations)))
    blobs.append(("FWO_", 1, CHAR, 1, 4, order.encode()))
    for index, base in enumerate(order):
        values = channels[base]
        blobs.append((f"DATA", 9 + index, SHORT, 2, len(values),
                      struct.pack(f">{len(values)}h", *values)))
    name = sample_name.encode()[:255]
    blobs.append(("SMPL", 1, PSTRING, 1, len(name) + 1,
                  bytes([len(name)]) + name))

    header_size = 128
    directory_offset = header_size
    directory_size = len(blobs) * 28
    data_offset = directory_offset + directory_size

    entries = bytearray()
    payload = bytearray()
    for tag_name, number, code, elem_size, elem_num, data in blobs:
        size = len(data)
        if size <= 4:
            # small values live inside the directory entry itself; the
            # parser reads them from the entry's own offset
            padded = data + b"\x00" * (4 - size)
            entries += struct.pack(DIRFMT, tag_name.encode(), number, code,
                                   elem_size, elem_num, size,
                                   struct.unpack(">I", padded)[0], 0)
        else:
            entries += _entry(tag_name, number, code, elem_size, elem_num,
                              size, data_offset + len(payload))
            payload += data

    # after the marker: version, tag name, tag number, element type,
    # element size, element count, data size, data offset
    header = struct.pack(HEADFMT, b"ABIF", 101, b"tdir", 1, 1023, 28,
                         len(blobs), directory_size, directory_offset)
    header = header.ljust(header_size, b"\x00")
    return bytes(header + entries + payload)


def read_of(reference: str, start: int, length: int, *,
            reverse: bool = False, mutations: dict[int, str] | None = None,
            lead_in: int = 35, tail_from: int = None,
            deletions: list[int] | None = None,
            low_quality: tuple[int, int] | None = None,
            low_quality_value: int = 8,
            rng: random.Random | None = None) -> tuple[str, list[int]]:
    """A realistic Sanger read taken from a reference sequence.

    Real reads are unusable for the first few dozen bases and decay towards
    the end, which is exactly what makes trimming necessary, so the
    fixtures reproduce both.

    `low_quality` forces a bad patch in the middle — a (start, end) range
    of read positions dropped to `low_quality_value` — and `deletions`
    removes base calls outright. Together they reproduce the case that
    matters most in practice: a gap called inside a compression or a dye
    blob, which is a basecalling artefact rather than a real indel.
    """
    rng = rng or random.Random(5)
    # a start before the origin, or a read running past the end, is normal
    # on a circular plasmid
    start %= len(reference)
    doubled = reference + reference
    piece = list(doubled[start:start + length])

    for position, base in (mutations or {}).items():
        if 0 <= position < len(piece):
            piece[position] = base

    qualities = []
    for i in range(len(piece)):
        if i < lead_in:
            quality = int(6 + 22 * (i / max(lead_in, 1)))
        elif tail_from is not None and i > tail_from:
            fade = (i - tail_from) / max(len(piece) - tail_from, 1)
            quality = int(58 - 45 * fade)
        else:
            quality = rng.randint(50, 60)
        qualities.append(max(2, min(62, quality)))

    if low_quality:
        lo, hi = low_quality
        for i in range(max(lo, 0), min(hi, len(qualities))):
            qualities[i] = low_quality_value

    # Dropped base calls, highest index first so the earlier ones keep
    # the positions the caller asked for.
    for position in sorted(deletions or [], reverse=True):
        if 0 <= position < len(piece):
            del piece[position]
            del qualities[position]

    # Wrong base calls follow the quality score, because that is what the
    # score means: Q20 is one error in a hundred, Q50 is one in a hundred
    # thousand. Corrupting bases independently of their quality would make
    # a clean read look full of high-confidence discrepancies, and any test
    # built on it would be meaningless.
    for i, quality in enumerate(qualities):
        if rng.random() < 10 ** (-quality / 10.0):
            piece[i] = rng.choice([b for b in "ACGT" if b != piece[i]])

    sequence = "".join(piece)
    if reverse:
        complement = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
        sequence = "".join(complement.get(b, "N") for b in reversed(sequence))
        qualities = list(reversed(qualities))
    return sequence, qualities


if __name__ == "__main__":
    import io

    from Bio import SeqIO

    seq, quals = read_of("ACGT" * 300, 10, 700, tail_from=600)
    data = build(seq, quals, "demo")
    record = SeqIO.read(io.BytesIO(data), "abi")
    print(f"wrote {len(data)} bytes, read back {len(record.seq)} bases")
    print("qualities:", record.letter_annotations["phred_quality"][:8], "…")
    trimmed = SeqIO.read(io.BytesIO(data), "abi-trim")
    print(f"after Mott trimming: {len(trimmed.seq)} bases")
    print("channels present:",
          [k for k in record.annotations["abif_raw"] if k.startswith("DATA")])

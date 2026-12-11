"""Reading a synthesis order back in.

A batch of genes is ordered as one file and arrives as one file, so the
constructs are entered from that same file rather than pasted in one at a
time. Three shapes turn up in practice:

* a GenScript order confirmation, which is a text file of ``Item >n``
  blocks;
* a Twist order spreadsheet, which is a CSV with a name column and a
  sequence column;
* a FASTA file, which is what everything else can be exported as.

A spreadsheet (.xlsx) is read the same way as the CSV, because an order
that has been through Excel on the way is still the same two columns.

Nothing here touches the database or assembles anything. It turns a file
into a list of named sequences and says what it could not make sense of,
and the caller decides what to do about it.
"""

from __future__ import annotations

import csv
import io
import re
from dataclasses import dataclass, field

DNA = set("ACGT")
# IUPAC ambiguity codes. A synthesised fragment should not contain any:
# the vendor made a definite molecule, so an N in the file means the file
# is not the thing that was made.
AMBIGUOUS = set("RYSWKMBDHVN")

# a header that holds the name, and one that holds the sequence; matched
# after lower-casing and dropping anything that is not a letter
NAME_HEADERS = ("name", "constructname", "construct", "genename", "gene",
                "id", "label", "insertname", "sequencename")
SEQUENCE_HEADERS = ("insertsequence", "sequence", "dnasequence", "dna",
                    "seq", "insert", "orderedsequence")
LENGTH_HEADERS = ("insertlength", "sequencelength", "length", "bp")


@dataclass
class OrderItem:
    """One sequence from the file, as read."""

    name: str
    sequence: str
    stated_length: int | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def usable(self) -> bool:
        """Whether this could be entered as a construct at all."""
        return bool(self.sequence) and not any(
            n.startswith("Not DNA") or n.startswith("No sequence")
            for n in self.notes)


@dataclass
class Order:
    items: list[OrderItem]
    format: str
    warnings: list[str] = field(default_factory=list)


def parse(data: bytes, filename: str = "") -> Order:
    """Read an order file, whichever of the three it is."""
    text = _text(data)
    suffix = filename.rsplit(".", 1)[-1].lower() if "." in filename else ""

    if suffix in ("xlsx", "xlsm"):
        items, warnings = _from_rows(*_spreadsheet_rows(data))
        return _finish(Order(items, "spreadsheet", warnings))

    if _looks_like_genscript(text):
        items, warnings = _genscript(text)
        return _finish(Order(items, "GenScript order", warnings))

    if _looks_like_fasta(text, suffix):
        items, warnings = _fasta(text)
        return _finish(Order(items, "FASTA", warnings))

    if suffix in ("csv", "tsv", "txt") or "," in text.split("\n")[0]:
        rows = list(csv.reader(io.StringIO(text), _dialect(text)))
        items, warnings = _from_rows(rows, "delimited file")
        return _finish(Order(items, "CSV", warnings))

    raise ValueError(
        "This file is not an order I can read. I know GenScript order "
        "confirmations (.txt), Twist-style CSV or Excel files with a name "
        "and a sequence column, and FASTA."
    )


# --------------------------------------------------------------------------
# the three formats
# --------------------------------------------------------------------------

def _looks_like_genscript(text: str) -> bool:
    return bool(re.search(r"^\s*Item\s*>\s*\d+", text, re.M)) and \
        "Sequence:" in text


def _genscript(text: str) -> tuple[list[OrderItem], list[str]]:
    """Read ``Item >n`` blocks.

    Each block is a run of ``Key:value,`` lines, then a line that is just
    ``Sequence:``, then the sequence, wrapped over as many lines as it
    takes. The block ends at the next item.
    """
    items: list[OrderItem] = []
    warnings: list[str] = []

    blocks = re.split(r"^\s*Item\s*>\s*(\d+)\s*$", text, flags=re.M)
    # re.split with one group gives [preamble, n, block, n, block, …]
    pairs = list(zip(blocks[1::2], blocks[2::2]))
    if not pairs:
        warnings.append("No items found in this GenScript file.")

    for number, block in pairs:
        # Key: value, one per line. Parsed a line at a time rather than with
        # a regex over the whole block: a pattern that allows whitespace
        # after the colon will happily step over the newline and take the
        # next line's value, which is how every field came out shifted by
        # one the first time this was written.
        lowered: dict[str, str] = {}
        for line in block.split("Sequence:")[0].splitlines():
            key, sep, value = line.partition(":")
            if not sep:
                continue
            lowered[key.strip().lower()] = value.strip().rstrip(",").strip()

        name = _clean_name(lowered.get("name", "")) or f"item {number}"

        stated = None
        raw_length = lowered.get("sequence length", "")
        if raw_length.isdigit():
            stated = int(raw_length)

        _, _, tail = block.partition("Sequence:")
        sequence = _letters(tail)
        item = OrderItem(name=name, sequence=sequence, stated_length=stated)
        if not sequence:
            item.notes.append("No sequence in this item.")
        items.append(item)

    return items, warnings


FASTA_SUFFIXES = {"fa", "fas", "fasta", "fsa", "fna", "ffn", "frn",
                  "seq", "txt", ""}


def _looks_like_fasta(text: str, suffix: str) -> bool:
    """Whether to read this as FASTA.

    Not "the first character is a >". Files that are plainly FASTA do not
    always start with one: an old-style ``;`` comment, a line of notes a
    colleague put at the top, or a blank first line are all common, and
    rejecting the whole file over the first byte is the wrong answer when
    every record below it is perfectly readable. A record line is the
    test instead, with the extension deciding how much preamble to
    tolerate: a .csv that happens to contain a > somewhere is still a
    .csv.
    """
    stripped = text.lstrip()
    if stripped.startswith(">"):
        return True
    if suffix not in FASTA_SUFFIXES:
        return False
    return any(line.startswith(">") for line in text.splitlines())


def _fasta(text: str) -> tuple[list[OrderItem], list[str]]:
    """Read records out of a FASTA file.

    Blank lines anywhere are ignored, including between records, which is
    how most editors leave a file. So are ``;`` comment lines, and
    anything before the first ``>``. A record with a header and no
    sequence is dropped rather than entered as a 0 bp construct, and
    named in a warning so it is clear which one went missing.
    """
    items: list[OrderItem] = []
    name: str | None = None
    chunks: list[str] = []
    warnings: list[str] = []
    empty: list[str] = []
    preamble: list[str] = []

    def flush():
        if name is None:
            return
        sequence = _letters("".join(chunks))
        if not sequence:
            empty.append(name)
            return
        items.append(OrderItem(name=_clean_name(name), sequence=sequence))

    for line in text.splitlines():
        if line.startswith(">"):
            flush()
            name = line[1:].strip() or f"sequence {len(items) + 1}"
            chunks = []
        elif line.lstrip().startswith(";"):
            continue                       # old-style FASTA comment
        elif name is not None:
            chunks.append(line)
        elif line.strip():
            preamble.append(line.strip())
    flush()

    if empty:
        warnings.append(
            "No sequence under " + ", ".join(f"“{n}”" for n in empty[:5])
            + (f" and {len(empty) - 5} more" if len(empty) > 5 else "")
            + ". Left out.")
    if preamble:
        warnings.append(
            f"{len(preamble)} line(s) before the first record were "
            f"ignored, starting “{preamble[0][:60]}”.")
    return items, warnings


def _dialect(text: str):
    try:
        return csv.Sniffer().sniff(text[:4000], delimiters=",;\t")
    except csv.Error:
        return csv.excel


def _spreadsheet_rows(data: bytes) -> tuple[list[list[str]], str]:
    from openpyxl import load_workbook

    book = load_workbook(io.BytesIO(data), read_only=True, data_only=True)
    sheet = book.active
    rows = [["" if cell is None else str(cell) for cell in row]
            for row in sheet.iter_rows(values_only=True)]
    book.close()
    return rows, "spreadsheet"


def _normalise(header: str) -> str:
    return re.sub(r"[^a-z]", "", (header or "").lower())


def _from_rows(rows: list[list[str]],
               what: str) -> tuple[list[OrderItem], list[str]]:
    """Read a table, finding the name and sequence columns by their headers."""
    rows = [row for row in rows if any(str(cell).strip() for cell in row)]
    if not rows:
        raise ValueError(f"This {what} is empty.")

    header = [_normalise(cell) for cell in rows[0]]
    name_at = _column(header, NAME_HEADERS)
    sequence_at = _column(header, SEQUENCE_HEADERS)
    length_at = _column(header, LENGTH_HEADERS)

    if sequence_at is None:
        raise ValueError(
            f"No sequence column in this {what}. The first row has "
            f"{', '.join(c for c in rows[0] if c) or 'nothing in it'}; one "
            f"of the columns needs a header like 'Insert Sequence'.")

    warnings: list[str] = []
    if name_at is None:
        warnings.append("No name column, so the sequences are numbered.")

    items: list[OrderItem] = []
    for index, row in enumerate(rows[1:], start=1):
        def cell(at):
            return row[at].strip() if at is not None and at < len(row) else ""

        sequence = _letters(cell(sequence_at))
        if not sequence and not cell(name_at):
            continue                     # a blank line at the end of the file
        stated = cell(length_at)
        items.append(OrderItem(
            name=_clean_name(cell(name_at)) or f"sequence {index}",
            sequence=sequence,
            stated_length=int(stated) if stated.isdigit() else None,
            notes=[] if sequence else ["No sequence in this row."],
        ))
    return items, warnings


def _column(header: list[str], candidates: tuple[str, ...]) -> int | None:
    # the earliest candidate that appears, so "Insert Sequence" is preferred
    # over a later "Sequence" column if a file has both
    for wanted in candidates:
        if wanted in header:
            return header.index(wanted)
    return None


# --------------------------------------------------------------------------
# tidying up
# --------------------------------------------------------------------------

def _text(data: bytes) -> str:
    for encoding in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            return data.decode(encoding)
        except UnicodeDecodeError:
            continue
    return data.decode("utf-8", "replace")


def _clean_name(name: str) -> str:
    """Tidy a name from a vendor file.

    Vendors pad names with underscores — a leading or trailing one is
    never part of what the gene is called, so it is dropped. Underscores
    inside the name are left exactly as they are, because that is where
    the meaning is: a name like ABCD_PROSS_opt says which design round
    and which method it came from, and stripping them loses that.
    """
    return (name or "").strip().strip("_").strip()


def _letters(blob: str) -> str:
    """Pull a sequence out of whatever it is wrapped in.

    Vendor files wrap sequences over many lines and sometimes number them,
    and a sequence pasted out of a PDF arrives with spaces in it. Anything
    that is not a letter is dropped; anything that is a letter is kept, so
    that a stray protein sequence or an N is reported rather than quietly
    cleaned away.
    """
    out = []
    for line in blob.splitlines():
        stripped = line.strip()
        if not stripped:
            if out:
                break           # a blank line ends the sequence block
            continue
        if ":" in stripped:
            break               # the next key: value line, so the block is over
        out.append(re.sub(r"[^A-Za-z]", "", stripped))
    return "".join(out).upper()


def _finish(order: Order) -> Order:
    """Check the items over and note anything that looks wrong."""
    seen: dict[str, int] = {}
    for item in order.items:
        letters = set(item.sequence)
        unknown = letters - DNA - AMBIGUOUS
        ambiguous = letters & AMBIGUOUS

        if item.sequence and unknown:
            item.notes.append(
                "Not DNA: " + ", ".join(sorted(unknown))
                + ". Is this a protein sequence?")
        elif ambiguous:
            item.notes.append(
                "Contains " + ", ".join(sorted(ambiguous))
                + ", which a synthesised fragment should not.")

        if (item.stated_length is not None and item.sequence
                and item.stated_length != item.length):
            item.notes.append(
                f"The file says {item.stated_length} bp but carries "
                f"{item.length}. Check the sequence was copied whole.")

        key = item.name.strip().lower()
        if key in seen:
            seen[key] += 1
            item.notes.append(
                f"The name appears {seen[key]} times in this file.")
        else:
            seen[key] = 1

    return order

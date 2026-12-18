"""Updating many constructs from an edited copy of the export.

The case this exists for: twenty constructs in a project turn out to
have been made the same way, and the expression notes are empty on all
of them. Opening twenty records and typing the same sentence is the
sort of job that does not get done, so the sentence stays missing and
the database is quietly wrong.

So: download the export, fill the column in a spreadsheet, upload it
again. Three sheets are read -- Constructs, Expression and Publications
-- and within each only the columns that hold something a person typed.

The three are not treated alike, because they are not alike. A construct
is a thing with a sequence and an identifier that something else may
point at, so rows are matched to existing constructs and never create
one. An expression run and a publication are records *about* a
construct, and entering a batch of them is the whole point of the
exercise: a plate of twenty expressions gives twenty rows to type. So
those two sheets may add rows, and still never delete any.

This is the one place in the application that can change many records at
once, which makes it the one place that can quietly ruin many records at
once. The design is accordingly defensive:

* Only columns in FIELDS are read. The protein mass, the coverage, the
  warnings and the rest are computed from the sequence, and a number
  typed over one of them in a spreadsheet is not a correction; it is a
  lie that would survive until someone recomputed. Those columns are not
  looked at, so editing them does nothing at all.
* Rows are matched on a key: the identifier on Constructs, the record
  number on Expression, the construct and DOI on Publications. A key
  that is not in the database is reported and skipped. Nothing is ever
  deleted, on any sheet: a row removed from the file is left alone,
  because "I deleted the row in Excel" and "I never exported that row"
  look identical by the time the file comes back.
* Reading the file and changing the database are separate steps. The
  first produces a plan, which is shown in full; the second applies that
  plan and not whatever the file says, so what is applied is what was
  read and approved.
* Every change goes through the normal revision machinery, so each one
  can be seen and undone afterwards in the construct's own history.
"""

from __future__ import annotations

from dataclasses import dataclass, field as dataclass_field

from sqlalchemy import select
from sqlalchemy.orm import Session

from .models import (Construct, ExpressionRecord, Person,
                     normalise_solubility)

#: Export column -> (attribute, human name). Nothing outside this map is
#: read. Keep it to what a person types: anything derived from the
#: sequence belongs to the engine, not to a spreadsheet.
FIELDS: dict[str, tuple[str, str]] = {
    "Name": ("name", "name"),
    "Comment": ("comment", "comment"),
    "Expression notes": ("expression_notes", "expression notes"),
    "Ordered from": ("ordered_from", "ordered from"),
    "Order date": ("order_date", "order date"),
    "Ordered as": ("ordered_name", "ordered as"),
    "eLabFTW": ("elabftw_url", "eLabFTW link"),
    "Benchling": ("benchling_url", "Benchling link"),
}

#: Handled separately: it is a link to another table, not a string.
PERSON_COLUMN = "Person"

#: The Expression sheet. `kind` says how a cell is read back: "text" as
#: typed, "number" through float(), "solubility" through the 0/0.5/1
#: scale. The key column is "Record", the row's own number.
EXPRESSION_FIELDS: dict[str, tuple[str, str, str]] = {
    "Host": ("host", "host", "text"),
    "Strain": ("strain", "strain", "text"),
    "Medium": ("medium", "medium", "text"),
    "Induction": ("induction", "induction", "text"),
    "T (C)": ("temperature_c", "temperature", "number"),
    "Duration (h)": ("duration_h", "duration", "number"),
    "Scale (mL)": ("scale_ml", "scale", "number"),
    "Outcome": ("outcome", "outcome", "text"),
    "Yield (mg/L)": ("yield_mg_per_l", "yield", "number"),
    "Soluble (0-1)": ("soluble_fraction", "soluble", "solubility"),
    "Purity (%)": ("purity_pct", "purity", "number"),
    "By": ("performed_by", "performed by", "text"),
    "Date": ("performed_on", "date", "text"),
    "eLabFTW": ("elabftw_url", "eLabFTW link", "text"),
    "Notes": ("notes", "notes", "text"),
}
EXPRESSION_KEY = "Record"

#: The Publications sheet. A publication lives in the construct's own
#: JSON, so it is keyed by the construct and the DOI rather than by a
#: row number, and only the citation can be rewritten -- changing a DOI
#: in place would silently turn one paper into another.
PUBLICATION_KEY = "DOI"
PUBLICATION_CITATION = "Citation"

#: A plan larger than this is almost certainly a mistake -- the wrong
#: file, or a spreadsheet that reformatted every cell on opening. It can
#: still be applied, but not without the warning being seen.
MANY = 200


@dataclass
class Change:
    identifier: str
    field: str                      # attribute name, or "person"
    label: str                      # what to call it on screen
    old: str
    new: str
    #: Which sheet it came from: "construct", "expression", "publication".
    kind: str = "construct"
    #: Which row within that sheet. An expression record's number, a
    #: publication's DOI, or "new:<row>" for a row being added.
    key: str = ""

    @property
    def adding(self) -> bool:
        return self.key.startswith("new:")

    @property
    def where(self) -> str:
        """What to show in the preview's first column."""
        if self.kind == "construct":
            return self.identifier
        what = "expression run" if self.kind == "expression" else "publication"
        if self.adding:
            return f"{self.identifier} — new {what}"
        return f"{self.identifier} — {what}"


@dataclass
class Plan:
    changes: list[Change] = dataclass_field(default_factory=list)
    unknown: list[str] = dataclass_field(default_factory=list)
    unchanged: int = 0
    rows: int = 0
    missing_people: list[str] = dataclass_field(default_factory=list)
    note: str = ""
    #: Sheets that were present and read, for the preview to name.
    sheets: list[str] = dataclass_field(default_factory=list)

    @property
    def constructs(self) -> list[str]:
        return sorted({c.identifier for c in self.changes})

    @property
    def crowded(self) -> bool:
        return len(self.constructs) > MANY

    @property
    def additions(self) -> int:
        """How many records this would create rather than change."""
        return len({(c.kind, c.identifier, c.key)
                    for c in self.changes if c.adding})


def _text(value) -> str:
    """A cell as the string a person meant by it.

    Spreadsheets are enthusiastic about types: an order date comes back
    as a datetime, an empty cell as None, and a number that was only ever
    an identifier as a float. None of those should look like an edit.
    """
    if value is None:
        return ""
    if hasattr(value, "strftime"):
        return value.strftime("%Y-%m-%d")
    if isinstance(value, float) and value.is_integer():
        return str(int(value))
    return str(value).strip()


def _number(value) -> str:
    """A numeric cell as the shortest string that means the same number."""
    text = _text(value)
    if not text:
        return ""
    try:
        number = float(text.replace(",", "."))
    except ValueError:
        return text
    return str(int(number)) if number.is_integer() else str(number)


def _as(kind: str, value) -> str:
    if kind == "number":
        return _number(value)
    if kind == "solubility":
        return normalise_solubility(value)
    return _text(value)


def _header(sheet) -> tuple[list[str], object] | tuple[None, None]:
    rows = sheet.iter_rows(values_only=True)
    try:
        return [_text(h) for h in next(rows)], rows
    except StopIteration:
        return None, None


def read_plan(workbook, session: Session) -> Plan:
    """Compare an uploaded workbook with the database. Changes nothing."""
    plan = Plan()
    if "Constructs" not in workbook.sheetnames:
        plan.note = ("No sheet named Constructs in this file. The upload "
                     "has to be a copy of the export, edited; other "
                     "spreadsheets are not read.")
        return plan

    sheet = workbook["Constructs"]
    rows = sheet.iter_rows(values_only=True)
    try:
        header = [_text(h) for h in next(rows)]
    except StopIteration:
        plan.note = "The Constructs sheet is empty."
        return plan
    if "ID" not in header:
        plan.note = ("The Constructs sheet has no ID column, so there is "
                     "no way to tell which record a row is about.")
        return plan

    index = {name: i for i, name in enumerate(header)}
    id_at = index["ID"]
    editable = {column: index[column] for column in FIELDS if column in index}
    person_at = index.get(PERSON_COLUMN)
    if not editable and person_at is None:
        plan.note = ("None of the columns this can update are in the file: "
                     + ", ".join(FIELDS) + f", {PERSON_COLUMN}.")
        return plan

    people = {p.full_name.strip().lower(): p
              for p in session.scalars(select(Person)) if p.full_name}

    for row in rows:
        identifier = _text(row[id_at]) if id_at < len(row) else ""
        if not identifier:
            continue
        plan.rows += 1
        construct = session.scalar(
            select(Construct).where(Construct.identifier == identifier))
        if construct is None or construct.deleted_at is not None:
            plan.unknown.append(identifier)
            continue

        touched = False
        for column, position in editable.items():
            if position >= len(row):
                continue
            attribute, label = FIELDS[column]
            new = _text(row[position])
            old = _text(getattr(construct, attribute, ""))
            if new == old:
                continue
            plan.changes.append(Change(identifier, attribute, label, old, new))
            touched = True

        if person_at is not None and person_at < len(row):
            new = _text(row[person_at])
            old = _text(construct.owner_name)
            if new != old:
                # A name that is not already in the database is not
                # turned into a person: a typo would otherwise create a
                # second "H. Lechner" that nothing links to.
                if new and new.strip().lower() not in people:
                    if new not in plan.missing_people:
                        plan.missing_people.append(new)
                else:
                    plan.changes.append(
                        Change(identifier, "person", "person", old, new))
                    touched = True

        if not touched:
            plan.unchanged += 1

    plan.sheets.append("Constructs")
    if "Expression" in workbook.sheetnames:
        _read_expression(workbook["Expression"], session, plan)
    if "Publications" in workbook.sheetnames:
        _read_publications(workbook["Publications"], session, plan)
    return plan


def _live(session: Session, identifier: str) -> Construct | None:
    if not identifier:
        return None
    construct = session.scalar(
        select(Construct).where(Construct.identifier == identifier))
    return construct if construct and construct.deleted_at is None else None


def _read_expression(sheet, session: Session, plan: Plan) -> None:
    """Expression runs: edit the rows that are there, add the ones that are not.

    A row keeps its record number, so an edited row is matched to the
    run it came from however the sheet has been sorted. A row with no
    number is a run somebody typed in: it is added to the construct
    named beside it, which is how a plate's worth of results gets
    entered without opening twenty pages.
    """
    header, rows = _header(sheet)
    if header is None:
        return
    index = {name: i for i, name in enumerate(header)}
    if "Construct" not in index:
        return
    editable = {column: index[column]
                for column in EXPRESSION_FIELDS if column in index}
    if not editable:
        return
    plan.sheets.append("Expression")
    key_at = index.get(EXPRESSION_KEY)

    for number, row in enumerate(rows, start=2):
        identifier = _text(row[index["Construct"]]) \
            if index["Construct"] < len(row) else ""
        key = _text(row[key_at]) if key_at is not None and key_at < len(row) \
            else ""
        values = {}
        for column, position in editable.items():
            if position < len(row):
                attribute, label, kind = EXPRESSION_FIELDS[column]
                values[attribute] = (label, kind, _as(kind, row[position]))
        if not identifier and not any(v[2] for v in values.values()):
            continue                      # a blank line at the end

        plan.rows += 1
        construct = _live(session, identifier)
        if construct is None:
            plan.unknown.append(identifier or f"Expression row {number}")
            continue

        record = None
        if key:
            record = session.get(ExpressionRecord, int(key)) \
                if key.isdigit() else None
            if record is None or record.construct_id != construct.id:
                # A number that names no run of this construct is a
                # mangled key, not an instruction to invent one.
                plan.unknown.append(f"{identifier} expression record {key}")
                continue

        touched = False
        for attribute, (label, kind, new) in values.items():
            old = _as(kind, getattr(record, attribute, "")) if record else ""
            if new == old:
                continue
            plan.changes.append(Change(
                identifier, attribute, label, old, new,
                kind="expression",
                key=key or f"new:{number}"))
            touched = True
        if not touched:
            plan.unchanged += 1


def _read_publications(sheet, session: Session, plan: Plan) -> None:
    """Papers: rewrite a citation, or add a DOI to a construct.

    The DOI is the key, so it is not editable in place -- changing it
    would turn one paper into another without saying so. A DOI that is
    not on the construct yet is added; removing a row does nothing.
    """
    header, rows = _header(sheet)
    if header is None:
        return
    index = {name: i for i, name in enumerate(header)}
    if "Construct" not in index or PUBLICATION_KEY not in index:
        return
    plan.sheets.append("Publications")
    citation_at = index.get(PUBLICATION_CITATION)

    for number, row in enumerate(rows, start=2):
        identifier = _text(row[index["Construct"]]) \
            if index["Construct"] < len(row) else ""
        doi = _text(row[index[PUBLICATION_KEY]]) \
            if index[PUBLICATION_KEY] < len(row) else ""
        citation = _text(row[citation_at]) \
            if citation_at is not None and citation_at < len(row) else ""
        if not identifier and not doi and not citation:
            continue

        plan.rows += 1
        construct = _live(session, identifier)
        if construct is None:
            plan.unknown.append(identifier or f"Publications row {number}")
            continue
        if not doi:
            plan.unknown.append(
                f"{identifier} publication row {number} (no DOI)")
            continue

        existing = next((e for e in construct.publications
                         if e.get("doi") == doi), None)
        if existing is None:
            plan.changes.append(Change(
                identifier, "publication", "paper", "", doi,
                kind="publication", key=f"new:{number}"))
            if citation:
                plan.changes.append(Change(
                    identifier, "citation", "citation", "", citation,
                    kind="publication", key=f"new:{number}"))
        elif citation and citation != _text(existing.get("citation")):
            plan.changes.append(Change(
                identifier, "citation", "citation",
                _text(existing.get("citation")), citation,
                kind="publication", key=doi))
        else:
            plan.unchanged += 1


def apply_plan(plan: Plan, session: Session) -> int:
    """Carry out a plan that was read and shown. Returns constructs changed.

    Works from the plan, not from the file: what is written is what was
    put in front of the person, even if the file has since changed on
    their disk.
    """
    people = {p.full_name.strip().lower(): p
              for p in session.scalars(select(Person)) if p.full_name}
    touched: set[str] = set()

    #: Changes that belong to one row of the Expression or Publications
    #: sheet arrive as several Change objects. Group them, so a new
    #: record is created once and filled, rather than once per column.
    grouped: dict[tuple, list[Change]] = {}
    order: list[tuple] = []
    for change in plan.changes:
        where = (change.kind, change.identifier, change.key)
        if where not in grouped:
            grouped[where] = []
            order.append(where)
        grouped[where].append(change)

    for where in order:
        kind, identifier, _ = where
        changes = grouped[where]
        construct = _live(session, identifier)
        if construct is None:
            continue

        if kind == "construct":
            for change in changes:
                if change.field == "person":
                    person = (people.get(change.new.strip().lower())
                              if change.new else None)
                    if change.new and person is None:
                        continue
                    construct.person_id = person.id if person else None
                else:
                    setattr(construct, change.field, change.new)
        elif kind == "expression":
            _apply_expression(session, construct, changes)
        elif kind == "publication":
            _apply_publication(construct, changes)
        touched.add(identifier)
    return len(touched)


def _coerce(attribute: str, value: str):
    """Put a cell back into the column's own type."""
    _, _, kind = next(
        ((a, b, c) for a, b, c in EXPRESSION_FIELDS.values()
         if a == attribute), (None, None, "text"))
    if kind != "number":
        return value
    if not value:
        return None
    try:
        return float(value)
    except ValueError:
        return None


def _apply_expression(session: Session, construct: Construct,
                      changes: list[Change]) -> None:
    first = changes[0]
    if first.adding:
        record = ExpressionRecord(construct_id=construct.id)
        session.add(record)
    else:
        record = session.get(ExpressionRecord, int(first.key))
        if record is None or record.construct_id != construct.id:
            return
    for change in changes:
        setattr(record, change.field, _coerce(change.field, change.new))


def _apply_publication(construct: Construct, changes: list[Change]) -> None:
    doi = next((c.new for c in changes if c.field == "publication"), "")
    citation = next((c.new for c in changes if c.field == "citation"), "")
    if doi:
        construct.add_publication(doi, citation)
        return
    # rewriting the citation of a paper already listed
    key = changes[0].key
    entries = [dict(e) for e in construct.publications]
    for entry in entries:
        if entry.get("doi") == key:
            entry["citation"] = citation
    construct.publications_json = {"entries": entries}

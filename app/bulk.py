"""Updating many constructs from an edited copy of the export.

The case this exists for: twenty constructs in a project turn out to
have been made the same way, and the expression notes are empty on all
of them. Opening twenty records and typing the same sentence is the
sort of job that does not get done, so the sentence stays missing and
the database is quietly wrong.

So: download the export, fill the column in a spreadsheet, upload it
again. Nothing else about the workbook matters -- only the Constructs
sheet is read, and within it only the few columns that hold something a
person typed.

This is the one place in the application that can change many records at
once, which makes it the one place that can quietly ruin many records at
once. The design is accordingly defensive:

* Only columns in FIELDS are read. The protein mass, the coverage, the
  warnings and the rest are computed from the sequence, and a number
  typed over one of them in a spreadsheet is not a correction; it is a
  lie that would survive until someone recomputed. Those columns are not
  looked at, so editing them does nothing at all.
* Rows are matched on the identifier. An identifier that is not in the
  database is reported and skipped -- never created. A construct missing
  from the file is left alone -- never deleted.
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

from .models import Construct, Person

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


@dataclass
class Plan:
    changes: list[Change] = dataclass_field(default_factory=list)
    unknown: list[str] = dataclass_field(default_factory=list)
    unchanged: int = 0
    rows: int = 0
    missing_people: list[str] = dataclass_field(default_factory=list)
    note: str = ""

    @property
    def constructs(self) -> list[str]:
        return sorted({c.identifier for c in self.changes})

    @property
    def crowded(self) -> bool:
        return len(self.constructs) > MANY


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
    return plan


def apply_plan(plan: Plan, session: Session) -> int:
    """Carry out a plan that was read and shown. Returns constructs changed.

    Works from the plan, not from the file: what is written is what was
    put in front of the person, even if the file has since changed on
    their disk.
    """
    people = {p.full_name.strip().lower(): p
              for p in session.scalars(select(Person)) if p.full_name}
    touched: set[str] = set()
    for change in plan.changes:
        construct = session.scalar(
            select(Construct).where(
                Construct.identifier == change.identifier))
        if construct is None or construct.deleted_at is not None:
            continue
        if change.field == "person":
            person = people.get(change.new.strip().lower()) if change.new \
                else None
            if change.new and person is None:
                continue
            construct.person_id = person.id if person else None
        else:
            setattr(construct, change.field, change.new)
        touched.add(change.identifier)
    return len(touched)

"""The Excel export: everything the database holds, one sheet per kind.

The point of this file is that somebody can be handed one workbook and
have the whole record — not a summary of it. A construct's row says what
it is; the other sheets say what was done to it, what came back, and
where the files are on disk. A group that stops using this application
should lose nothing but the web pages.

Three rules it follows:

* **Every sheet keys back to the construct identifier**, so the sheets
  can be joined in a pivot table without a lookup table.
* **File paths are included as stored**, absolute, next to the file
  name. They are what a backup or a script needs; the name alone is not
  enough to find anything.
* **Header and row lengths are asserted to match.** They silently came
  apart once, and a spreadsheet one column out of step is worse than no
  spreadsheet, because it looks right.
"""

from __future__ import annotations

import json
from typing import Any, Iterable

from sqlalchemy import select
from sqlalchemy.orm import Session

from .models import (
    Box, Cassette, Construct, ExpressionRecord, Person, Project, Revision,
    SequencingRead, StructureFile, Vector,
)

#: Excel refuses a cell over 32767 characters. A plasmid sequence is
#: usually well under that; a few are not, and a refused write loses the
#: whole workbook rather than one cell.
CELL_LIMIT = 32000


def _cell(value: Any) -> Any:
    """A value Excel will accept."""
    if value is None or isinstance(value, (int, float, bool)):
        return value
    text = str(value)
    if len(text) > CELL_LIMIT:
        return text[:CELL_LIMIT] + f"… [{len(text)} characters in all]"
    return text


def _date(value) -> str:
    return value.strftime("%Y-%m-%d %H:%M") if value else ""


class Sheet:
    """A sheet whose rows are checked against its own headers."""

    def __init__(self, workbook, title: str, headers: list[str],
                 note: str = ""):
        self.ws = workbook.create_sheet(title) if workbook.sheetnames != [
            "Sheet"] else workbook.active
        self.ws.title = title
        self.headers = headers
        self.note = note
        self.ws.append(headers)
        self.ws.freeze_panes = "A2"

    def add(self, row: list[Any]) -> None:
        if len(row) != len(self.headers):
            raise AssertionError(
                f"{self.ws.title}: {len(row)} values for "
                f"{len(self.headers)} columns")
        self.ws.append([_cell(v) for v in row])

    def fit(self) -> None:
        for column in self.ws.columns:
            widest = max((len(str(c.value)) for c in column if c.value),
                         default=8)
            self.ws.column_dimensions[column[0].column_letter].width = \
                min(widest + 2, 46)


def _props(holder, which: str = "mature") -> dict:
    return (holder.properties or {}).get(which, {}) or {}


def build(session: Session, workbook, project_id: int | None = None) -> None:
    """Fill a workbook with the database, or with one project of it.

    With a `project_id` every sheet that hangs off a construct is cut
    down to that project: constructs, cassettes, sequences, structures,
    reads, expression, publications, history, versions and the trash.

    The reference sheets are not cut down. Vectors, projects, people and
    boxes stay whole, because a project's export is read by someone who
    then has to know what pDEM-T7 is and where Box 7 stands, and a list
    of twelve vectors costs nothing. A filtered export is a smaller view
    of the same workbook, not a different one: every sheet keeps its
    name, its columns and their order, so anything built on the full
    export keeps working on a filtered one.
    """
    query = select(Construct).order_by(Construct.identifier)
    if project_id is not None:
        query = query.where(Construct.project_id == project_id)
    constructs = list(session.scalars(query))
    live = [c for c in constructs if c.deleted_at is None]
    keep = {c.id for c in constructs} if project_id is not None else None

    _constructs(workbook, live)
    _cassettes(workbook, live)
    _sequences(workbook, live)
    _structures(workbook, session, keep)
    _reads(workbook, session, keep)
    _expression(workbook, session, keep)
    _publications(workbook, live)
    _history(workbook, live)
    _versions(workbook, session, keep)
    _vectors(workbook, session)
    _projects(workbook, session)
    _people(workbook, session)
    _boxes(workbook, session)
    _trash(workbook, [c for c in constructs if c.deleted_at is not None])


def _only(query, column, keep: set[int] | None):
    """Narrow a query to the constructs an export is limited to."""
    return query if keep is None else query.where(column.in_(keep))


def _constructs(wb, constructs: Iterable[Construct]) -> None:
    sheet = Sheet(wb, "Constructs", [
        "ID", "Name", "Project", "Project name", "Status", "Verification",
        "Origin", "Box", "Box location", "Person", "Vector", "Method",
        "Cassettes", "Plasmid (bp)", "Circular",
        "Full protein (aa)", "Mature protein (aa)", "MW mature (Da)",
        "MW mature, Met removed (Da)", "pI Bjellqvist", "pI IPC2",
        "e280 red", "A280 0.1%", "GRAVY", "Cys", "Instability index",
        "Same protein as", "Design id",
        "Ordered from", "Order date", "Ordered as", "Order file",
        "Publications", "Comment", "Expression notes",
        "eLabFTW", "Benchling",
        "Reads", "Structures", "Expression records",
        "Warnings", "Created", "Updated",
    ])
    for c in constructs:
        mature = _props(c)
        sheet.add([
            c.identifier, c.name, c.project.code, c.project.name, c.status,
            c.verification_label, c.origin_label, c.box_label,
            c.box_location, c.owner_name, c.vector_label, c.method_label,
            len(c.cassettes), len(c.assembled_sequence),
            "yes" if c.is_circular else "no",
            len(c.full_protein), len(c.mature_protein), mature.get("mw"),
            mature.get("mw_met_removed"),
            (mature.get("pi") or {}).get("Bjellqvist"),
            (mature.get("pi") or {}).get("IPC2_protein"),
            mature.get("ext_reduced"), mature.get("a280_reduced"),
            mature.get("gravy"), mature.get("n_cys"),
            mature.get("instability_index"),
            ", ".join(s.identifier for s in c.siblings), c.design_id,
            c.ordered_from, c.order_date, c.ordered_name, c.ordered_source,
            "; ".join(p.get("doi") or p.get("citation", "")
                      for p in c.publications),
            c.comment, c.expression_notes, c.elabftw_url, c.benchling_url,
            len(c.reads), len(c.structures), len(c.expressions),
            " | ".join(c.messages or []),
            _date(c.created_at), _date(c.updated_at),
        ])
    sheet.fit()


def _cassettes(wb, constructs: Iterable[Construct]) -> None:
    """One row per protein, so a two-gene plasmid is two rows.

    The Constructs sheet can only describe one of them; this is where
    the second gene of a one-pot assembly actually appears.
    """
    sheet = Sheet(wb, "Cassettes", [
        "Construct", "Position", "Label", "Enzyme", "Ordered as",
        "Order file", "Insert (bp)", "CDS (bp)", "Full protein (aa)",
        "Mature protein (aa)", "Processing", "MW mature (Da)",
        "pI Bjellqvist", "e280 red", "Design id",
    ])
    for c in constructs:
        for k in c.cassettes:
            mature = (k.properties or {}).get("mature", {}) or {}
            sheet.add([
                c.identifier, k.position, k.label, k.enzyme, k.ordered_name,
                k.ordered_source, len(k.insert_sequence), len(k.cds),
                len(k.full_protein), len(k.mature_protein),
                Construct.describe_steps(k.steps), mature.get("mw"),
                (mature.get("pi") or {}).get("Bjellqvist"),
                mature.get("ext_reduced"),
                k.design.id if k.design else None,
            ])
    sheet.fit()


def _sequences(wb, constructs: Iterable[Construct]) -> None:
    """The sequences themselves, which is what makes this a backup.

    Long ones are truncated at Excel's cell limit with the full length
    noted, since a workbook that fails to save is worse than a plasmid
    that has to be fetched from the GenBank download.
    """
    sheet = Sheet(wb, "Sequences", [
        "Construct", "Cassette", "Assembled plasmid", "As ordered",
        "Insert as assembled", "Coding sequence", "Translated protein",
        "Mature protein", "Insert-encoded protein",
    ])
    for c in constructs:
        for k in c.cassettes:
            sheet.add([
                c.identifier, k.position,
                c.assembled_sequence if k.position == 1 else "",
                k.ordered_sequence, k.insert_sequence, k.cds,
                k.full_protein, k.mature_protein, k.insert_protein,
            ])
    sheet.fit()


def _structures(wb, session: Session,
                keep: set[int] | None = None) -> None:
    sheet = Sheet(wb, "Structures", [
        "Construct", "Label", "File", "Path on disk", "Format",
        "Size (bytes)", "Uploaded", "By", "Status", "Chains",
        "Compared with", "Identity (%)", "Of expected modelled (%)",
        "Mismatches", "pI folded (PROPKA)", "Titratable groups",
        "Shifted pKa", "SAP max", "SAP residues above threshold",
    ])
    for s in session.scalars(_only(
            select(StructureFile).join(Construct)
            .order_by(Construct.identifier, StructureFile.id),
            StructureFile.construct_id, keep)):
        report = s.report or {}
        comparison = report.get("comparison") or {}
        propka = s.propka_json or {}
        sap = s.sap or {}
        sheet.add([
            s.construct.identifier, s.label, s.filename, s.stored_path,
            s.format, s.size_bytes, _date(s.uploaded_at), s.uploaded_by,
            s.status,
            ", ".join(f"{ch.get('id')} ({ch.get('length')} aa)"
                      for ch in (report.get("chains") or [])),
            comparison.get("matched_against"), comparison.get("identity"),
            comparison.get("coverage_expected"),
            len(comparison.get("mismatches") or []),
            propka.get("pi_folded"), propka.get("n_titratable"),
            len(propka.get("shifted") or []),
            sap.get("max"), len(sap.get("prone") or []),
        ])
    sheet.fit()


def _reads(wb, session: Session,
           keep: set[int] | None = None) -> None:
    sheet = Sheet(wb, "Sequencing", [
        "Construct", "File", "Path on disk", "Primer", "Uploaded", "By",
        "Status", "Aligned", "Strand", "Bases read", "Trimmed from",
        "Trimmed to", "Covers plasmid from", "to", "Identity (%)",
        "Mean quality", "Differences", "Where they are", "Message",
    ])
    for r in session.scalars(_only(
            select(SequencingRead).join(Construct)
            .order_by(Construct.identifier, SequencingRead.id),
            SequencingRead.construct_id, keep)):
        report = r.report or {}
        differences = r.differences or []
        sheet.add([
            r.construct.identifier, r.filename, r.stored_path, r.primer,
            _date(r.uploaded_at), r.uploaded_by, r.status,
            "yes" if r.aligned else "no", report.get("strand"),
            report.get("n_bases"), report.get("trimmed_from"),
            report.get("trimmed_to"), report.get("start"),
            report.get("end"), report.get("identity"),
            report.get("mean_quality"), len(differences),
            # the construct's own verdict is on the Constructs sheet;
            # this is the evidence it was reached from
            ", ".join(str(d.get("position")) for d in differences[:40])
            + (" …" if len(differences) > 40 else ""),
            report.get("message"),
        ])
    sheet.fit()


def _expression(wb, session: Session,
                keep: set[int] | None = None) -> None:
    # "Record" is the row's own number. It is here so an edited copy of
    # this sheet can be uploaded back: without it a reordered sheet has
    # no way to say which run a row is about.
    sheet = Sheet(wb, "Expression", [
        "Record", "Construct", "Host", "Strain", "Medium", "Induction",
        "T (C)",
        "Duration (h)", "Scale (mL)", "Outcome", "Yield (mg/L)",
        "Soluble (0-1)", "Purity (%)", "By", "Date", "eLabFTW", "Notes",
    ])
    for r in session.scalars(_only(
            select(ExpressionRecord).join(Construct)
            .order_by(Construct.identifier, ExpressionRecord.id),
            ExpressionRecord.construct_id, keep)):
        sheet.add([
            r.id,
            r.construct.identifier, r.host, r.strain, r.medium, r.induction,
            r.temperature_c, r.duration_h, r.scale_ml, r.outcome,
            r.yield_mg_per_l, r.soluble_fraction, r.purity_pct,
            r.performed_by, r.performed_on, r.elabftw_url, r.notes,
        ])
    sheet.fit()


def _publications(wb, constructs: Iterable[Construct]) -> None:
    sheet = Sheet(wb, "Publications",
                  ["Construct", "DOI", "Citation", "Added"])
    for c in constructs:
        for pub in c.publications:
            sheet.add([c.identifier, pub.get("doi", ""),
                       pub.get("citation", ""), pub.get("added", "")])
    sheet.fit()


def _history(wb, constructs: Iterable[Construct]) -> None:
    """Every correction, with who made it and why.

    The one part of the record that cannot be reconstructed from the
    current state, which makes it the part most worth exporting.
    """
    sheet = Sheet(wb, "Changes", [
        "Construct", "When", "By", "What changed", "Reason", "Details",
    ])
    for c in constructs:
        for entry in (c.history or []):
            # anything a future version adds to an entry rides along in
            # the last column rather than being dropped on the floor
            details = {k: v for k, v in entry.items()
                       if k not in ("at", "who", "what", "why")}
            sheet.add([
                c.identifier, entry.get("at", ""), entry.get("who", ""),
                entry.get("what", ""), entry.get("why", ""),
                json.dumps(details, ensure_ascii=False) if details else "",
            ])
    sheet.fit()


def _versions(wb, session: Session,
              keep: set[int] | None = None) -> None:
    """The saved versions, as a list of what each one changed.

    Not the snapshots themselves — a spreadsheet cell holding a whole
    plasmid helps nobody. What is useful outside the application is the
    audit trail: when the construct changed, who said so, and which
    fields moved.
    """
    from . import revisions as rev

    sheet = Sheet(wb, "Versions", [
        "Construct", "When", "By", "Reason", "Changed fields", "What changed",
    ])
    rows = list(session.scalars(_only(
        select(Revision).order_by(Revision.construct_id, Revision.at,
                                  Revision.id),
        Revision.construct_id, keep)))
    previous: dict[int, dict] = {}
    for row in rows:
        before = previous.get(row.construct_id)
        diffs = rev.differences(before, row.data or {}) if before else []
        previous[row.construct_id] = row.data or {}
        construct = row.construct
        sheet.add([
            construct.identifier if construct else "",
            _date(row.at), row.who, row.why,
            ", ".join(d["label"] for d in diffs) if before else "entered",
            rev.summarise(diffs) if before else "entered into the database",
        ])
    sheet.fit()


def _vectors(wb, session: Session) -> None:
    sheet = Sheet(wb, "Vectors", [
        "Name", "Method", "Enzyme", "Length (bp)", "Circular", "Host",
        "Resistance", "Tag", "Start anchor", "End anchor", "Sites",
        "Processing recipe", "In use", "Constructs", "Notes",
    ])
    for v in session.scalars(select(Vector).order_by(Vector.name)):
        if v.is_placeholder:
            continue
        sheet.add([
            v.name, v.method, v.enzyme, len(v.sequence or ""),
            "yes" if v.is_circular else "no", v.host, v.resistance,
            v.tag_description, v.orf_anchor, v.orf_end_anchor,
            v.site_summary,
            json.dumps(v.processing, ensure_ascii=False)
            if v.processing else "",
            "yes" if v.active else "retired",
            len([c for c in v.constructs if c.deleted_at is None]),
            v.notes,
        ])
    sheet.fit()


def _projects(wb, session: Session) -> None:
    sheet = Sheet(wb, "Projects", [
        "Code", "Name", "Worked on by", "Constructs", "Next number",
        "Description",
    ])
    for p in session.scalars(select(Project).order_by(Project.code)):
        sheet.add([
            p.code, p.name, p.owner_names,
            len([c for c in p.constructs if c.deleted_at is None]),
            p.counter + 1, p.description,
        ])
    sheet.fit()


def _people(wb, session: Session) -> None:
    sheet = Sheet(wb, "People", [
        "Name", "Position", "From", "Until", "Projects", "Constructs",
        "Notes",
    ])
    for person in sorted(session.scalars(select(Person)),
                         key=lambda x: x.sort_key):
        sheet.add([
            person.full_name, person.position, person.start_year,
            person.end_year,
            ", ".join(p.code for p in person.projects),
            len([c for c in person.constructs if c.deleted_at is None]),
            person.notes,
        ])
    sheet.fit()


def _boxes(wb, session: Session) -> None:
    sheet = Sheet(wb, "Boxes", [
        "Box", "Where it stands", "In use", "Constructs", "Which ones",
        "Notes",
    ])
    for box in sorted(session.scalars(select(Box)), key=lambda b: b.sort_key):
        inside = box.live_constructs
        sheet.add([
            box.name, box.location, "no" if box.retired else "yes",
            len(inside), ", ".join(c.identifier for c in inside), box.notes,
        ])
    sheet.fit()


def _trash(wb, deleted: Iterable[Construct]) -> None:
    """Deleted constructs are still part of the record until purged."""
    sheet = Sheet(wb, "Trash", [
        "ID", "Name", "Project", "Vector", "Deleted", "By", "Reason",
    ])
    for c in deleted:
        sheet.add([
            c.identifier, c.name, c.project.code, c.vector_label,
            _date(c.deleted_at), c.deleted_by, c.delete_reason,
        ])
    sheet.fit()

"""Point-in-time copies of a construct, so a change can be undone.

The change history already said *that* something changed. This says what
it changed from, and puts it back.

Three decisions worth knowing about.

**Only the inputs are kept.** A snapshot holds what someone typed or
chose — the insert, the vector, the name, the box, the links — and
nothing that the engine works out from them. Restoring therefore means
putting the inputs back and reassembling, which is the only way a restore
can be trusted: a construct can never come back with a protein sequence
that does not follow from its own insert, because the protein is not in
the snapshot to come back wrong.

**They are taken automatically.** Hand-written calls in each route would
be forgotten exactly once, in the route that later turned out to matter,
so this listens for a construct being written and takes the snapshot
itself. A revision is only stored when the snapshot actually differs from
the one before it, so a save that changes nothing leaves no trace.

**Attachments are out of scope.** Structure models, sequencing reads and
expression runs are rows and files of their own; deleting one is already
deliberate and reversing it would mean resurrecting a file from disk. The
history page says so rather than leaving it to be discovered.
"""

from __future__ import annotations

import datetime as dt

from sqlalchemy import event, select
from sqlalchemy.orm import Session

from .config import REVISION_RETENTION_DAYS
from .models import Cassette, Construct, Revision, utcnow

#: How far back revisions are kept. Six months by default, matching the
#: trash: long enough to cover "it was right before the summer" and short
#: enough that the table does not grow without end.
KEEP_DAYS = REVISION_RETENTION_DAYS

#: The construct's own fields that a person sets. Everything else on the
#: row is derived and is rebuilt from these.
FIELDS = [
    "identifier", "name", "project_id", "vector_id", "person_id",
    "protein_origin", "insert_sequence", "comment", "expression_notes",
    "elabftw_url", "benchling_url", "ordered_from", "order_date",
    "ordered_sequence", "ordered_name", "ordered_source", "created_by",
    "box", "box_id", "publications_json",
    # an uploaded plasmid carries its own file and reading frame instead
    # of an insert and a vector recipe. Its assembled_sequence is an
    # input too, not something the engine works out — see the top of
    # service.py — so it has to be snapshotted or a restore would put
    # back one version's GenBank file beside another version's sequence.
    # For an assembled construct it is derived, and rebuild() overwrites
    # whatever a restore puts there, so storing it costs a little space
    # and changes nothing.
    "source", "plasmid_genbank", "assembled_sequence", "is_circular",
    "orf_start", "orf_strand", "recipe_json",
    # the soft-delete state, so that emptying the trash by mistake is
    # itself undoable
    "deleted_at", "deleted_by", "delete_reason",
]

#: The same, for a second or third cassette on one plasmid.
CASSETTE_FIELDS = [
    "position", "label", "enzyme", "insert_sequence", "ordered_sequence",
    "ordered_name", "ordered_source", "orf_start", "orf_strand",
]

#: What to call each field on the history page. Anything not named here
#: is shown as its column name with the underscores taken out, which is
#: readable enough for the rest.
LABELS = {
    "insert_sequence": "insert sequence",
    "vector_id": "vector",
    "person_id": "entered by",
    "box_id": "box",
    "project_id": "project",
    "publications_json": "publications",
    "plasmid_genbank": "uploaded plasmid file",
    "assembled_sequence": "plasmid sequence",
    "recipe_json": "processing recipe",
    "protein_origin": "protein origin",
    "elabftw_url": "eLabFTW link",
    "benchling_url": "Benchling link",
    "deleted_at": "in the trash",
}

#: Fields too long to print a before and after for.
BULKY = {"insert_sequence", "ordered_sequence", "plasmid_genbank",
         "assembled_sequence"}

#: Fields that merely mirror another one, and the field they mirror.
#: `box` holds the name of the box `box_id` points at, and `created_by`
#: the name of the person `person_id` points at, so a change to either
#: pair prints twice unless the copy is left out. It is only left out
#: when the field it shadows changed in the same revision: a construct
#: whose box was typed by hand before the boxes table existed has a
#: `box` and no `box_id`, and that change is worth showing.
SHADOWS = {"box": "box_id", "created_by": "person_id"}

#: Fields whose value is the id of a row somewhere else. The page passes
#: in a way to turn those into names; without one they print as ids,
#: which is ugly but never wrong.
REFERENCES = {"vector_id": "vectors", "person_id": "people",
              "box_id": "boxes", "project_id": "projects"}

def attribute(session: Session, who: str = "", why: str = "") -> None:
    """Name the person behind the changes about to be made on this session.

    Kept on the session rather than in a context variable. The commit
    that writes the revision happens when the request's session is torn
    down, which in this framework is not the same execution context the
    route body ran in, so a context variable set in the route is gone by
    then — quietly, with the revision written and nobody's name on it.
    The session is the one object both halves certainly share.
    """
    session.info["revision_author"] = (who or "", why or "")


def forget_author(session: Session) -> None:
    session.info.pop("revision_author", None)


def snapshot(construct: Construct) -> dict:
    """Everything about a construct that a person decided."""
    data = {}
    for field in FIELDS:
        value = getattr(construct, field, None)
        if isinstance(value, dt.datetime):
            value = value.isoformat(timespec="seconds")
        data[field] = value
    # Only an uploaded plasmid's sequence is a decision. For an
    # assembled construct it is worked out from the insert and the
    # vector, and rebuild() sets it after the row is first written — so
    # storing it there would record a second version for every creation
    # and every rebuild that touched it, which is how a history of
    # decisions turns into a log of recomputations.
    if construct.source != "plasmid":
        data["assembled_sequence"] = None

    data["cassettes"] = [
        {field: getattr(k, field, None) for field in CASSETTE_FIELDS}
        for k in sorted(construct.extra_cassettes, key=lambda k: k.position)
    ]
    data["related"] = sorted(c.identifier for c in construct.all_related)
    return data


def label_for(field: str) -> str:
    return LABELS.get(field, field.replace("_", " "))


def _short(field: str, value, names=None) -> str:
    """One value, as it should read in a sentence about the change."""
    if value in (None, "", {}, []):
        return "nothing"
    if field in REFERENCES and names is not None:
        return names(REFERENCES[field], value) or str(value)
    if field in BULKY:
        return f"{len(value)} bp" if isinstance(value, str) else "set"
    if field == "publications_json":
        entries = (value or {}).get("entries", [])
        return f"{len(entries)} entry" if len(entries) == 1 \
            else f"{len(entries)} entries"
    if field == "recipe_json":
        return "a recipe"
    if isinstance(value, (list, dict)):
        return "set"
    text = str(value)
    return text if len(text) <= 60 else text[:57] + "…"


def _sequence_change(was, now) -> str:
    """How two sequences differ, when saying their lengths would not.

    "819 bp → 819 bp" is the least useful sentence this page could
    print, and a corrected insert is very often the same length as the
    one it replaces — a point mutation is the commonest correction there
    is. Counting the positions is cheap and answers the question.
    """
    if not isinstance(was, str) or not isinstance(now, str):
        return ""
    if len(was) != len(now):
        return f"{len(was)} bp → {len(now)} bp"
    differing = sum(a != b for a, b in zip(was, now))
    if differing == 0:
        return f"{len(now)} bp, unchanged"
    return (f"{len(now)} bp, {differing} base"
            f"{'' if differing == 1 else 's'} different")


def differences(before: dict, after: dict, names=None) -> list[dict]:
    """What changed between two snapshots, in the order the fields are in.

    Each difference carries the raw values as well as the printable ones,
    because the page wants to show a sequence change differently from a
    renamed construct. `names(kind, id)` turns a foreign key into
    something readable, where the caller has a database to look it up in.
    """
    changed = {field for field in FIELDS + ["cassettes", "related"]
               if before.get(field) != after.get(field)}
    out = []
    for field in FIELDS + ["cassettes", "related"]:
        if field not in changed:
            continue
        if SHADOWS.get(field) in changed:
            continue                      # printed by the field it mirrors
        was, now = before.get(field), after.get(field)
        same_length = (field in BULKY and isinstance(was, str)
                       and isinstance(now, str) and was and now)
        out.append({
            "field": field,
            "label": label_for(field),
            "was": was,
            "now": now,
            "was_text": _short(field, was, names),
            "now_text": _short(field, now, names),
            "one_line": _sequence_change(was, now) if same_length else "",
            "bulky": field in BULKY,
        })
    return out


def summarise(diffs: list[dict]) -> str:
    """A one-line description of a set of changes, for the list."""
    if not diffs:
        return "no change"
    parts = []
    for d in diffs[:3]:
        if d["field"] == "deleted_at":
            parts.append("moved to the trash" if d["now"]
                         else "taken out of the trash")
        elif d.get("one_line"):
            parts.append(f"{d['label']} {d['one_line']}")
        else:
            parts.append(f"{d['label']} {d['was_text']} → {d['now_text']}")
    if len(diffs) > 3:
        parts.append(f"and {len(diffs) - 3} more")
    return "; ".join(parts)


def latest(session: Session, construct_id: int) -> Revision | None:
    return session.scalar(
        select(Revision).where(Revision.construct_id == construct_id)
        .order_by(Revision.at.desc(), Revision.id.desc()).limit(1))


def namer(session: Session):
    """A way to turn the ids in a snapshot into names people recognise.

    Resolved when the page is drawn rather than stored in the snapshot,
    so that renaming a box or a person does not leave every revision
    quoting the old name. A row that has since been deleted falls back
    to its id, which at least does not lie.
    """
    from .models import Box, Person, Project, Vector

    tables = {"vectors": Vector, "people": Person, "boxes": Box,
              "projects": Project}
    cache: dict[tuple[str, int], str] = {}

    def name(kind: str, value) -> str:
        if not isinstance(value, int):
            return ""
        if (kind, value) not in cache:
            row = session.get(tables[kind], value)
            cache[(kind, value)] = "" if row is None else (
                getattr(row, "full_name", None) or getattr(row, "name", None)
                or getattr(row, "code", "") or "")
        return cache[(kind, value)]

    return name


def history(session: Session, construct: Construct) -> list[dict]:
    """Every stored revision, newest first, each with what it changed.

    A revision records the state *after* a change, so what the change
    consisted of is the difference from the revision before it. The
    oldest one has nothing before it and is shown as the starting point.
    """
    rows = list(session.scalars(
        select(Revision).where(Revision.construct_id == construct.id)
        .order_by(Revision.at, Revision.id)))
    name = namer(session)
    out = []
    for index, row in enumerate(rows):
        before = rows[index - 1].data if index else None
        diffs = differences(before, row.data, name) if before else []
        out.append({
            "revision": row,
            "diffs": diffs,
            "first": index == 0,
            "current": index == len(rows) - 1,
            "summary": "entered" if index == 0 else summarise(diffs),
        })
    out.reverse()
    return out


# --------------------------------------------------------------------------
# taking them
# --------------------------------------------------------------------------

def record(session: Session, construct: Construct,
           who: str = "", why: str = "") -> Revision | None:
    """Store the construct's current state, if it is not already stored."""
    data = snapshot(construct)
    previous = latest(session, construct.id) if construct.id else None
    if previous is not None and previous.data == data:
        return None
    row = Revision(construct=construct, at=utcnow(), data=data,
                   who=who, why=why)
    session.add(row)
    return row


def _touched(session: Session) -> list[Construct]:
    """The constructs this flush is about to write.

    A cassette being edited counts as its construct changing: the two are
    one record as far as anybody using this is concerned, and a snapshot
    that missed a second insert would restore a plasmid with one gene.
    """
    seen: dict[int, Construct] = {}
    for obj in list(session.new) + list(session.dirty):
        if isinstance(obj, Construct):
            seen.setdefault(id(obj), obj)
        elif isinstance(obj, Cassette) and obj.construct is not None:
            seen.setdefault(id(obj.construct), obj.construct)
    for obj in session.deleted:
        if isinstance(obj, Cassette) and obj.construct is not None:
            seen.setdefault(id(obj.construct), obj.construct)
    return list(seen.values())


def _after_flush(session: Session, flush_context) -> None:
    """Write a revision for each construct this flush wrote.

    *After* the flush rather than before it, because before it a new
    construct has neither a primary key nor its column defaults: the
    snapshot taken then is mostly nulls, and restoring it would null the
    row. After the flush everything is settled.

    The rows go in through Core on the flush's own connection rather
    than as ORM objects. Adding ORM objects at this point in the flush
    is not supported, and there is nothing to gain from it here — a
    revision is written once, read as data, and never edited.
    """
    if getattr(session, "_constructdb_recording", False):
        return
    touched = [c for c in _touched(session) if c.id is not None]
    if not touched:
        return

    session._constructdb_recording = True
    try:
        who, why = session.info.get("revision_author", ("", ""))
        connection = session.connection()
        table = Revision.__table__
        for construct in touched:
            with session.no_autoflush:
                data = snapshot(construct)
            previous = connection.execute(
                select(table.c.data)
                .where(table.c.construct_id == construct.id)
                .order_by(table.c.at.desc(), table.c.id.desc())
                .limit(1)).scalar()
            if previous == data:
                continue
            connection.execute(table.insert().values(
                construct_id=construct.id, at=utcnow(), who=who, why=why,
                data=data))
    finally:
        session._constructdb_recording = False


def install() -> None:
    """Start taking snapshots. Called once, when the app starts."""
    if not event.contains(Session, "after_flush", _after_flush):
        event.listen(Session, "after_flush", _after_flush)


# --------------------------------------------------------------------------
# putting one back
# --------------------------------------------------------------------------

def restore(session: Session, construct: Construct,
            revision: Revision) -> list[dict]:
    """Put a construct back to a stored state, and say what moved.

    The identifier is deliberately not restored. It is written on tubes
    and referred to in notebooks, so a change to it is the one change
    that must stay deliberate; if it was renumbered, the history shows
    the old number and it can be set back by hand.
    """
    from . import service

    data = dict(revision.data or {})
    before = snapshot(construct)

    for field in FIELDS:
        if field == "identifier" or field not in data:
            continue
        value = data[field]
        if field == "assembled_sequence" and value is None:
            # not recorded for an assembled construct, where rebuild()
            # works it out again below; writing the None back would
            # empty the column
            continue
        if field == "deleted_at" and isinstance(value, str):
            value = dt.datetime.fromisoformat(value)
        setattr(construct, field, value)

    wanted = {k["position"]: k for k in data.get("cassettes", [])}
    for cassette in list(construct.extra_cassettes):
        if cassette.position not in wanted:
            session.delete(cassette)
    for position, fields in sorted(wanted.items()):
        cassette = next((k for k in construct.extra_cassettes
                         if k.position == position), None)
        if cassette is None:
            cassette = Cassette(construct=construct, position=position)
            session.add(cassette)
        for field, value in fields.items():
            setattr(cassette, field, value)
    session.flush()

    service.rebuild(construct, session)
    return differences(before, snapshot(construct))


def prune(session: Session, keep_days: int = KEEP_DAYS,
          now: dt.datetime | None = None) -> int:
    """Drop revisions older than the retention window. Returns how many.

    The most recent revision of each construct is kept whatever its age,
    so that a construct nobody has touched for a year still has a
    recorded state rather than none at all.
    """
    cutoff = (now or utcnow()) - dt.timedelta(days=keep_days)
    newest = {}
    for row in session.scalars(select(Revision)):
        current = newest.get(row.construct_id)
        if current is None or (row.at, row.id) > (current.at, current.id):
            newest[row.construct_id] = row
    keep = {row.id for row in newest.values()}
    gone = 0
    for row in list(session.scalars(
            select(Revision).where(Revision.at < cutoff))):
        if row.id in keep:
            continue
        session.delete(row)
        gone += 1
    return gone

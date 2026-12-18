"""Database schema.

Design notes
------------
Construct is the only entity with a user-facing identifier (PRJ-0001).
Ordered fragments are not stored as records of their own: the insert
sequence lives on the construct, which is what the lab actually keeps in
the freezer.

Design exists only to link constructs that encode the same protein. It
carries no identifier and is created automatically from a hash of the
mature protein sequence, so two people entering the same protein against
different vectors end up linked without either of them having to remember
to do it. For relationships that are not byte-identical (point mutants,
truncations, codon variants) there is an explicit many-to-many link.

Everything derived from the insert and the vector (the assembled sequence,
the protein, every property) is recomputed rather than typed in. The
stored copies are a cache, refreshed whenever the inputs change, so the
database cannot drift away from the sequences it is built on.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
from dataclasses import dataclass, field
import re

from sqlalchemy import (
    JSON, Column, DateTime, ForeignKey, Integer, String, Table, Text,
    UniqueConstraint, func,
)
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column, relationship


class Base(DeclarativeBase):
    pass


def utcnow() -> dt.datetime:
    return dt.datetime.now(dt.timezone.utc)


# A DOI is "10." then a registrant number, a slash, and a suffix that may
# contain almost anything. Deliberately loose: the point is to catch a
# pasted title or a bare URL, not to validate against the registry.
DOI_PATTERN = re.compile(r"^10\.\d{4,9}/\S+$")


def normalise_doi(value: str) -> str:
    """Accept a DOI however it was pasted: bare, as a URL, or with doi:."""
    doi = (value or "").strip()
    for prefix in ("https://doi.org/", "http://doi.org/",
                   "https://dx.doi.org/", "http://dx.doi.org/",
                   "doi:", "DOI:", "doi.org/"):
        if doi.lower().startswith(prefix.lower()):
            doi = doi[len(prefix):]
            break
    return doi.strip().strip(".")


def protein_hash(protein: str) -> str:
    return hashlib.sha256(protein.strip().upper().encode()).hexdigest()


# explicit, manually curated links between constructs
construct_links = Table(
    "construct_links",
    Base.metadata,
    Column("left_id", Integer, ForeignKey("constructs.id", ondelete="CASCADE"),
           primary_key=True),
    Column("right_id", Integer, ForeignKey("constructs.id", ondelete="CASCADE"),
           primary_key=True),
)


#: Who owns which project. A project is usually worked on by two or three
#: people at once, and a person moves between projects, so neither side
#: can hold the other as a column.
project_owners = Table(
    "project_owners", Base.metadata,
    Column("project_id", ForeignKey("projects.id"), primary_key=True),
    Column("person_id", ForeignKey("people.id"), primary_key=True),
)


class Person(Base):
    """Someone in the group.

    Not a login. The installation has one shared password and that is not
    changing; this table exists so that "whose construct is this" and
    "what is she working on" have answers that survive the person
    leaving, which free-text names did not — three spellings of the same
    name filter as three people.

    The years are years, not dates: nobody remembers the day a master's
    student started, and a year is enough to tell whose era a construct
    belongs to. An open end year means still here.
    """

    __tablename__ = "people"

    id: Mapped[int] = mapped_column(primary_key=True)
    full_name: Mapped[str] = mapped_column(String(200), index=True)
    position: Mapped[str] = mapped_column(String(120), default="")
    start_year: Mapped[int | None] = mapped_column(Integer, nullable=True)
    end_year: Mapped[int | None] = mapped_column(Integer, nullable=True)
    notes: Mapped[str] = mapped_column(Text, default="")
    created_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)

    projects: Mapped[list["Project"]] = relationship(
        secondary=project_owners, back_populates="owners",
        order_by="Project.code")
    constructs: Mapped[list["Construct"]] = relationship(
        back_populates="person")

    @property
    def here(self) -> bool:
        """Whether they have not left yet, as far as the record says."""
        return self.end_year is None

    @property
    def years(self) -> str:
        if self.start_year and self.end_year:
            if self.start_year == self.end_year:
                return str(self.start_year)
            return f"{self.start_year}–{self.end_year}"
        if self.start_year:
            return f"since {self.start_year}"
        if self.end_year:
            return f"until {self.end_year}"
        return ""

    @property
    def label(self) -> str:
        """Name, position and years, for a dropdown."""
        bits = [self.full_name]
        trailing = " · ".join(x for x in (self.position, self.years) if x)
        if trailing:
            bits.append(f"({trailing})")
        return " ".join(bits)

    @property
    def sort_key(self) -> tuple:
        """Current people first, then alphabetically."""
        return (0 if self.here else 1, self.full_name.lower())


class Box(Base):
    """A physical box, and where it stands.

    The same reasoning as the people table. Free text worked until the
    same box was spelled three ways and "what is in box 3" stopped
    answering the question; a row that can be picked from a list is one
    box however it is typed.

    `location` stays free text — "freezer A, room BC 102.103", "−80 top
    shelf", "the one in the corridor" — because no scheme imposed here
    would survive contact with a real institute, and the only job of this
    field is to get somebody standing in front of the right door.
    """

    __tablename__ = "boxes"

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(120), index=True)
    location: Mapped[str] = mapped_column(String(300), default="")
    notes: Mapped[str] = mapped_column(Text, default="")
    retired: Mapped[int] = mapped_column(Integer, default=0)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)

    constructs: Mapped[list["Construct"]] = relationship(
        back_populates="box_ref")

    @property
    def label(self) -> str:
        """Name and place, for a dropdown."""
        if self.location:
            return f"{self.name} — {self.location}"
        return self.name

    @property
    def live_constructs(self) -> list["Construct"]:
        return [c for c in self.constructs if c.deleted_at is None]

    @property
    def sort_key(self) -> tuple:
        return (1 if self.retired else 0, self.name.lower())


class Project(Base):
    __tablename__ = "projects"

    id: Mapped[int] = mapped_column(primary_key=True)
    code: Mapped[str] = mapped_column(String(3), unique=True, index=True)
    name: Mapped[str] = mapped_column(String(200))
    # Who is actually doing the work. Kept as free text for the projects
    # entered before the people table existed; `owner_names` prefers the
    # linked people and falls back to this, so nothing entered then is
    # lost and nothing has to be migrated.
    owner: Mapped[str] = mapped_column(String(200), default="")
    owners: Mapped[list["Person"]] = relationship(
        secondary=project_owners, back_populates="projects",
        order_by="Person.full_name")
    description: Mapped[str] = mapped_column(Text, default="")
    counter: Mapped[int] = mapped_column(Integer, default=0)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)

    constructs: Mapped[list["Construct"]] = relationship(
        back_populates="project", cascade="all, delete-orphan"
    )

    @property
    def owner_names(self) -> str:
        """Who to show as working on this, people table or old free text."""
        if self.owners:
            return ", ".join(p.full_name for p in self.owners)
        return self.owner

    def next_identifier(self) -> str:
        """Allocate the next identifier. Counters never go backwards.

        An identifier is never reused, even if the construct it belonged to
        is deleted, because it will already be written on a tube.
        """
        self.counter += 1
        return f"{self.code}-{self.counter:04d}"


@dataclass
class VectorSite:
    """One Golden Gate site on a vector, and what it expresses.

    A site is not just an enzyme: each cassette has its own leader, so it
    needs its own anchor to find the reading frame and its own processing
    recipe. A His-SUMO-TEV cassette and a plain His cassette on the same
    plasmid produce two different proteins from two different precursors.
    """

    position: int
    label: str
    enzyme: str
    orf_anchor: str = ""
    orf_end_anchor: str = ""
    processing: list = field(default_factory=list)


class Vector(Base):
    __tablename__ = "vectors"

    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(120), unique=True, index=True)
    sequence: Mapped[str] = mapped_column(Text)
    is_circular: Mapped[int] = mapped_column(Integer, default=1)

    method: Mapped[str] = mapped_column(String(20), default="golden_gate")
    enzyme: Mapped[str] = mapped_column(String(20), default="BsaI")

    orf_anchor: Mapped[str] = mapped_column(Text, default="")
    orf_end_anchor: Mapped[str] = mapped_column(Text, default="")
    processing_json: Mapped[str] = mapped_column(Text, default="[]")

    host: Mapped[str] = mapped_column(String(80), default="")
    resistance: Mapped[str] = mapped_column(String(80), default="")
    tag_description: Mapped[str] = mapped_column(String(200), default="")
    notes: Mapped[str] = mapped_column(Text, default="")
    genbank: Mapped[str] = mapped_column(Text, default="")
    active: Mapped[int] = mapped_column(Integer, default=1)
    # A stand-in row for constructs that were uploaded as finished plasmids
    # and so belong to no vector. Keeping the foreign key non-null this way
    # avoids rebuilding the table on an existing database, and the label
    # reads correctly wherever a vector name is shown.
    is_placeholder: Mapped[int] = mapped_column(Integer, default=0)

    # Further Golden Gate sites, beyond the one described by the columns
    # above. A plasmid with a BsaI cassette and a SapI cassette takes two
    # different genes in one reaction, each going to the site its overhangs
    # fit. Kept as JSON rather than a table of its own because a vector has
    # one or two of these and they are edited on the vector's own form:
    #   [{"label", "enzyme", "orf_anchor", "orf_end_anchor", "processing"}]
    sites_json: Mapped[str] = mapped_column(Text, default="[]")

    constructs: Mapped[list["Construct"]] = relationship(back_populates="vector")

    @property
    def processing(self) -> list[dict]:
        try:
            return json.loads(self.processing_json or "[]")
        except json.JSONDecodeError:
            return []

    @processing.setter
    def processing(self, value: list[dict]) -> None:
        self.processing_json = json.dumps(value, indent=2)

    @property
    def recipe_keys(self) -> set[str]:
        """Which cleavage checkboxes this vector's recipe corresponds to."""
        from .processing import recipe_keys

        return recipe_keys(self.processing)

    # --- cloning sites ----------------------------------------------------
    # The first site is the one the columns above describe, so a vector
    # that has always had one site needs no migration and keeps working
    # exactly as it did. Any further site lives in sites_json.

    @property
    def extra_sites(self) -> list[dict]:
        try:
            loaded = json.loads(self.sites_json or "[]")
        except json.JSONDecodeError:
            return []
        return loaded if isinstance(loaded, list) else []

    @extra_sites.setter
    def extra_sites(self, value: list[dict]) -> None:
        self.sites_json = json.dumps(value, indent=2)

    @property
    def sites(self) -> list["VectorSite"]:
        """Every cloning site, the built-in one first."""
        out = [VectorSite(
            position=1,
            label=self.tag_description or "cassette 1",
            enzyme=self.enzyme,
            orf_anchor=self.orf_anchor,
            orf_end_anchor=self.orf_end_anchor,
            processing=self.processing,
        )]
        for index, site in enumerate(self.extra_sites, start=2):
            out.append(VectorSite(
                position=index,
                label=site.get("label") or f"cassette {index}",
                enzyme=site.get("enzyme") or self.enzyme,
                orf_anchor=site.get("orf_anchor", ""),
                orf_end_anchor=site.get("orf_end_anchor", ""),
                processing=site.get("processing") or [],
            ))
        return out

    def site_recipe_keys(self, position: int) -> set[str]:
        """Which cleavage boxes a given site's recipe corresponds to."""
        from .processing import recipe_keys

        for site in self.sites:
            if site.position == position:
                return recipe_keys(site.processing)
        return set()

    @property
    def is_multi_site(self) -> bool:
        return len(self.extra_sites) > 0

    @property
    def site_summary(self) -> str:
        if self.method != "golden_gate":
            return "Gibson"
        return ", ".join(f"{s.label} ({s.enzyme})" for s in self.sites)

    @property
    def recipe_is_standard(self) -> bool:
        """False when the recipe needs the advanced JSON field to express."""
        from .processing import recipe_is_standard

        return recipe_is_standard(self.processing)


class Design(Base):
    """A protein. Groups every construct that expresses the same sequence."""

    __tablename__ = "designs"

    id: Mapped[int] = mapped_column(primary_key=True)
    protein_sha256: Mapped[str] = mapped_column(String(64), unique=True, index=True)
    label: Mapped[str] = mapped_column(String(200), default="")
    protein: Mapped[str] = mapped_column(Text)
    length: Mapped[int] = mapped_column(Integer, default=0)
    created_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)

    constructs: Mapped[list["Construct"]] = relationship(back_populates="design")


class Construct(Base):
    __tablename__ = "constructs"
    __table_args__ = (UniqueConstraint("identifier", name="uq_construct_identifier"),)

    id: Mapped[int] = mapped_column(primary_key=True)
    identifier: Mapped[str] = mapped_column(String(20), index=True)
    name: Mapped[str] = mapped_column(String(200), default="")

    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"))
    vector_id: Mapped[int] = mapped_column(ForeignKey("vectors.id"))
    # who made it, as a link rather than a typed name; `created_by` below
    # keeps whatever was typed before this existed
    person_id: Mapped[int | None] = mapped_column(
        ForeignKey("people.id"), nullable=True, index=True)
    design_id: Mapped[int | None] = mapped_column(ForeignKey("designs.id"), nullable=True)

    insert_sequence: Mapped[str] = mapped_column(Text, default="")

    # "designed" or "native"; empty on constructs entered before the
    # distinction existed, which is why it is a string and not a boolean —
    # unknown is a different thing from wild-type.
    protein_origin: Mapped[str] = mapped_column(String(20), default="")

    # --- where this construct came from ------------------------------------
    # "assembly": an ordered insert simulated into a vector, the usual case.
    # "plasmid":  a finished plasmid uploaded whole, with its expression
    #             cassette identified in the file or chosen by hand.
    source: Mapped[str] = mapped_column(String(20), default="assembly")
    plasmid_genbank: Mapped[str] = mapped_column(Text, default="")
    is_circular: Mapped[int] = mapped_column(Integer, default=1)
    orf_start: Mapped[int | None] = mapped_column(Integer, nullable=True)
    orf_strand: Mapped[int] = mapped_column(Integer, default=1)
    # processing recipe for an uploaded plasmid; a vector-based construct
    # uses its vector's recipe instead
    recipe_json: Mapped[dict] = mapped_column(JSON, default=dict)

    # --- derived, recomputed from insert + vector ---------------------------
    assembled_sequence: Mapped[str] = mapped_column(Text, default="")
    cds: Mapped[str] = mapped_column(Text, default="")
    full_protein: Mapped[str] = mapped_column(Text, default="")
    mature_protein: Mapped[str] = mapped_column(Text, default="")
    # What the ordered fragment itself encodes, with everything the
    # vector contributes removed. This is what "the same protein as"
    # groups on; empty for an uploaded plasmid, where there is no insert
    # and the mature protein is used instead.
    insert_protein: Mapped[str] = mapped_column(Text, default="")
    properties_json: Mapped[dict] = mapped_column(JSON, default=dict)
    processing_json: Mapped[dict] = mapped_column(JSON, default=dict)
    status: Mapped[str] = mapped_column(String(20), default="ok")
    messages_json: Mapped[dict] = mapped_column(JSON, default=dict)

    # --- optional, user supplied -------------------------------------------
    comment: Mapped[str] = mapped_column(Text, default="")
    expression_notes: Mapped[str] = mapped_column(Text, default="")
    # The two places the wet-lab record of this construct lives: the
    # notebook entry and the sequence in Benchling. Both are links rather
    # than integrations — see the note in the README on why.
    elabftw_url: Mapped[str] = mapped_column(String(500), default="")
    benchling_url: Mapped[str] = mapped_column(String(500), default="")
    ordered_from: Mapped[str] = mapped_column(String(120), default="")
    order_date: Mapped[str] = mapped_column(String(20), default="")

    # What the order file said, kept exactly as it arrived and never
    # recomputed. `insert_sequence` is the working copy: it is cleaned on
    # the way in and overwritten by a correction, so once a construct has
    # been corrected there is otherwise no record of what was actually
    # bought. `ordered_source` names the file it was read from.
    ordered_sequence: Mapped[str] = mapped_column(Text, default="")
    ordered_name: Mapped[str] = mapped_column(String(200), default="")
    ordered_source: Mapped[str] = mapped_column(String(200), default="")
    created_by: Mapped[str] = mapped_column(String(120), default="")

    # Where the physical material is. `box_ref` is the box itself; `box`
    # keeps whatever was typed before the boxes table existed and is what
    # is shown when nothing is linked, so nothing had to be migrated. It
    # stays indexed because "what is in box X" is a question people ask
    # while standing at an open freezer.
    box: Mapped[str] = mapped_column(String(120), default="", index=True)
    box_id: Mapped[int | None] = mapped_column(
        ForeignKey("boxes.id"), nullable=True, index=True)

    # Papers this construct appears in. A list rather than one field,
    # because a construct that is worth keeping usually outlives the first
    # paper it was made for.
    publications_json: Mapped[dict] = mapped_column(JSON, default=dict)

    # --- sequencing verification -------------------------------------------
    # The computed verdict over all uploaded reads, and separately a tick
    # for a construct confirmed somewhere else. They are kept apart on
    # purpose: a manual tick must never hide a mismatch found here.
    verification_json: Mapped[dict] = mapped_column(JSON, default=dict)
    manual_confirmed: Mapped[int] = mapped_column(Integer, default=0)
    manual_confirmed_by: Mapped[str] = mapped_column(String(120), default="")
    manual_confirmed_at: Mapped[str] = mapped_column(String(20), default="")
    manual_confirmed_note: Mapped[str] = mapped_column(String(300), default="")

    # --- soft delete -------------------------------------------------------
    # Deleting a construct only sets deleted_at. The row stays, with
    # everything attached to it, until the retention period has passed and
    # the purge script removes it. An identifier is never reused either
    # way, because the project counter only ever goes up: a tube labelled
    # PET-0007 can never come to mean a different construct.
    deleted_at: Mapped[dt.datetime | None] = mapped_column(
        DateTime, nullable=True, index=True, default=None
    )
    deleted_by: Mapped[str] = mapped_column(String(120), default="")
    delete_reason: Mapped[str] = mapped_column(Text, default="")

    # --- change history ----------------------------------------------------
    # Corrections to the insert sequence or the vector are recorded, because
    # a construct whose sequence changed after people had already worked
    # from it is exactly the thing someone will need to explain later. Only
    # a summary is kept, not whole sequences, so the column stays small.
    history_json: Mapped[dict] = mapped_column(JSON, default=dict)

    def add_history(self, what: str, who: str = "", why: str = "") -> None:
        entries = list((self.history_json or {}).get("entries", []))
        entries.append({
            "at": utcnow().strftime("%Y-%m-%d %H:%M"),
            "what": what,
            "who": who,
            "why": why,
        })
        self.history_json = {"entries": entries}

    @property
    def history(self) -> list[dict]:
        return (self.history_json or {}).get("entries", [])

    created_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)
    updated_at: Mapped[dt.datetime] = mapped_column(
        DateTime, default=utcnow, onupdate=utcnow
    )

    project: Mapped[Project] = relationship(back_populates="constructs")
    vector: Mapped[Vector] = relationship(back_populates="constructs")
    person: Mapped["Person | None"] = relationship(
        back_populates="constructs")
    box_ref: Mapped["Box | None"] = relationship(back_populates="constructs")
    design: Mapped[Design | None] = relationship(back_populates="constructs")
    expressions: Mapped[list["ExpressionRecord"]] = relationship(
        back_populates="construct", cascade="all, delete-orphan"
    )
    reads: Mapped[list["SequencingRead"]] = relationship(
        back_populates="construct", cascade="all, delete-orphan",
        order_by="SequencingRead.uploaded_at",
    )
    structures: Mapped[list["StructureFile"]] = relationship(
        back_populates="construct", cascade="all, delete-orphan",
        order_by="StructureFile.uploaded_at.desc()",
    )
    # cassettes two and up; the first one is this construct's own columns
    extra_cassettes: Mapped[list["Cassette"]] = relationship(
        back_populates="construct", cascade="all, delete-orphan",
        order_by="Cassette.position",
    )
    revisions: Mapped[list["Revision"]] = relationship(
        back_populates="construct", cascade="all, delete-orphan",
        order_by="Revision.at",
    )

    related: Mapped[list["Construct"]] = relationship(
        "Construct",
        secondary=construct_links,
        primaryjoin=id == construct_links.c.left_id,
        secondaryjoin=id == construct_links.c.right_id,
        backref="related_back",
    )

    @property
    def properties(self) -> dict:
        return self.properties_json or {}

    @property
    def messages(self) -> list[str]:
        """Problems worth someone's attention."""
        return (self.messages_json or {}).get("messages", [])

    @property
    def notes(self) -> list[str]:
        """Statements of fact about the assembly, not problems."""
        return (self.messages_json or {}).get("notes", [])

    @property
    def verification(self) -> dict:
        return self.verification_json or {"state": "not_sequenced"}

    @property
    def verification_state(self) -> str:
        """The single word shown as a badge.

        A manual tick stands in only where this instance has nothing to
        say. If reads were uploaded and disagree with the construct, that
        wins: a tick made before the reads came back cannot un-find a
        mismatch.
        """
        computed = self.verification.get("state", "not_sequenced")
        if computed == "mismatch":
            return "mismatch"
        if self.manual_confirmed and computed in ("not_sequenced", "partial",
                                                  "failed"):
            return "confirmed_elsewhere"
        return computed

    @property
    def verification_label(self) -> str:
        return {
            "not_sequenced": "not sequenced",
            "partial": "partly covered",
            "confirmed": "sequence confirmed",
            "confirmed_elsewhere": "confirmed elsewhere",
            "silent": "confirmed, silent mutation",
            "mismatch": "mismatch",
            "failed": "reads failed",
        }.get(self.verification_state, self.verification_state)

    @property
    def publications(self) -> list[dict]:
        return (self.publications_json or {}).get("entries", [])

    def add_publication(self, doi: str, citation: str = "") -> str | None:
        """Record a paper. Returns an error message, or None on success."""
        doi = normalise_doi(doi)
        if not doi and not citation.strip():
            return "Give a DOI, or a citation if the work has no DOI yet."
        if doi and not DOI_PATTERN.match(doi):
            return (f"{doi!r} does not look like a DOI. A DOI starts with "
                    "10. and a registrant code, for example "
                    "10.1038/s41586-025-01234-5.")
        entries = list(self.publications)
        if doi and any(e.get("doi") == doi for e in entries):
            return f"{doi} is already listed."
        entries.append({"doi": doi, "citation": citation.strip()})
        self.publications_json = {"entries": entries}
        return None

    def remove_publication(self, index: int) -> None:
        entries = list(self.publications)
        if 0 <= index < len(entries):
            del entries[index]
            self.publications_json = {"entries": entries}

    @property
    def from_plasmid(self) -> bool:
        return self.source == "plasmid"

    @property
    def origin_label(self) -> str:
        return {"designed": "designed", "native": "native"}.get(
            self.protein_origin, "")

    # --- cassettes ---------------------------------------------------------
    # One plasmid can carry more than one gene, put there in a single
    # Golden Gate reaction with two enzymes. The first cassette's data is
    # on this row; the rest are in the cassettes table. These two
    # properties are the only thing that should be used to read them, so
    # that the asymmetry in how they are stored stays out of everything
    # else.

    @property
    def cassettes(self) -> list["CassetteView"]:
        out = [CassetteView.primary(self)]
        out.extend(CassetteView.of(extra) for extra in self.extra_cassettes)
        return out

    @property
    def is_multi_cassette(self) -> bool:
        return bool(self.extra_cassettes)

    @property
    def proteins(self) -> list[str]:
        """Every distinct protein this plasmid expresses."""
        seen = []
        for cassette in self.cassettes:
            if cassette.mature_protein and cassette.mature_protein not in seen:
                seen.append(cassette.mature_protein)
        return seen

    @property
    def backbone(self) -> "Vector | None":
        """The vector an uploaded plasmid is built on, when it is a known one.

        A finished plasmid usually sits in a backbone the lab already has
        in the database; saying which one is what lets it be found
        alongside the constructs assembled into the same vector. A
        placeholder means the backbone was not named.
        """
        if self.vector is None or self.vector.is_placeholder:
            return None
        return self.vector

    @staticmethod
    def describe_steps(steps: list[dict]) -> str:
        """"TEV (N-terminal, −124 aa)", for the mature protein heading.

        Which end was cut matters as much as which protease did it, and
        it was previously only in the processing table, which has gone.
        Steps recorded before the terminus was stored have it read back
        out of their note, which this application wrote itself in a
        fixed form ("removed 124 N-terminal residues"). Parsing your own
        output is not something to be proud of, but the alternative is
        every construct in an existing database showing half a heading
        until somebody runs a script, and the note is not going to
        surprise us.
        """
        parts = []
        for step in steps:
            name = step.get("name", "")
            end = step.get("terminus")
            removed = step.get("removed")
            if not (end and removed):
                found = re.search(r"removed (\d+) ([NC])-terminal",
                                  step.get("note", "") or "")
                if found:
                    removed, end = int(found.group(1)), found.group(2)
            if end and removed:
                side = "N-terminal" if end == "N" else "C-terminal"
                parts.append(f"{name} ({side}, −{removed} aa)")
            else:
                parts.append(name)
        return ", ".join(p for p in parts if p)

    @property
    def box_label(self) -> str:
        """Where this one is: the linked box, or the name typed at the time."""
        return self.box_ref.name if self.box_ref else self.box

    @property
    def box_location(self) -> str:
        return self.box_ref.location if self.box_ref else ""

    @property
    def owner_name(self) -> str:
        """Who made it: the linked person, or the name typed at the time."""
        return self.person.full_name if self.person else self.created_by

    @property
    def vector_label(self) -> str:
        if self.from_plasmid:
            backbone = self.backbone
            return backbone.name if backbone else "uploaded plasmid"
        return self.vector.name if self.vector else "—"

    @property
    def method_label(self) -> str:
        if self.from_plasmid:
            return "uploaded"
        if not self.vector:
            return "—"
        return ("Golden Gate" if self.vector.method == "golden_gate"
                else "Gibson")

    @property
    def recipe(self) -> list[dict]:
        """The processing steps that apply to this construct."""
        if self.from_plasmid:
            return (self.recipe_json or {}).get("steps", [])
        return self.vector.processing if self.vector else []

    @property
    def is_deleted(self) -> bool:
        return self.deleted_at is not None

    def days_until_purge(self, retention_days: int) -> int | None:
        """Whole days left before the purge script may remove this row."""
        if self.deleted_at is None:
            return None
        deleted = self.deleted_at
        if deleted.tzinfo is None:
            deleted = deleted.replace(tzinfo=dt.timezone.utc)
        remaining = (deleted + dt.timedelta(days=retention_days)) - utcnow()
        return max(0, remaining.days)

    @property
    def siblings(self) -> list["Construct"]:
        """Other live constructs encoding exactly the same protein."""
        if not self.design:
            return []
        return [c for c in self.design.constructs
                if c.id != self.id and not c.is_deleted]

    @property
    def all_related(self) -> list["Construct"]:
        seen = {self.id}
        out = []
        for c in list(self.related) + list(getattr(self, "related_back", [])):
            if c.id not in seen and not c.is_deleted:
                seen.add(c.id)
                out.append(c)
        return out


class StructureFile(Base):
    """A structure model uploaded for a construct.

    The coordinates live on disk rather than in the database, because a
    predicted model of a 500-residue protein is a few megabytes and there
    may be several per construct. The row holds the path plus everything
    the check worked out, so the page can be rendered without parsing the
    file again.
    """

    __tablename__ = "structure_files"

    id: Mapped[int] = mapped_column(primary_key=True)
    construct_id: Mapped[int] = mapped_column(
        ForeignKey("constructs.id", ondelete="CASCADE"), index=True
    )

    filename: Mapped[str] = mapped_column(String(300))
    stored_path: Mapped[str] = mapped_column(String(500))
    format: Mapped[str] = mapped_column(String(10), default="pdb")
    size_bytes: Mapped[int] = mapped_column(Integer, default=0)

    label: Mapped[str] = mapped_column(String(200), default="")
    uploaded_by: Mapped[str] = mapped_column(String(120), default="")
    uploaded_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)

    report_json: Mapped[dict] = mapped_column(JSON, default=dict)
    status: Mapped[str] = mapped_column(String(20), default="ok")
    propka_json: Mapped[dict] = mapped_column(JSON, default=dict)
    # Spatial aggregation propensity, computed on request rather than on
    # upload: it takes a few seconds on a large model and is not something
    # every structure needs.
    sap_json: Mapped[dict] = mapped_column(JSON, default=dict)

    construct: Mapped[Construct] = relationship(back_populates="structures")

    @property
    def report(self) -> dict:
        return self.report_json or {}

    @property
    def comparison(self) -> dict:
        return (self.report_json or {}).get("comparison") or {}

    @property
    def warnings(self) -> list[str]:
        report = self.report_json or {}
        return list(report.get("warnings", [])) + list(
            (report.get("comparison") or {}).get("warnings", [])
        )

    @property
    def notes(self) -> list[str]:
        report = self.report_json or {}
        return list(report.get("notes", [])) + list(
            (report.get("comparison") or {}).get("notes", [])
        )

    @property
    def ligands(self) -> list[dict]:
        return (self.report_json or {}).get("ligands", [])

    @property
    def drawable_ligands(self) -> list[dict]:
        """Everything the viewer should draw: ligands, ions and additives."""
        return [l for l in self.ligands if l.get("kind") in
                ("ligand", "ion", "additive")]

    @property
    def sap(self) -> dict:
        return self.sap_json or {}

    @property
    def has_sap(self) -> bool:
        return bool((self.sap_json or {}).get("residues"))

    @property
    def pka_sites(self) -> dict:
        """The residues PROPKA puts far from their solution pKa.

        Shaped for the viewer: the number to select on, and enough text
        for a label. Records written before the number was stored have it
        picked out of the "ASP123" string, which is the one place that is
        worth doing rather than making people recalculate.
        """
        data = self.propka_json or {}
        shifted = data.get("shifted") or []
        residues = []
        for entry in shifted:
            number = entry.get("number")
            if number is None:
                digits = "".join(ch for ch in str(entry.get("residue", ""))
                                 if ch.isdigit())
                number = int(digits) if digits else None
            if number is None:
                continue
            residues.append({
                "number": number,
                "label": entry.get("residue", str(number)),
                "chain": entry.get("chain") or "",
                "pka": entry.get("pka"),
                "shift": entry.get("shift"),
            })
        if not residues:
            return {}
        return {"residues": residues}

    @property
    def has_pka_sites(self) -> bool:
        return bool(self.pka_sites)

    @property
    def differences(self) -> dict:
        """Where this model and the construct's own protein disagree.

        Two kinds, and they are not the same thing. A mismatch is a
        different amino acid at a position both sequences have — a point
        mutation, or a model built from the wrong variant. An extra
        residue is one the model has and the plasmid's protein does not:
        a tag the structure was predicted with, or an expression artefact
        left in the file. Residues missing from the model cannot be shown
        at all, since there is nothing there to colour; the table above
        the viewer lists those.
        """
        cmp = self.comparison
        if not cmp:
            return {}
        mismatches = [{"number": m[3], "position": m[0],
                       "expected": m[1], "observed": m[2]}
                      for m in cmp.get("mismatches", [])
                      if isinstance(m, (list, tuple)) and len(m) >= 4
                      and isinstance(m[3], int)]
        extra = [{"number": e[0], "observed": e[1]}
                 for e in cmp.get("extra_residues", [])
                 if isinstance(e, (list, tuple)) and len(e) >= 2
                 and isinstance(e[0], int)]
        if not mismatches and not extra:
            return {}
        return {"chain": cmp.get("chain_id"),
                "against": cmp.get("matched_against"),
                "mismatches": mismatches, "extra": extra}

    @property
    def has_differences(self) -> bool:
        return bool(self.differences)

    @property
    def viewer_chains(self) -> list[dict]:
        """The chains the viewer can isolate, each with its own ligands.

        A ligand belongs to the chain whose residues line it, not to the
        chain it happens to be filed under: a file that puts every
        heterogen in a chain of its own would otherwise lose its ligand the
        moment one chain of a dimer is shown alone. Where the lining
        residues were not recorded — a model checked before this was
        added — the ligand is shown with every chain rather than
        disappearing from all of them.
        """
        report = self.report_json or {}
        chains = list(report.get("chains", [])) + list(
            report.get("extra_chains", []))
        ids = [c.get("id") for c in chains if c.get("id") is not None]
        matched = (report.get("comparison") or {}).get("chain_id")

        out = []
        for chain in chains:
            cid = chain.get("id")
            mine = []
            for ligand in self.drawable_ligands:
                touching = ligand.get("contact_chains")
                if touching:
                    if cid in touching:
                        mine.append(ligand)
                elif ligand.get("chain") in ids:
                    if ligand.get("chain") == cid:
                        mine.append(ligand)
                else:
                    mine.append(ligand)
            out.append({"id": cid, "length": chain.get("length"),
                        "ligands": mine, "matched": cid == matched})
        # the chain the construct's protein matched is the one to show first
        out.sort(key=lambda entry: not entry["matched"])
        return out


@dataclass
class CassetteView:
    """One cassette, however it happens to be stored.

    The first cassette lives in the construct's own columns and the rest
    in the cassettes table; templates and reports should not have to care
    which. Everything that reads a cassette goes through this.
    """

    position: int
    label: str
    enzyme: str
    insert_sequence: str
    insert_protein: str
    ordered_sequence: str
    ordered_name: str
    ordered_source: str
    cds: str
    full_protein: str
    mature_protein: str
    properties: dict
    processing: dict
    orf_start: int | None
    design: "Design | None"
    row: "Cassette | None" = None      # None for the first cassette

    @classmethod
    def primary(cls, construct: "Construct") -> "CassetteView":
        sites = (construct.vector.sites
                 if construct.vector and not construct.from_plasmid else [])
        return cls(
            position=1,
            label=(sites[0].label if sites else "") or "cassette 1",
            enzyme=sites[0].enzyme if sites else "",
            insert_sequence=construct.insert_sequence,
            insert_protein=construct.insert_protein,
            ordered_sequence=construct.ordered_sequence,
            ordered_name=construct.ordered_name,
            ordered_source=construct.ordered_source,
            cds=construct.cds,
            full_protein=construct.full_protein,
            mature_protein=construct.mature_protein,
            properties=construct.properties_json or {},
            processing=construct.processing_json or {},
            orf_start=construct.orf_start,
            design=construct.design,
        )

    @classmethod
    def of(cls, row: "Cassette") -> "CassetteView":
        return cls(
            position=row.position,
            label=row.label or f"cassette {row.position}",
            enzyme=row.enzyme,
            insert_sequence=row.insert_sequence,
            insert_protein=row.insert_protein,
            ordered_sequence=row.ordered_sequence,
            ordered_name=row.ordered_name,
            ordered_source=row.ordered_source,
            cds=row.cds,
            full_protein=row.full_protein,
            mature_protein=row.mature_protein,
            properties=row.properties_json or {},
            processing=row.processing_json or {},
            orf_start=row.orf_start,
            design=row.design,
            row=row,
        )

    @property
    def name(self) -> str:
        """What to call this cassette's protein on a tab."""
        if self.design and self.design.label:
            return self.design.label
        return self.label

    @property
    def steps(self) -> list[dict]:
        return (self.processing or {}).get("steps", [])

    @property
    def internal_sites(self) -> list[dict]:
        return (self.processing or {}).get("internal_sites", [])

    @property
    def length(self) -> int:
        return len(self.mature_protein)


class Cassette(Base):
    """A second (or third) expression cassette in one plasmid.

    A one-pot Golden Gate reaction with two enzymes puts two different
    genes into two different sites of the same vector, so one construct —
    one plasmid, one tube, one identifier — carries two proteins.

    The *first* cassette's data stays on the construct itself, in the
    columns that were always there. That is deliberate: it keeps every
    existing query, export, GenBank file and sequencing check working
    unchanged, and a database full of single-cassette constructs needs no
    migration at all. Only the extra cassettes live here. Nothing should
    read this table directly: `construct.cassettes` presents all of them,
    first one included, through one interface.
    """

    __tablename__ = "cassettes"

    id: Mapped[int] = mapped_column(primary_key=True)
    construct_id: Mapped[int] = mapped_column(
        ForeignKey("constructs.id"), index=True)
    design_id: Mapped[int | None] = mapped_column(
        ForeignKey("designs.id"), nullable=True)

    # 2 for the second cassette, and so on; 1 is the construct itself
    position: Mapped[int] = mapped_column(Integer, default=2)
    label: Mapped[str] = mapped_column(String(120), default="")
    enzyme: Mapped[str] = mapped_column(String(20), default="")

    insert_sequence: Mapped[str] = mapped_column(Text, default="")
    ordered_sequence: Mapped[str] = mapped_column(Text, default="")
    ordered_name: Mapped[str] = mapped_column(String(200), default="")
    ordered_source: Mapped[str] = mapped_column(String(200), default="")
    orf_start: Mapped[int | None] = mapped_column(Integer, nullable=True)
    orf_strand: Mapped[int] = mapped_column(Integer, default=1)

    cds: Mapped[str] = mapped_column(Text, default="")
    full_protein: Mapped[str] = mapped_column(Text, default="")
    mature_protein: Mapped[str] = mapped_column(Text, default="")
    # What the ordered fragment itself encodes, with everything the
    # vector contributes removed. This is what "the same protein as"
    # groups on; empty for an uploaded plasmid, where there is no insert
    # and the mature protein is used instead.
    insert_protein: Mapped[str] = mapped_column(Text, default="")
    properties_json: Mapped[dict] = mapped_column(JSON, default=dict)
    processing_json: Mapped[dict] = mapped_column(JSON, default=dict)

    construct: Mapped["Construct"] = relationship(
        back_populates="extra_cassettes")
    design: Mapped[Design | None] = relationship()

    @property
    def properties(self) -> dict:
        return self.properties_json or {}

    @property
    def processing_steps(self) -> list[dict]:
        return (self.processing_json or {}).get("steps", [])

    @property
    def internal_sites(self) -> list[dict]:
        return (self.processing_json or {}).get("internal_sites", [])


class Revision(Base):
    """A construct as it stood at one moment.

    `data` is the snapshot: the fields a person set, and nothing the
    engine derives from them, so restoring one cannot produce a construct
    whose protein disagrees with its own insert. `app/revisions.py` owns
    the format and is the only thing that should read it.

    Taken automatically whenever a construct is written and the result
    differs from the revision before it, which makes the chain of rows a
    complete account of how the construct reached its present state —
    within the retention window, after which the purge script drops all
    but the most recent.
    """

    __tablename__ = "revisions"

    id: Mapped[int] = mapped_column(primary_key=True)
    construct_id: Mapped[int] = mapped_column(
        ForeignKey("constructs.id", ondelete="CASCADE"), index=True)

    at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow,
                                            index=True)
    who: Mapped[str] = mapped_column(String(120), default="")
    why: Mapped[str] = mapped_column(Text, default="")
    data: Mapped[dict] = mapped_column(JSON, default=dict)

    construct: Mapped[Construct] = relationship(back_populates="revisions")

    @property
    def when(self) -> str:
        return self.at.strftime("%Y-%m-%d %H:%M")


class SequencingRead(Base):
    """One uploaded .ab1 file and what it says about its construct."""

    __tablename__ = "sequencing_reads"

    id: Mapped[int] = mapped_column(primary_key=True)
    construct_id: Mapped[int] = mapped_column(
        ForeignKey("constructs.id", ondelete="CASCADE"), index=True
    )

    filename: Mapped[str] = mapped_column(String(300))
    stored_path: Mapped[str] = mapped_column(String(500))
    primer: Mapped[str] = mapped_column(String(120), default="")
    uploaded_by: Mapped[str] = mapped_column(String(120), default="")
    uploaded_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)

    report_json: Mapped[dict] = mapped_column(JSON, default=dict)
    status: Mapped[str] = mapped_column(String(20), default="ok")

    construct: Mapped[Construct] = relationship(back_populates="reads")

    @property
    def report(self) -> dict:
        return self.report_json or {}

    @property
    def differences(self) -> list[dict]:
        return self.report.get("differences", [])

    @property
    def aligned(self) -> bool:
        return bool(self.report.get("aligned"))


class ExpressionRecord(Base):
    """Structured expression result.

    Deliberately structured rather than free text. Free-text expression
    notes cannot be compared across constructs or aggregated later; a table
    of host, strain, conditions and yield can be.
    """

    __tablename__ = "expression_records"

    id: Mapped[int] = mapped_column(primary_key=True)
    construct_id: Mapped[int] = mapped_column(
        ForeignKey("constructs.id", ondelete="CASCADE")
    )

    host: Mapped[str] = mapped_column(String(80), default="")
    strain: Mapped[str] = mapped_column(String(80), default="")
    medium: Mapped[str] = mapped_column(String(80), default="")
    induction: Mapped[str] = mapped_column(String(120), default="")
    temperature_c: Mapped[float | None] = mapped_column(nullable=True)
    duration_h: Mapped[float | None] = mapped_column(nullable=True)
    scale_ml: Mapped[float | None] = mapped_column(nullable=True)

    outcome: Mapped[str] = mapped_column(String(40), default="")
    yield_mg_per_l: Mapped[float | None] = mapped_column(nullable=True)
    soluble_fraction: Mapped[str] = mapped_column(String(40), default="")
    purity_pct: Mapped[float | None] = mapped_column(nullable=True)

    performed_by: Mapped[str] = mapped_column(String(120), default="")
    performed_on: Mapped[str] = mapped_column(String(20), default="")
    elabftw_url: Mapped[str] = mapped_column(String(500), default="")
    notes: Mapped[str] = mapped_column(Text, default="")
    created_at: Mapped[dt.datetime] = mapped_column(DateTime, default=utcnow)

    construct: Mapped[Construct] = relationship(back_populates="expressions")

    @property
    def soluble_label(self) -> str:
        """What to show on the page: the words, not the bare number."""
        value = (self.soluble_fraction or "").strip()
        return {"0": "not soluble", "0.5": "partly soluble",
                "1": "fully soluble"}.get(value, value)


OUTCOMES = ["not attempted", "no expression", "insoluble", "soluble low",
            "soluble good", "toxic", "failed"]

#: How soluble the protein was, as a number rather than a sentence.
#:
#: A gel of a lysate answers one question -- did it stay in the
#: supernatant -- and the answer has three useful states. Writing it as
#: 0, 0.5 and 1 means the column can be sorted, averaged across a
#: project, and plotted against temperature or medium, which "mostly in
#: the pellet, some soluble" cannot. The words stay in the notes.
SOLUBILITY = [
    ("0", "0 — not soluble, all in the pellet"),
    ("0.5", "0.5 — both: pellet and supernatant"),
    ("1", "1 — fully soluble"),
]
SOLUBILITY_LABELS = dict(SOLUBILITY)


def normalise_solubility(value) -> str:
    """Accept 0, 0.5 and 1 however they are written; keep anything else.

    A spreadsheet hands back 1.0 where a form sent 1, and a person
    typing in a hurry writes .5 or 50%. All of those mean one of the
    three states, so they are accepted. Text that is not one of them is
    returned unchanged rather than thrown away: it is either an older
    record's own words or somebody's note, and losing it would be worse
    than storing something the dropdown cannot show.
    """
    if value is None:
        return ""
    text = str(value).strip().rstrip("%").strip()
    if not text:
        return ""
    try:
        number = float(text.replace(",", "."))
    except ValueError:
        return str(value).strip()
    if str(value).strip().endswith("%"):
        number = number / 100
    for known in (0.0, 0.5, 1.0):
        if abs(number - known) < 1e-9:
            return {0.0: "0", 0.5: "0.5", 1.0: "1"}[known]
    return str(value).strip()
HOSTS = ["E. coli", "P. pastoris", "S. cerevisiae", "Insect cells",
         "Mammalian", "Cell-free", "Other"]

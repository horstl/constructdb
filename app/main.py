"""ConstructDB web application."""

from __future__ import annotations

import csv
import io
import zipfile
import json
import re
import secrets

from jinja2 import pass_context
from fastapi import Depends, FastAPI, Form, HTTPException, Request, UploadFile
from fastapi.responses import (HTMLResponse, JSONResponse, RedirectResponse,
                               Response)
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates
from sqlalchemy import func, or_, select
from sqlalchemy.orm import Session
from starlette.middleware.sessions import SessionMiddleware

from pathlib import Path
from urllib.parse import quote_plus

from . import (bulk, export, genbank_io, orders, revisions, sap,
               sequencing,
               service, similarity, structure)
from .assembly import AssemblyError, clean_sequence, fragment_sequences
from .config import (
    BASE_DIR, DATA_DIR, MAX_ORDER_BYTES, MAX_STRUCTURE_BYTES,
    SECRET_KEY, SHARED_PASSWORD, VIEWER_PASSWORD,
    SITE_NAME, TRASH_RETENTION_DAYS,
)
from .db import get_session, init_db
from .enzymes import ENZYMES, site_census
from .models import (
    Cassette,
    HOSTS, OUTCOMES, SOLUBILITY, Box, Construct, Design, ExpressionRecord,
    Person, Project, Revision, normalise_solubility,
    SequencingRead, StructureFile, Vector, utcnow,
)
from .processing import (
    CLEAVAGE_PRESETS, build_recipe, detect_anchors, orf_candidates,
    recipe_keys,
)
from .protparam import PI_SETS_SHOWN, propka_available

app = FastAPI(title=SITE_NAME, docs_url=None, redoc_url=None)
app.mount("/static", StaticFiles(directory=BASE_DIR / "app" / "static"), name="static")

def url_base(request: Request) -> str:
    """The public path prefix this app is served under.

    Empty when the app is at the root of its host. When it is served under
    a subpath by a reverse proxy, uvicorn is started with
    --root-path /that/prefix and this returns it, so that every link and
    redirect the app generates stays inside the prefix. Without this, a
    link to /constructs would leave the prefix and be served by whatever
    else lives at the root of that host.
    """
    return (request.scope.get("root_path", "") or "").rstrip("/")


def app_path(request: Request) -> str:
    """The request path as the application sees it, without the prefix.

    Depending on the server and its version, scope["path"] either includes
    the public prefix or does not. uvicorn --root-path includes it; the
    test client does not. Routing handles both, but anything that compares
    the path by hand has to normalise it first, or a prefixed deployment
    stops matching its own public paths and redirect-loops on the login
    page.
    """
    path = request.url.path
    base = url_base(request)
    if base and (path == base or path.startswith(base + "/")):
        path = path[len(base):] or "/"
    return path


def _base_context(request: Request) -> dict:
    return {"base": url_base(request)}


def redirect(request: Request, path: str) -> RedirectResponse:
    """Redirect to an app path, keeping the public prefix.

    A bare Location header such as /constructs is resolved by the browser
    against the host, not against the prefix, and ProxyPassReverse does not
    rewrite a relative Location. So the prefix has to be added here.
    """
    return RedirectResponse(f"{url_base(request)}{path}", status_code=303)


def _asset_version() -> str:
    """A token that changes whenever a static file changes.

    Appended to the stylesheet and script URLs. Without it a browser keeps
    serving the copy it cached before an upgrade, and the symptom is
    bewildering: the page works but a feature that depends on new CSS or
    new JavaScript silently does nothing.
    """
    static = BASE_DIR / "app" / "static"
    try:
        newest = max(f.stat().st_mtime for f in static.iterdir() if f.is_file())
    except (OSError, ValueError):
        return "0"
    return str(int(newest))


ASSET_VERSION = _asset_version()


templates = Jinja2Templates(directory=str(BASE_DIR / "app" / "templates"),
                            context_processors=[_base_context])
templates.env.globals["site_name"] = SITE_NAME
templates.env.globals["pi_sets_shown"] = PI_SETS_SHOWN
templates.env.globals["asset_version"] = ASSET_VERSION
templates.env.globals["presets"] = CLEAVAGE_PRESETS
templates.env.globals["retention_days"] = TRASH_RETENTION_DAYS
templates.env.globals["revision_days"] = revisions.KEEP_DAYS
# the quality below which a difference is not reported; shown wherever a
# read is discussed, so the number in the prose cannot drift from the code
templates.env.globals["min_quality"] = sequencing.MIN_QUALITY
# used by both the construct and the cassette templates, which hold their
# steps on different objects
templates.env.globals["describe_steps"] = Construct.describe_steps


@pass_context
def _editable(context) -> bool:
    """Whether what is on this page may be changed from it.

    Two things decide it: the role of whoever is logged in, and whether
    the page itself is a read-only view of something (a construct in the
    trash). Templates ask `editable()` and do not care which.

    A Jinja global rather than a context key, because it is needed by
    base.html and by half the partials: threading it through every
    TemplateResponse would mean the one route that forgot it showed a
    viewer an edit form that then refuses the save.
    """
    if context.get("read_only"):
        return False
    request = context.get("request")
    return bool(request) and may_edit(request)


templates.env.globals["editable"] = _editable


@pass_context
def _is_viewer(context) -> bool:
    request = context.get("request")
    return bool(request) and role_of(request) == "viewer"


templates.env.globals["is_viewer"] = _is_viewer


# Created at import rather than on a startup event, so that the schema
# exists regardless of how the app is launched (uvicorn, a worker, a test
# client). create_all is a no-op once the tables are there.
STRUCTURE_DIR = DATA_DIR / "structures"
READ_DIR = DATA_DIR / "reads"

init_db()

# Snapshots of every construct, taken by listening for one being written
# rather than by a call in each route that writes: a call is forgotten
# exactly once, in the route that later turns out to matter.
revisions.install()


# --------------------------------------------------------------------------
# authentication: two shared passwords, one per role
# --------------------------------------------------------------------------

PUBLIC_PATHS = {"/login", "/static", "/healthz"}

#: Paths a viewer may still POST to, because they change nothing about
#: the data. Only the session's own business.
VIEWER_POSTS = {"/logout"}


def role_of(request: Request) -> str:
    return request.session.get("role") or ""


def may_edit(request: Request) -> bool:
    return role_of(request) == "editor"


@app.middleware("http")
async def require_login(request: Request, call_next):
    path = app_path(request)
    if any(path == p or path.startswith(p + "/") for p in PUBLIC_PATHS):
        return await call_next(request)
    if not request.session.get("authenticated"):
        return redirect(request, "/login")

    # One gate rather than a check in each of the sixty routes that
    # write. Everything that changes anything here is a POST, so a
    # viewer is stopped by method, and a route added next year is
    # covered without anybody remembering to cover it.
    if request.method not in ("GET", "HEAD", "OPTIONS") \
            and not may_edit(request) and path not in VIEWER_POSTS:
        return templates.TemplateResponse(
            request, "read_only.html",
            {"request": request, "path": path}, status_code=403)
    return await call_next(request)


# Added last so that it wraps the auth middleware: Starlette applies
# middleware outermost-last, and require_login needs request.session to
# already be populated when it runs.
app.add_middleware(SessionMiddleware, secret_key=SECRET_KEY,
                   max_age=14 * 24 * 3600, same_site="lax")


@app.get("/healthz")
def healthz() -> dict:
    return {"status": "ok"}


@app.get("/login", response_class=HTMLResponse)
def login_form(request: Request):
    return templates.TemplateResponse(request, "login.html", {"request": request, "error": None})


@app.post("/login")
def login(request: Request, password: str = Form("")):
    """The password decides the role.

    No account to pick at the login box, so nobody signs in as the wrong
    one. compare_digest on both, and the editor password is checked
    first so that a misconfiguration can never downgrade an editor.
    """
    # An empty box is a wrong password, not a malformed request: it is
    # what a stray Enter sends, and 422 would be a puzzle.
    if password and secrets.compare_digest(password, SHARED_PASSWORD):
        request.session.update({"authenticated": True, "role": "editor"})
        return redirect(request, "/")
    if VIEWER_PASSWORD and secrets.compare_digest(password, VIEWER_PASSWORD):
        request.session.update({"authenticated": True, "role": "viewer"})
        return redirect(request, "/")
    return templates.TemplateResponse(
        request, "login.html",
        {"request": request, "error": "Wrong password."}, status_code=401)


@app.get("/logout")
def logout(request: Request):
    request.session.clear()
    return redirect(request, "/login")


# --------------------------------------------------------------------------
# dashboard
# --------------------------------------------------------------------------

@app.get("/", response_class=HTMLResponse)
def index(request: Request, session: Session = Depends(get_session)):
    projects = session.scalars(select(Project).order_by(Project.code)).all()
    counts = dict(
        session.execute(
            select(Construct.project_id, func.count(Construct.id))
            .group_by(Construct.project_id)
        ).all()
    )
    recent = session.scalars(
        select(Construct).where(Construct.deleted_at.is_(None))
        .order_by(Construct.created_at.desc()).limit(12)
    ).all()
    problems = session.scalars(
        select(Construct).where(Construct.status != "ok",
                                Construct.deleted_at.is_(None))
        .order_by(Construct.identifier)
    ).all()
    return templates.TemplateResponse(request, "index.html", {
        "request": request, "projects": projects, "counts": counts,
        "recent": recent, "problems": problems,
        "n_vectors": session.scalar(select(func.count(Vector.id))),
        "n_constructs": session.scalar(
            select(func.count(Construct.id))
            .where(Construct.deleted_at.is_(None))),
        "n_trashed": session.scalar(
            select(func.count(Construct.id))
            .where(Construct.deleted_at.is_not(None))),
        "n_designs": _distinct_proteins(session),
        # for the checklist on the overview: a real vector is one that is
        # not the placeholder row an uploaded plasmid is parked against
        "n_people": session.scalar(select(func.count(Person.id))),
        "n_boxes": session.scalar(select(func.count(Box.id))),
        "n_real_vectors": session.scalar(
            select(func.count(Vector.id))
            .where(Vector.is_placeholder == 0)),
        "n_reads": session.scalar(select(func.count(SequencingRead.id))),
        "n_structures": session.scalar(select(func.count(StructureFile.id))),
    })


# --------------------------------------------------------------------------
# people
# --------------------------------------------------------------------------

def _distinct_proteins(session: Session, project_id: int | None = None) -> int:
    """How many different proteins the live constructs encode.

    Counted from what the constructs point at, not from the designs
    table. A Design row is made the first time a protein is seen and is
    never removed, so the table also holds every protein that has since
    been superseded — by a correction, a replaced plasmid, a changed
    reading frame — and every protein of a construct that was thrown
    away. Counting the rows reported more proteins than there were
    constructs, which cannot be true.

    Cassettes count as well as constructs: a plasmid built in one pot
    from two Golden Gate sites encodes two proteins, and the second is
    as real as the first.
    """
    from_constructs = select(Construct.design_id).where(
        Construct.deleted_at.is_(None), Construct.design_id.is_not(None))
    from_cassettes = (
        select(Cassette.design_id)
        .join(Construct, Cassette.construct_id == Construct.id)
        .where(Construct.deleted_at.is_(None),
               Cassette.design_id.is_not(None)))
    if project_id is not None:
        from_constructs = from_constructs.where(
            Construct.project_id == project_id)
        from_cassettes = from_cassettes.where(
            Construct.project_id == project_id)
    both = from_constructs.union(from_cassettes).subquery()
    return session.scalar(select(func.count()).select_from(both)) or 0


def _person(session: Session, person_id: str) -> Person | None:
    """The person a form's dropdown picked, if it picked one."""
    if not str(person_id).strip().isdigit():
        return None
    return session.get(Person, int(person_id))


def _people(session: Session) -> list[Person]:
    """Everyone, current first, for a dropdown."""
    return sorted(session.scalars(select(Person)).all(),
                  key=lambda x: x.sort_key)


def _year(value: str) -> int | None:
    """A year from a form field, or None. Nonsense becomes None."""
    value = (value or "").strip()
    if not value.isdigit():
        return None
    year = int(value)
    return year if 1950 <= year <= 2100 else None


def _assign_owners(project: Project, owner_ids: list[str],
                   session: Session) -> None:
    """Set a project's owners from the multi-select."""
    wanted = []
    for raw in owner_ids:
        for part in str(raw).split(","):      # tolerant of either shape
            part = part.strip()
            if part.isdigit():
                person = session.get(Person, int(part))
                if person is not None and person not in wanted:
                    wanted.append(person)
    project.owners = wanted


@app.get("/people", response_class=HTMLResponse)
def list_people(request: Request, session: Session = Depends(get_session)):
    return templates.TemplateResponse(request, "people.html", {
        "request": request, "people": _people(session),
        "boxes": _boxes(session),
        "error": request.query_params.get("error"), "form": {},
    })


@app.post("/people")
def create_person(request: Request, full_name: str = Form(""),
                  position: str = Form(""), start_year: str = Form(""),
                  end_year: str = Form(""), notes: str = Form(""),
                  session: Session = Depends(get_session)):
    full_name = full_name.strip()
    if not full_name:
        return redirect(request, "/people?error=" +
                        quote_plus("A person needs a full name."))
    clash = session.scalar(select(Person).where(
        func.lower(Person.full_name) == full_name.lower()))
    if clash is not None:
        return redirect(request, "/people?error=" + quote_plus(
            f"{clash.full_name} is already in the list."))
    session.add(Person(full_name=full_name, position=position.strip(),
                       start_year=_year(start_year), end_year=_year(end_year),
                       notes=notes.strip()))
    return redirect(request, "/people")


@app.post("/people/{person_id}/edit")
def edit_person(request: Request, person_id: int, full_name: str = Form(""),
                position: str = Form(""), start_year: str = Form(""),
                end_year: str = Form(""), notes: str = Form(""),
                session: Session = Depends(get_session)):
    person = session.get(Person, person_id)
    if person is None:
        raise HTTPException(404, "No such person.")
    if not full_name.strip():
        return redirect(request, "/people?error=" +
                        quote_plus("A person needs a full name."))
    person.full_name = full_name.strip()
    person.position = position.strip()
    person.start_year = _year(start_year)
    person.end_year = _year(end_year)
    person.notes = notes.strip()
    return redirect(request, f"/people/{person.id}")


@app.post("/people/{person_id}/delete")
def delete_person(request: Request, person_id: int,
                  session: Session = Depends(get_session)):
    """Remove someone who was entered by mistake.

    Only while nothing points at them. Someone who has left keeps their
    row and gets an end year instead, because their constructs are still
    theirs and a tube with no owner is worse than a name that has gone.
    """
    person = session.get(Person, person_id)
    if person is None:
        raise HTTPException(404, "No such person.")
    n = len(person.constructs) + len(person.projects)
    if n:
        return redirect(request, "/people?error=" + quote_plus(
            f"{person.full_name} is on {n} construct(s) and project(s). "
            "Give an end year instead of deleting the entry."))
    session.delete(person)
    return redirect(request, "/people")


@app.get("/people/{person_id}", response_class=HTMLResponse)
def person_detail(request: Request, person_id: int,
                  session: Session = Depends(get_session)):
    """One person: their projects, and the constructs they made."""
    person = session.get(Person, person_id)
    if person is None:
        raise HTTPException(404, "No such person.")
    constructs = session.scalars(
        select(Construct)
        .where(Construct.person_id == person.id,
               Construct.deleted_at.is_(None))
        .order_by(Construct.identifier)).all()
    # the projects they own, plus any project they have made something in
    # without being listed as an owner — which is the usual way a student
    # shows up on someone else's project
    owned = list(person.projects)
    also = [p for p in {c.project for c in constructs} if p not in owned]
    return templates.TemplateResponse(request, "person_detail.html", {
        "request": request, "person": person, "constructs": constructs,
        "owned": owned, "also": sorted(also, key=lambda p: p.code),
        "error": request.query_params.get("error"),
    })


# --------------------------------------------------------------------------
# similarity search
# --------------------------------------------------------------------------

def _protein_pool(session: Session, skip: int | None = None
                  ) -> list[tuple[str, str, dict]]:
    """Every construct's protein, as candidates for a search.

    The mature protein, because that is what is in the tube. A two-gene
    plasmid contributes both of its proteins, labelled, or the second
    one could never be found.
    """
    pool = []
    for c in session.scalars(
            select(Construct).where(Construct.deleted_at.is_(None))
            .order_by(Construct.identifier)):
        if skip is not None and c.id == skip:
            continue
        for k in c.cassettes:
            if not k.mature_protein:
                continue
            label = c.name or c.identifier
            if c.is_multi_cassette:
                label = f"{label} — {k.label}"
            pool.append((f"{c.identifier}#{k.position}", k.mature_protein, {
                "label": label, "identifier": c.identifier,
                "position": k.position, "project": c.project.code,
                # carried along so showing the alignment does not have to
                # find its way back to the row the protein came from
                "protein": k.mature_protein,
            }))
    return pool


@app.get("/similar", response_class=HTMLResponse)
def similarity_search(request: Request, q: str = "", source: str = "",
                      against: str = "", limit: int = 25,
                      session: Session = Depends(get_session)):
    """Which proteins in the database look like this one.

    Either a pasted sequence or `source=<identifier>` to start from a
    construct. `against` shows the alignment for one of the hits.
    """
    query = q.strip()
    start = None
    if source:
        start = session.scalar(select(Construct)
                               .where(Construct.identifier == source.upper()))
        if start is not None and not query:
            query = start.mature_protein

    warning = None
    if query and similarity.looks_like_dna(query):
        warning = ("That looks like DNA. This searches protein sequences, "
                   "and A, C, G and T are all amino acids too, so a gene "
                   "pasted here would be aligned as a very odd protein. "
                   "Paste the translation instead.")
        hits = []
    elif query:
        hits = similarity.search(
            query, _protein_pool(session, skip=start.id if start else None),
            limit=max(1, min(limit, 100)))
    else:
        hits = []

    shown = None
    if against and query:
        for hit in hits:
            if hit.key == against:
                shown = {"hit": hit,
                         "blocks": similarity.alignment_blocks(
                             query, hit.extra["protein"])}
                break

    return templates.TemplateResponse(request, "similar.html", {
        "request": request, "q": query, "source": start, "hits": hits,
        "warning": warning, "shown": shown, "against": against,
        "clean_length": len(similarity.clean(query)),
    })


# --------------------------------------------------------------------------
# boxes
# --------------------------------------------------------------------------

def _boxes(session: Session) -> list[Box]:
    """Every box, the ones still in use first."""
    return sorted(session.scalars(select(Box)).all(), key=lambda b: b.sort_key)


def _box(session: Session, box_id: str) -> Box | None:
    if not str(box_id).strip().isdigit():
        return None
    return session.get(Box, int(box_id))


@app.get("/boxes", response_class=HTMLResponse)
def list_boxes(request: Request, session: Session = Depends(get_session)):
    return templates.TemplateResponse(request, "boxes.html", {
        "request": request, "boxes": _boxes(session),
        "error": request.query_params.get("error"),
    })


@app.post("/boxes")
def create_box(request: Request, name: str = Form(""),
               location: str = Form(""), notes: str = Form(""),
               session: Session = Depends(get_session)):
    name = name.strip()
    if not name:
        return redirect(request, "/boxes?error=" +
                        quote_plus("A box needs a name."))
    clash = session.scalar(select(Box).where(
        func.lower(Box.name) == name.lower()))
    if clash is not None:
        return redirect(request, "/boxes?error=" + quote_plus(
            f"There is already a box called {clash.name}."))
    session.add(Box(name=name, location=location.strip(),
                    notes=notes.strip()))
    return redirect(request, "/boxes")


@app.post("/boxes/{box_id}/edit")
def edit_box(request: Request, box_id: int, name: str = Form(""),
             location: str = Form(""), notes: str = Form(""),
             retired: str = Form(""),
             session: Session = Depends(get_session)):
    box = session.get(Box, box_id)
    if box is None:
        raise HTTPException(404, "No such box.")
    if not name.strip():
        return redirect(request, "/boxes?error=" +
                        quote_plus("A box needs a name."))
    box.name = name.strip()
    box.location = location.strip()
    box.notes = notes.strip()
    box.retired = 1 if retired else 0
    return redirect(request, f"/boxes/{box.id}")


@app.post("/boxes/{box_id}/delete")
def delete_box(request: Request, box_id: int,
               session: Session = Depends(get_session)):
    """Only while it holds nothing. A full box is retired, not deleted."""
    box = session.get(Box, box_id)
    if box is None:
        raise HTTPException(404, "No such box.")
    if box.constructs:
        return redirect(request, "/boxes?error=" + quote_plus(
            f"{box.name} holds {len(box.constructs)} construct(s). "
            "Mark it as no longer in use instead of deleting it."))
    session.delete(box)
    return redirect(request, "/boxes")


@app.get("/boxes/{box_id}", response_class=HTMLResponse)
def box_detail(request: Request, box_id: int,
               session: Session = Depends(get_session)):
    """One box: where it is, and what is in it."""
    box = session.get(Box, box_id)
    if box is None:
        raise HTTPException(404, "No such box.")
    constructs = sorted(box.live_constructs, key=lambda c: c.identifier)
    return templates.TemplateResponse(request, "box_detail.html", {
        "request": request, "box": box, "constructs": constructs,
        "error": request.query_params.get("error"),
    })


# --------------------------------------------------------------------------
# projects
# --------------------------------------------------------------------------

@app.get("/projects", response_class=HTMLResponse)
def list_projects(request: Request, session: Session = Depends(get_session)):
    projects = session.scalars(select(Project).order_by(Project.code)).all()
    return templates.TemplateResponse(request, "projects.html", {
        "request": request, "projects": projects, "error": None,
        "people": _people(session),
    })


@app.get("/projects/{code}", response_class=HTMLResponse)
def project_detail(request: Request, code: str,
                   session: Session = Depends(get_session)):
    project = session.scalar(select(Project).where(Project.code == code.upper()))
    if project is None:
        raise HTTPException(404, f"No project {code.upper()}.")

    constructs = session.scalars(
        select(Construct)
        .where(Construct.project_id == project.id,
               Construct.deleted_at.is_(None))
        .order_by(Construct.identifier)
    ).all()
    trashed = session.scalar(
        select(func.count(Construct.id))
        .where(Construct.project_id == project.id,
               Construct.deleted_at.is_not(None))
    )

    # how many distinct proteins this project has made, and in which vectors
    by_vector: dict[str, int] = {}
    for c in constructs:
        by_vector[c.vector.name] = by_vector.get(c.vector.name, 0) + 1
    designs = _distinct_proteins(session, project.id)

    return templates.TemplateResponse(request, "project_detail.html", {
        "request": request, "p": project, "constructs": constructs,
        "by_vector": dict(sorted(by_vector.items())),
        "n_designs": designs, "n_trashed": trashed,
        # the code is part of every identifier already issued, so it can
        # only be changed while the project has issued none
        "code_editable": project.counter == 0,
        "people": _people(session),
        "error": request.query_params.get("error"),
    })


@app.post("/projects/{code}/edit")
def edit_project(request: Request, code: str,
                 # not Form(...): an empty field counts as missing there and
                 # produces a raw 422 page instead of a readable message
                 name: str = Form(""), description: str = Form(""),
                 owner: str = Form(""), new_code: str = Form(""),
                 owner_ids: list[str] = Form(default=[]),
                 session: Session = Depends(get_session)):
    """Rename a project, or fix its description.

    The three-letter code is different: it is baked into every identifier
    the project has handed out, and those are written on tubes. It can
    therefore only be changed while the counter is still at zero, which is
    the case where someone has just mistyped it.
    """
    project = session.scalar(select(Project).where(Project.code == code.upper()))
    if project is None:
        raise HTTPException(404, f"No project {code.upper()}.")

    if not name.strip():
        return redirect(request,
                        f"/projects/{project.code}?error=The+project+needs+a+name.")

    new_code = new_code.strip().upper()
    if new_code and new_code != project.code:
        if project.counter != 0:
            return redirect(request, f"/projects/{project.code}?error=" +
                            quote_plus(
                                f"{project.code} has already issued identifiers, "
                                "so its code cannot be changed; they are written "
                                "on tubes. Create a new project instead."))
        if len(new_code) != 3 or not new_code.isalpha():
            return redirect(request, f"/projects/{project.code}?error=" +
                            quote_plus("The code must be exactly three letters."))
        if session.scalar(select(Project).where(Project.code == new_code)):
            return redirect(request, f"/projects/{project.code}?error=" +
                            quote_plus(f"Code {new_code} is already in use."))
        project.code = new_code

    project.name = name.strip()
    project.owner = owner.strip()
    _assign_owners(project, owner_ids, session)
    project.description = description.strip()
    return redirect(request, f"/projects/{project.code}")


@app.post("/projects")
def create_project(request: Request, code: str = Form(...), name: str = Form(...),
                   owner: str = Form(""), description: str = Form(""),
                   owner_ids: list[str] = Form(default=[]),
                   session: Session = Depends(get_session)):
    code = code.strip().upper()
    error = None
    if len(code) != 3 or not code.isalpha():
        error = "The project code must be exactly three letters."
    elif session.scalar(select(Project).where(Project.code == code)):
        error = f"Project code {code} is already in use."

    if error:
        projects = session.scalars(select(Project).order_by(Project.code)).all()
        return templates.TemplateResponse(
            request, "projects.html",
            {"request": request, "projects": projects, "error": error,
             "people": _people(session)},
            status_code=400,
        )

    project = Project(code=code, name=name.strip(), owner=owner.strip(),
                      description=description.strip())
    session.add(project)
    _assign_owners(project, owner_ids, session)
    return redirect(request, "/projects")


# --------------------------------------------------------------------------
# vectors
# --------------------------------------------------------------------------

def _second_site(enzyme: str, label: str, anchor: str, end_anchor: str,
                 cleavage: list[str], processing: str) -> list[dict]:
    """The vector's second Golden Gate site, if one was given.

    A site with no enzyme is no site: leaving the field blank is how a
    vector goes back to having one cassette.
    """
    enzyme = (enzyme or "").strip()
    if not enzyme:
        return []
    return [{
        "label": label.strip() or "cassette 2",
        "enzyme": enzyme,
        "orf_anchor": anchor.strip().upper().replace(" ", ""),
        "orf_end_anchor": end_anchor.strip().upper().replace(" ", ""),
        "processing": _recipe_from_form(cleavage, processing),
    }]


def _origin(designed: str) -> str:
    """"designed" or "native", from a tick box.

    An unticked box sends nothing, so the absence of the field is the
    answer "native" rather than "not stated" — the form always asks.
    """
    return "designed" if designed else "native"


def _recipe_from_form(cleavage: list[str], processing: str) -> list[dict]:
    """Build a processing recipe from the checkboxes, or from raw JSON.

    The checkboxes cover the cases people actually use. The JSON field is
    kept for the ones they do not, and wins when it is filled in, so that
    an unusual protease or a custom motif is still possible without having
    to add a checkbox for it.
    """
    text = (processing or "").strip()
    if text and text not in ("[]", "null"):
        try:
            recipe = json.loads(text)
        except json.JSONDecodeError as exc:
            raise HTTPException(
                400, f"The advanced processing recipe is not valid JSON: {exc}")
        if not isinstance(recipe, list):
            raise HTTPException(
                400, "The advanced processing recipe must be a list of steps.")
        return recipe
    return build_recipe(cleavage)


@app.get("/vectors", response_class=HTMLResponse)
def list_vectors(request: Request, session: Session = Depends(get_session)):
    vectors = session.scalars(
        select(Vector).where(Vector.is_placeholder == 0)
        .order_by(Vector.name)).all()
    return templates.TemplateResponse(request, "vectors.html", {
        "request": request, "vectors": vectors, "enzymes": sorted(ENZYMES),
        "error": request.query_params.get("error"),
        "detected": request.query_params.get("detected"),
    })


@app.post("/vectors")
async def create_vector(request: Request,
                        name: str = Form(""),
                        method: str = Form("golden_gate"),
                        enzyme: str = Form("BsaI"),
                        orf_anchor: str = Form(""),
                        orf_end_anchor: str = Form(""),
                        processing: str = Form(""),
                        cleavage: list[str] = Form(default=[]),
                        enzyme2: str = Form(""),
                        label2: str = Form(""),
                        orf_anchor2: str = Form(""),
                        orf_end_anchor2: str = Form(""),
                        processing2: str = Form(""),
                        cleavage2: list[str] = Form(default=[]),
                        host: str = Form(""),
                        resistance: str = Form(""),
                        tag_description: str = Form(""),
                        notes: str = Form(""),
                        sequence: str = Form(""),
                        genbank_file: UploadFile | None = None,
                        session: Session = Depends(get_session)):
    gb_text = ""
    if genbank_file is not None and genbank_file.filename:
        gb_text = (await genbank_file.read()).decode("utf-8", errors="replace")
        try:
            parsed = genbank_io.parse_vector_genbank(gb_text)
        except ValueError as exc:
            raise HTTPException(400, f"Could not read the GenBank file: {exc}")
        sequence = parsed["sequence"]
        name = name.strip() or parsed["name"]
        is_circular = parsed["is_circular"]
    else:
        is_circular = 1

    try:
        sequence = clean_sequence(sequence)
    except AssemblyError as exc:
        raise HTTPException(400, str(exc))

    if not name.strip():
        raise HTTPException(400, "The vector needs a name.")
    if session.scalar(select(Vector).where(Vector.name == name.strip())):
        raise HTTPException(400, f"A vector called {name.strip()} already exists.")

    recipe = _recipe_from_form(cleavage, processing)

    start_anchor = orf_anchor.strip().upper().replace(" ", "")
    end_anchor = orf_end_anchor.strip().upper().replace(" ", "")
    if not start_anchor and gb_text:
        # read the cassette out of the file rather than making someone find
        # the start codon and copy thirty bases without going wrong
        detected = detect_anchors(gb_text, sequence)
        if detected:
            start_anchor = detected.orf_anchor
            end_anchor = end_anchor or detected.orf_end_anchor

    vector = Vector(
        name=name.strip(), sequence=sequence, is_circular=is_circular,
        method=method, enzyme=enzyme,
        orf_anchor=start_anchor,
        orf_end_anchor=end_anchor,
        processing_json=json.dumps(recipe, indent=2),
        host=host.strip(), resistance=resistance.strip(),
        tag_description=tag_description.strip(), notes=notes.strip(),
        genbank=gb_text,
        sites_json=json.dumps(
            _second_site(enzyme2, label2, orf_anchor2, orf_end_anchor2,
                         cleavage2, processing2), indent=2),
    )
    session.add(vector)
    return redirect(request, "/vectors")


@app.post("/vectors/{vector_id}/detect")
def detect_vector_anchors(request: Request, vector_id: int,
                          session: Session = Depends(get_session)):
    """Fill a vector's ORF anchors from the GenBank file it was made from."""
    vector = session.get(Vector, vector_id)
    if vector is None:
        raise HTTPException(404, "No such vector.")
    if not vector.genbank.strip():
        return redirect(
            request, "/vectors?error=" + quote_plus(
                f"{vector.name} was registered from a pasted sequence, so "
                "there are no annotations to read. Upload its GenBank file, "
                "or set the anchors by hand."))

    detected = detect_anchors(vector.genbank, vector.sequence)
    if detected is None:
        return redirect(
            request, "/vectors?error=" + quote_plus(
                f"No expression cassette could be identified in {vector.name}. "
                "The file has no CDS feature and no recognisable tag or "
                "protease annotation."))

    vector.orf_anchor = detected.orf_anchor
    vector.orf_end_anchor = detected.orf_end_anchor
    for construct in vector.constructs:
        service.rebuild(construct, session)
    return redirect(request, "/vectors?detected=" + quote_plus(
        f"{vector.name}: anchors taken from {detected.explanation}. "
        f"Cassette: {detected.protein[:60]}"))


@app.post("/vectors/{vector_id}/update")
def update_vector(request: Request, vector_id: int,
                  orf_anchor: str = Form(""), orf_end_anchor: str = Form(""),
                  processing: str = Form(""),
                  cleavage: list[str] = Form(default=[]),
                  method: str = Form("golden_gate"),
                  enzyme: str = Form("BsaI"), tag_description: str = Form(""),
                  enzyme2: str = Form(""), label2: str = Form(""),
                  orf_anchor2: str = Form(""),
                  orf_end_anchor2: str = Form(""),
                  processing2: str = Form(""),
                  cleavage2: list[str] = Form(default=[]),
                  host: str = Form(""), resistance: str = Form(""),
                  notes: str = Form(""), active: str = Form("1"),
                  session: Session = Depends(get_session)):
    vector = session.get(Vector, vector_id)
    if vector is None:
        raise HTTPException(404, "No such vector.")
    recipe = _recipe_from_form(cleavage, processing)

    vector.orf_anchor = orf_anchor.strip().upper().replace(" ", "")
    vector.orf_end_anchor = orf_end_anchor.strip().upper().replace(" ", "")
    vector.processing_json = json.dumps(recipe, indent=2)
    vector.method, vector.enzyme = method, enzyme
    vector.extra_sites = _second_site(enzyme2, label2, orf_anchor2,
                                      orf_end_anchor2, cleavage2, processing2)
    vector.tag_description, vector.host = tag_description, host
    vector.resistance, vector.notes = resistance, notes
    vector.active = 1 if active == "1" else 0

    # every construct in this vector is now out of date
    for construct in vector.constructs:
        service.rebuild(construct, session)
    return redirect(request, "/vectors")


# --------------------------------------------------------------------------
# constructs
# --------------------------------------------------------------------------

@app.get("/constructs", response_class=HTMLResponse)
def list_constructs(request: Request, q: str = "", project: str = "",
                    vector: str = "", status: str = "", person: str = "",
                    session: Session = Depends(get_session)):
    # The trash has its own page; it never appears in the normal list.
    stmt = select(Construct).where(Construct.deleted_at.is_(None))
    who = session.get(Person, int(person)) if person.isdigit() else None
    if who is not None:
        # Everything they are involved in, not only what they entered: a
        # student's constructs often sit in a project someone else runs,
        # and a group leader's work is the project rather than the tube.
        # Both readings of "her constructs" are the same list here.
        owned = [p.id for p in who.projects]
        stmt = stmt.where(or_(
            Construct.person_id == who.id,
            Construct.project_id.in_(owned) if owned else False,
        ))
    if project:
        stmt = stmt.join(Project).where(Project.code == project.upper())
    if vector:
        stmt = stmt.join(Vector).where(Vector.name == vector)
    if status:
        stmt = stmt.where(Construct.status == status)
    if q:
        like = f"%{q.strip()}%"
        stmt = stmt.where(or_(
            Construct.identifier.ilike(like),
            Construct.name.ilike(like),
            Construct.comment.ilike(like),
            Construct.box.ilike(like),
            Construct.mature_protein.ilike(like.upper()),
            # a protein in the second cassette of a two-gene plasmid is
            # just as much a part of that construct
            Construct.extra_cassettes.any(
                Cassette.mature_protein.ilike(like.upper())),
        ))
    constructs = session.scalars(stmt.order_by(Construct.identifier)).all()
    return templates.TemplateResponse(request, "constructs.html", {
        "request": request, "constructs": constructs, "q": q,
        "projects": session.scalars(select(Project).order_by(Project.code)).all(),
        "vectors": session.scalars(select(Vector).order_by(Vector.name)).all(),
        "people": _people(session),
        "sel_project": project, "sel_vector": vector, "sel_status": status,
        "sel_person": person, "who": who,
    })


@app.get("/constructs/new", response_class=HTMLResponse)
def new_construct_form(request: Request, session: Session = Depends(get_session)):
    vectors = session.scalars(
        select(Vector).where(Vector.active == 1, Vector.is_placeholder == 0)
        .order_by(Vector.name)).all()
    return templates.TemplateResponse(request, "construct_new.html", {
        "request": request,
        "projects": session.scalars(select(Project).order_by(Project.code)).all(),
        "vectors": vectors,
        # the second insert box is only shown to a lab that has a vector
        # which could use it
        "dual_vectors": [v.name for v in vectors if v.is_multi_site],
        "people": _people(session), "boxes": _boxes(session),
        "error": None,
    })


@app.post("/constructs/new")
def create_construct(request: Request,
                     project_id: int = Form(...),
                     vector_ids: list[int] = Form(default=[]),
                     insert_sequence: str = Form(...),
                     insert_sequence2: str = Form(""),
                     name: str = Form(""),
                     comment: str = Form(""),
                     elabftw_url: str = Form(""),
                     benchling_url: str = Form(""),
                     ordered_from: str = Form(""),
                     order_date: str = Form(""),
                     created_by: str = Form(""),
                     person_id: str = Form(""),
                     box_id: str = Form(""),
                     doi: str = Form(""), citation: str = Form(""),
                     box: str = Form(""),
                     designed: str = Form(""),
                     session: Session = Depends(get_session)):
    # The multi-select arrives as a repeated form field; FastAPI collects it
    # into a list. The body must not be read by hand here: the auth
    # middleware wraps the request stream, and a manual read comes back
    # empty.
    name = name.strip()
    # kept before the strip and the clean-up, because this is the record
    # of what was bought and a correction later overwrites the working copy
    as_ordered, as_ordered2 = insert_sequence, insert_sequence2
    insert_sequence = insert_sequence.strip()
    insert_sequence2 = insert_sequence2.strip()
    comment = comment.strip()
    elabftw_url = elabftw_url.strip()
    benchling_url = benchling_url.strip()
    ordered_from = ordered_from.strip()
    order_date = order_date.strip()
    created_by = created_by.strip()
    box = box.strip()

    submitted = {
        "project_id": project_id, "vector_ids": vector_ids, "name": name,
        "insert_sequence": insert_sequence,
        "insert_sequence2": insert_sequence2, "comment": comment,
        "elabftw_url": elabftw_url, "benchling_url": benchling_url,
        "ordered_from": ordered_from,
        "order_date": order_date, "created_by": created_by, "box": box,
        "person_id": person_id, "box_id": box_id,
        "doi": doi, "citation": citation,
    }

    def back(message: str):
        """Re-render the form with everything the user typed still in it.

        Raising an HTTPException here would return a bare JSON error and
        lose a pasted sequence, which is the one thing in this form nobody
        wants to type twice.
        """
        return templates.TemplateResponse(request, "construct_new.html", {
            "request": request, "people": _people(session),
        "boxes": _boxes(session),
            "projects": session.scalars(select(Project).order_by(Project.code)).all(),
            "vectors": session.scalars(
                select(Vector).where(Vector.active == 1).order_by(Vector.name)).all(),
            "dual_vectors": [v.name for v in session.scalars(
                select(Vector).where(Vector.active == 1)).all()
                if v.is_multi_site],
            "error": message,
            "form": submitted,
        }, status_code=400)

    project = session.get(Project, project_id)
    if project is None:
        return back("Select a project.")
    if not insert_sequence:
        return back("Paste the sequence you ordered.")
    if not vector_ids:
        return back("Select at least one vector.")

    try:
        clean_sequence(insert_sequence)
        if insert_sequence2:
            clean_sequence(insert_sequence2)
    except AssemblyError as exc:
        return back(str(exc))

    vectors = [session.get(Vector, vid) for vid in vector_ids]
    vectors = [v for v in vectors if v is not None]
    if insert_sequence2:
        single = [v.name for v in vectors if not v.is_multi_site]
        if single:
            return back(
                f"A second insert was given, but {', '.join(single)} "
                f"{'has' if len(single) == 1 else 'have'} only one cloning "
                "site. Add a second site to the vector first, or leave the "
                "second insert empty.")

    maker = _person(session, person_id)
    where = _box(session, box_id)
    created = service.create_constructs(
        session, project, vectors, insert_sequence, name,
        comment=comment, elabftw_url=elabftw_url,
        benchling_url=benchling_url,
        ordered_from=ordered_from, order_date=order_date,
        created_by=created_by or (maker.full_name if maker else ""),
        person=maker,
        box=(where.name if where else box), box_ref=where,
        protein_origin=_origin(designed),
        second_insert=insert_sequence2,
        ordered_sequence=as_ordered, ordered_name=name,
        ordered_source="entered by hand",
        second_ordered=(as_ordered2, name, "entered by hand"),
    )
    if doi.strip() or citation.strip():
        for construct in created:
            construct.add_publication(doi, citation)
    session.commit()

    if len(created) == 1:
        return redirect(request, f"/constructs/{created[0].identifier}")
    ids = ",".join(c.identifier for c in created)
    return redirect(request, f"/constructs?q=&created={ids}")


@app.get("/constructs/batch", response_class=HTMLResponse)
def batch_form(request: Request, session: Session = Depends(get_session)):
    return templates.TemplateResponse(request, "construct_batch.html", {
        "request": request, "people": _people(session),
        "boxes": _boxes(session),
        "projects": session.scalars(select(Project).order_by(Project.code)).all(),
        "vectors": session.scalars(
            select(Vector).where(Vector.active == 1).order_by(Vector.name)).all(),
        "error": None, "form": {}, "order": None, "rows": None,
    })


@app.post("/constructs/batch")
async def batch_preview(request: Request,
                        order_file: UploadFile | None = None,
                        project_id: int = Form(...),
                        vector_ids: list[int] = Form(default=[]),
                        ordered_from: str = Form(""),
                        order_date: str = Form(""),
                        created_by: str = Form(""),
                        person_id: str = Form(""),
                        box_id: str = Form(""),
                        box: str = Form(""),
                        comment: str = Form(""),
                        designed: str = Form(""),
                        session: Session = Depends(get_session)):
    """Read an order file and show what entering it would produce.

    Nothing is written here. A whole order is checked first — every
    sequence against every selected vector — because a file with one
    truncated sequence in it should be fixed before it becomes a row of
    constructs flagged as errors.
    """
    submitted = {"project_id": project_id, "vector_ids": vector_ids,
                 "ordered_from": ordered_from, "order_date": order_date,
                 "created_by": created_by, "box": box, "comment": comment,
                 "person_id": person_id, "box_id": box_id,
                 "designed": designed}

    def back(message: str):
        return templates.TemplateResponse(request, "construct_batch.html", {
            "request": request, "people": _people(session),
        "boxes": _boxes(session),
            "projects": session.scalars(
                select(Project).order_by(Project.code)).all(),
            "vectors": session.scalars(
                select(Vector).where(Vector.active == 1)
                .order_by(Vector.name)).all(),
            "error": message, "form": submitted, "order": None, "rows": None,
        }, status_code=400)

    project = session.get(Project, project_id)
    if project is None:
        return back("Select a project.")
    vectors = [v for v in (session.get(Vector, vid) for vid in vector_ids)
               if v is not None]
    if not vectors:
        return back("Select at least one vector.")
    if order_file is None or not order_file.filename:
        return back("Choose the order file.")

    data = await order_file.read()
    if len(data) > MAX_ORDER_BYTES:
        return back(f"{order_file.filename} is larger than "
                    f"{MAX_ORDER_BYTES // 1024} kB, which no order file is.")
    try:
        order = orders.parse(data, order_file.filename)
    except ValueError as exc:
        return back(str(exc))
    if not order.items:
        return back(f"No sequences found in {order_file.filename}.")

    taken = {name.lower() for name in session.scalars(
        select(Construct.name).where(Construct.project_id == project.id))}

    # the enzymes doing the assembly: two sites of one of these are the
    # flanks and expected, anything else is a site that will matter the
    # moment the construct goes through another Golden Gate step
    assembly_enzymes = {v.enzyme for v in vectors if v.method == "golden_gate"}

    rows = []
    for item in order.items:
        census = site_census(item.sequence) if item.usable else []
        flanks, others = [], []
        for label, count in census:
            if label.split("/")[0] in assembly_enzymes and count == 2:
                flanks.append(f"{label} ×2, the flanks")
            else:
                others.append(f"{label} ×{count}")
        checks = []
        for vector in vectors:
            ok, note, length = (service.dry_run(vector, item.sequence)
                                if item.usable else (False, "", 0))
            checks.append({"vector": vector, "ok": ok, "note": note,
                           "length": length})
        rows.append({
            "name": item.name, "sequence": item.sequence,
            "length": item.length, "notes": list(item.notes),
            "exists": item.name.lower() in taken, "checks": checks,
            "flanks": flanks, "other_sites": others,
        })

    return templates.TemplateResponse(request, "construct_batch.html", {
        "request": request, "people": _people(session),
        "boxes": _boxes(session),
        "projects": session.scalars(select(Project).order_by(Project.code)).all(),
        "vectors": session.scalars(
            select(Vector).where(Vector.active == 1).order_by(Vector.name)).all(),
        "error": None, "form": submitted, "order": order, "rows": rows,
        "filename": order_file.filename,
        # what the confirmation posts back, so nothing has to be stored
        # between the two steps
        "payload": json.dumps([{"name": r["name"], "sequence": r["sequence"]}
                               for r in rows]),
        "n_constructs": len(rows) * len(vectors),
    })


@app.post("/constructs/batch/create")
def batch_create(request: Request,
                 payload: str = Form(...),
                 project_id: int = Form(...),
                 vector_ids: list[int] = Form(default=[]),
                 skip: list[str] = Form(default=[]),
                 source_file: str = Form(""),
                 ordered_from: str = Form(""),
                 order_date: str = Form(""),
                 created_by: str = Form(""),
                 person_id: str = Form(""),
                 box_id: str = Form(""),
                 box: str = Form(""),
                 comment: str = Form(""),
                 designed: str = Form(""),
                 session: Session = Depends(get_session)):
    """Enter the order that was previewed."""
    project = session.get(Project, project_id)
    if project is None:
        raise HTTPException(400, "Select a project.")
    vectors = [v for v in (session.get(Vector, vid) for vid in vector_ids)
               if v is not None]
    if not vectors:
        raise HTTPException(400, "Select at least one vector.")
    try:
        items = json.loads(payload)
    except json.JSONDecodeError:
        raise HTTPException(400, "The preview could not be read back. "
                                 "Upload the file again.")

    maker = _person(session, person_id)
    where = _box(session, box_id)
    leave_out = {s.strip().lower() for s in skip}
    created = []
    for item in items:
        name = (item.get("name") or "").strip()
        sequence = (item.get("sequence") or "").strip()
        if not sequence or name.lower() in leave_out:
            continue
        created.extend(service.create_constructs(
            session, project, vectors, sequence, name,
            comment=comment.strip(), ordered_from=ordered_from.strip(),
            order_date=order_date.strip(),
            created_by=created_by.strip() or (maker.full_name if maker else ""),
            person=maker,
            box=(where.name if where else box.strip()), box_ref=where,
            protein_origin=_origin(designed),
            # the file is the authority on what was ordered; keep it
            ordered_sequence=sequence, ordered_name=name,
            ordered_source=source_file.strip(),
        ))
    if not created:
        raise HTTPException(400, "Every sequence in the order was left out.")
    session.commit()
    ids = ",".join(c.identifier for c in created)
    return redirect(request, f"/constructs?q=&created={ids}")


@app.get("/constructs/upload", response_class=HTMLResponse)
def upload_plasmid_form(request: Request, session: Session = Depends(get_session)):
    return templates.TemplateResponse(request, "construct_upload.html", {
        "request": request, "people": _people(session),
        "boxes": _boxes(session),
        "projects": session.scalars(select(Project).order_by(Project.code)).all(),
        "vectors": session.scalars(
            select(Vector).where(Vector.active == 1, Vector.is_placeholder == 0)
            .order_by(Vector.name)).all(),
        "presets": CLEAVAGE_PRESETS,
        "error": None, "form": {},
    })


def _placeholder_vector(session: Session) -> Vector:
    """The stand-in a plasmid is filed under when no backbone is named."""
    placeholder = session.scalar(
        select(Vector).where(Vector.is_placeholder == 1))
    if placeholder is None:
        placeholder = Vector(
            name="(uploaded plasmid)", sequence="", is_placeholder=1,
            active=0, method="uploaded",
            notes="Stand-in for constructs uploaded as finished plasmids. "
                  "It holds no sequence and is not a cloning destination.",
        )
        session.add(placeholder)
        session.flush()
    return placeholder


@app.post("/constructs/upload")
async def upload_plasmid(request: Request,
                         plasmid_file: UploadFile | None = None,
                         project_id: int = Form(...),
                         name: str = Form(""),
                         sequence: str = Form(""),
                         topology: str = Form("circular"),
                         cleavage: list[str] = Form(default=[]),
                         box: str = Form(""),
                         comment: str = Form(""),
                         created_by: str = Form(""),
                         person_id: str = Form(""),
                         box_id: str = Form(""),
                         elabftw_url: str = Form(""),
                         benchling_url: str = Form(""),
                         designed: str = Form(""),
                         backbone_id: int = Form(0),
                         use_vector_recipe: str = Form(""),
                         session: Session = Depends(get_session)):
    """Take a finished plasmid and give it the same record as an assembly."""
    project = session.get(Project, project_id)
    if project is None:
        raise HTTPException(400, "No such project.")

    genbank_text = ""
    if plasmid_file is not None and plasmid_file.filename:
        raw = await plasmid_file.read()
        if len(raw) > MAX_STRUCTURE_BYTES:
            raise HTTPException(413, "That file is too large.")
        text = raw.decode("utf-8", errors="replace")
        if text.lstrip().startswith("LOCUS"):
            try:
                parsed = genbank_io.parse_vector_genbank(text)
            except ValueError as exc:
                raise HTTPException(400, f"Could not read the GenBank file: {exc}")
            sequence = parsed["sequence"]
            genbank_text = text
            if not name.strip():
                name = parsed["name"]
            if parsed["is_circular"] == 0:
                topology = "linear"
        else:
            sequence = text

    try:
        sequence = clean_sequence(sequence)
    except AssemblyError as exc:
        raise HTTPException(400, str(exc))
    if not sequence:
        raise HTTPException(400, "Upload a plasmid file or paste its sequence.")

    # A plasmid that sits in a vector the lab already has is filed under
    # that vector, so it is found alongside everything assembled into the
    # same backbone. Without one it goes under a placeholder.
    backbone = session.get(Vector, backbone_id) if backbone_id else None
    if backbone is not None and backbone.is_placeholder:
        backbone = None
    filed_under = backbone or _placeholder_vector(session)

    # The named vector knows what it cleaves off, which is almost always
    # right for a plasmid built on it; the boxes are there for the case
    # where this particular plasmid differs.
    steps = (backbone.processing if (backbone is not None and use_vector_recipe)
             else build_recipe(cleavage))

    maker = _person(session, person_id)
    where = _box(session, box_id)
    construct = Construct(
        identifier=project.next_identifier(),
        name=name.strip(), project=project, vector=filed_under,
        source="plasmid", insert_sequence="",
        assembled_sequence=sequence, plasmid_genbank=genbank_text,
        is_circular=0 if topology == "linear" else 1,
        recipe_json={"steps": steps},
        comment=comment.strip(),
        created_by=(created_by.strip()
                    or (maker.full_name if maker else "")),
        person=maker,
        box=(where.name if where else box.strip()), box_ref=where,
        elabftw_url=elabftw_url.strip(),
        benchling_url=benchling_url.strip(),
        protein_origin=_origin(designed),
    )

    # choose the cassette up front, so the usual case needs no second step
    candidates = orf_candidates(sequence, genbank_text,
                                bool(construct.is_circular))
    if candidates:
        construct.orf_start = candidates[0].start
        construct.orf_strand = candidates[0].strand

    session.add(construct)
    session.flush()
    service.rebuild(construct, session)
    session.commit()
    return redirect(request, f"/constructs/{construct.identifier}")


def _get_construct(session: Session, identifier: str,
                   include_deleted: bool = False) -> Construct:
    construct = session.scalar(
        select(Construct).where(Construct.identifier == identifier.upper())
    )
    if construct is None:
        raise HTTPException(404, f"No construct {identifier}.")
    if construct.is_deleted and not include_deleted:
        # Deliberately not a 404: the record still exists and is
        # recoverable, and saying so is more useful than pretending the
        # identifier was never used.
        raise HTTPException(
            410, f"{construct.identifier} is in the trash. "
                 "Restore it from the trash page to work with it again."
        )
    return construct


# --------------------------------------------------------------------------
# trash: deleting a construct is reversible for TRASH_RETENTION_DAYS
# --------------------------------------------------------------------------

@app.post("/constructs/{identifier}/delete")
def delete_construct(request: Request, identifier: str,
                     deleted_by: str = Form(""), reason: str = Form(""),
                     session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    revisions.attribute(session, deleted_by.strip(), reason.strip())
    construct.deleted_at = utcnow()
    construct.deleted_by = deleted_by.strip()
    construct.delete_reason = reason.strip()
    return redirect(request, "/constructs")


@app.get("/trash", response_class=HTMLResponse)
def trash(request: Request, session: Session = Depends(get_session)):
    constructs = session.scalars(
        select(Construct).where(Construct.deleted_at.is_not(None))
        .order_by(Construct.deleted_at.desc())
    ).all()
    return templates.TemplateResponse(request, "trash.html", {
        "request": request, "constructs": constructs,
        "retention_days": TRASH_RETENTION_DAYS,
    })


@app.get("/trash/{identifier}", response_class=HTMLResponse)
def trash_detail(request: Request, identifier: str,
                 session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier, include_deleted=True)
    if not construct.is_deleted:
        return redirect(request, f"/constructs/{construct.identifier}")
    propka_ok, propka_note = propka_available()
    return templates.TemplateResponse(request, "construct_detail.html", {
        "request": request, "c": construct, "people": _people(session),
        "boxes": _boxes(session),
        "outcomes": OUTCOMES, "hosts": HOSTS, "solubility": SOLUBILITY,
        "propka_note": propka_note,
        "propka_ready": propka_ok,
        "all_constructs": [],
        "vectors": [],
        "read_only": True,
        "days_left": construct.days_until_purge(TRASH_RETENTION_DAYS),
    })


@app.post("/trash/{identifier}/restore")
def restore_construct(request: Request, identifier: str,
                      session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier, include_deleted=True)
    construct.deleted_at = None
    construct.deleted_by = ""
    construct.delete_reason = ""
    # The vector or its recipe may have changed while this was in the
    # trash, so the derived values are recomputed rather than trusted.
    service.rebuild(construct, session)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/trash/{identifier}/purge")
def purge_construct(request: Request, identifier: str,
                    confirm: str = Form(""),
                    session: Session = Depends(get_session)):
    """Remove one construct for good, before its retention period is up.

    Requires the identifier to be typed back, because this is the only
    irreversible action in the application.
    """
    construct = _get_construct(session, identifier, include_deleted=True)
    if not construct.is_deleted:
        raise HTTPException(400, "Delete it first; only trashed constructs "
                                 "can be purged.")
    if confirm.strip().upper() != construct.identifier:
        raise HTTPException(
            400, f"Type {construct.identifier} exactly to confirm. "
                 "This cannot be undone."
        )
    session.delete(construct)
    return redirect(request, "/trash")


@app.get("/constructs/{identifier}", response_class=HTMLResponse)
def construct_detail(request: Request, identifier: str,
                     session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    propka_ok, propka_note = propka_available()
    return templates.TemplateResponse(request, "construct_detail.html", {
        "request": request, "c": construct, "people": _people(session),
        "boxes": _boxes(session),
        "outcomes": OUTCOMES, "hosts": HOSTS, "solubility": SOLUBILITY,
        "propka_note": propka_note,
        "propka_ready": propka_ok,
        # the current vector is offered even if retired, so that correcting
        # an unrelated mistake cannot silently move the construct
        "vectors": session.scalars(
            select(Vector).where((Vector.active == 1)
                                 | (Vector.id == construct.vector_id))
            .where(Vector.is_placeholder == 0)
            .order_by(Vector.name)).all(),
        "backbone_options": session.scalars(
            select(Vector).where(Vector.active == 1, Vector.is_placeholder == 0)
            .order_by(Vector.name)).all(),
        "orf_options": (orf_candidates(construct.assembled_sequence,
                                       construct.plasmid_genbank,
                                       bool(construct.is_circular))
                        if construct.assembled_sequence
                        and (construct.from_plasmid
                             or construct.status != "ok"
                             or construct.orf_start is not None) else []),
        "checked": recipe_keys(construct.recipe),
        "error": request.query_params.get("error"),
        "all_constructs": session.scalars(
            select(Construct).where(Construct.deleted_at.is_(None))
            .order_by(Construct.identifier)).all(),
    })


@app.post("/constructs/{identifier}/edit")
def edit_construct(request: Request, identifier: str,
                   name: str = Form(""), comment: str = Form(""),
                   expression_notes: str = Form(""), elabftw_url: str = Form(""),
                   benchling_url: str = Form(""),
                   ordered_from: str = Form(""), order_date: str = Form(""),
                   box: str = Form(""),
                   person_id: str = Form(""),
                   box_id: str = Form(""), box_mode: str = Form(""),
                   doi: str = Form(""), citation: str = Form(""),
                   created_by: str = Form(""),
                   designed: str = Form(""),
                   origin_field: str = Form(""),
                   session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)

    # Whether the protein is designed or native used to be settable only
    # when the construct was created, or through "Correct this
    # construct" — which asks for an insert and a vector, and so is not
    # shown for a plasmid that was uploaded whole. A tick box got wrong
    # at upload was then permanent. It belongs here: it is a fact about
    # the protein, not something that needs reassembling to change.
    #
    # origin_field is the form saying it carried the box at all. An
    # unticked checkbox sends nothing, so without the marker a partial
    # post from a script would read as "native" and quietly flip it.
    if origin_field:
        origin = _origin(designed)
        if origin != construct.protein_origin:
            construct.add_history(
                f"protein origin changed from {construct.protein_origin} "
                f"to {origin}", created_by.strip(), "")
            construct.protein_origin = origin
    # whichever of the two fields this installation is showing
    maker = _person(session, person_id)
    if maker is not None:
        construct.person = maker
        construct.created_by = maker.full_name
    elif person_id.strip() == "" and created_by.strip():
        construct.created_by = created_by.strip()
    elif person_id.strip() == "":
        construct.person = None
    # box_mode says which field the form actually rendered, so an empty
    # value means "none selected" rather than "this form had no dropdown"
    # — without it, saving a construct whose box is still free text would
    # wipe that text every time.
    if box_mode == "select":
        shelf = _box(session, box_id)
        construct.box_ref = shelf
        construct.box = shelf.name if shelf is not None else ""
    elif box_mode == "text":
        construct.box_ref = None
        construct.box = box.strip()
    construct.name = name.strip()
    construct.comment = comment.strip()
    construct.expression_notes = expression_notes.strip()
    construct.elabftw_url = elabftw_url.strip()
    construct.benchling_url = benchling_url.strip()
    construct.ordered_from = ordered_from.strip()
    construct.order_date = order_date.strip()
    # a publication filled in on the same form is added by the same save
    if doi.strip() or citation.strip():
        error = construct.add_publication(doi, citation)
        if error:
            return redirect(request,
                            f"/constructs/{construct.identifier}?error="
                            + quote_plus(error))
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/publications/{index}/remove")
def remove_publication(request: Request, identifier: str, index: int,
                       session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    construct.remove_publication(index)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/link")
def link_construct(request: Request, identifier: str, other: str = Form(...),
                   session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    target = _get_construct(session, other)
    if target.id != construct.id and target not in construct.related:
        construct.related.append(target)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/unlink")
def unlink_construct(request: Request, identifier: str, other: str = Form(...),
                     session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    target = _get_construct(session, other)
    if target in construct.related:
        construct.related.remove(target)
    elif construct in target.related:
        target.related.remove(construct)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/cassette")
def set_cassette(request: Request, identifier: str,
                 orf: str = Form(""), cleavage: list[str] = Form(default=[]),
                 backbone_id: int = Form(-1),
                 session: Session = Depends(get_session)):
    """Choose the reading frame and the processing for an uploaded plasmid."""
    construct = _get_construct(session, identifier)

    # -1 means the form did not carry the field, which is the case for an
    # assembled construct; 0 means "none of our vectors"
    if construct.from_plasmid and backbone_id >= 0:
        chosen = session.get(Vector, backbone_id) if backbone_id else None
        if chosen is not None and chosen.is_placeholder:
            chosen = None
        was = construct.vector_label
        construct.vector = chosen or _placeholder_vector(session)
        if construct.vector_label != was:
            construct.add_history(
                f"backbone changed from {was} to {construct.vector_label}", "", "")

    if orf == "anchor":
        # hand the choice back to the vector's anchor
        construct.orf_start = None
        service.rebuild(construct, session)
        return redirect(request, f"/constructs/{construct.identifier}")

    if orf:
        try:
            start_text, strand_text = orf.split(":")
            construct.orf_start = int(start_text)
            construct.orf_strand = 1 if int(strand_text) >= 0 else -1
        except (ValueError, TypeError):
            raise HTTPException(400, "That reading frame is not valid.")

    # an assembled construct keeps taking its processing from the vector;
    # only an uploaded plasmid carries its own
    if construct.from_plasmid:
        construct.recipe_json = {"steps": build_recipe(cleavage)}
    service.rebuild(construct, session)
    return redirect(request, f"/constructs/{construct.identifier}")


# --------------------------------------------------------------------------
# revisions: what a construct looked like before, and putting it back
# --------------------------------------------------------------------------

@app.get("/constructs/{identifier}/history", response_class=HTMLResponse)
def construct_history(request: Request, identifier: str,
                      session: Session = Depends(get_session)):
    # include_deleted: a construct in the trash has a history too, and
    # restoring it out of the trash is one of the things this is for
    construct = _get_construct(session, identifier, include_deleted=True)

    # Restoring is asked about before it happens, and what is shown is
    # not the old version but the difference between it and what is
    # there now: "this is what pressing the button will change" is the
    # question somebody actually has.
    confirm = None
    wanted = request.query_params.get("confirm", "")
    if wanted.isdigit():
        revision = session.get(Revision, int(wanted))
        if revision is not None and revision.construct_id == construct.id:
            confirm = {
                "revision": revision,
                "diffs": revisions.differences(
                    revisions.snapshot(construct), revision.data or {},
                    revisions.namer(session)),
            }

    return templates.TemplateResponse(request, "history.html", {
        "request": request, "c": construct,
        "entries": revisions.history(session, construct),
        "confirm": confirm,
        "keep_days": revisions.KEEP_DAYS,
        "restored": request.query_params.get("restored"),
        "error": request.query_params.get("error"),
    })


@app.post("/constructs/{identifier}/history/{revision_id}/restore")
def restore_revision(request: Request, identifier: str, revision_id: int,
                     changed_by: str = Form(""),
                     session: Session = Depends(get_session)):
    """Put a construct back to one of its stored states.

    The restore is itself a change, so it leaves a revision of its own
    and can be undone in turn — there is no way to lose the state you
    were in by pressing this.
    """
    construct = _get_construct(session, identifier, include_deleted=True)
    revision = session.get(Revision, revision_id)
    if revision is None or revision.construct_id != construct.id:
        raise HTTPException(404, "No such revision of this construct.")

    revisions.attribute(session, changed_by.strip(),
                        f"restored the version of {revision.when}")
    try:
        changed = revisions.restore(session, construct, revision)
    except AssemblyError as exc:
        # a restore reassembles, and a vector that has been edited since
        # may no longer fit the insert that was stored
        session.rollback()
        return redirect(request, f"/constructs/{identifier}/history?error="
                        + quote_plus(str(exc)))
    if changed:
        construct.add_history(
            f"restored to the version of {revision.when}: "
            + revisions.summarise(changed),
            changed_by.strip(), "")
    session.commit()
    return redirect(request, f"/constructs/{construct.identifier}/history"
                             f"?restored={len(changed)}")


IDENTIFIER_PATTERN = re.compile(r"^([A-Za-z]{3})[-\s]?(\d{1,4})$")


@app.post("/constructs/{identifier}/identifier")
def change_identifier(request: Request, identifier: str,
                      new_identifier: str = Form(alias="identifier"),
                      changed_by: str = Form(""),
                      why: str = Form(""),
                      session: Session = Depends(get_session)):
    """Renumber a construct onto an identifier that is still free.

    A construct that predates this database already has a number written
    on its tube, and the number it was given here on the way in is the
    wrong one. Only a free identifier is allowed: numbers are never
    reused, and that includes numbers belonging to constructs in the
    trash, which can still be restored.
    """
    construct = _get_construct(session, identifier)
    project = construct.project

    wanted = new_identifier.strip().upper()
    if wanted.isdigit():                       # "7" means PET-0007
        wanted = f"{project.code}-{int(wanted):04d}"
    match = IDENTIFIER_PATTERN.match(wanted)
    if not match:
        raise HTTPException(
            400, f"{new_identifier!r} is not an identifier. Give a number, "
                 f"or the whole thing like {project.code}-0007.")
    code, number = match.group(1).upper(), int(match.group(2))
    if code != project.code:
        raise HTTPException(
            400, f"This construct is in project {project.code}, so its "
                 f"identifier has to start with {project.code}.")
    wanted = f"{code}-{number:04d}"

    if wanted == construct.identifier:
        return redirect(request, f"/constructs/{construct.identifier}")

    # deleted constructs count as taken: their number is still on a tube
    # somewhere, and they can be restored from the trash
    taken = session.scalar(
        select(Construct).where(Construct.identifier == wanted))
    if taken is not None:
        where = " (in the trash)" if taken.deleted_at else ""
        raise HTTPException(
            400, f"{wanted} already belongs to {taken.name or 'a construct'}"
                 f"{where}. Identifiers are never reused.")

    revisions.attribute(session, changed_by.strip(), why.strip())
    was = construct.identifier
    construct.identifier = wanted
    # keep the counter ahead of what has been handed out by hand, or the
    # next construct created would be given this number again
    project.counter = max(project.counter, number)
    construct.add_history(f"identifier changed from {was} to {wanted}",
                          changed_by.strip(), why.strip())
    session.commit()
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/correct")
def correct_construct(request: Request, identifier: str,
                      insert_sequence: str = Form(...),
                      insert_sequence2: str = Form(""),
                      vector_id: int = Form(...),
                      name: str = Form(""),
                      changed_by: str = Form(""),
                      why: str = Form(""),
                      designed: str = Form(""),
                      session: Session = Depends(get_session)):
    """Change the insert sequence or the vector of an existing construct.

    This is the way to fix a construct that was entered wrongly, instead of
    deleting it and starting again. The identifier is kept, because it is
    already written on a tube, and the change is recorded in the
    construct's history so that a sequence which changed under people's
    feet can be explained afterwards.
    """
    construct = _get_construct(session, identifier)
    vector = session.get(Vector, vector_id)
    if vector is None:
        raise HTTPException(400, "No such vector.")
    revisions.attribute(session, changed_by.strip(), why.strip())

    # Keep the text as pasted: a cassette can be several fragments, and
    # cleaning them into one string here would concatenate them through
    # their Type IIS flanks and assemble nonsense. Each fragment is
    # validated on its own; the service splits the text again when it
    # builds.
    try:
        new_parts = fragment_sequences(insert_sequence)
        second_parts = (fragment_sequences(insert_sequence2)
                        if insert_sequence2.strip() else [])
    except AssemblyError as exc:
        raise HTTPException(400, str(exc))
    new_insert = insert_sequence.strip() if new_parts else ""
    new_second = insert_sequence2.strip() if second_parts else ""

    def _described(parts: list[str]) -> str:
        total = sum(len(p) for p in parts)
        if len(parts) <= 1:
            return f"{total} bp"
        return f"{total} bp in {len(parts)} fragments"
    if new_second and not vector.is_multi_site:
        raise HTTPException(
            400, f"{vector.name} has one cloning site, so it cannot take a "
                 "second insert. Add a second site to the vector first, or "
                 "clear that box.")

    old_insert = construct.insert_sequence or ""
    old_second = next((k.insert_sequence for k in construct.extra_cassettes
                       if k.position == 2), "")
    old_parts = fragment_sequences(old_insert) if old_insert.strip() else []
    old_second_parts = (fragment_sequences(old_second)
                        if old_second.strip() else [])
    changes: list[str] = []
    if new_insert != old_insert:
        changes.append(
            f"insert sequence replaced ({_described(old_parts)} -> "
            f"{_described(new_parts)})"
        )
    if vector.id != construct.vector_id:
        changes.append(f"vector changed from {construct.vector.name} to {vector.name}")
    if name.strip() != construct.name:
        changes.append(f"renamed from {construct.name or '(unnamed)'!r}")
    origin = _origin(designed)
    if origin != construct.protein_origin:
        changes.append(f"marked as a {origin} protein")

    if new_second != old_second:
        if not new_second:
            changes.append("second insert removed")
        elif not old_second:
            changes.append(
                f"second insert added ({_described(second_parts)})")
        else:
            changes.append(
                f"second insert replaced ({_described(old_second_parts)} -> "
                f"{_described(second_parts)})")

    construct.insert_sequence = new_insert
    construct.vector = vector
    service.set_cassette(construct, 2, new_second, vector)
    construct.protein_origin = origin
    if name.strip():
        construct.name = name.strip()

    if changes:
        construct.add_history("; ".join(changes), changed_by.strip(), why.strip())

    service.rebuild(construct, session)
    # the sequence just moved under every read that was judged against it
    session.flush()
    _recheck_reads(construct)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/replace")
async def replace_plasmid(request: Request, identifier: str,
                          plasmid_file: UploadFile | None = None,
                          sequence: str = Form(""),
                          topology: str = Form(""),
                          changed_by: str = Form(""),
                          why: str = Form(""),
                          session: Session = Depends(get_session)):
    """Put a corrected plasmid file in place of the one on record.

    The counterpart of /correct for a construct that was uploaded whole:
    there the inputs are an insert and a vector, here it is the plasmid
    itself, so a wrong annotation or the wrong version of a file can
    only be fixed by replacing it.

    The identifier is kept, because it is already written on a tube.
    Everything hanging off the construct — the reads, the structures,
    the expression records, the history — is kept too, and the reads are
    judged again against the new sequence, since their stored verdicts
    were about the old one.
    """
    construct = _get_construct(session, identifier)
    if not construct.from_plasmid:
        raise HTTPException(
            400, "This construct was assembled from an ordered insert. "
                 "Use 'Correct this construct' to change its sequence.")

    genbank_text = ""
    found_name = ""
    circular = None
    if plasmid_file is not None and plasmid_file.filename:
        raw = await plasmid_file.read()
        if len(raw) > MAX_STRUCTURE_BYTES:
            raise HTTPException(413, "That file is too large.")
        text = raw.decode("utf-8", errors="replace")
        if text.lstrip().startswith("LOCUS"):
            try:
                parsed = genbank_io.parse_vector_genbank(text)
            except ValueError as exc:
                raise HTTPException(400, f"Could not read the GenBank file: {exc}")
            sequence = parsed["sequence"]
            genbank_text = text
            found_name = parsed["name"]
            circular = bool(parsed["is_circular"])
        else:
            sequence = text

    try:
        sequence = clean_sequence(sequence)
    except AssemblyError as exc:
        raise HTTPException(400, str(exc))
    if not sequence:
        raise HTTPException(400, "Upload the corrected file, or paste the "
                                 "sequence.")

    if topology in ("circular", "linear"):
        circular = topology == "circular"
    if circular is None:
        circular = bool(construct.is_circular)

    was_sequence = construct.assembled_sequence or ""
    was_genbank = construct.plasmid_genbank or ""
    changes = []
    if sequence != was_sequence:
        changes.append(f"plasmid sequence replaced, {len(was_sequence)} → "
                       f"{len(sequence)} bp")
    if genbank_text and genbank_text != was_genbank:
        changes.append("annotation replaced from a new GenBank file"
                       + (f" ({found_name})" if found_name else ""))
    if bool(construct.is_circular) != circular:
        changes.append("topology now "
                       + ("circular" if circular else "linear"))
    if not changes:
        raise HTTPException(400, "That is the sequence already on record; "
                                 "nothing was changed.")

    revisions.attribute(session, changed_by.strip(), why.strip())
    construct.assembled_sequence = sequence
    construct.is_circular = 1 if circular else 0
    if genbank_text:
        construct.plasmid_genbank = genbank_text

    # The reading frame is a position in the old sequence and means
    # nothing in the new one, so it is chosen again from the new
    # annotation rather than carried over — carrying it over is how a
    # corrected annotation ends up translating from the wrong base.
    before = (construct.orf_start, construct.orf_strand)
    construct.orf_start = None
    construct.orf_strand = 1
    candidates = orf_candidates(sequence, genbank_text or
                                construct.plasmid_genbank or "", circular)
    if candidates:
        construct.orf_start = candidates[0].start
        construct.orf_strand = candidates[0].strand
    if (construct.orf_start, construct.orf_strand) != before:
        changes.append("reading frame chosen again from the new annotation")

    construct.add_history("; ".join(changes), changed_by.strip(), why.strip())
    service.rebuild(construct, session)
    session.flush()
    rechecked = _recheck_reads(construct)
    if rechecked:
        construct.add_history(
            f"{rechecked} sequencing read(s) judged again against the new "
            "sequence", changed_by.strip(), "")
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/structures")
async def upload_structure(request: Request, identifier: str,
                           structure_file: UploadFile | None = None,
                           label: str = Form(""),
                           uploaded_by: str = Form(""),
                           run_propka: str = Form(""),
                           session: Session = Depends(get_session)):
    """Store a structure model and check it against the construct's protein."""
    construct = _get_construct(session, identifier)
    if structure_file is None or not structure_file.filename:
        raise HTTPException(400, "Choose a .pdb or .cif file to upload.")

    data = await structure_file.read()
    if len(data) > MAX_STRUCTURE_BYTES:
        raise HTTPException(
            413, f"That file is {len(data) / 1e6:.1f} MB; the limit is "
                 f"{MAX_STRUCTURE_BYTES / 1e6:.0f} MB. Strip waters, or upload "
                 "a gzipped copy."
        )
    if not data:
        raise HTTPException(400, "That file is empty.")

    try:
        fmt = structure.detect_format(structure_file.filename)
    except ValueError as exc:
        raise HTTPException(400, str(exc))

    directory = STRUCTURE_DIR / str(construct.id)
    directory.mkdir(parents=True, exist_ok=True)
    suffix = ".gz" if data[:2] == b"\x1f\x8b" else ""
    stored = directory / f"{secrets.token_hex(8)}.{fmt}{suffix}"
    stored.write_bytes(data)

    record = StructureFile(
        construct=construct,
        filename=Path(structure_file.filename).name,
        stored_path=str(stored),
        format=fmt,
        size_bytes=len(data),
        label=label.strip(),
        uploaded_by=uploaded_by.strip(),
    )

    try:
        report = structure.analyse(stored, fmt, construct.mature_protein,
                                   construct.full_protein,
                                   candidates=_protein_candidates(construct))
    except (ValueError, Exception) as exc:  # noqa: BLE001
        # A file that cannot be parsed is still kept, so that the person can
        # see what they uploaded and replace it, rather than losing it to an
        # error page.
        record.report_json = {
            "warnings": [f"This file could not be read as a structure: {exc}"],
            "notes": [], "ligands": [], "chains": [], "comparison": None,
            "format": fmt, "n_models": 0, "extra_chains": [],
        }
        record.status = "error"
        session.add(record)
        return redirect(request, f"/constructs/{construct.identifier}")

    record.report_json = report.as_dict()
    record.status = "warning" if record.warnings else "ok"

    if run_propka:
        available, _ = propka_available()
        if available:
            try:
                record.propka_json = structure.run_propka(stored, fmt)
            except Exception as exc:  # noqa: BLE001
                record.propka_json = {"error": str(exc)}

    session.add(record)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/structures/{structure_id}/propka")
def structure_propka(request: Request, identifier: str, structure_id: int,
                     session: Session = Depends(get_session)):
    """Run PROPKA on a model that is already stored.

    The checkbox at upload is easy to miss, and a model uploaded before
    PROPKA was installed never had the choice at all; without this the
    only way to get the numbers was to upload the file a second time.
    """
    construct = _get_construct(session, identifier)
    record = session.get(StructureFile, structure_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such structure for this construct.")
    path = Path(record.stored_path)
    if not path.exists():
        raise HTTPException(404, "The stored file is missing from disk.")
    available, note = propka_available()
    if not available:
        raise HTTPException(400, f"PROPKA is not installed. {note}")
    try:
        record.propka_json = structure.run_propka(path, record.format)
    except Exception as exc:  # noqa: BLE001
        record.propka_json = {"error": str(exc)}
    session.commit()
    return redirect(request, f"/constructs/{construct.identifier}#structures")


@app.post("/constructs/{identifier}/structures/{structure_id}/sap")
def structure_sap(request: Request, identifier: str, structure_id: int,
                  session: Session = Depends(get_session)):
    """Work out the spatial aggregation propensity of a model.

    On request rather than on upload: it takes a few seconds on a large
    model, and it is a question about one particular model rather than
    something every structure needs answered.
    """
    construct = _get_construct(session, identifier)
    record = session.get(StructureFile, structure_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such structure for this construct.")
    path = Path(record.stored_path)
    if not path.exists():
        raise HTTPException(404, "The stored file is missing from disk.")

    # the chain the construct's own protein matched, where one did
    matched = (record.report_json or {}).get("comparison", {}).get("chain_id")
    try:
        record.sap_json = sap.compute(path, record.format, matched)
    except Exception as exc:  # noqa: BLE001
        record.sap_json = {"error": str(exc)}
    session.commit()
    return redirect(request, f"/constructs/{construct.identifier}#structures")


@app.get("/constructs/{identifier}/structures/{structure_id}/sap.csv")
def structure_sap_csv(identifier: str, structure_id: int,
                      session: Session = Depends(get_session)):
    """The per-residue scores, for plotting or comparing elsewhere."""
    construct = _get_construct(session, identifier, include_deleted=True)
    record = session.get(StructureFile, structure_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such structure for this construct.")
    rows = (record.sap_json or {}).get("residues")
    if not rows:
        raise HTTPException(404, "SAP has not been calculated for this model.")

    out = io.StringIO()
    writer = csv.writer(out)
    writer.writerow(["residue", "aa", "sap", "relative_sasa",
                     "sidechain_sasa", "surface", "aggregation_prone",
                     "neighbours"])
    for row in rows:
        writer.writerow([row["number"], row["aa"], row["sap"], row["rsa"],
                         row["sidechain_sasa"], int(row["surface"]),
                         int(row["aggregation_prone"]), row["neighbours"]])
    name = f"{construct.identifier}_structure{record.id}_sap.csv"
    return Response(out.getvalue(), media_type="text/csv",
                    headers={"Content-Disposition":
                             f'attachment; filename="{name}"'})


@app.get("/constructs/{identifier}/structures/{structure_id}/file")
def structure_file_contents(identifier: str, structure_id: int,
                            session: Session = Depends(get_session)):
    """Serve the coordinates to the viewer in the page."""
    construct = _get_construct(session, identifier, include_deleted=True)
    record = session.get(StructureFile, structure_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such structure for this construct.")
    path = Path(record.stored_path)
    if not path.exists():
        raise HTTPException(404, "The stored file is missing from disk.")
    # always served as plain text, decompressed, because the viewer in the
    # page cannot unzip
    return Response(structure.read_text(path), media_type="text/plain")


@app.get("/constructs/{identifier}/structures/{structure_id}/download")
def structure_download(identifier: str, structure_id: int,
                       session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier, include_deleted=True)
    record = session.get(StructureFile, structure_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such structure for this construct.")
    path = Path(record.stored_path)
    if not path.exists():
        raise HTTPException(404, "The stored file is missing from disk.")
    return Response(path.read_bytes(), media_type="application/octet-stream",
                    headers={"Content-Disposition":
                             f'attachment; filename="{record.filename}"'})


@app.post("/constructs/{identifier}/structures/{structure_id}/delete")
def delete_structure(request: Request, identifier: str, structure_id: int,
                     session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    record = session.get(StructureFile, structure_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such structure for this construct.")
    path = Path(record.stored_path)
    session.delete(record)
    session.flush()
    try:
        path.unlink(missing_ok=True)
    except OSError:
        pass
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/structures/{structure_id}/recheck")
def recheck_structure(request: Request, identifier: str, structure_id: int,
                      session: Session = Depends(get_session)):
    """Re-run the check, for after the construct's sequence was corrected."""
    construct = _get_construct(session, identifier)
    record = session.get(StructureFile, structure_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such structure for this construct.")
    path = Path(record.stored_path)
    if not path.exists():
        raise HTTPException(404, "The stored file is missing from disk.")
    try:
        report = structure.analyse(path, record.format,
                                   construct.mature_protein,
                                   construct.full_protein)
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(400, f"Could not re-read the structure: {exc}")
    record.report_json = report.as_dict()
    record.status = "warning" if record.warnings else "ok"
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/reads")
async def upload_reads(request: Request, identifier: str,
                       primer: str = Form(""), uploaded_by: str = Form(""),
                       session: Session = Depends(get_session)):
    """Take one or more .ab1 files and check them against the construct."""
    construct = _get_construct(session, identifier)
    form = await request.form()
    uploads = [f for f in form.getlist("read_files")
               if getattr(f, "filename", "")]
    if not uploads:
        raise HTTPException(400, "Choose at least one .ab1 file.")

    directory = READ_DIR / str(construct.id)
    directory.mkdir(parents=True, exist_ok=True)

    for upload in uploads:
        data = await upload.read()
        if len(data) > MAX_STRUCTURE_BYTES:
            raise HTTPException(413, f"{upload.filename} is too large.")
        if not data:
            continue
        stored = directory / f"{secrets.token_hex(8)}.ab1"
        stored.write_bytes(data)

        record = SequencingRead(
            construct=construct, filename=Path(upload.filename).name,
            stored_path=str(stored), primer=primer.strip(),
            uploaded_by=uploaded_by.strip(),
        )
        try:
            result = sequencing.check_read(
                data, record.filename, construct.assembled_sequence,
                circular=bool(construct.is_circular),
                regions=_coding_regions(construct))
            record.report_json = result.as_dict()
            record.status = ("ok" if result.aligned and not result.differences
                             else "warning" if result.aligned else "error")
        except Exception as exc:  # noqa: BLE001
            # an unreadable file is kept, so it can be seen and replaced
            record.report_json = {"aligned": False, "differences": [],
                                  "message": f"Could not read this file: {exc}"}
            record.status = "error"
        session.add(record)

    session.flush()
    _recompute_verification(construct)
    return redirect(request, f"/constructs/{construct.identifier}")


def _cds_start_of(construct) -> int | None:
    """Where the coding sequence starts in the assembled plasmid."""
    if not construct.cds or not construct.assembled_sequence:
        return None
    position = construct.assembled_sequence.find(construct.cds[:45])
    return position if position >= 0 else None


def _protein_candidates(construct) -> list[tuple[str, str]]:
    """Every protein an uploaded model could be of.

    With one cassette this is just the mature and the full protein, named
    as they always were. With two, each cassette contributes both, so a
    model of the second gene is recognised rather than reported as a bad
    match for the first.
    """
    cassettes = construct.cassettes
    out: list[tuple[str, str]] = []
    for k in cassettes:
        prefix = "" if len(cassettes) == 1 else f"{k.label} "
        out.append((f"{prefix}mature", k.mature_protein))
        out.append((f"{prefix}full", k.full_protein))
    return out


def _coding_regions(construct) -> list:
    """Every reading frame in this plasmid, for judging a read against.

    A plasmid built in one pot from two Golden Gate sites expresses two
    proteins, and a read has to be checked against both: a mutation in the
    second gene matters as much as one in the first, and the construct is
    only confirmed once both have been covered.
    """
    plasmid = construct.assembled_sequence or ""
    if not plasmid:
        return []
    cassettes = construct.cassettes
    out = []
    for k in cassettes:
        if not k.cds:
            continue
        start = k.orf_start
        if start is None:
            found = plasmid.find(k.cds[:45])
            if found < 0:
                continue
            start = found
        # Where the ordered fragment sits inside this frame. On a
        # His-tag or SUMO fusion most of the frame is vector: the
        # sequencing is there to check what was synthesised, and the
        # ordered sequence is the record of that. Several fragments for
        # one cassette are located together, from the first to the last,
        # since they are contiguous in the product.
        insert_start = insert_length = None
        ordered = (k.ordered_sequence or k.insert_sequence or "")
        if ordered.strip():
            placed = [sequencing.locate_insert(piece, plasmid)
                      for piece in fragment_sequences(ordered)]
            placed = [span for span in placed if span]
            if placed:
                low = min(span[0] for span in placed)
                high = max(span[0] + span[1] for span in placed)
                insert_start, insert_length = low, high - low

        out.append(sequencing.CodingRegion(
            start, len(k.cds), "" if len(cassettes) == 1 else k.label,
            insert_start=insert_start, insert_length=insert_length or 0))
    return out


def _recheck_reads(construct) -> int:
    """Judge every stored read against the construct as it now stands.

    A read's verdict is worked out once, when it is uploaded, against
    the sequence the construct had at that moment. Change that sequence
    — correct an insert, replace an uploaded plasmid — and every stored
    verdict silently refers to a sequence that no longer exists: reads
    that matched the old plasmid still read "confirmed" against the new
    one, and differences from the new sequence are not reported at all.
    Re-reading the traces is the only way to keep them honest, so every
    route that changes the sequence calls this.

    A trace whose file has gone, or which cannot be read, keeps its
    stored verdict rather than being wiped: a stale verdict is worse
    than a fresh one and better than none.
    """
    regions = _coding_regions(construct)
    rechecked = 0
    for record in construct.reads:
        path = Path(record.stored_path)
        if not path.exists():
            continue
        try:
            result = sequencing.check_read(
                path.read_bytes(), record.filename,
                construct.assembled_sequence,
                circular=bool(construct.is_circular), regions=regions)
        except Exception:                                  # noqa: BLE001
            continue
        record.report_json = result.as_dict()
        record.status = ("ok" if result.aligned and not result.differences
                         else "warning" if result.aligned else "error")
        rechecked += 1
    _recompute_verification(construct)
    return rechecked


def _recompute_verification(construct) -> None:
    reports = [r.report for r in construct.reads]
    construct.verification_json = sequencing.verdict(
        reports, len(construct.assembled_sequence or ""),
        regions=_coding_regions(construct),
    )


@app.post("/constructs/{identifier}/reads/{read_id}/delete")
def delete_read(request: Request, identifier: str, read_id: int,
                session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    record = session.get(SequencingRead, read_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such read for this construct.")
    path = Path(record.stored_path)
    session.delete(record)
    session.flush()
    try:
        path.unlink(missing_ok=True)
    except OSError:
        pass
    session.refresh(construct)
    _recompute_verification(construct)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/reads/recheck")
def recheck_reads(request: Request, identifier: str,
                  session: Session = Depends(get_session)):
    """Re-run every read, for after the construct's sequence changed."""
    construct = _get_construct(session, identifier)
    regions = _coding_regions(construct)
    for record in construct.reads:
        path = Path(record.stored_path)
        if not path.exists():
            continue
        try:
            result = sequencing.check_read(
                path.read_bytes(), record.filename,
                construct.assembled_sequence,
                circular=bool(construct.is_circular), regions=regions)
            record.report_json = result.as_dict()
            record.status = ("ok" if result.aligned and not result.differences
                             else "warning" if result.aligned else "error")
        except Exception as exc:  # noqa: BLE001
            record.report_json = {"aligned": False, "differences": [],
                                  "message": f"Could not read this file: {exc}"}
            record.status = "error"
    _recompute_verification(construct)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.get("/constructs/{identifier}/reads/{read_id}/trace.json")
def read_trace_data(identifier: str, read_id: int,
                    session: Session = Depends(get_session)):
    """The whole read, for the interactive viewer.

    Everything is worked out here rather than in the browser: the read is
    oriented the way the construct runs, the expected base sits in every
    column beside the observed one, and the differences are the same ones
    the table above shows, because both come from the same alignment.
    """
    construct = _get_construct(session, identifier, include_deleted=True)
    record = session.get(SequencingRead, read_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such read for this construct.")
    path = Path(record.stored_path)
    if not path.exists():
        raise HTTPException(404, "The stored file is missing from disk.")

    cds = construct.cds
    plasmid = construct.assembled_sequence
    cds_start = plasmid.find(cds[:45]) if cds and plasmid else -1
    try:
        payload = sequencing.trace_view(
            path.read_bytes(), record.filename, plasmid,
            circular=bool(construct.is_circular),
            regions=_coding_regions(construct),
        )
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(400, f"This file could not be read: {exc}")

    payload["primer"] = record.primer
    payload["report"] = record.report
    payload["cds_start"] = cds_start + 1 if cds_start >= 0 else None
    payload["cds_length"] = len(cds) if cds else 0
    payload["plasmid_length"] = len(plasmid)
    return JSONResponse(payload,
                        headers={"Cache-Control": "private, max-age=3600"})


@app.get("/constructs/{identifier}/reads/{read_id}/download")
def read_download(identifier: str, read_id: int,
                  session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier, include_deleted=True)
    record = session.get(SequencingRead, read_id)
    if record is None or record.construct_id != construct.id:
        raise HTTPException(404, "No such read for this construct.")
    path = Path(record.stored_path)
    if not path.exists():
        raise HTTPException(404, "The stored file is missing from disk.")
    return Response(path.read_bytes(), media_type="application/octet-stream",
                    headers={"Content-Disposition":
                             f'attachment; filename="{record.filename}"'})


@app.post("/constructs/{identifier}/confirm")
def set_manual_confirmation(request: Request, identifier: str,
                            confirmed: str = Form(""),
                            confirmed_by: str = Form(""),
                            note: str = Form(""),
                            session: Session = Depends(get_session)):
    """Tick a construct as confirmed somewhere else, such as in Benchling."""
    construct = _get_construct(session, identifier)
    if confirmed:
        construct.manual_confirmed = 1
        construct.manual_confirmed_by = confirmed_by.strip()
        construct.manual_confirmed_at = utcnow().strftime("%Y-%m-%d")
        construct.manual_confirmed_note = note.strip()
    else:
        construct.manual_confirmed = 0
        construct.manual_confirmed_by = ""
        construct.manual_confirmed_at = ""
        construct.manual_confirmed_note = ""
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/rebuild")
def rebuild_construct(request: Request, identifier: str,
                      session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    service.rebuild(construct, session)
    return redirect(request, f"/constructs/{construct.identifier}")


@app.post("/constructs/{identifier}/expression")
def add_expression(request: Request, identifier: str,
                   host: str = Form(""), strain: str = Form(""),
                   medium: str = Form(""), induction: str = Form(""),
                   temperature_c: str = Form(""), duration_h: str = Form(""),
                   scale_ml: str = Form(""), outcome: str = Form(""),
                   yield_mg_per_l: str = Form(""), soluble_fraction: str = Form(""),
                   purity_pct: str = Form(""), performed_by: str = Form(""),
                   performed_on: str = Form(""), elabftw_url: str = Form(""),
                   notes: str = Form(""),
                   session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)

    def num(value: str) -> float | None:
        try:
            return float(value.replace(",", "."))
        except (TypeError, ValueError):
            return None

    session.add(ExpressionRecord(
        construct=construct, host=host, strain=strain, medium=medium,
        induction=induction, temperature_c=num(temperature_c),
        duration_h=num(duration_h), scale_ml=num(scale_ml), outcome=outcome,
        yield_mg_per_l=num(yield_mg_per_l),
        soluble_fraction=normalise_solubility(soluble_fraction),
        purity_pct=num(purity_pct), performed_by=performed_by,
        performed_on=performed_on, elabftw_url=elabftw_url, notes=notes,
    ))
    return redirect(request, f"/constructs/{construct.identifier}")


# --------------------------------------------------------------------------
# downloads
# --------------------------------------------------------------------------

@app.get("/constructs/{identifier}/genbank")
def download_genbank(identifier: str, session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    if not construct.assembled_sequence:
        raise HTTPException(400, "This construct has no assembled sequence.")
    try:
        text = service.genbank_for(construct)
    except AssemblyError as exc:
        raise HTTPException(400, str(exc))
    return Response(text, media_type="chemical/seq-na-genbank", headers={
        "Content-Disposition": f'attachment; filename="{construct.identifier}.gb"'
    })


SKILL_DIR = Path(__file__).resolve().parent / "static" / "skills"


@app.get("/vectors/recipe-skill.zip")
def download_recipe_skill():
    """The recipe instructions, packaged as a skill for Claude.

    A zip rather than the bare Markdown because that is the shape
    claude.ai takes when someone adds a skill to their account: upload
    it once and it is there for anyone registering a vector, without
    them having to know what a processing recipe is before they start.
    """
    folder = SKILL_DIR / "constructdb-vector-recipe"
    if not folder.is_dir():
        raise HTTPException(404, "The skill is not installed.")
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                archive.write(path, path.relative_to(folder.parent))
    buffer.seek(0)
    return Response(buffer.read(), media_type="application/zip", headers={
        "Content-Disposition":
            'attachment; filename="constructdb-vector-recipe.zip"'})


@app.get("/vectors/recipe-skill.md")
def read_recipe_skill():
    """The same thing as plain text, for reading or pasting into a chat."""
    path = SKILL_DIR / "constructdb-vector-recipe" / "SKILL.md"
    if not path.is_file():
        raise HTTPException(404, "The skill is not installed.")
    return Response(path.read_text(encoding="utf-8"),
                    media_type="text/markdown; charset=utf-8")


@app.get("/vectors/{vector_id}/genbank")
def download_vector_genbank(vector_id: int,
                            session: Session = Depends(get_session)):
    """The empty vector as a file.

    Its own imported file is returned byte for byte where there is one:
    it holds the annotations SnapGene or Benchling put there, and nothing
    here could rebuild them. Only a vector typed in by hand gets a
    reconstructed map, which says so in its COMMENT.
    """
    vector = session.get(Vector, vector_id)
    if vector is None or vector.is_placeholder:
        raise HTTPException(404, "No such vector.")
    if not vector.sequence:
        raise HTTPException(400, "This vector has no sequence stored.")
    text = (vector.genbank if vector.genbank.strip()
            else genbank_io.to_genbank(genbank_io.build_vector_record(vector)))
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", vector.name) or f"vector{vector.id}"
    return Response(text, media_type="chemical/seq-na-genbank", headers={
        "Content-Disposition": f'attachment; filename="{name}.gb"'
    })


@app.get("/vectors/{vector_id}/fasta")
def download_vector_fasta(vector_id: int,
                          session: Session = Depends(get_session)):
    vector = session.get(Vector, vector_id)
    if vector is None or vector.is_placeholder or not vector.sequence:
        raise HTTPException(404, "No such vector.")
    name = re.sub(r"[^A-Za-z0-9_.-]", "_", vector.name) or f"vector{vector.id}"
    header = f"{vector.name}|empty vector|{len(vector.sequence)} bp"
    return Response(genbank_io.to_fasta(header, vector.sequence),
                    media_type="text/plain",
                    headers={"Content-Disposition":
                             f'attachment; filename="{name}.fasta"'})


@app.get("/constructs/{identifier}/fasta")
def download_fasta(identifier: str, what: str = "mature", cassette: int = 1,
                   session: Session = Depends(get_session)):
    construct = _get_construct(session, identifier)
    # a plasmid with two cassettes has two of everything but the plasmid
    # itself, so the caller says which one it wants
    k = next((x for x in construct.cassettes if x.position == cassette),
             construct.cassettes[0])
    sequences = {
        "plasmid": construct.assembled_sequence,
        "cds": k.cds,
        "full": k.full_protein,
        "mature": k.mature_protein,
        "insert": k.insert_sequence,
        "ordered": k.ordered_sequence,
    }
    seq = sequences.get(what, "")
    if not seq:
        raise HTTPException(404, f"No {what} sequence for {construct.identifier}.")
    suffix = "" if len(construct.cassettes) == 1 else f"|{k.label}"
    header = f"{construct.identifier}|{what}{suffix}|{construct.name or ''}"
    name = (f"{construct.identifier}_{what}" if len(construct.cassettes) == 1
            else f"{construct.identifier}_{k.position}_{what}")
    return Response(genbank_io.to_fasta(header, seq), media_type="text/plain",
                    headers={"Content-Disposition":
                             f'attachment; filename="{name}.fasta"'})


@app.get("/export", response_class=HTMLResponse)
def export_page(request: Request, session: Session = Depends(get_session)):
    """The download, and -- folded away -- the way back in."""
    return templates.TemplateResponse(request, "export.html", {
        "request": request, "plan": None, "fields": bulk.FIELDS,
        "person_column": bulk.PERSON_COLUMN,
        "projects": session.scalars(
            select(Project).order_by(Project.code)).all(),
    })


@app.post("/export/update", response_class=HTMLResponse)
async def export_update_preview(request: Request,
                                session: Session = Depends(get_session)):
    """Read an edited export and say what it would change. Writes nothing."""
    from openpyxl import load_workbook

    form = await request.form()
    upload = form.get("workbook")
    if not getattr(upload, "filename", ""):
        raise HTTPException(400, "Choose the edited export file.")
    try:
        workbook = load_workbook(io.BytesIO(await upload.read()),
                                 read_only=True, data_only=True)
    except Exception as exc:                        # noqa: BLE001
        raise HTTPException(
            400, f"That file could not be read as a spreadsheet: {exc}")

    plan = bulk.read_plan(workbook, session)
    return templates.TemplateResponse(request, "export.html", {
        "request": request, "plan": plan, "fields": bulk.FIELDS,
        "person_column": bulk.PERSON_COLUMN,
        "filename": upload.filename,
        "plan_json": json.dumps([c.__dict__ for c in plan.changes]),
    })


@app.post("/export/update/apply")
def export_update_apply(request: Request, plan_json: str = Form(...),
                        changed_by: str = Form(""), why: str = Form(""),
                        session: Session = Depends(get_session)):
    """Apply the plan that was shown -- not the file, which is not re-read."""
    try:
        rows = json.loads(plan_json)
    except ValueError:
        raise HTTPException(400, "The confirmation was malformed.")
    plan = bulk.Plan(changes=[bulk.Change(**row) for row in rows])
    if not plan.changes:
        return redirect(request, "/export")

    revisions.attribute(
        session, changed_by,
        why or f"bulk update from an edited export "
               f"({len(plan.changes)} field(s))")
    touched = bulk.apply_plan(plan, session)
    session.commit()
    return redirect(request, f"/export?updated={touched}")


@app.get("/export.xlsx")
def export_xlsx(project: str = "", session: Session = Depends(get_session)):
    """Everything, as one workbook, or one project of it.

    `project` is a project id; anything else, including a project that
    has since been deleted, exports the whole database rather than an
    empty workbook -- a silently empty export is the worse failure.
    """
    from openpyxl import Workbook

    chosen = None
    if project.strip().isdigit():
        chosen = session.get(Project, int(project))

    wb = Workbook()
    export.build(session, wb, chosen.id if chosen else None)
    buf = io.BytesIO()
    wb.save(buf)
    name = (f"constructdb_{chosen.code}_export.xlsx" if chosen
            else "constructdb_export.xlsx")
    return Response(
        buf.getvalue(),
        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        headers={"Content-Disposition": f'attachment; filename="{name}"'},
    )


@app.get("/designs/{design_id}", response_class=HTMLResponse)
def design_detail(request: Request, design_id: int,
                  session: Session = Depends(get_session)):
    design = session.get(Design, design_id)
    if design is None:
        raise HTTPException(404, "No such design.")
    return templates.TemplateResponse(request, "design_detail.html", {
        "request": request, "d": design,
    })

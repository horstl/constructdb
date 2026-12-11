"""Database session management."""

from __future__ import annotations

import logging
from collections.abc import Iterator

from sqlalchemy import create_engine, event, inspect, text
from sqlalchemy.orm import Session, sessionmaker

logger = logging.getLogger(__name__)

from .config import DATABASE_URL
from .models import Base

connect_args = {"check_same_thread": False} if DATABASE_URL.startswith("sqlite") else {}
engine = create_engine(DATABASE_URL, connect_args=connect_args, future=True)

if DATABASE_URL.startswith("sqlite"):
    @event.listens_for(engine, "connect")
    def _sqlite_pragmas(dbapi_connection, _record):
        cursor = dbapi_connection.cursor()
        # WAL keeps readers from blocking the single writer, which is all a
        # group of this size needs.
        cursor.execute("PRAGMA journal_mode=WAL")
        cursor.execute("PRAGMA foreign_keys=ON")
        cursor.execute("PRAGMA synchronous=NORMAL")
        cursor.close()

SessionLocal = sessionmaker(bind=engine, autoflush=False, expire_on_commit=False,
                            class_=Session)


def _default_clause(column) -> str:
    """A DEFAULT for a backfilled column, where the model gives one.

    Only plain scalars are used. A callable default (``default=dict`` on a
    JSON column, ``datetime.utcnow`` on a timestamp) stays a Python-side
    default: the existing rows get NULL, which every reader of those
    columns already copes with, because a row written before the column
    existed has no value to give it anyway.
    """
    default = column.default
    if default is None or not getattr(default, "is_scalar", False):
        return ""
    value = default.arg
    if isinstance(value, bool):
        return f" DEFAULT {int(value)}"
    if isinstance(value, (int, float)):
        return f" DEFAULT {value}"
    if isinstance(value, str):
        escaped = value.replace("'", "''")
        return f" DEFAULT '{escaped}'"
    return ""


def _add_missing_columns() -> None:
    """Add columns that a database created by an earlier version lacks.

    create_all() creates missing tables but never alters an existing one,
    so a column added to a model after deployment would be missing from
    the live database and every query against it would fail.

    What is missing is worked out from the models themselves rather than
    from a hand-written list. The list was the obvious way to do it and it
    was wrong: it was keyed by table name, one key read "structures" where
    the table is "structure_files", and a key that matches no table is
    skipped in silence — so that column was never added and every page
    that touched a structure returned a 500 on the live database while
    every test passed, because a fresh database gets its columns from
    create_all. Deriving the list means a column added to a model is
    migrated by having been added, with nothing to keep in step.
    """
    inspector = inspect(engine)
    existing_tables = set(inspector.get_table_names())

    with engine.begin() as conn:
        for name, table in Base.metadata.tables.items():
            if name not in existing_tables:
                continue  # create_all will have made it with every column
            have = {c["name"] for c in inspector.get_columns(name)}
            for column in table.columns:
                if column.name in have:
                    continue
                type_sql = column.type.compile(engine.dialect)
                # NOT NULL is dropped: SQLite refuses to add a NOT NULL
                # column to a table that already has rows unless it has a
                # constant default, and the rows predate the column.
                ddl = f"{column.name} {type_sql}{_default_clause(column)}"
                try:
                    conn.execute(
                        text(f"ALTER TABLE {name} ADD COLUMN {ddl}"))
                except Exception:  # noqa: BLE001
                    # One column that cannot be added must not stop the
                    # application from starting; the log says which.
                    logger.exception("could not add column %s.%s",
                                     name, column.name)
                else:
                    logger.info("added column %s.%s", name, column.name)

        # indexes; IF NOT EXISTS makes these idempotent
        if "constructs" in existing_tables:
            conn.execute(text(
                "CREATE INDEX IF NOT EXISTS ix_constructs_deleted_at "
                "ON constructs (deleted_at)"
            ))
            conn.execute(text(
                "CREATE INDEX IF NOT EXISTS ix_constructs_box "
                "ON constructs (box)"
            ))


def init_db() -> None:
    Base.metadata.create_all(engine)
    _add_missing_columns()


def get_session() -> Iterator[Session]:
    session = SessionLocal()
    try:
        yield session
        session.commit()
    except Exception:
        session.rollback()
        raise
    finally:
        session.close()

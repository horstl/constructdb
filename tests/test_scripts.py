"""The command-line scripts, and the trap they used to fall into.

A script run by hand does not inherit the systemd unit's environment. The
default then points at `<repo>/data/constructdb.sqlite3`, which does not
exist, so the application creates it — empty — and the script reports
that there is nothing to do. For `recompute_properties.py` that looks
like a clean no-op on a database it never opened; for `purge_trash.py`,
which deletes things, it is worse.

So these check the two things that make that impossible: the scripts
resolve the database before importing anything that would create one,
and the rule they resolve it with is the same rule the application uses.
"""

import os
import subprocess
import textwrap
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

SCRIPTS = ["recompute_properties.py", "recheck_reads.py", "purge_trash.py"]
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def run(script, *args, env=None):
    done = subprocess.run([sys.executable, str(ROOT / "scripts" / script),
                           *args],
                          env={**os.environ, **(env or {})},
                          capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def main() -> int:
    print("the two ways of finding the database agree:")
    tmp = tempfile.mkdtemp(prefix="constructdb-scripts-")
    os.environ["CONSTRUCTDB_DATA"] = tmp
    os.environ.pop("CONSTRUCTDB_DATABASE_URL", None)

    import _target                                  # noqa: E402

    _, path = _target._database_path()
    from app import config                          # noqa: E402
    check("the same file",
          str(path) == config.DATABASE_URL[len("sqlite:///"):],
          f"{path} vs {config.DATABASE_URL}")

    os.environ["CONSTRUCTDB_DATABASE_URL"] = "postgresql://host/db"
    url, path = _target._database_path()
    check("a backend that is not SQLite is left alone",
          path is None and url.startswith("postgresql"))
    os.environ.pop("CONSTRUCTDB_DATABASE_URL")

    print("a database that is not there:")
    missing = Path(tmp) / "not-here"
    for script in SCRIPTS:
        code, out = run(script, "--dry-run", "--data-dir", str(missing))
        check(f"{script} stops", code == 2, f"exit {code}")
        check(f"{script} says where it looked",
              str(missing / "constructdb.sqlite3") in out, out[:120])
        check(f"{script} says how to point it at the real one",
              "--data-dir /var/lib/constructdb" in out
              and "CONSTRUCTDB_DATA" in out)
    check("and no directory was created for it",
          not missing.exists(),
          "importing app.config would have made one, so the check has to "
          "happen before the import")

    print("a database that is there:")
    real = Path(tmp) / "real"
    real.mkdir()
    env = {"CONSTRUCTDB_DATA": str(real)}
    # make one the way the application would
    import importlib

    os.environ["CONSTRUCTDB_DATA"] = str(real)
    for name in [m for m in list(sys.modules) if m.startswith("app")]:
        del sys.modules[name]
    db = importlib.import_module("app.db")
    db.init_db()
    db.engine.dispose()

    for script in SCRIPTS:
        code, out = run(script, "--dry-run", env=env)
        check(f"{script} runs", code == 0, out[:200])
        check(f"{script} names the database it opened",
              f"database: {real / 'constructdb.sqlite3'}" in out, out[:200])

    print("--quiet:")
    # the purge runs from cron and must say nothing when there is nothing
    # to say; the recompute is run by hand and keeps its summary, and
    # above all keeps the line naming the database it touched
    code, out = run("purge_trash.py", "--dry-run", "--quiet", env=env)
    check("purge_trash.py prints nothing at all", out == "",
          repr(out[:120]))
    check("and exits cleanly", code == 0)
    code, out = run("recompute_properties.py", "--dry-run", "--quiet",
                    env=env)
    check("recompute_properties.py still names the database",
          "database:" in out, repr(out[:80]))
    check("and still reports the summary", "0 changed" in out)

    print("--data-dir and the environment variable do the same thing:")
    code, by_flag = run("recompute_properties.py", "--dry-run",
                        "--data-dir", str(real))
    code2, by_env = run("recompute_properties.py", "--dry-run", env=env)
    check("same output", by_flag == by_env and code == code2 == 0)

    print("a script that cannot write says so before doing any work:")
    # SQLite reports a read-only database at the first write, which for a
    # script that reads everything and changes it at the end is after all
    # the work, as a traceback, with nothing written. The check runs
    # before that. It is exercised here with os.access patched, because
    # the tests may well be running as root, and root is allowed to write
    # to a file whose permission bits forbid it.
    probe = textwrap.dedent("""
        import os, sys
        sys.path.insert(0, %r)
        import _target
        deny = set(sys.argv[2].split("|"))
        real = os.access
        os.access = lambda p, m: False if str(p) in deny else real(p, m)
        _target.resolve(sys.argv[1], writing=True)
        print("resolved")
    """) % str(ROOT / "scripts")
    probe_path = Path(tmp) / "probe.py"
    probe_path.write_text(probe)
    db = real / "constructdb.sqlite3"
    for label, deny in [("the database file", str(db)),
                        ("the directory", str(real)),
                        ("both", f"{db}|{real}")]:
        out = subprocess.run([sys.executable, str(probe_path), str(real), deny],
                             capture_output=True, text=True)
        check(f"refuses when {label} is not writable",
              out.returncode == 2, f"exit {out.returncode}")
        check(f"  and says nothing was changed ({label})",
              "Nothing has been changed" in out.stderr,
              out.stderr.strip().splitlines()[:1])
        check(f"  and names the user to run it as ({label})",
              "sudo -u" in out.stderr)
    out = subprocess.run([sys.executable, str(probe_path), str(real), "none"],
                         capture_output=True, text=True)
    check("and allows it when everything is writable",
          out.returncode == 0 and "resolved" in out.stdout,
          out.stderr[-80:])

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all script tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

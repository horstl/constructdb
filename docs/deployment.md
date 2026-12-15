# Deployment

Installing ConstructDB on a server, putting it behind a reverse proxy, backups, and keeping it up to date.

## Install

On the server, as root:

```bash
adduser --system --group --home /opt/constructdb constructdb
mkdir -p /var/lib/constructdb /etc/constructdb
chown constructdb:constructdb /var/lib/constructdb

git clone https://github.com/horstl/constructdb.git /opt/constructdb
cd /opt/constructdb
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
chown -R constructdb:constructdb /opt/constructdb
```

Clone it rather than copying a snapshot in: that is what makes
`git pull` an upgrade path later, and what lets you tag and roll back a
bad one. The checkout holds code only — the database lives in
`/var/lib/constructdb` and the password in `/etc/constructdb`, neither
of which git touches.

`chown` last, and to the service user: `git pull` writes into
`.git/`, so if root owns the checkout the pull leaves root-owned files
behind and the next one fails. Run later pulls as
`sudo -u constructdb git pull`.

The service user's home is the checkout, so anything it accumulates
(`.gitconfig`, `.cache/`) appears in the working tree. Those names are
in `.gitignore` already. If you need a git setting for that user, use
`git config --system` rather than `--global`, which would write
`/opt/constructdb/.gitconfig`.

Run that `pip install -r requirements.txt` again after every upgrade,
before restarting the service. It is the one step that catches a new
dependency; without it the service restart-loops on an import error and
Apache answers 503.

Create `/etc/constructdb/constructdb.env`, readable only by root:

```bash
CONSTRUCTDB_PASSWORD=<the shared group password>
CONSTRUCTDB_SECRET_KEY=<output of: openssl rand -hex 32>
CONSTRUCTDB_SITE_NAME=ConstructDB
# optional: a second password that can read everything and write
# nothing. It must differ from the one above, and the service refuses
# to start if it does not. Leave it out and there is only one role.
CONSTRUCTDB_VIEWER_PASSWORD=<the viewing password>
```

```bash
chmod 600 /etc/constructdb/constructdb.env
cp deploy/constructdb.service /etc/systemd/system/
systemctl daemon-reload && systemctl enable --now constructdb
```

The service listens on `127.0.0.1:8077` only, so the reverse proxy is the
single way in. That is what makes any restriction configured there
effective.

Check which web server you actually run before picking a config:

```bash
sudo ss -ltnp '( sport = :80 or sport = :443 )'
```

**Apache** (`apache2` on Debian/Ubuntu, `httpd` on RHEL-family):

```bash
a2enmod proxy proxy_http headers ssl
cp deploy/apache-constructdb.conf /etc/apache2/sites-available/constructdb.conf
# edit the Require ip lines to your real ranges first
a2ensite constructdb && apache2ctl configtest && systemctl reload apache2
```

**nginx:** use `deploy/nginx-constructdb.conf` instead, editing the `allow`
lines.

Either way the config denies everything first and then allows your ranges,
so a mistake in those lines locks people out rather than letting strangers
in. Both files also carry a warning about `X-Forwarded-For`: if the server
sits behind another proxy, the address the web server sees is that proxy's,
and the IP restriction admits everyone until you configure the real client
address from a trusted upstream.

### Serving it under a path instead of its own hostname

To put it at `https://your.host/constructdb/` on a vhost that already
serves something else, paste the block from
`deploy/apache-constructdb-subpath.conf` inside that existing
`<VirtualHost>` and add `--root-path /constructdb` to the `ExecStart` line
in the systemd unit. Do **not** install
`deploy/apache-constructdb.conf` as well: a second vhost with the same
`ServerName` is ignored by Apache, with only a warning in the log.
The block above is the whole of it. Drop it inside the existing
`<VirtualHost>` of the site that already serves your wiki, above any
catch-all `<Location />`, and leave the rest of that vhost alone.

The prefix must be identical in both places. The app cannot discover it on
its own, so a mismatch renders every page with broken links — a confusing
failure, because the pages themselves look fine.

`tests/test_subpath.py` drives the app with the prefix set and asserts that
no link, form action or redirect escapes it.

That subpath config sets `Require all granted`, so unlike the standalone
vhost it adds no restriction of its own: the application's shared password
is then the only barrier, plus whatever the network does. Worth checking
from outside the institute network whether the host answers at all, and
picking the password accordingly.

Set up the nightly backup:

```bash
install -m 755 deploy/backup.sh /usr/local/bin/constructdb-backup
echo '17 3 * * * root /usr/local/bin/constructdb-backup' > /etc/cron.d/constructdb
```

That one copies the database only, onto the same disk, which covers the
mistake you notice the same week. For the weekly copy onto other
hardware, including everything anybody uploaded, see
[backups beyond the nightly one](#backups-beyond-the-nightly-one).

And the monthly trash purge:

```bash
cat > /etc/cron.d/constructdb-purge <<'EOF'
5 4 1 * * constructdb /opt/constructdb/.venv/bin/python /opt/constructdb/scripts/purge_trash.py --quiet
EOF
```

Nothing is deleted for good until that job runs, so until then every
deletion can still be undone.

Run it locally first to try it out:

```bash
CONSTRUCTDB_PASSWORD=test .venv/bin/uvicorn app.main:app --reload --port 8077
```

### Updating

```bash
cd /opt/constructdb
sudo -u constructdb git pull
sudo .venv/bin/pip install -r requirements.txt   # catches new dependencies
sudo systemctl restart constructdb
sudo systemctl status constructdb --no-pager
```

Two things that bite:

- The service user must own the checkout, or `git pull` writes files
  root owns and the next one fails — hence the `chown` at the end of the
  install above.
- `.venv/` sits inside `/opt/constructdb` and is ignored, so it survives
  a pull untouched. That is why the `pip install` is a separate step and
  not optional: a pull that brings a new import without it leaves the
  service restart-looping and Apache answering 503.

Tag what you deploy, so a bad upgrade has something to go back to:

```bash
git tag -a v2026-12-09 -m "silent mutations, replace plasmid, paper box"
git push --tags
```

and to go back:

```bash
sudo -u constructdb git checkout v2026-12-05
sudo systemctl restart constructdb
```

That rolls back the code alone. The database is not in git and is not
touched. Going back a version is survivable because the schema only ever
gains columns, and a column added to a table that already has rows is
added without NOT NULL (SQLite will not do otherwise) — so the older
application writes rows that leave the newer column empty rather than
failing on it. What it cannot do is read data only the newer version
knew how to write. Treat a rollback as a way to get the service
answering again, not as something to sit on.

Restoring a database from the backup is a separate and much rarer
operation, and the one case where the two have to move together: a
database restored from before a schema change, opened by the current
code, is migrated forward on the next start.

### After updating: bringing old records forward

Nothing stored is recomputed on its own: a construct
keeps the numbers it was given when it was entered, which is the right
default — numbers already written into a thesis should not change under
you — but it means a change to how a protein is derived reaches only the
constructs entered afterwards.

`scripts/recompute_properties.py` is the other half of that. It derives
the translation, the processing chain, the mature protein and then the
properties again, for every construct or for the ones you name, and
prints what changed. It derives the sequences rather than only
recomputing numbers from the stored ones, because recomputing the
properties of a sequence that is itself out of date gives you new numbers
for the wrong protein. `--dry-run` reports and writes nothing.

```bash
cd /opt/constructdb
.venv/bin/python scripts/recompute_properties.py --data-dir /var/lib/constructdb --dry-run
sudo -u constructdb .venv/bin/python scripts/recompute_properties.py \
    --data-dir /var/lib/constructdb
```

Changing a sequence from inside the application re-judges that
construct's reads on the spot — correcting an insert or replacing an
uploaded plasmid both do it — so this script is for the other case: a
change to the judging rules rather than to the data.

`scripts/recheck_reads.py` does the same for sequencing. A read is
judged once, when it is uploaded, and the verdict is stored, so a change
to the judging rules — a new quality rule, a new kind of difference, a
change to what counts as a mismatch — reaches only reads uploaded
afterwards. This runs the current rules over the stored `.ab1` files
again. It re-derives each verdict from the trace rather than
recomputing it from the stored report, for the same reason as above: the
stored report is the old version's opinion. It prints every read and
verdict that moved.

```bash
.venv/bin/python scripts/recheck_reads.py --data-dir /var/lib/constructdb --dry-run
sudo -u constructdb .venv/bin/python scripts/recheck_reads.py \
    --data-dir /var/lib/constructdb
```

A read whose `.ab1` has gone from disk is reported and left alone rather
than reset, since an empty verdict would be worse than a stale one. Both
scripts take the same arguments: identifiers to limit them, `--dry-run`,
`--include-deleted`, `--quiet`, `--data-dir`.

**`--data-dir` matters.** Run by hand, a script does not inherit the
systemd unit's environment, so it looks for the database beside itself
rather than in `/var/lib/constructdb` — and the application would create
an empty one there and report, cheerfully, that there are no constructs.
Every script now prints the database it opened on its first line, and
stops with instructions rather than inventing one. `--data-dir` and
`CONSTRUCTDB_DATA` do the same thing; `systemctl show constructdb -p
Environment` says which directory the service uses.

Run it as the service user, not as root. Writing as root leaves
root-owned `-wal` and `-shm` files next to the database and the service
then cannot write to it; the script refuses rather than letting that
happen, though `--dry-run` as root is fine since it writes nothing. The
same applies to `purge_trash.py`, where the empty-database trap would
have been worse.

It leaves identifiers, names, comments, the change history, the trash,
reads, structures and expression records alone, and it is safe to run
twice: the second run reports nothing changed.

Saved versions start empty after an upgrade, since nothing was recorded
before there was anywhere to record it. Each construct gets its first
version the next time it is saved, and from then on the history is
complete.

The schema catches up by itself on start: every
column a model declares is compared against the live table and anything
missing is added, so a database from the first deployment keeps working
without a migration framework and without being recreated. There is no
down-migration, so take a copy of the database file first — the backup
script in `deploy/` does nothing else.

The list of columns used to be written out by hand in `app/db.py`, which
failed exactly once in the way hand-written lists do: it was keyed by
table name and one key said `structures` where the table is
`structure_files`. A key matching no table is skipped in silence, so the
column was never added, every page touching a structure returned a 500 on
the server, and every test passed, because a test database is created
whole by `create_all()` and never migrated at all.
`tests/test_migration.py` now builds a database with columns removed and
opens it, which is the only test here that exercises the path a running
installation actually takes.

Reads judged before coverage was counted from base calls keep the
figures they were given: their stored reports have no record of where
the trace was Q20 or better, and guessing would be worse than leaving
them. `scripts/recheck_reads.py` re-reads the stored `.ab1` files and
puts them on the current basis. Expect some coverage percentages to fall
when you do — a weak read that aligned over 287 bases may only have had
usable calls at 196 of them, and the old number counted the span.


If any vector uses the SUMO protease step, run `fix_sumo_recipe.py`
before `recompute_properties.py`. The old preset matched a bare `GG` and
took the *last* copy, which in an insert carrying a GS linker is inside
the protein rather than at the end of the SUMO domain. The mature
protein was then a short C-terminal remnant, and the mass, extinction
coefficient and A280 shown for the construct were all computed from it.
The script rewrites only recipes that hold exactly the old definition:

    .venv/bin/python scripts/fix_sumo_recipe.py --dry-run
    .venv/bin/python scripts/fix_sumo_recipe.py
    .venv/bin/python scripts/recompute_properties.py --dry-run


## Two passwords: viewing and editing

`CONSTRUCTDB_PASSWORD` is the editing password and the one the lab has
always used. Setting `CONSTRUCTDB_VIEWER_PASSWORD` as well adds a second
one that can read everything and change nothing: give that one to a
student on a rotation, a collaborator, or a screen in the lab. Leave it
unset and nothing changes. The two must differ, and the application
refuses to start if they are the same rather than letting one of them
silently decide the role.

The password decides which it is — there is nothing to choose at the
login box. A viewer gets a *viewing only* badge in the top bar, and the
buttons that write are not drawn for them.

The gate is not the hidden buttons. Everything that changes anything
here is a POST, so one check in the middleware refuses every non-GET
request from a viewer, and a route added next year is covered without
anybody remembering to cover it. `tests/test_roles.py` goes at the URLs
the hidden buttons would have posted to, directly, and checks each one
comes back 403 and that nothing took effect.

It is still a shared password, not a login: the application knows the
role, not the person. Who did what is still what the people list and the
*your name* fields are for.

## Backups beyond the nightly one

`deploy/backup.sh`, installed above, runs nightly and copies the SQLite
file to `/var/backups/constructdb` on the same machine. That is the
cheap tier, and it has two limits worth being explicit about: it is on
the same disk as the thing it is backing up, and it copies the database
*only*. The uploaded structure models in `data/structures`, the `.ab1`
traces in `data/reads` and the GenBank files the purge script leaves in
`data/purged` are not in the database, so a restore from a nightly
backup alone comes back with every record intact and every file behind
it gone.

Covering that properly — a weekly copy onto separate hardware, with the
files included — is a server administration job rather than a
ConstructDB one, and it lives in its own bundle: **ago-server-admin**,
which also holds the mail, RAID and disk monitoring for this machine.
Its `README.md` and `CHECKLIST.md` cover installing it. ConstructDB does
not depend on it; it is the other way round.

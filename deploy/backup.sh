#!/usr/bin/env bash
# Nightly backup of the ConstructDB SQLite database.
#
# Uses the sqlite3 .backup command rather than copying the file, because
# the database is in WAL mode and a plain copy taken mid-write is not
# guaranteed to be consistent.
#
# Install with:
#   sudo cp backup.sh /usr/local/bin/constructdb-backup
#   sudo chmod +x /usr/local/bin/constructdb-backup
#   sudo crontab -e      ->  17 3 * * *  /usr/local/bin/constructdb-backup

set -euo pipefail

DB="${CONSTRUCTDB_DB:-/var/lib/constructdb/constructdb.sqlite3}"
DEST="${CONSTRUCTDB_BACKUP_DIR:-/var/backups/constructdb}"
KEEP_DAYS="${CONSTRUCTDB_BACKUP_KEEP_DAYS:-60}"

mkdir -p "$DEST"
stamp="$(date +%Y-%m-%d_%H%M)"
out="$DEST/constructdb_$stamp.sqlite3"

sqlite3 "$DB" ".backup '$out'"
gzip -9 "$out"

# Keep the most recent backups only.
find "$DEST" -name 'constructdb_*.sqlite3.gz' -mtime "+$KEEP_DAYS" -delete

echo "Backup written: $out.gz"

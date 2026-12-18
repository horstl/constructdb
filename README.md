# ConstructDB

A self-hosted database and web interface for cloning constructs. You paste
the sequence you ordered, pick the vectors it goes into, and get back an
assembled plasmid, an annotated GenBank file, the protein that will be
expressed, and its properties before and after tag cleavage.

Built for a group server with no Docker: Python, SQLite, systemd, and a
reverse proxy restricted to the institute IP range.

MIT-licensed, so any lab can run it, change it and keep the changes. It
was written for one group's way of working and makes assumptions to
match — identifiers like `PET-0001`, one shared password rather than
accounts, two fragments per assembly. Those are under **Known limits**
below, and most of them are small to change.

## What it does


- Simulates **Golden Gate** (BsaI, BsmBI/Esp3I, BbsI/BpiI, SapI, PaqCI and
  others) and **Gibson** assembly, into a circular vector
- Takes constructs two ways: an insert assembled into a vector here, or a
  finished plasmid uploaded whole, both ending up with the same record
- Allocates identifiers per project: `PET-0001`, four digits, never reused,
  with a note of who is working on the project
- Marks each construct as a **designed** or a **native** protein, on the
  construct and in both overview lists
- **Enters a whole synthesis order** from the vendor's own file (GenScript,
  Twist, FASTA), with a dry run of every sequence before anything is
  written
- **Assembles two genes into one plasmid in one pot**, from a vector with
  two Golden Gate sites, and keeps both proteins on the construct
- Records which freezer box the material is in, shown as a column in the
  construct list and searchable from the same box
- Links publications by DOI, however the DOI was pasted
- **Verifies constructs from Sanger reads**: upload .ab1 files and each is
  trimmed, aligned to the plasmid on both strands and compared base by
  base, with a four-state verdict shown as a badge and a zoomable trace
  viewer showing the chromatogram against the expected sequence
- **Draws the plasmid map** in the page, circular or linear, from the same
  annotated GenBank the download gives you
- Derives the expressed protein by translating the ORF, then applies the
  vector's **processing recipe** (signal peptidase, Kex2, Ste13, TEV, SUMO
  protease, whatever that vector does) to get the mature protein
- Computes, for the fusion and for the mature protein: length, average and
  monoisotopic mass, **pI under four pKa sets**, extinction coefficient at
  280 nm reduced and with cystines, A280 of a 1 mg/mL solution, net charge,
  GRAVY, instability index, aromaticity, full amino acid composition
- **Links constructs that encode the same protein automatically**, across
  vectors and across cloning methods, plus a manual link for variants
- Exports annotated GenBank with the vector's own features carried over,
  FASTA, and an Excel workbook of everything — or of one project, for
  handing a collaborator exactly their part of it
- **Takes an edited export back**: fill a column in for twenty
  constructs, or type a plate's worth of expression runs, and upload the
  workbook again; every change is shown and confirmed before anything is
  written, and nothing is ever created or deleted that shouldn't be
- Records expression results in a structured table, not free text,
  with solubility as 0, 0.5 or 1 so the column can be sorted and
  averaged across a project
- **Takes structure models**, checks that the modelled sequence really is
  this construct's protein, and shows it in the page: cartoon for the
  chain, small spheres and thin sticks for ligands and ions, thin sticks
  for the residues lining them
- **Scores aggregation propensity** on a model (SAP) and draws the
  exposed hydrophobic patches on the structure
- **Keeps a list of the people in the group**, so projects and constructs
  carry a name that can be filtered and followed rather than typed
- **Finds proteins similar to a given one** by local alignment with
  BLOSUM62, ranked by identity with an E-value, with the alignment
  printed — for the variants that an exact match cannot find
- **Keeps every save as a version that can be read and put back**, for
  six months, showing what each change moved
- **Has a viewing password as well as an editing one**, so a visitor or
  a student on rotation can read everything and change nothing
- **Deleting is reversible**: a deleted construct goes to a trash page and
  stays there until the purge job removes it, no sooner than
  180 days (six months) after deletion

## What it looks like

A construct's own page. Everything below the name is derived from the
insert and the vector — the plasmid, the protein, the numbers:

![A construct page: identifier, protein properties for the fusion and the mature protein side by side](docs/images/construct.png)

The map on the same page, drawn from the annotated GenBank the download
button gives you. The vector's own features — promoter, operator, tags,
resistance marker, origin — are carried into the assembled plasmid's
coordinates, and the insert, the expressed protein and the mature
protein after TEV cleavage are added on top:

![A circular plasmid map with the T7 promoter, lac operator, RBS, TEV site, insert, AmpR and ori labelled](docs/images/map.png)

The construct list, filterable by project, vector, person, box and
verification status:

![The construct list: five constructs with their proteins, sizes, boxes, owners and verification badges](docs/images/constructs.png)

These are real screenshots of the demo data in **[demo/](demo/)** — a
synthetic vector and five public proteins — which loads into an empty
database in one command and is a reasonable way to look around before
putting anything of your own in:

```bash
.venv/bin/python scripts/load_demo.py --data-dir /tmp/constructdb-demo
CONSTRUCTDB_DATA=/tmp/constructdb-demo .venv/bin/uvicorn app.main:app --port 8000
```

## What it deliberately refuses to do


The engine raises rather than guessing when an assembly is ambiguous or
impossible: mismatched overhangs, an undomesticated internal Type IIS site,
homology arms that match the vector in two places, an ORF anchor that is
not unique. A silently wrong plasmid map is worse than an error message.

It also checks that the stop codon lands where the vector expects it. This
is what catches a frameshifted junction; translating alone would not
notice, it would just return a shorter protein.

Statements of fact about an assembly, such as how long the Gibson homology
arms were or how much vector sequence an insertion replaces, are shown as
notes and do not affect a construct's status. Only things that might be
mistakes mark it as a warning. A status that every Gibson construct
tripped would tell nobody anything.

## Install

Python 3.11 or newer, and nothing else to install first — no Docker, no
database server, no node.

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

Set a password and a session key in `/etc/constructdb/constructdb.env`,
install the systemd unit and a reverse-proxy config from `deploy/`, and
start it. The full walk-through, including the subpath setup and
backups, is in **[docs/deployment.md](docs/deployment.md)**.

To try it without any of that:

```bash
git clone https://github.com/horstl/constructdb.git && cd constructdb
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
CONSTRUCTDB_PASSWORD=test .venv/bin/uvicorn app.main:app --port 8077
```

Then open `http://127.0.0.1:8077/` and log in with `test`.

## Getting started

1. Add a project. Its code becomes the prefix of every identifier it
   issues, so `pet` gives `PET-0001`.
2. Add a vector. This is the only fiddly part and it is done once per
   vector — see **[docs/vectors.md](docs/vectors.md)**.
3. Enter a construct: paste the insert, pick the vector, and everything
   else is derived. See
   **[docs/entering-constructs.md](docs/entering-constructs.md)**.

## Documentation

| | |
| --- | --- |
| [docs/deployment.md](docs/deployment.md) | install, reverse proxy, the two passwords, backups, upgrading |
| [docs/vectors.md](docs/vectors.md) | setting a vector up, anchors, importing an existing collection |
| [docs/entering-constructs.md](docs/entering-constructs.md) | the two ways in, cleavage steps, reading frames, corrections, plasmid maps |
| [docs/sequencing.md](docs/sequencing.md) | Sanger `.ab1` verification and what each verdict means |
| [docs/structures.md](docs/structures.md) | structure upload, the sequence check, SAP and pKa |
| [docs/working-with-records.md](docs/working-with-records.md) | people, boxes, publications, versions, deletion, search, export |
| [docs/internals.md](docs/internals.md) | code layout, how the tests are built, the pI values |
| [demo/README.md](demo/README.md) | the demo vector and inserts, and where they come from |

## Tests

```bash
for t in tests/test_*.py; do .venv/bin/python "$t" || break; done
```

Twenty-three suites, no test framework — each file runs on its own and
prints what it checked. A few of them need real plasmids and order files
that are not in this repository; those skip with a line saying so, and
everything else runs. See `tests/lab_fixtures.py` and
[docs/internals.md](docs/internals.md).

## Known limits


- Golden Gate takes any number of fragments: several joined to each
  other to build one cassette, several cassettes in one pot, or both.
  Gibson takes any number of fragments at one insertion site, but only
  one site, because nothing in a homology reaction tells two insertion
  points apart. Every arrangement has to come out unique or the assembly
  is refused.
- No primer design and no codon optimisation.
- Nanopore reads are not read; Sanger `.ab1` is.
- The eLabFTW and Benchling connections are link fields, not API
  integrations. Both sit on every construct, next to each other: the
  notebook entry and the sequence record are the two places the wet-lab
  side of a construct lives, and a link that is pasted once is worth more
  than an integration nobody maintains.
- Vectors and projects cannot be deleted, only vectors retired. A
  construct must always point at the vector it was built in.
- One shared password and no per-user audit trail, by choice. The trash
  and the change history record who, but only because the forms ask. If
  you later need to know who changed what for certain, that is a schema
  change, not a bolt-on.

## How this was written

The code was written by Claude (Anthropic), model **Claude Opus 5**,
working from the requirements, the lab's real plasmids and order files,
and the corrections of Horst Lechner, who specified what it had to do,
tested it against actual constructs, and runs it. Design decisions —
what the identifiers look like, deriving everything from the sequence
rather than asking anyone to type it, refusing an ambiguous assembly
instead of picking one — came out of that back and forth.

This is said plainly because it bears on how you should read the code.
Two things follow:

- The tests are the assurance, not an author's reputation. There are
  twenty-four suites, no framework, and each one prints what it checked.
  Where a result could be computed two ways, they compare against the
  other way rather than against a stored answer: a multi-fragment
  assembly is checked by reproducing the plasmid the single-insert
  fixture gives, Sanger verdicts against an independently built trace,
  order parsing against a second reading of the same file. Run them.
- For anything where being wrong matters — a protein you are about to
  express, a sequence you are about to order — check the output against
  a tool you already trust the first few times. That is sound advice for
  any new software and more so here.

Bugs, and the reasoning behind a piece of code, are in the comments and
in [docs/internals.md](docs/internals.md).

## Licence

MIT; see [LICENSE](LICENSE). The copyright is Horst Lechner's: Claude is
a tool, and the person who directed the work and is answerable for it
holds the rights, which is also why `CITATION.cff` names him and not a
model. The two vendored JavaScript libraries keep their own licences —
see [THIRD-PARTY.md](THIRD-PARTY.md). If it was useful in your work,
[CITATION.cff](CITATION.cff) says how to cite it.

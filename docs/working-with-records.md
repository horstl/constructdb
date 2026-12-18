# Working with records

Everything around a construct once it exists: people, boxes, publications, versions, deletion, search and export.

## Deleting constructs

Deleting a construct moves it to the trash. The record, its sequences and
its expression entries all stay; it simply stops appearing in the
construct list, the search, the export and the same-protein links. The
trash page shows who deleted it, why, and how many days remain before it
may be purged. Restoring it recomputes everything against the current
vector definition, in case the vector changed meanwhile.

`scripts/purge_trash.py` is what actually removes anything, and only
entries deleted more than `CONSTRUCTDB_TRASH_DAYS` ago (default 180). It
also prunes saved versions past `CONSTRUCTDB_REVISION_DAYS`; pass
`--versions-only` to do that and leave the trash alone.
Run it from cron monthly, and with `--dry-run` first if you want to see
what it would take. Before removing a construct it writes an annotated
GenBank file to `data/purged/`, so even a purge leaves the sequence on
disk; keep that directory in your backups.

Every file field on the site is also a drop target: drop a `.pdb`, an
`.ab1` or a GenBank file onto it and it is picked up as if it had been
chosen through the dialog, several at once where the field takes several.
A file of the wrong kind is refused with a reason rather than silently
ignored, and dropping anywhere else on a page does nothing, instead of the
browser navigating away and losing what you had typed.

### Two genes in one plasmid

A vector can declare a **second Golden Gate site** with a different
enzyme — a BsaI cassette and a SapI cassette, say. Give such a vector two
inserts and both go in together, in one pot: the vector is digested with
both enzymes, and each fragment finds the site its own overhangs fit. The
product is one plasmid, one tube, one identifier, carrying two proteins.

The second site is declared on the vector's own form. It is not just an
enzyme: each cassette has its own leader, so it needs its own ORF anchors
and its own cleavage recipe. A His-SUMO-TEV cassette and a plain
untagged cassette on the same plasmid express two quite different
precursors.

On the construct, tabs under the headline switch between the proteins —
properties, processing, composition and sequences are per cassette, while
the plasmid, its map, its reads and its structures are shared. The tab is
kept in the URL, so a link can point at one of the two proteins. Without
JavaScript both cassettes are simply listed one after the other.

Everything downstream knows about both:

- the exported GenBank marks and names both reading frames and both
  mature peptides;
- a search matches a protein in either cassette;
- a construct is **confirmed** by sequencing only when *both* coding
  sequences have been read, and a difference is reported against the
  cassette it actually falls in, with that cassette's codon number — a
  codon number alone would point at the wrong protein;
- an uploaded structure is compared against every protein in the plasmid,
  so a model of the second gene is recognised rather than reported as a
  bad match for the first.

Leaving the second insert empty is fine and useful: only the enzymes of
the cassettes being filled go into the reaction, so the other site keeps
its stuffer. The engine refuses anything it cannot resolve — an insert
with an internal site of either enzyme, two inserts that compete for the
same site, or a vector cut the wrong number of times — rather than
guessing which product was meant.

### Entering a whole order

A batch of genes is ordered as one file and comes back as one file, so it
is entered from that file rather than pasted in one at a time. "Enter a
whole order", from the New construct page, reads:

| file | what it is |
|---|---|
| `.txt` | a GenScript order confirmation, as `Item >n` blocks |
| `.csv`, `.xlsx` | a Twist-style order, or any table with a name column and a sequence column |
| `.fa`, `.fasta`, `.seq` | anything else, exported as FASTA |

FASTA is read the way FASTA files actually arrive rather than the way the
format is written down. Blank lines are ignored wherever they are,
including between records, which is what most editors leave behind.
Lowercase and spaces inside a sequence are cleaned up. `;` comment lines
and anything typed above the first `>` are skipped, with a note saying so
— a file is not worth rejecting over a line of notes at the top when
every record below it is readable. A header with no sequence under it is
left out rather than entered as a 0 bp construct, and named in a warning
so it is clear which one went missing. A protein sequence is read but
flagged, not silently accepted as DNA.

**The assumption, which is stated on the form:** every sequence in the
file goes into the same project and the same vector. That is what an order
is in practice — one batch of designs for one campaign, headed for one
backbone. Picking more than one vector puts every sequence into every one
of them, which is how a batch cloned into both an expression and a
secretion backbone is entered in one go. Each sequence still gets its own
identifier and its own record, and the same insert in two backbones links
as one protein exactly as it does when entered by hand.

Nothing is written until the order has been looked over. The preview runs
the real assembly for every sequence against every chosen vector and shows
what it would produce or why it would fail, so an order with one truncated
or wrongly flanked sequence in it is caught before it becomes a row of
constructs flagged as errors. It also reports:

- a stated length that disagrees with the sequence carried, which is what
  a half-copied sequence looks like;
- a sequence that is not DNA, or carries an N;
- a name already used in that project;
- which Type IIS enzymes cut each fragment — two sites of the assembly
  enzyme are the flanks and expected, anything else matters the moment the
  construct goes through a second Golden Gate step.

Any row can be unticked and left out. Names are taken from the file, with
leading and trailing underscores removed, since vendors pad them and a
flanking underscore is never part of what the gene is called.

### A gene ordered with its own stop codon

The frame check compares where translation actually stops with where the
vector's end anchor says it should. That is what catches a frameshifted
junction. But there is a perfectly ordinary reason for the stop to come
early, and it is common: **the ordered gene includes its own stop codon**.
Translation then ends inside the insert, the vector's C-terminal tag is
never made, and the gap between the two stops is whatever the design
happens to make it — frequently not a multiple of three. Calling that a
frameshift is wrong, and alarming.

So the check is given the insert's span. A stop within the last 15 bases
of the insert is the stop the gene was ordered with, and is reported as a
note rather than a warning: the construct stays "ok" and says that the
cassette's C-terminal tag is not part of this protein. A stop well inside
the insert is still a warning, and now says how far from the 3' end it
is — the thing that distinguishes an intended stop from a frameshift —
alongside the frame arithmetic.

The distance is measured as a signed value, because the stop codon can
finish just *past* the end of the insert: a Gibson insert's span excludes
its homology arms, so the junction falls wherever it falls, and it is
quite common for two bases of the stop to be inside the insert and the
third outside. Taking that distance modulo the plasmid length turned a
one-base overhang into "5697 bp before its 3' end" on a 5698 bp plasmid.

### Saying which vector an uploaded plasmid sits in

A finished plasmid usually sits in a backbone the lab already has. The
upload form asks which, and the construct is then filed under that vector
— it reads "pET28-GG · uploaded as a finished plasmid", shows pET28-GG in
the construct list, and sits alongside everything assembled into the same
backbone. Leave it as "not one of our vectors" and it stays an anonymous
uploaded plasmid, as before.

The claim is checked rather than taken on trust, because a plasmid filed
under the wrong backbone is worse than one filed under none: short probes
from around the vector are looked for in the uploaded sequence, on both
strands and across the origin, so rotation and orientation do not matter.
A plasmid that really is that backbone matches nearly all of them — one
or two always miss, since the cassette is exactly the part that differs —
and the construct says so. One that is not matches almost none, and the
construct is flagged.

Naming the backbone also offers to take the cleavage steps from it, which
is almost always what is wanted for a plasmid built on it. The backbone
can be changed later under Expression cassette, and the change is
recorded in the construct's history.

### Which reading frame an uploaded plasmid uses

A plasmid uploaded whole has no vector anchor to go on, so the cassette is
chosen from the file. It is **not** chosen by length: on a real expression
plasmid the longest annotated CDS is lacI at 1083 bp, which starts with
GTG and carries no protease site, so picking the longest one produces two
warnings and the wrong protein. What marks the cassette is that the tags
live inside it — a 6xHis or a TEV site annotated *within* a CDS is that
CDS's purification handle, and nothing else on a plasmid looks like that.
So candidates are ranked by:

- a tag or protease feature annotated inside them (strongly preferred);
- a label that names a backbone gene — lacI, KanR, AmpR, rop, araC and
  the rest (strongly against);
- being a tag annotation themselves, or shorter than 30 residues
  (against);
- length, only as a tiebreak.

With no usable annotation at all the detected reading frames are ranked
the same way, from the translation: a frame containing HHHHHH, ENLYFQ or
another common tag motif is taken over a longer untagged one.

The construct says which annotation its frame came from. A construct whose
stored frame looks wrong — it produces warnings and some other candidate
now ranks higher — is told so, by name, with a pointer to the Expression
cassette panel. A rebuild never silently changes a frame somebody chose.

### Renumbering a construct

A construct that existed before the database was set up already has a
number written on its tube, and the identifier allocated to it on the way
in is the wrong one. "Change the identifier", at the foot of the construct
page, moves it onto a free number: give the whole identifier or just the
number, and the project's counter moves up so nothing allocated later can
collide with it. A number that is taken is refused, and that includes one
belonging to a construct in the trash, since it can be restored and the
number is on a tube either way. Uploads are filed under the construct's
row rather than its identifier, so its structures and reads come with it.
The change is recorded in the construct's history.

Each construct records whether its protein is **designed** — de novo,
scaffolded or engineered — or **native**. It is a tick box when the
construct is created or uploaded, it can be changed afterwards from
"Correct this construct" (the change is recorded in the history), and it
shows as a pill on the construct and as a column in the construct list and
the project's own list. A construct with neither set shows nothing
rather than claiming to be wild-type: not stated is not the same as
native.

A project carries whoever is working on it, alongside its name and
description. That field is free text rather than a list of users, because
the installation has one shared login and a campaign is often run by two
people; it shows in the project list, on the front page and at the head of
the project itself. Name, owner and description can all be changed at any
time from the project's own page. Its three-letter code can only be changed while the project has
issued no identifiers, because the code is part of every identifier it has
handed out and those are written on tubes; after that the field is
read-only and says why.

**An identifier is never reused.** The project counter only counts up, so
whether a construct is restored or purged, `PET-0007` can never come to
mean something different from what is written on the tube.

There is also a per-construct "remove permanently, now" on the trashed
record, which skips the retention period. It requires the identifier to be
typed back, and it is the only irreversible action in the application.

## Versions, and putting one back

Every save of a construct is kept as a version that can be read and
restored, for `CONSTRUCTDB_REVISION_DAYS` (default 180). **Versions** on
the construct page, under Change history, lists them newest first with
what each one changed; *Restore* shows what putting it back would change
before it does anything.

Three things are worth knowing about how it works.

**Only the inputs are stored.** A version holds what somebody chose —
the insert, the vector, the name, the comment, the box, the person, the
links, the publications, the ordered sequence, any second cassette, and
whether the construct is in the trash — and nothing the engine derives
from those. Restoring puts the inputs back and reassembles, so the
protein, the properties and the map are recomputed rather than copied.
That is the only way a restore can be trusted: a construct cannot come
back carrying a protein sequence that does not follow from its own
insert, because the protein was never in the snapshot to come back
wrong. `tests/test_revisions.py` checks exactly this, by comparing every
derived field against a copy taken beforehand.

**They are taken automatically.** A call in each route that writes would
be forgotten exactly once, in the route that later turned out to matter,
so `app/revisions.py` listens for a construct being written and takes
the snapshot itself — after the flush, when the row has its primary key
and its column defaults. A version is only stored when it differs from
the one before it, so saving a page twice leaves one version, not two.
This also means a construct entered today has a version from the moment
it was entered, which is what the first correction needs to go back to.

**The identifier is never restored**, and attachments are not part of a
version. The identifier is written on tubes, so changing it back stays a
separate, deliberate act. Structure models, sequencing reads and
expression runs are rows and files of their own, each with its own
delete button; the Versions page says so rather than leaving it to be
discovered.

Restoring is itself a change and leaves a version of its own, so
nothing is lost by trying one. A construct in the trash has a history
too, and taking it back out is one of the things a restore does.

On disk a version is a few kilobytes, except for a construct that was
uploaded as a whole plasmid, where the GenBank file is part of what was
chosen and so part of the snapshot. Those run to tens of kilobytes
each. With the default six-month window the table stays small for a
group of this size; `scripts/purge_trash.py`, run monthly from cron, is
what keeps it that way.

## People

Under **People**, top right. Each entry is a full name, a position, and
the years they started and left; an open end year means they are still
here. That is all — it is not a login, and the password stays shared.

What it buys is that a name becomes something to follow rather than
something to type. A project takes several owners at once, picked from
the list; a construct records who entered it; the constructs overview
gains a **Person** filter; and a name anywhere on the site links to that
person's page, which gathers their projects and their constructs.

Filtering by a person shows everything they are involved in, not only
what they typed: their own constructs, plus everything in the projects
they own. Those are the same list for a student with one project, and
for a group leader the second half is the useful one — he enters almost
nothing himself.

Someone who leaves gets an end year. Their row greys out, sorts below
the people still here, and keeps every construct attributed to them; a
tube with no owner is worse than a name that has gone. An entry can only
be deleted while nothing points at it, which covers the case of a
mistyped name added a minute ago.

## Boxes

Under **Boxes**, top right, built the same way as the people list and for
the same reason: a box typed by hand becomes three boxes the moment two
people spell it differently, and "what is in box 3" stops answering the
question.

Each box is a name, a free-text location — "freezer A, room BC 102.103",
"−80 in the corridor" — and optional notes. Constructs pick one from a
dropdown that shows both, since which box is meant is the name and where
to walk is the location. The box's own page lists what is in it. A box
that is full or gone is marked *no longer in use* rather than deleted:
it drops out of the dropdown for new constructs but stays selected on
the ones already in it, because the tubes have not moved. Deleting is
only possible while a box holds nothing.

## Expression runs

Each attempt at expressing a construct is its own row under **Expression**
on the construct's page: host, strain, medium, induction, temperature,
duration, scale, outcome, yield, purity, who did it and when. A failed
run is worth recording — the second person to try the same construct
should find out that 37 °C puts it in the pellet before repeating it,
not after.

**Soluble** is a number, not a sentence: `0`, `0.5` or `1`.

| | |
| --- | --- |
| `0` | not soluble — all in the pellet |
| `0.5` | both: pellet and supernatant |
| `1` | fully soluble |

A gel of a lysate answers one question, and the answer has three useful
states. Writing it as a number means the column sorts, averages across a
project and plots against temperature or medium, which "mostly inclusion
bodies, a bit soluble" does not. The sentence still belongs in the
notes, where it can say what it likes.

The page shows the words rather than the bare number — *not soluble*,
*partly soluble*, *fully soluble* — because a 0 in a table column tells
a reader nothing on its own. The export writes the number, because that
is the form a spreadsheet can work with.

Anything that means one of the three is accepted however it is written,
which matters for the round-trip update below: a spreadsheet hands back
`1.0` where the form sent `1`, and somebody in a hurry types `.5` or
`50%`. A value that is not one of the three — `0.7` from an actual
densitometry measurement, or free text from a record written before the
scale existed — is kept as typed rather than discarded.

## Publications

A construct can carry any number of papers, each a DOI, a free-text
citation, or both. A DOI pasted as a doi.org link or with a `doi:` prefix
is reduced to the DOI itself, and anything that is not a DOI is refused
rather than stored as one; a preprint with no DOI yet can be recorded as a
citation alone. They appear in the Excel export.

It is part of the record rather than a thing of its own. The two fields
sit in the record's own form and are written by the same Save as the
name and the comment — there is no separate Add — and the same pair is
on the construct form, because a construct made for a paper usually
knows which paper when it is entered and asking later means it never
gets filled in. What is already attached is listed above the form with a
Remove beside each one.

## Same protein as

Two constructs are the same protein when **the fragment that was ordered
encodes the same thing**, whatever backbone it ended up in. The match is
exact, on amino acids, with no alignment: the insert's translated region
is hashed and constructs sharing a hash share a `Design` row. DNA is
never compared, so the same design ordered from two vendors with
different codon usage groups together, and one residue of difference
does not.

The vector's contribution is stripped first — the tag, the leader, and
the scar a cleavage leaves behind. That matters: grouping on the mature
protein instead would separate the same gene in two vectors whenever
their cleavages leave different scars, `GSHM…` after thrombin against
`G…` after TEV, which is not a difference anybody means by "the same
protein". Which codons belong to the insert is decided by coordinates,
not by comparing sequences: a codon is the insert's when its middle base
falls inside the insert's span in the finished plasmid. The middle base,
because the codons at each junction straddle the boundary, their
overhang bases being shared between vector and insert.

An uploaded plasmid has no insert to speak of, so it falls back to its
mature protein.

## Similar proteins

"Same protein as" above is an exact match, which answers *is this the
same thing* and says nothing about the point mutant somebody made two
years ago, the truncation in another project, or the design that got
renamed. **Find similar proteins**, on every construct page and linked
from the constructs view, answers that one.

It is a Smith-Waterman local alignment through Biopython's
`PairwiseAligner`, BLOSUM62 with gaps of −11/−1 — the same matrix and
penalties BLAST uses for proteins, so the numbers read the way people
expect. Local rather than global on purpose: a mature protein and the
fusion it came from differ by a tag at one end, which globally scores
poorly and locally is found. Paste a sequence, or start from a construct
and its own protein is filled in; every cassette of every construct is a
candidate, so the second gene of a two-gene plasmid is findable too.

Each hit shows identity, similarity (conservative substitutions, the
ones BLOSUM62 scores positive), coverage of the query, the aligned
length, the raw score and an **E-value**. *Align* prints the alignment
itself, in blocks of sixty with the match line and residue numbers.

The E-value is the part that makes the page usable rather than merely
plausible. A local alignment always finds *something*: an unrelated GFP
and a cutinase reliably share about thirty-five residues at a quarter
identity, which is true and worthless, and no threshold on identity or
on length separates that from a real distant hit — the noise is short
and the real hit is long, but a genuinely interesting short match
exists too. The Karlin-Altschul expectation handles all three, because
it weighs the score against the size of the search space. Anything
expected to arise by chance more often than once in a hundred searches
is dropped, along with anything under twenty aligned residues. On the
test fixtures the unrelated GFP scores E ≈ 3 and a real 85%-coverage
truncation E ≈ 2 × 10⁻¹³⁰.

A pasted *gene* is caught and refused rather than aligned. A, C, G and T
are all amino acids, so a nucleotide sequence pasted here would align
against proteins and come back with confident nonsense instead of an
error.

Above a few hundred candidates a shared-3-mer prescreen runs first and
only the most promising are aligned in full, so the page stays fast as
the database grows. `app/similarity.py`; `tests/test_similarity.py`
builds a wild type, a point mutant, a truncation and an unrelated
protein and checks the ranking, the statistics and that the unrelated
one does not appear.

## The export

**Export**, top right, gives one workbook with fourteen sheets:
Constructs, Cassettes, Sequences, Structures, Sequencing, Expression,
Publications, Changes, Versions, Vectors, Projects, People, Boxes and
Trash. Every sheet keys back to the construct identifier, so they join
in a pivot table without a lookup column.

It is meant as a way out, not a summary. The Sequences sheet carries the
assembled plasmid, what was ordered, the insert, the coding sequence and
both translations in full; the Structures and Sequencing sheets carry
**the path to each file on disk** beside its name, which is what a
backup script or a move to another machine needs; the Changes sheet
carries the corrections, with who made each one and why, and the
Versions sheet the full audit trail of every save — when, by whom, and
which fields moved. Those two are the part of the record that cannot be
reconstructed from the current state. A group that stopped using this
application should lose nothing but the web pages.

The Versions sheet lists what changed, not the snapshots themselves: a
spreadsheet cell holding a whole plasmid helps nobody, and the sequences
are already in the Sequences sheet.

Two details worth knowing. Excel refuses a cell over 32,767 characters,
so a sequence longer than that is truncated with its real length noted
rather than failing the whole workbook. And every sheet asserts that its
rows are as wide as its header: that came apart once, silently, and a
spreadsheet one column out of step is worse than no spreadsheet because
it looks right.

`app/export.py` builds it; `tests/test_export.py` builds a construct
with a structure, a read, an expression record, a publication, a
correction, a box and a person hanging off it, and checks each one
arrives in the workbook with its file actually present at the path given.

### One project at a time

The dropdown beside the download button limits the workbook to a single
project. Every sheet that hangs off a construct is cut down with it —
constructs, cassettes, sequences, structures, reads, expression,
publications, history, versions, the trash — and the file is named after
the project, `constructdb_PET_export.xlsx`.

The reference sheets are not cut down. Vectors, projects, people and
boxes stay whole, because whoever is handed a project's workbook still
has to know what pDEM-T7 is and where Box 7 stands, and a list of twelve
vectors costs nothing.

The sheets, their names and their columns are identical to the full
export's, which is what makes a project's workbook editable and
uploadable in exactly the same way. A project id that matches nothing —
a project deleted since the page was loaded — exports the whole database
rather than an empty workbook: a download that silently contains nothing
is the worse failure of the two, because it looks like an answer.

## Updating many records from an edited export

Twenty constructs made the same way need the same sentence in each
expression note. Typing it twenty times is how notes end up in nineteen
records. So the export goes the other way too: download the workbook,
type into it, upload it again.

It is on the Export page, behind a fold called *Update records from an
edited export*, because it is the one place where a single click changes
many records at once. Uploading does not apply anything. The page first
shows every change it proposes, row by row, old value beside new, and
only then offers a button. Nothing is written until that button is
pressed.

Three sheets are read, and they are not treated alike.

**Constructs**, matched on `ID`. Eight columns are read back: Name,
Comment, Expression notes, Ordered from, Order date, Ordered as, eLabFTW
and Benchling, plus Person. Everything else is ignored — the molecular
weight, the length, the status, the plasmid size are worked out from the
sequence, and a number typed over one of them in a spreadsheet would be
a lie the database then repeated. The sheet still carries them because
an export is for reading.

**Expression**, matched on `Record`, the run's own number, which is why
that column is in the export at all: without it a sheet somebody sorted
by yield has no way of saying which run a row is about. Every other
column can be edited. A row with `Record` left empty is a new run, added
to the construct named beside it — which is the point: a plate of twenty
expressions is twenty rows to type, and typing them into a spreadsheet
beats opening twenty pages.

**Publications**, matched on the construct and the `DOI`. A DOI the
construct does not have yet is added; the Citation of one it already has
can be rewritten. The DOI itself is never changed in place, because
editing a DOI in a cell would turn one paper into another with nothing
on the page to say so. To replace a paper, add the right one and remove
the wrong one from the construct.

What it will not do, on any sheet:

- **Create a construct.** A row whose `ID` is not already in the
  database is listed as unknown and skipped. Constructs are added one at
  a time, with their sequence. Expression runs and publications are a
  different matter — they are records *about* a construct, and adding
  them in bulk is the job.
- **Delete anything.** A row taken out of the file is left alone. A row
  deleted in Excel and a row that was never exported look identical by
  the time the file comes back, so the file is read as a set of changes,
  never as the new state of the world.
- **Invent a person.** A name in the Person column must match somebody
  already on the People page. An unmatched name is reported and skipped,
  so a typo makes no second Horst.
- **Trust a key it cannot match.** A `Record` number that names no run
  of that construct is reported, not turned into a new run: a mangled
  key is a mistake, not an instruction.

Changes to a construct, and to its publications, are revisions like any
other — `publications_json` is part of the snapshot — so each construct's
Versions page shows them and can put them back. Expression runs are rows
of their own and are not versioned, so an edit to one is not revertable;
the preview labels those rows, and that is the reason to read it. A
revert is per construct in any case: there is no single undo for a whole
upload, which is the other reason for the preview.

`app/bulk.py` reads the plan and applies it; the plan is carried through
the confirmation step as JSON rather than by re-reading the file, so what
is applied is exactly what was shown, even if the file has changed on
disk since. `tests/test_bulk.py` drives the whole round trip through the
web interface for all three sheets and checks each of the refusals above,
that the preview writes nothing, that a removed row deletes nothing, and
that a viewer-mode session cannot reach the route at all.

## Where things are in the top bar

The left-hand side is what is used daily — the overview, projects,
constructs, and the one action that adds to them. Everything that is set
up once and then left alone sits on the right: vectors, people, boxes,
the trash and the export. A vector is registered once and used for
years, which is why it is there rather than beside Constructs.

## The walkthrough on the overview

The overview page opens with **How to use this**: the order of
operations, from putting yourself in the people list to hanging the
`.ab1` and the `.pdb` on a finished construct. Each step says how much of
it is already there. It is folded away by default and one click opens it:
for anyone who uses the database daily it is the same list every time,
and the constructs below it are what they came for. The counts of
constructs, proteins and vectors sit above it as one quiet line, for the
same reason.

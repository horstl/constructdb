# Internals

How the code is arranged, how the tests are built, and a few decisions that are not obvious from the outside.

## Layout

```
app/
  assembly.py    Golden Gate and Gibson simulation
  structure.py   structure parsing, the sequence check, PROPKA
  sap.py         spatial aggregation propensity from the coordinates
  orders.py      reading a synthesis order back in: GenScript, CSV, FASTA
  sequencing.py  .ab1 reading, trimming, alignment, the verdict, traces
                 (the trace is drawn in the browser, not here)
  processing.py  ORF location, translation, cleavage recipes
  protparam.py   protein properties, four pKa sets
  genbank_io.py  GenBank in, annotated GenBank out
  models.py      schema
  service.py     the one place a construct is built from its inputs
  main.py        routes
  static/        stylesheet, vendored 3Dmol.js and SeqViz, the structure
                 viewer, the plasmid map, the Sanger trace viewer and the
                 drop targets on the file fields.
                 Each script is wrapped in a function: they are plain
                 <script> tags sharing one scope, and two of them once
                 declared the same name, which silently broke the map
deploy/          systemd unit, Apache and nginx configs, nightly backup
scripts/         importers, and the trash purge job
tests/
docs/            the rest of the documentation
LICENSE          MIT
THIRD-PARTY.md   licences of the two vendored JavaScript libraries
CITATION.cff     fills in GitHub's "Cite this repository" button
```

Everything derived is recomputed from the insert sequence and the vector,
never typed in. If a value could be edited by hand, the database would
drift away from the sequences it is built on within a month.

## Tests

```bash
.venv/bin/python tests/test_engine.py     # assembly, translation, properties
.venv/bin/python tests/test_webapp.py     # the application end to end
.venv/bin/python tests/test_subpath.py    # links stay inside a path prefix
.venv/bin/python tests/test_trash.py      # soft delete, restore, purge
.venv/bin/python tests/test_corrections.py  # editing a construct after entry
.venv/bin/python tests/test_structures.py   # upload, sequence check, viewer, SAP
.venv/bin/python tests/test_plasmid_upload.py  # uploaded plasmids, cleavage boxes
.venv/bin/python tests/test_anchors.py     # anchors read from annotations
.venv/bin/python tests/test_sequencing.py  # ab1 verification and the map
.venv/bin/python tests/test_static.py      # the scripts do not collide
.venv/bin/python tests/test_batch.py       # reading a whole synthesis order
.venv/bin/python tests/test_two_cassettes.py  # two genes, one plasmid
.venv/bin/python tests/test_migration.py   # opening an older database
.venv/bin/python tests/test_people.py      # the people list and the filter
.venv/bin/python tests/test_boxes.py       # the box list and its locations
.venv/bin/python tests/test_skill.py       # the downloadable recipe skill
.venv/bin/python tests/test_export.py      # the workbook, sheet by sheet
.venv/bin/python tests/test_recompute.py   # bringing old constructs forward
.venv/bin/python tests/test_recheck.py     # re-judging stored reads
.venv/bin/python tests/test_scripts.py     # the scripts find the right database
.venv/bin/python tests/test_roles.py       # the viewing password cannot write
.venv/bin/python tests/test_revisions.py   # saved versions, and restoring one
.venv/bin/python tests/test_similarity.py  # the alignment and its statistics
```

The engine tests build a vector and an insert backwards from an intended
final construct, then assert that the assembly reproduces that exact
sequence, and that the failure modes that matter are refused rather than
silently accepted.

### Fixtures that are not in the repository

Most fixtures are generated: `tests/build_fixtures.py` builds a vector
and an insert backwards from an intended final construct. That proves
the assembly is self-consistent, and no more than that — a synthetic
plasmid is parsed by the same code that wrote it, so it agrees with
itself by construction.

The tests that found real bugs used real files: a SnapGene export with
duplicate `/label` qualifiers, a feature crossing the origin, a stop
codon straddling a Gibson junction, a vendor order sheet with a stated
length that disagreed with the sequence beside it. Five such files sit
in `tests/` and `tests/orders/` on the lab server, under deliberately
generic names (`lab-vector.gb`, `lab-construct.gb`, `lab-plasmid.gb`,
`orders/lab_order.txt`, `orders/lab_order.csv`). They are actual
constructs, an expression vector and two synthesis orders, so they are
listed in `.gitignore` and a clone does not have them. No construct,
gene or design name appears in the tests either: expected names, item
counts and the gene label are read out of the files at run time, which
also makes those checks stronger than a list typed once.

The suites that use them skip, with a line saying which file is missing,
rather than failing: `test_anchors` and `test_batch` are entirely built
on them and skip whole; `test_engine` and `test_plasmid_upload` skip
only the affected sections. Everything else runs. See
`tests/lab_fixtures.py`.

If you are running this at your own institute, the way to get that
coverage back is to drop a few of your own plasmids and order files in
under those names. Nothing else needs changing — the suites adapt to
what they find.

## About the pI values

Two pKa sets are reported side by side, because they disagree. Reporting
one number would imply a precision that does not exist, so each value is
labelled with the set it came from:

- **ExPASy (Bjellqvist)** — via Biopython, including the residue-specific
  terminal corrections
- **IPC2** — Kozlowski 2021. The terminal values in this set are fitted
  parameters rather than physical pKa values.

For a pI that accounts for the fold rather than the sequence alone, upload
a structure and run PROPKA; see **Structure models** above.

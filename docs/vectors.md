# Vectors

Setting a vector up is the only fiddly part, and it is done once per vector. This is also where an existing collection is imported.

## Setting up a vector

This is the only fiddly part, and it only has to be done once per vector.
Upload the GenBank file, then fill in three things.

**ORF anchors — normally nothing to type.** Upload the vector's GenBank
file and both anchors are read from its annotations: the CDS feature if
there is one, otherwise the reading frame that contains the annotated His
tag and protease site. The vectors page says which it used and shows the
cassette protein, so you can see it picked the expression cassette and not
the resistance marker. **Read anchors from the file** re-runs it for a
vector registered earlier.

Type them only when the file has no usable annotation, or to override:

- *start anchor*: 25–30 bases beginning at the start codon of the cassette,
  unique in the finished plasmid.
- *end anchor*: about 25 bases immediately after the stop codon. This is
  the frameshift check.

A vector registered from a pasted sequence has no annotations to read, and
the app says so rather than guessing.

The result is stated with the protein it produced — *Mature protein after
TEV (N-terminal, −124 aa)* — rather than in a table of its own. Which end
was cut matters as much as which protease did it, and the separate
processing table said the same thing one scroll further down, where it
was read less.

**Processing recipe.** An ordered list of cleavage events, applied to the
translated fusion:

```json
[
  {"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}
]
```

- `motif` is a regular expression on the protein sequence
- `cut_after` is how many residues of the match stay with the N-terminal
  piece, or `"end"` for the whole match, which is what a variable-length
  motif such as the Ste13 `(EA)+` repeat needs
- `terminus` is `"N"` to keep what is downstream of the cut, which is the
  normal case for an N-terminal tag, or `"C"` to keep what is upstream, for
  a C-terminal tag
- `required` is `true` by default; set it `false` for a step that may or may
  not apply
- `occurrence` is `"first"` by default, or `"last"`

A pPICZα-style secretion vector with a C-terminal tag needs several steps
in order, and the model handles that:

```json
[
  {"name": "Kex2", "motif": "KR", "cut_after": 2, "terminus": "N"},
  {"name": "Ste13", "motif": "^(EA)+", "cut_after": "end", "terminus": "N",
   "required": false},
  {"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "C"}
]
```

Two details in that example are worth copying. The Ste13 repeat is
anchored with `^` so it matches only at the N-terminus of what Kex2 left
behind; unanchored, `(EA)+` also hits `EA` inside the pro-region and
produces a warning on every construct. And the TEV step uses
`"cut_after": 6` with `"terminus": "C"`, because TEV cuts between the Q and
the following residue, so the `ENLYFQ` scar stays on the protein. This
recipe is exercised in the test suite.

Changing a vector recomputes every construct built from it.

## Getting a vector back out

**Download GenBank** and **FASTA** next to each registered vector give
the empty plasmid as a file. The GenBank is the file that was imported,
byte for byte, where there is one: it carries annotations from SnapGene
or Benchling that nothing here could rebuild. A vector typed in by hand
gets a reconstructed map instead, holding the sequence, the topology and
the cassette anchors, and saying so in its COMMENT — the anchors being
the part of an empty vector worth having on a map, since they are what
decides the reading frame of everything built in it.

## Migrating your existing data

```bash
# all the Benchling GenBank exports in a folder become vectors
.venv/bin/python scripts/import_vectors.py ~/vectors --method golden_gate

# then the spreadsheet; edit MAPPING at the top of the script first
.venv/bin/python scripts/import_constructs.py old.xlsx --dry-run
.venv/bin/python scripts/import_constructs.py old.xlsx
```

Rows that will not assemble are imported anyway and flagged as errors, so
nothing disappears quietly during the migration. Filter the construct list
by status to work through them.

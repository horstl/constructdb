---
name: constructdb-vector-recipe
description: Write the processing-recipe JSON for a vector in ConstructDB — the ordered list of cleavages that turns the translated fusion into the mature protein. Use when someone is registering a plasmid in ConstructDB and needs the recipe field, or asks what a tag/protease layout should look like as JSON.
---

# Writing a ConstructDB processing recipe

ConstructDB translates the whole cassette of a plasmid and then applies a
**recipe**: an ordered list of cleavages that strips off what the vector
contributes and leaves the mature protein. The recipe belongs to the
vector, not to the construct, so it is written once and every construct
built in that vector is processed with it.

Your job is to produce that JSON. Produce **only** a JSON array, then a
short note on anything you were unsure of.

## What you need from the person

Ask for whichever of these is missing, and stop at the first one that
settles it:

1. **The vector's GenBank file**, or its name if it is a catalogue
   plasmid (pET-28a(+), pET-29a(+), pPICZαA, a lab backbone).
2. **The protein sequence of the leader** — everything between the start
   codon and the first residue of their own protein. If they can paste
   the first 40 residues of the translated fusion, that is enough.
3. Whether the tag is at the **N- or C-terminus**, if it is not obvious.

Do not guess a catalogue vector's leader from memory alone. If you are
not certain of the exact sequence, say so and ask them to paste it; a
recipe built on a misremembered leader cuts in the wrong place and every
construct in that vector is then wrong by a few residues.

## The format

A JSON array of steps, applied in the order given. Each step:

| field | meaning |
|---|---|
| `name` | what to call it on the page: `"TEV"`, `"Thrombin"`, `"Kex2"` |
| `motif` | a **regular expression matched against the protein sequence**, not DNA |
| `cut_after` | how many residues of the match stay on the upstream side; or `"end"` for the whole match |
| `terminus` | `"N"` keeps what is downstream of the cut, `"C"` keeps what is upstream |
| `required` | `false` lets the step be skipped silently when the site is absent, instead of failing the construct |
| `occurrence` | `"first"` (default) or `"last"`, when the motif matches more than once. Prefer a longer motif over relying on this |

An empty array, `[]`, is correct for a vector with no tag to remove.

## The ones you will meet

```json
[{"name": "TEV", "motif": "ENLY[FY]Q", "cut_after": 6, "terminus": "N", "required": true}]
```
TEV cuts after the Q; the following residue (usually G) stays on the
protein. The character class covers both the canonical and the common
variant site.

```json
[{"name": "Thrombin", "motif": "LVPR", "cut_after": 4, "terminus": "N", "required": true}]
```
pET-28a(+) (`MGSSHHHHHHSSGLVPR↓GSHM…`) and pET-29a(+)
(`MKETAAAKFERQHMDSPDLGTLVPR↓GS…`) both end their leader this way. Note
that pET-29a's C-terminal His-tag, if the insert reads through into it,
is **not** removed by anything — do not invent a step for it.

```json
[{"name": "SUMO protease", "motif": "LRLRGG", "cut_after": 6, "terminus": "N", "required": true}]
```
Ulp1 cuts after the GG at the end of the SUMO domain, leaving no scar on
the protein. **Take the motif from the vector, not from this example**:
use the last five or six residues of its SUMO domain as they appear in
that file, ending in the GG. The sequence above is only a plausible
tail.

Do not shorten it to `"GG"`. SUMO contains other GG pairs, and
`occurrence: "last"` is not a fix — it searches the whole chain, so a
passenger protein containing a GG anywhere (and plenty do) is cut in the
middle instead of at the junction. A six-residue motif is unique enough
that neither problem arises.

```json
[{"name": "TEV", "motif": "ENLY[FY]Q", "cut_after": 6, "terminus": "C", "required": true}]
```
A C-terminal tag: `…protein–ENLYFQ–GSHHHHHH`. `"C"` keeps what is
upstream and throws the tag away.

```json
[{"name": "Kex2", "motif": "KR", "cut_after": 2, "terminus": "N", "required": true},
 {"name": "Ste13", "motif": "^(EA)+", "cut_after": "end", "terminus": "N", "required": false}]
```
A Pichia secretion cassette (pPICZαA). Two steps in order: Kex2 at the
end of the α-factor pro-region, then Ste13 trimming the EAEA spacer.
Ste13 is `required: false` because that trimming is often incomplete and
a construct should not be marked broken over it.

Others, for reference: HRV 3C `LEVLFQ` cut_after 6; enterokinase
`DDDDK` cut_after 5; Factor Xa `IEGR` cut_after 4; all N-terminal,
all leaving the following residue on the protein.

## Rules to hold to

- **The motif is matched against protein, not DNA.** `ENLYFQ`, never
  `GAAAACCTGTATTTTCAG`.
- **Anchor with `^` only when you mean the N-terminus** of the sequence
  at that point in the chain — after an earlier step has already cut,
  `^` means the start of what that step left.
- **Order matters.** Steps are applied one after another, each to the
  product of the last.
- **`cut_after` counts within the match**, from its first residue. For
  `ENLYFQ` with `cut_after: 6`, all six stay upstream and the cut falls
  immediately after the Q.
- **A step that would leave an empty product is skipped** and reported,
  so a wrong `terminus` shows up as a warning rather than a blank page.
- **Make the motif long enough to occur once.** Two or three residues
  will match somewhere inside a passenger protein sooner or later, and
  the construct is then cut in the middle with no warning, because a
  match is a match. Five or six residues from the vector's own sequence
  is the habit to keep.
- Prefer `required: true` unless the site genuinely may be absent:
  a missing required site is a warning on the construct, which is what
  you want when a vector was registered wrongly.

## What not to put in the recipe

- Removal of the **initiator methionine**. ConstructDB applies the
  host's own rule and reports it beside the mass; a step for it would
  double-count.
- **Signal peptide cleavage** that the cassette's own anchors already
  exclude.
- Anything about the **ribosome binding site, promoter or terminator**:
  the recipe is about the protein only.

## Before you hand it over

Say, in one or two lines beneath the JSON:

- which leader you assumed, written out as residues;
- what the mature protein will start (or end) with after the cut;
- anything you could not confirm.

Then tell them the recipe goes in **Advanced: write the recipe as JSON**
on the vector form, and that the field it does *not* replace is the
anchors: uploading the vector's GenBank file and pressing **Read anchors
from the file** is what tells ConstructDB where the cassette begins and
ends. A perfect recipe with the wrong anchors still gives the wrong
protein.

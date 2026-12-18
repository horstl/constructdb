# Entering constructs

How a construct gets into the database, what is derived from it, and how to correct one that went in wrongly.

## Two ways a construct gets in

**Assembled here.** Paste the insert you ordered, pick the vectors, and
the assembly is simulated. This is the usual route and the one the
identifier scheme is built around.

**Uploaded whole.** For a plasmid that already exists — a gift, an older
construct, something a service returned — **Upload plasmid** takes a
GenBank or FASTA file, or a pasted sequence, and produces the same record:
identifier, translated protein, mature protein, every property, the same
same-protein links, structures, expression entries and trash behaviour.
The only difference is where the sequence came from.

Since an uploaded plasmid has no vector definition behind it, two things
are asked for that a vector would otherwise supply:

- **which reading frame is the expression cassette.** A CDS feature in a
  GenBank file is used automatically, which is the reason to upload
  GenBank rather than FASTA. Otherwise the open reading frames are listed
  on the construct page with their lengths and first residues, and you
  pick. The longest is chosen as a default, but a plasmid also carries its
  resistance marker and often lacI, so that default is a starting point
  rather than an answer.
- **what is cleaved off**, from the same checkboxes the vector form uses.

Both can be changed afterwards under **Expression cassette** on the
construct page, which recomputes everything.

## Several fragments for one cassette

A cassette does not have to arrive as one piece. A promoter, a gene and
a terminator ordered separately, or a long gene split because the vendor
would not synthesise it whole, go into the same box: paste them as FASTA
or separated by a blank line. A line-wrapped sequence is still one
fragment, since wrapping is how every tool exports.

Separators are forgiving, because they have to be: a sequence wrapped
across lines and two sequences on consecutive lines look identical. For
Golden Gate it does not matter — fragments pasted one after another,
separated by a space, a newline or nothing at all, are still read as
fragments. The stretch between two separately ordered fragments is made
of their flanks and still carries both recognition sites, so it could
never survive the reaction; it is the join, not sequence, and it is
dropped. The record says when this happened.

That is also how a genuine internal site is still caught: its
recognition sequence sits inside a piece at one end of the digest, with
the remaining pieces failing to meet, and the assembly is refused with
the advice to domesticate it.

The order they are pasted in does not matter. For Golden Gate the order
is read off the overhangs, and for Gibson off the terminal homology; a
fragment entered as its reverse complement is placed the right way round
either way. What comes out is **one** cassette with one protein, not one
per fragment — the fragments are how it was ordered, not what it is.

The record says which overhangs made the internal joins, for example

    4 fragments joined in the order the overhangs allow, at GAAG, TCTA, ATCT

and those four-base strings are the thing to check against the design,
because they are the whole of what decided the order.

### What is refused, and why that is the point

A multi-part assembly is only worth trusting if the engine will not
guess. Every arrangement of every fragment, in both orientations, is
enumerated, and the assembly goes through only when exactly one product
comes out. Refused cases include:

- a fragment left out, or one entered twice
- overhangs that let a fragment drop into its slot **both ways round**:
  two different plasmids are then possible and the reaction gives both
- fragments that close into a circle among themselves, without the
  backbone — a real molecule, but one that carries no origin and will
  not transform
- fragments of one cassette whose overhangs put backbone between them,
  which means they were assigned to the wrong site
- for Gibson, the same stretch at more than one junction: a shared
  terminator or the same tag on two fragments can be joined in more
  than one order, and the reaction gives a mixture

The refusal always names the overhangs or arms it was working with, so
the fix is usually visible in the message.

### How much to trust it

For Golden Gate, a great deal. The junctions are exact four-base (or
three-base, for SapI) strings fixed by the enzyme, there is no judgement
involved, and the product is checked to contain no surviving recognition
site. If the design is sound the engine produces the one right sequence;
if it is not, it says so instead of choosing.

For Gibson, less, and the reason is chemistry rather than code. A
junction is however much homology the primers put there, not something
the enzyme defines, so three things are true that are not true of Golden
Gate: the exact overlap boundary is a convention, so the sequence is
certain while the annotation of where one fragment ends is a choice;
repeated sequence makes junctions ambiguous and will be refused more
often; and a four-fragment Gibson with short overlaps can misassemble in
the tube in ways no amount of sequence analysis predicts. The engine is
confident about the **intended** product. Sequence the result.

Gibson fills one insertion site, however many fragments go into it. Two
separate insertion points in one reaction need a vector with two Golden
Gate sites, where the enzyme defines the junctions.

## Cleavage steps

Processing is set with checkboxes rather than by writing JSON: Kex2,
Ste13, signal peptidase, SUMO protease, TEV and HRV 3C in N- and
C-terminal variants, thrombin, enterokinase and Factor Xa. They are always
applied in the order they happen in the cell or the tube — signal
processing first, a C-terminal tag last — not in the order they were
ticked.

An advanced field still accepts a raw JSON recipe for a protease or motif
the checkboxes do not cover, and replaces them when it is filled in. A
vector whose recipe cannot be expressed by the checkboxes says so and
opens that field.

**Have Claude write it.** *Download the recipe skill* on the vector form
gives a zip to add to a Claude account under Settings → Skills (the same
text is readable at `/vectors/recipe-skill.md`). Describe the vector or
paste its GenBank file and Claude returns the JSON for the recipe box,
plus what the mature protein will start with, which is the part worth
checking. The skill lives in `app/static/skills/`, and
`tests/test_skill.py` pulls every JSON block out of it and runs it
through the real engine against the leader it claims to belong to —
documentation that somebody acts on without checking is the dangerous
kind, and a recipe that cuts in the wrong place is not visibly broken
anywhere on the page.

A protease motif has to be specific enough to match once. SUMO protease
is the instructive case: it recognises the folded Ulp1 domain and cuts
after the diglycine ending `[EQ]Q[IT]GG`, so the preset matches that and
cuts at the end of the match. A bare `GG` would also match a GS linker
inside the passenger protein, and the mature protein would then be a
C-terminal remnant with the mass, extinction coefficient and A280 to
match. Anything written into the recipe box is held to the same standard:
if a motif could occur twice, say which occurrence is meant.

**Worked examples** on the vector form show what a real vector looks like
entered — pET-28a(+), pET-29a(+), His–TEV, His–SUMO, a C-terminal His, a
pPICZαA secretion cassette, and no tag at all — each with the leader it
has and a button that writes that recipe into the JSON box, so it can be
edited rather than typed from nothing. They lead with the anchors rather
than the recipe, because the recipe is the easy part: uploading the
vector's GenBank file and pressing *Read anchors from the file* settles
the cassette boundaries from the vendor's own annotation, and getting
those wrong is what makes every construct in that vector wrong.

### The initiator methionine

Methionine aminopeptidase takes the initiator methionine off the nascent
chain when the second residue is small, in every expression host here,
before any protease anybody adds. This is **reported, not applied**: the
sequences on the page stay as the gene and the declared proteases leave
them, and the mass without the methionine is printed under the mass with
it.

That is deliberate. The other processing steps are declared by the vector
and performed on purpose; this one depends only on the protein, nobody
chooses it, and it happens only partly. The mass with the methionine is a
fact about the construct and the mass without it is a prediction about
which species dominates, so the fact goes first. Applying it would also
leave the *translated* protein disagreeing with the gene it was
translated from.

Which residues count is from Frottin *et al.*, *Mol. Cell. Proteomics*
**5** (2006) 2336, the same rule Hirel *et al.* (*PNAS* 1989) stated as a
side-chain length cutoff: **A, C, G, P, S, T, V** at position two and
nothing else. It is not all-or-nothing — alanine is cleaved in about 97%
of proteins, threonine 69%, valine 64%, and roughly 13% of eligible
proteins keep the methionine anyway — so the note names the partial cases,
and says so the other way round too when the second residue is large and
the methionine stays.

Only the mass is worth printing twice. Measured on a 264-residue protein:
the mass moves 131.2 Da (0.46%) and A280 follows it, the Bjellqvist pI
moves 0.011, the instability index 1.6, and the extinction coefficient,
the IPC2 pI and the net charge do not move at all.

## Which sequence is which

The **Sequences** panel sits under the plasmid map, because both are the
plasmid rather than the protein. It can hold four nucleotide sequences
that differ only by a tag and a pair of flanks, so each is labelled with
what it actually is:

- **Assembled plasmid** — the whole circle.
- **As ordered** — what the order said, kept exactly as it arrived,
  under the name the vendor's file gave it. It is recorded once, at
  creation, and a later correction does not touch it: otherwise a
  construct that was entered wrongly and then fixed has no record of
  what was actually bought. Shown when it came from an order file, or
  when it no longer matches the insert; a sequence typed in and never
  corrected would otherwise appear twice under two names.
- **Insert as assembled** — the working copy the plasmid was built from,
  with its Type IIS sites and overhangs or Gibson arms, and no tag.
- **Coding sequence** — the whole reading frame as it sits in the
  plasmid, start codon to stop. This is the one that carries the
  vector's tag and leader, which is the usual mix-up.

Then the two translations, before and after processing.

## The assembled map

A circular product has no inherent first base, so it is rotated to start
where the vector's own numbering started. Carried-over features then keep
very nearly the coordinates they had in the parent map, which is what
makes a new construct diffable against the vector it came from. For a
Gibson assembly the insert is annotated without its homology arms: those
are copies of vector sequence that happen to ride on the ordered fragment,
and marking them as insert makes both junctions misleading.

## Choosing the reading frame by hand

A vector's anchor cannot always resolve the cassette. The case that breaks
it is an insert carrying its own tag and start codon: the product then has
two cassettes and no anchor is unique. When that happens the construct
page offers the reading frames found in the product, with lengths and
first residues, and the one you pick is used for everything downstream
including the exported map. **Go back to using the vector's anchor** undoes
it.

## When an assembly lands in the wrong place

An assembly can be perfectly valid and still put the insert somewhere the
promoter will never reach — homology arms copied from the wrong part of a
vector do exactly this. The product looks healthy, because the vector's own
cassette still translates, and the protein on the page is then the
vector's stuffer rather than anything that was ordered.

Two checks catch it. The anchor must be unique in the product: an insert
that carries its own copy of the vector's leader breaks that, and the
message says so and points at the homology arms rather than advising you
to lengthen the anchor. And when the anchor is still unique but the insert
falls outside the reading frame the vector expresses, that is reported
too.

## Fixing a construct that was entered wrongly

A construct's ordered sequence and its vector can both be changed after
the fact, from **Correct this construct** on the construct page. The panel
opens by itself when the construct is flagged as an error, which is where
you will be looking anyway.

The identifier does not change, because it is already written on a tube.
Everything derived from the sequence is recomputed, the same-protein links
are re-evaluated, and the change is recorded in a change history on the
construct page with who made it and why. A correction that still does not
assemble is saved anyway, so it can be corrected again rather than
blocking.

The new-construct form keeps what you typed when a submission is
rejected. A pasted sequence is the one thing nobody should have to enter
twice.

To get rid of a construct entirely rather than fix it, delete it; see
below.

## Replacing an uploaded plasmid

A construct assembled here has an insert and a vector as its inputs, and
**Correct this construct** changes them. A construct uploaded whole has
the plasmid itself as its input, so the equivalent is **Replace this
plasmid**: a corrected file, or the right version of one.

The identifier is kept, because it is already written on a tube, and so
is everything hanging off the construct — the sequencing reads, the
structure models, the expression records, the history.

Two things it does that are easy to get wrong by hand.

**The reading frame is chosen again from the new annotation** rather
than carried over. `orf_start` is a position in the old sequence and
means nothing in the new one; keeping it is how a corrected annotation
ends up translating from the wrong base.

**The sequencing reads are judged again against the new sequence.** A
read's verdict is worked out once, at upload, against the sequence the
construct had then. Move that sequence and every stored verdict
silently describes a sequence that no longer exists: reads that matched
the old plasmid still say "confirmed", and differences from the new one
are not reported at all. Correcting an assembled construct re-judges
them for the same reason.

Whether the protein is designed or native is set with the rest of the
details under **Edit**, not here, so a box ticked wrongly at upload can
be put right afterwards.

The old plasmid is recoverable. For an uploaded construct the sequence
is an input rather than something derived, so it is part of the version
snapshot — the GenBank file and the bases together — and **Versions**
will put it back.

## The plasmid map

The construct page draws its own map, circular or linear, with a control
to show or hide primer annotations. It is rendered by
[SeqViz](https://github.com/Lattice-Automation/seqviz) from the same
annotated GenBank the download button produces, so the picture and the
file cannot drift apart.

SeqViz is vendored into `app/static/` with one change, recorded in
`app/static/seqviz.NOTICE.txt`: its webfont loader points at Google Fonts,
which a server without outbound access cannot reach, so every map would
wait for that request to time out. The URL is replaced with an inert
`data:` URL and the viewer uses a local monospace font.

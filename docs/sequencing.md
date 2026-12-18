# Sequence verification

Reading Sanger traces against the expected sequence, and what each verdict means.

## Sequence verification

Upload .ab1 files on a construct page. Each read is trimmed by Mott's
algorithm, aligned to the plasmid on both strands with the reference
doubled so a read crossing the origin still places in one piece, and
compared base by base. A difference below Q20 is not reported, because
below that the base call is not worth arguing with.

A difference inside the coding sequence is reported with its codon and the
amino acid change, `G→T at position 151, Q56 — codon 51, G51C`, because a
nucleotide position on its own is not actionable.

The verdict is one of five states, and the distinctions between the
middle three are the whole point:

| state | meaning |
|---|---|
| **not sequenced** | nothing uploaded |
| **partly covered** | the reads agree, but part of the ORF was never read |
| **confirmed** | the whole ORF read at Q20 or better, no differences |
| **confirmed, silent mutation** | the whole ORF read; the DNA differs from the design but the protein does not |
| **mismatch** | a difference that changes the protein |

A synonymous change is its own state, in orange, rather than a mismatch.
The plasmid is not what was designed, which is worth seeing — a
sequencing artefact and a real silent change look the same here, and the
codon matters if the construct is ever used as a PCR template. But the
protein it encodes is the intended one, so the construct is usable, and
calling it a mismatch sends somebody back to the cloning bench for
nothing. The per-difference list marks the synonymous ones in the same
orange, so a read with five differences shows at a glance whether any of
them matters. A difference outside the reading frame has never counted
as a mismatch and still does not; it is mentioned in the explanation.

**Gaps are judged by their neighbourhood, not just their own base call.**
A substitution rests on one base call, so one below Q20 is no evidence
and is dropped. An insertion or deletion also depends on the aligner
having placed the gap correctly, and that placement is what poor
neighbouring calls undermine — Sanger indels are far more often the
basecaller than the clone, and they cluster in compressions, dye blobs
and the decaying end of a read. So a gap is reported whatever its
quality, and marked *uncertain* when any base call within three
positions is below Q20. An uncertain gap appears in the read table, in
the difference list with a dashed amber edge, and in the verdict with
"look at the trace" — but it does not make the construct a mismatch.

This closed a real hole rather than only adding a label. A gap took the
quality of the base after it, and if that was below Q20 the whole
difference was discarded, so a genuine single-base deletion inside a dye
blob disappeared from the record with nothing said at all. A gap in
clean sequence is still a mismatch, which `tests/test_sequencing.py`
checks alongside the blob case — the useful half of this is that it does
not swallow real frameshifts.

Coverage is measured over the coding sequence, not the whole plasmid:
nobody sequences the backbone, and calling a construct unconfirmed because
its origin of replication was unread would make the badge useless. One
Sanger read gives roughly 700–900 usable bases, so a single read of a
1.2 kb ORF lands on **partly covered** and says which bases are still
missing. A read from each end usually closes it.

**Confirmed elsewhere** is a separate tick, for a construct verified in
Benchling or anywhere else. It is stored apart from the reads and it never
overrides a mismatch: a tick made before the reads came back cannot
un-find a difference, and the page says so when the two disagree.

### What has to be covered

Every read is used, and coverage is the **union** of them: three reads
that each cover a third of the gene confirm it between them, and the
order they were uploaded in makes no difference.

What has to be covered is **the fragment you ordered**, not the whole
reading frame. On a His-tag or SUMO fusion most of the frame comes from
the vector — the same bases in every construct built in it — and a
primer that lands a few dozen bases downstream of the ATG would
otherwise leave a construct stuck at "partly covered" for ever, over
sequence that was never in question. If the vector were wrong there,
every construct in that backbone would be wrong, which is not something
one read of one clone can tell you. Both numbers are shown:

    100.0% of the ordered insert read, 68.6% of the whole reading frame

The ordered fragment is found by anchoring on an exact 25-base match and
growing outwards, so it works whether the flanks were lost to a Type IIS
digest or kept as Gibson homology. Where it cannot be located — an
imported construct with no ordered sequence on record — the whole frame
is used, as before.

An ordered fragment does not end at the stop codon — it carries its
overhang or its homology arm past it. Those bases are **reported but do
not gate the verdict**: a gap out there is noted in the explanation, the
same way a difference out there is already reported without being called
a mismatch. Nothing outside the reading frame changes the protein. What
has to be read is the part of the ordered fragment that codes for
something.

No figure reads 100% while anything is missing. One base short of a
thousand is shown as 99.9%, not rounded up — "100% covered" beside a
verdict of "partly covered" is a contradiction whether it arrives
through arithmetic or through string formatting.

### Two quality thresholds, not one

Phred quality is a log scale: **Q20 is one wrong base in a hundred, Q15
is one in thirty-two**. Reading a base and calling a difference on it are
different claims, and they do not want the same threshold.

| | threshold | why |
| --- | --- | --- |
| counts as **read** | Q15 | a weak claim; a miscall shows up as a disagreement, not as false agreement, so admitting marginal bases buys reach cheaply |
| counts as a **real difference** | Q20 | a strong claim; this is what decides whether a clone is thrown away |

The numbers come from measurement, not taste. Over 300 simulated reads
of a clone that is **actually correct**, with Phred-calibrated errors:

| calling threshold | reads reporting a false difference |
| --- | --- |
| Q25 | 8.7% |
| Q20 | 36.0% |
| Q15 | 75.7% |

Dropping the calling threshold to Q15 would mean three reads in four
flagging a difference on a construct that is perfectly correct. A
verdict that cries wolf that often is worse than no verdict. (The
absolute percentages depend on how harsh the simulated tail is — two
real traces from the lab gave none at all — but the *ratios* between
thresholds are the robust part, and they are stark.)

Lowering the **coverage** floor to Q15 costs nothing and gains about 5%
more usable sequence; on one weak real trace it added 69 bases.

A substitution between the two thresholds is neither dropped nor
decisive: the base counts as read, the disagreement is shown and
counted, and it is marked **uncertain**. Nothing is silently discarded
just because it was marginal — which is the failure that would be
impossible to notice.

### Coverage means base calls, not the aligned span

A read is credited with the positions where it has a **Q20-or-better
base call**, not with everything it aligns over. The two are not the
same: one real trace here aligned over 287 bases and had a usable call
at 196 of them, in 45 separate stretches. Counting the span would have
claimed 287 bases were "read at Q20 or better" when they were not.

The per-read table shows both, so a weak trace is visible:

    COVERS   2955–3242
             196 bp at Q20+

### A read that adds nothing says so

If every position a read covers is already covered by the others, it is
listed as adding nothing new. It usually means the same primer was used
twice, and the comfort of "we have two reads" is not there.

### When two reads disagree

Differences are not simply pooled. If one read reports a difference at a
base that another read has a Q20-or-better call for and reports as
clean, that difference is marked **uncertain** rather than counted as a
mismatch, and the explanation names the read that contradicts it:

    1 difference(s) are contradicted by another read of the same base and
    are not counted as mismatches: position 601 (read cleanly by
    T7_fwd.ab1). One of the two traces is wrong; look at both.

Nothing is hidden — the difference stays on the record and in the read's
own row. It is not counted against the clone, because a real mutation is
in the plasmid: every read covering it reports it, and nothing
contradicts it. One poor trace disagreeing with a good one is a property
of the trace.

### Looking at a read

Each read has a fold-out holding an interactive viewer, drawn in the
browser on one shared x axis:

| row | what it shows |
|---|---|
| overview | the whole read, its quality, and the window you are looking at |
| plasmid | the coordinate in the construct, and where the ORF starts |
| expected | the base the construct says should be there |
| read | the base the machine called |
| quality | the Q value of each call, with the Q20 line across it |
| trace | the chromatogram |

So a suspicious peak, the base called from it, its quality and the base
that was expected all line up in a column. That is what settles a mixed
clone: a clean single peak means the base call is sound and the construct
really differs, while a double peak means two clones were sequenced
together and the "mismatch" is an artefact of sequencing a mixture.

Drag to pan, ctrl- or ⌘-scroll to zoom (a trackpad pinch does the same),
drag the bar at the top to move the window, and use the buttons to jump
between differences or back to the kept region. With the canvas focused,
`n` and `p` step through the differences, the arrow keys pan and `+`/`-`
zoom. "Save picture" writes what is on screen to a PNG, for a notebook or
a report. Zoomed out past three pixels per base the peaks are narrower
than a pixel, so the chromatogram is dropped rather than drawn as noise
and the panel shrinks to match.

A reverse read is shown reverse-complemented, so every read runs in the
same direction as the construct and the coordinate increases from left to
right. The server does that, along with putting the expected base in each
column, so the browser never has to reason about strands. The viewer and
the table of differences above it are filtered from the same alignment, in
the same order, which is how "show" beside a difference knows where to
jump.

The badge appears on the construct page, the construct list and the
project page.

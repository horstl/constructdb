# Demo data

Enough to fill an empty installation with something to look at: one
vector, five inserts, five constructs. It is what the screenshots in the
main README show. Nothing here is anybody's unpublished work.

Load it into a fresh database:

```bash
.venv/bin/python scripts/load_demo.py --data-dir /tmp/constructdb-demo
CONSTRUCTDB_DATA=/tmp/constructdb-demo .venv/bin/uvicorn app.main:app --port 8000
```

It refuses to run against a database that already holds constructs, so
it cannot be dropped on top of a real one by accident.

## Where it comes from

**`pDEM-T7.gb`** — a synthetic T7 expression vector, 2952 bp. The
backbone is the real pUC19 sequence (GenBank L09137) with its polylinker
replaced by a T7 cassette: T7 promoter, *lac* operator, ribosome binding
site, an N-terminal His6 tag, a linker, a TEV protease site, then two
outward-facing BsaI sites around a stuffer, then the T7 terminator. The
single BsaI site pUC19 carries inside AmpR has been removed with a
synonymous substitution, the way a real destination vector is
domesticated — the beta-lactamase protein is unchanged.

**`inserts.fasta`** — five coding sequences with BsaI flanks, ready to
paste into the construct form. The proteins are public entries:

| Insert | UniProt | Notes |
|---|---|---|
| sfGFP | P42212 | *Aequorea victoria* GFP |
| lysozyme C | P00698 | chicken, mature chain only |
| carbonic anhydrase II | P00918 | human |
| ubiquitin | P0CG48 | one unit of polyubiquitin-C |
| barnase | P00648 | *B. amyloliquefaciens*, mature chain |

Each was back-translated one codon per residue, so these are not the
sequences anybody actually ordered — they are sequences that assemble,
translate and give sensible numbers. Every insert begins `GGCAGC`, which
is the four-base overhang `GGCA` plus the rest of a Gly-Ser pair: the
glycine is the residue TEV leaves behind when it cuts `ENLYFQ↓G`.

The expression notes and yields in the loader are invented. The people
and freezer boxes are invented. Nobody called Alex Turner works here.

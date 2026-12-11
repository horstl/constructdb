# Structure models

Uploading a predicted or solved structure, checking it against the sequence, and what is computed from the coordinates.

## Structure models

Upload a PDB or mmCIF file (gzipped is fine) on a construct page and it is
checked against that construct's protein before anything is drawn. The
check answers the question that actually matters: is this really a model
of this construct?

It reports, in residue terms rather than percentages:

- residues that differ, as `V31→W (residue 31 in the model)`
- stretches of the protein that are not modelled, distinguishing an
  internal gap (a disordered loop, usually) from missing termini
- residues in the model that are not in the protein, with a hint when they
  look like a His tag or a TEV site, which means the model is of the
  uncleaved fusion
- a flat statement that the file does not belong to this construct, when
  it does not

The model is compared with both the mature protein and the full fusion,
and the better fit is reported. That comparison is scored on how much of
the *model* each candidate explains, not only on identity: terminal gaps
are free in the alignment, so a model of the tagged fusion otherwise
matches the mature protein perfectly while quietly ignoring the tag.

Extra chains are handled: a second copy of the same sequence is noted as a
dimer, a different sequence is flagged in case the file is the wrong one.

**Heterogens** are classified rather than lumped together: ligands, single
ions, and likely crystallisation additives (glycerol, PEG, sulfate and the
rest), so nobody reads a cryoprotectant as a substrate analogue. Waters are
listed nowhere and drawn never. For each one the residues within 6 Å are
listed, which is the pocket lining.

The viewer is [3Dmol.js](https://3dmol.csb.pitt.edu/), vendored into
`app/static/` so the page needs no CDN and works on a server with no
outbound access. Styling follows a PyMOL session for an active site:
cartoon for the chain, ligands as sticks with small spheres, and the
lining residues as sticks including their backbone. **Surface** adds a
transparent surface over the whole chain, which is what shows whether a
ligand is buried, in a cleft, or on the outside; it is a toggle because
generating it takes a moment on a large model. Heterogens are left out of
the surface, so the ligand is not buried by it.

**Chain A only** appears when the file holds more than one chain, and
steps through them one at a time before returning to all of them. An
isolated chain keeps the ligands that chain binds and loses the others,
which is decided by which chain's residues line each heterogen rather
than by the chain the heterogen is filed under — many files put every
ligand in a chain of its own, and going by that label would drop the
ligand from the subunit it sits in. The surface and the camera follow the
isolated chain. The sizes are the constants at the top of
`app/static/viewer.js`:

```js
const LIGAND_SPHERE_SCALE = 0.3;   // PyMOL: set sphere_scale, 0.3
const LIGAND_STICK_RADIUS = 0.15;  // PyMOL default is 0.25
const POCKET_STICK_RADIUS = 0.16;  // the lining residues, backbone included
const POCKET_RADIUS = 6.0;         // Angstrom, matches the contact list
const SURFACE_OPACITY = 0.6;
```

The pocket selection uses 3Dmol's `byres`, the equivalent of PyMOL's
`byres`: it expands from the individual atoms inside the cutoff to the
whole residues they belong to, so the backbone is drawn too rather than a
few disconnected side-chain atoms.

If the construct's sequence is corrected later, **Check again** re-runs the
comparison without re-uploading.

Nothing has to be installed for the viewer: 3Dmol.js is a file in
`app/static/` that the browser loads from your own server. Static URLs
carry a version token derived from the files' timestamps, so after an
upgrade a browser cannot keep using a stylesheet or script it cached
earlier. The viewer panel also sets its height and positioning inline for
the same reason, since a stale stylesheet would otherwise collapse it to
nothing.

### Differences from the construct's own protein

Every model is aligned against the protein this construct encodes when it
is uploaded, and the residues that disagree are tabulated under the
viewer. **Differences** puts the same residues on the structure: a grey
cartoon with red sticks where the model has a different amino acid at a
position both sequences have, and amber sticks where the model has a
residue the plasmid's protein does not — a linker or tag the structure
was predicted with, or an expression artefact left in the file. Those are
not the same finding, which is why they are not the same colour. Up to a
dozen differences are labelled in place (`V31W`); beyond that the labels
would hide what they point at, so only the sticks are drawn. The view
zooms to the differences, since one changed residue on a 400-residue
model is invisible otherwise.

Residues *missing* from the model cannot be shown — there is nothing in
the file to colour — so those stay in the table above the viewer.

The button appears only when there is something to show, and it works on
models uploaded before it existed: it reads the comparison that was
already stored with the model, so nothing needs re-uploading.

### Aggregation propensity (SAP)

**Calculate SAP** under a model works out the spatial aggregation
propensity of Chennamsetty *et al.* (*J. Phys. Chem. B* **2010**, 114,
6614): for each residue, the sum over every residue whose atoms come
within 5 Å — itself included — of how exposed that side chain is compared
with the same side chain fully exposed, times its Black & Mould
hydrophobicity with glycine at zero. Positive means an exposed
hydrophobic neighbourhood, which is where aggregation nucleates; negative
means a polar or buried one. It cannot be done from sequence: the same
protein folded two ways scores differently, because the question is what
ends up next to what on the surface.

It runs on request rather than on upload, because it takes a few seconds
on a large model and it is a question about one particular model.
`app/sap.py` holds the whole calculation, and it is deliberately short
enough to read:

```python
CUTOFF = 5.0           # Angstrom, the neighbourhood radius
SAP_THRESHOLD = 0.2    # above this a residue counts as high
SURFACE_RSA = 0.20     # and it must also be this exposed
```

Accessibility is Shrake-Rupley from `Bio.PDB.SASA`, computed once per
residue; the side-chain share is the residue's area minus N, CA, C, O and
OXT, which is what the method asks for. Water is stripped first, every
other heterogen is kept — a bound ligand correctly shields the residues
lining its site, and dropping it would invent an exposed patch there.
Relative accessibility is normalised with the maxima of Tien *et al.*
(2013) and taken from the same surface rather than from DSSP, which is
the one deviation from the paper worth naming; both deviations are
printed under the table so the number is never presented as more
canonical than it is.

A residue is called **aggregation-prone** when it is both above the SAP
threshold and above the surface cutoff. The panel lists the 25 worst,
with the full per-residue table behind **All residues as CSV** for
plotting or comparing models. **Aggregation (SAP)** in the viewer row
draws the arrangement the lab's PyMOL script uses: grey cartoon,
half-transparent surface, and the prone residues in red sticks and
spheres, so the patches are the only coloured thing on the model. It is a
toggle, and the ligands stay visible underneath, since a patch beside a
bound ligand is worth seeing in context.

The button and the panel appear per model, so two predictions of the same
protein can be scored and compared side by side.

### PROPKA

**Plain** and **Rainbow** take everything off the cartoon first — the
surface and any of the three overlays — and un-press those buttons. They
are what you press to get back to where you started, and before this they
redrew the cartoon underneath whatever was on top of it, so pressing
Plain with a surface on did nothing at all and the button looked dead.
**Reset view** does the same and re-frames.

**Shifted pKa** in the viewer row draws the residues the calculation
found: a grey cartoon with each one in sticks, warm where the pKa is
raised and cool where it is lowered, because the direction is the point
— a raised aspartate and a lowered lysine mean different things.
Pointing at one gives its number and value (`ASP123  pKa 6.2 (+2.4)`);
up to eight are labelled outright as well, so a screenshot of the view
still says something. Beyond that the labels would hide what they point
at, and the hover carries it.

**Calculate pKa values** under a model runs PROPKA on the coordinates:
the pI of the folded protein, and the residues whose predicted pKa sits
at least a unit away from the usual solution value, which is what an
active site tends to produce. It is the calculation that cannot be done
from sequence.

It can be run on a model that is already stored, like SAP, rather than
only through the checkbox at upload: that checkbox is easy to miss, and
a model uploaded before PROPKA was installed never had the choice at
all. The button appears only when PROPKA is importable, and says so
when it is not.

A model that is backbone-only or heavily truncated gets a warning across
the numbers rather than silence — PROPKA will return a pI for anything,
including a structure it could not protonate.


The checkbox on the upload form does the same thing at the moment a model
arrives.

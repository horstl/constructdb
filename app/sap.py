"""Spatial Aggregation Propensity, from a structure.

SAP marks the patches of a folded protein where exposed hydrophobic
surface clusters together, which is where aggregation tends to start. It
needs coordinates: the same sequence folded two ways has different SAP,
because the question is what ends up next to what on the surface.

The definition here is the one in the lab's own `protein_analyzer.py`,
which follows Chennamsetty, Voynov, Kayser, Helk and Trout
(J. Phys. Chem. B 2010, 114, 6614–6624):

    SAP(i) = Σ  [ SAA_sidechain(j) / SAA_exposed(aa_j) ] × h(aa_j)
             j

summed over every residue j with any atom within the cutoff of any atom
of residue i, residue i included. The ratio is how exposed j's side chain
is compared with the same side chain fully exposed, and h is the
Black & Mould hydrophobicity normalised so that glycine is zero — so a
buried residue contributes almost nothing, and a well exposed charged one
contributes a negative amount.

Two deliberate differences from that script, both noted wherever the
result is shown:

* Relative solvent accessibility is computed from the same Shrake-Rupley
  run rather than from DSSP, so no external program is needed. The
  normalisation constants are the same (Tien et al. 2013).
* Water is removed before the surface is computed, and any other
  heteroatom is kept. A ligand genuinely does bury the residues lining
  its site, and ignoring it would report that pocket as exposed; the
  script, written for apo predicted models, does not distinguish. For a
  model with no heteroatoms the two agree exactly.
"""

from __future__ import annotations

import statistics
from dataclasses import asdict, dataclass
from pathlib import Path

from Bio.PDB import NeighborSearch
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.SASA import ShrakeRupley

from .structure import _one_letter, _plain, parse

# Black, S. D.; Mould, D. R. Anal. Biochem. 1991, 193, 72-82, normalised so
# glycine is zero, as used in J. Phys. Chem. B 2010, 114, 6614-6624.
BM_HYDROPHOBICITY = {
    "I": 0.442, "L": 0.442, "V": 0.324, "F": 0.499, "M": 0.237,
    "W": 0.377, "A": 0.115, "C": 0.179, "G": 0.000, "Y": 0.379,
    "T": -0.051, "S": -0.142, "N": -0.250, "Q": -0.265, "P": 0.210,
    "H": -0.336, "E": -0.458, "K": -0.218, "D": -0.473, "R": -0.501,
}

# Side-chain SAA of each residue fully exposed, in A^2. Histidine is the
# HSD tautomer; HSE would be 149.451, which the lab's script also neglects.
SAA_EXPOSED = {
    "F": 186.7, "I": 151.242, "L": 139.524, "Y": 200.306, "W": 229.619,
    "V": 124.237, "M": 164.674, "P": 111.533, "C": 95.2439, "A": 64.7809,
    "G": 23.1338, "T": 111.597, "S": 81.2159, "K": 177.366, "Q": 147.855,
    "N": 113.187, "H": 146.449, "E": 143.924, "D": 110.209, "R": 210.02,
}

# Maximum allowed solvent accessibility per residue, for the relative
# figure. Tien, Meyer, Sydykova, Spielman, Wilke (2013) PLOS ONE 8:e80635.
RES_MAX_ACC = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

CUTOFF = 5.0            # A, the radius the sum runs over
SAP_THRESHOLD = 0.2     # above this a residue counts as high SAP
SURFACE_RSA = 0.20      # above this a residue counts as surface

BACKBONE = ("N", "CA", "C", "O", "OXT")
WATERS = {"HOH", "WAT", "DOD", "H2O", "TIP3", "SOL"}


@dataclass
class ResidueSap:
    number: int
    aa: str
    sap: float
    rsa: float
    sidechain_sasa: float
    surface: bool
    aggregation_prone: bool
    neighbours: int


def compute(path: Path, fmt: str, chain_id: str | None = None,
            cutoff: float = CUTOFF) -> dict:
    """SAP for every residue of one chain.

    Returns a dictionary ready to store as JSON: the per-residue scores,
    the parameters used, and the summary worth putting on a page.
    """
    structure = parse(Path(path), fmt)
    model = next(iter(structure))

    # Water would bury the whole surface; nothing else is removed.
    waters = 0
    for chain in model:
        for residue in list(chain):
            if residue.get_resname().strip().upper() in WATERS:
                chain.detach_child(residue.id)
                waters += 1

    chains = [c for c in model
              if any(is_aa(r, standard=False) for r in c)]
    if not chains:
        raise ValueError("No amino acid chain in this model.")
    chain = next((c for c in chains if c.id == chain_id), chains[0])

    ShrakeRupley().compute(model, level="R")

    residues = []
    for residue in chain:
        if not is_aa(residue, standard=False):
            continue
        letter = _one_letter(residue.get_resname())
        if letter not in SAA_EXPOSED:
            continue            # a modified residue with no reference value
        backbone = sum(residue[name].sasa for name in BACKBONE
                       if name in residue)
        residues.append((residue, letter, max(residue.sasa - backbone, 0.0)))

    if not residues:
        raise ValueError("No standard amino acids in this chain.")

    # Every residue in the model is a possible neighbour, including the
    # other chains of a multimer: a residue at a subunit interface is
    # shielded by its partner, and that is part of the answer.
    searchable = [atom for atom in model.get_atoms()
                  if is_aa(atom.get_parent(), standard=False)]
    search = NeighborSearch(searchable)

    # the per-residue term of the sum, by residue object
    term = {}
    for residue, letter, sidechain in residues:
        term[residue] = (sidechain / SAA_EXPOSED[letter]
                         * BM_HYDROPHOBICITY[letter])

    out: list[ResidueSap] = []
    for residue, letter, sidechain in residues:
        near = set()
        for atom in residue:
            for found in search.search(atom.coord, cutoff, level="R"):
                if found in term:
                    near.add(found)
        near.add(residue)                      # residue i counts itself

        score = sum(term[other] for other in near)
        rsa = residue.sasa / RES_MAX_ACC[letter]
        surface = rsa > SURFACE_RSA
        out.append(ResidueSap(
            number=residue.id[1], aa=letter, sap=round(score, 4),
            rsa=round(rsa, 3), sidechain_sasa=round(sidechain, 1),
            surface=surface,
            aggregation_prone=surface and score > SAP_THRESHOLD,
            neighbours=len(near) - 1,
        ))

    scores = [r.sap for r in out]
    prone = [r for r in out if r.aggregation_prone]
    # Biopython hands back numpy scalars, which json.dumps refuses
    return _plain({
        "chain": chain.id,
        "cutoff": cutoff,
        "sap_threshold": SAP_THRESHOLD,
        "surface_rsa": SURFACE_RSA,
        "n_residues": len(out),
        "min": round(min(scores), 4),
        "median": round(statistics.median(scores), 4),
        "max": round(max(scores), 4),
        "n_high": sum(1 for r in out if r.sap > SAP_THRESHOLD),
        "n_surface": sum(1 for r in out if r.surface),
        "n_prone": len(prone),
        # the patches worth looking at, worst first
        "prone": [asdict(r) for r in
                  sorted(prone, key=lambda r: -r.sap)],
        "residues": [asdict(r) for r in out],
        "waters_removed": waters,
        "heteroatoms_kept": any(
            not is_aa(r, standard=False) for c in model for r in c),
    })

"""Generate synthetic PDB files for testing the structure checks.

Real coordinates are not needed to test sequence extraction, the
comparison logic or ligand detection, but the geometry has to be plausible
enough that a ligand placed near the chain really is within the contact
cutoff. Residues are laid out along an ideal alpha helix, which gives
sensible interatomic distances.
"""

from __future__ import annotations

import math

THREE = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY",
    "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
    "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER", "T": "THR", "V": "VAL",
    "W": "TRP", "Y": "TYR",
}

# ideal alpha helix: 1.5 A rise per residue, 100 degrees per residue, 2.3 A radius
RISE = 1.5
TWIST = math.radians(100.0)
RADIUS = 2.3


# Residues per helical segment, and how the segments are packed. A single
# continuous helix would be ~1.5 A per residue in one direction, so a
# 260-residue chain becomes a 390 A rod: viewed end-on that is a dot, and
# nothing like a real fold. Breaking the chain into short helices packed
# into a grid gives a compact object of realistic dimensions, which is what
# the viewer and the contact search should be exercised against.
SEGMENT = 14
COLUMNS = 4
SPACING = 10.5


def _helix_point(i: int, radius: float = RADIUS, offset: float = 0.0):
    """Position of residue i in a folded bundle of short helices."""
    segment, within = divmod(i, SEGMENT)
    column = segment % COLUMNS
    row = segment // COLUMNS
    # alternate direction so consecutive segments run antiparallel, as in a
    # real helical bundle, and the chain does not have to jump back
    direction = 1 if segment % 2 == 0 else -1
    z = within * RISE * direction + (0.0 if direction > 0 else SEGMENT * RISE)
    angle = i * TWIST + offset
    return (
        radius * math.cos(angle) + column * SPACING,
        radius * math.sin(angle) + row * SPACING,
        z,
    )


def _atom_line(serial: int, name: str, resname: str, chain: str, resnum: int,
               xyz, element: str, het: bool = False, occ: float = 1.00,
               bfac: float = 20.0) -> str:
    record = "HETATM" if het else "ATOM  "
    # PDB is column-oriented; the atom name field is itself padded by
    # convention, with one leading space for a single-character element
    name_field = f" {name:<3}" if len(name) < 4 else name
    return (
        f"{record}{serial:>5} {name_field}{'':1}{resname:>3} {chain}{resnum:>4}"
        f"{'':1}   {xyz[0]:>8.3f}{xyz[1]:>8.3f}{xyz[2]:>8.3f}"
        f"{occ:>6.2f}{bfac:>6.2f}          {element:>2}\n"
    )


def protein_chain(sequence: str, chain: str = "A", first_resnum: int = 1,
                  serial_start: int = 1, skip: set[int] | None = None,
                  z_offset: float = 0.0, radius: float = RADIUS) -> tuple[str, int]:
    """Backbone plus CB for one chain.

    `skip` holds 1-based positions within the sequence that are left out
    entirely, which is how a disordered loop is simulated.
    """
    skip = skip or set()
    out = []
    serial = serial_start
    for i, aa in enumerate(sequence):
        position = i + 1
        if position in skip:
            continue
        resnum = first_resnum + i
        resname = THREE[aa]
        ca = _helix_point(i, radius)
        ca = (ca[0], ca[1], ca[2] + z_offset)
        # place N, C and O around CA at realistic distances
        n = (ca[0] - 0.9, ca[1] - 0.8, ca[2] - 0.6)
        c = (ca[0] + 1.0, ca[1] + 0.6, ca[2] + 0.5)
        o = (c[0] + 0.5, c[1] + 0.9, c[2] + 0.3)
        for name, xyz, element in (("N", n, "N"), ("CA", ca, "C"),
                                   ("C", c, "C"), ("O", o, "O")):
            out.append(_atom_line(serial, name, resname, chain, resnum,
                                  xyz, element))
            serial += 1
        if aa != "G":
            cb = (ca[0] * 1.6, ca[1] * 1.6, ca[2])
            out.append(_atom_line(serial, "CB", resname, chain, resnum, cb, "C"))
            serial += 1
    return "".join(out), serial


def hetatm_residue(resname: str, atoms: list[tuple[str, tuple, str]],
                   chain: str, resnum: int, serial_start: int) -> tuple[str, int]:
    out = []
    serial = serial_start
    for name, xyz, element in atoms:
        out.append(_atom_line(serial, name, resname, chain, resnum, xyz,
                              element, het=True))
        serial += 1
    return "".join(out), serial


def build(sequence: str, *, ligand: bool = False, ion: bool = False,
          additive: bool = False, water: int = 0, skip: set[int] | None = None,
          second_chain: str | None = None, first_resnum: int = 1,
          models: int = 1, ligand_chain: str = "A") -> str:
    """Assemble a complete PDB file."""
    body, serial = protein_chain(sequence, "A", first_resnum, 1, skip)

    if second_chain is not None:
        extra, serial = protein_chain(second_chain, "B", 1, serial,
                                      z_offset=25.0, radius=RADIUS)
        body += extra

    hetero = ""
    # put the ligand right next to residue 10 of chain A so that contacts
    # are genuinely within the cutoff
    anchor = _helix_point(9)
    if ligand:
        centre = (anchor[0] + 4.0, anchor[1], anchor[2])
        atoms = [
            ("C1", centre, "C"),
            ("C2", (centre[0] + 1.4, centre[1], centre[2]), "C"),
            ("O1", (centre[0] + 1.4, centre[1] + 1.2, centre[2]), "O"),
            ("O2", (centre[0], centre[1] - 1.2, centre[2]), "O"),
            ("N1", (centre[0] - 1.3, centre[1], centre[2] + 0.8), "N"),
        ]
        chunk, serial = hetero_append(hetero, "LIG", atoms, serial,
                                      chain=ligand_chain)
        hetero += chunk
    if ion:
        pos = (anchor[0] + 3.0, anchor[1] + 2.5, anchor[2] + 1.0)
        chunk, serial = hetero_append(hetero, "ZN", [("ZN", pos, "ZN")], serial,
                                      resnum=301)
        hetero += chunk
    if additive:
        pos = (anchor[0] - 6.0, anchor[1] + 6.0, anchor[2] + 6.0)
        atoms = [("C1", pos, "C"),
                 ("O1", (pos[0] + 1.4, pos[1], pos[2]), "O"),
                 ("C2", (pos[0], pos[1] + 1.4, pos[2]), "C")]
        chunk, serial = hetero_append(hetero, "GOL", atoms, serial, resnum=401)
        hetero += chunk
    for k in range(water):
        pos = (anchor[0] + 8.0 + k, anchor[1] + 8.0, anchor[2])
        chunk, serial = hetero_append(hetero, "HOH", [("O", pos, "O")], serial,
                                      resnum=500 + k)
        hetero += chunk

    header = (
        "HEADER    SYNTHETIC TEST STRUCTURE                 01-JAN-70   TEST\n"
        "TITLE     GENERATED FOR CONSTRUCTDB TESTS\n"
    )
    if models > 1:
        parts = [header]
        for m in range(1, models + 1):
            parts.append(f"MODEL     {m:>4}\n{body}{hetero}ENDMDL\n")
        parts.append("END\n")
        return "".join(parts)
    return f"{header}{body}{hetero}TER\nEND\n"


def hetero_append(existing: str, resname: str, atoms, serial_start: int,
                  resnum: int = 201, chain: str = "A"):
    return hetatm_residue(resname, atoms, chain, resnum, serial_start)


if __name__ == "__main__":
    seq = "MGSSHHHHHHSSGENLYFQSGYDRVLNGAPYPAGITVTEAAILLMDGRVEEATALLEQLIA"
    pdb = build(seq, ligand=True, ion=True, additive=True, water=3,
                skip={30, 31, 32})
    print(pdb[:400])
    print(f"... {len(pdb.splitlines())} lines")

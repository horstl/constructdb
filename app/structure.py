"""Structure models: parsing, checking them against the construct, and
working out what to show in the viewer.

The point of the check is to catch the mistakes that actually happen: a
model uploaded against the wrong construct, a crystal structure of an
older variant, a model that still carries the tag the mature protein does
not, or a point mutation nobody mentioned. The report is written in terms
of residues rather than percentages wherever it can be, because "G142 is S
in the model" is actionable and "99.6% identity" is not.
"""

from __future__ import annotations

import contextlib
import gzip
import io
import re
from dataclasses import dataclass, field
from pathlib import Path

from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, NeighborSearch, PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.Data.IUPACData import protein_letters_3to1_extended

# Residues that are solvent and never worth drawing.
WATER = {"HOH", "DOD", "WAT", "H2O"}

# Single-atom species that belong in the picture as spheres rather than
# sticks. Metals an enzyme group cares about are in here.
IONS = {
    "ZN", "MG", "CA", "MN", "FE", "FE2", "FE3", "CU", "CU1", "CO", "NI",
    "NA", "K", "CS", "RB", "LI", "CD", "HG", "CL", "BR", "IOD", "F",
    "SR", "BA", "PB", "AU", "AG", "PT", "W", "MO", "V",
}

# Things that are usually left over from crystallisation rather than
# deliberate. Still drawn, but flagged, so nobody reads a glycerol as a
# substrate analogue.
CRYO = {
    "GOL", "EDO", "PEG", "PG4", "PGE", "1PE", "2PE", "P6G", "MPD", "DMS",
    "SO4", "PO4", "ACT", "ACY", "FMT", "CIT", "TRS", "TLA", "MES", "EPE",
    "IMD", "BME", "DTT", "NH4", "AZI", "SCN", "NO3", "MLI", "BCT",
}

# Modified residues that are part of the chain, not ligands.
MODIFIED_AA = {"MSE": "M", "SEP": "S", "TPO": "T", "PTR": "Y", "CSO": "C",
               "CSD": "C", "CME": "C", "KCX": "K", "MLY": "K", "HIC": "H",
               "PCA": "Q", "FME": "M", "ABA": "A", "CGU": "E", "OCS": "C"}


def _plain(value):
    """Convert numpy scalars to built-in types for JSON storage.

    Biopython hands back numpy integers for residue numbers and numpy
    floats for coordinates. They behave like numbers everywhere except in
    json.dumps, which refuses them, so they are converted here at the one
    boundary where it matters rather than at every use.
    """
    if isinstance(value, dict):
        return {str(k): _plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(v) for v in value]
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return value
    if hasattr(value, "item"):          # numpy scalar
        return value.item()
    if isinstance(value, int):
        return int(value)
    if isinstance(value, float):
        return float(value)
    return value


@dataclass
class Chain:
    chain_id: str
    sequence: str
    residue_numbers: list[int]
    icodes: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass
class Ligand:
    resname: str
    chain_id: str
    resnum: int
    n_atoms: int
    kind: str                       # "ligand", "ion" or "additive"
    contacts: list[str] = field(default_factory=list)
    # Chains whose residues line this heterogen. Not the same as chain_id:
    # many files put every ligand in a chain of its own, so the chain it is
    # filed under says nothing about what it binds. The viewer needs this to
    # keep the right ligand when one chain of a multimer is isolated.
    contact_chains: list[str] = field(default_factory=list)

    @property
    def selector(self) -> dict:
        """A 3Dmol selection for exactly this residue."""
        return {"resn": self.resname, "chain": self.chain_id,
                "resi": str(self.resnum)}


@dataclass
class Comparison:
    matched_against: str            # "mature" or "full"
    chain_id: str
    identity: float                 # over the aligned region, 0..1
    coverage: float                 # fraction of the expected sequence modelled
    explained: float = 0.0          # fraction of the MODEL the expectation covers
    missing_internal: list[tuple[int, int, str]] = field(default_factory=list)
    missing_nterm: tuple[int, int, str] | None = None
    missing_cterm: tuple[int, int, str] | None = None
    extra: list[tuple[str, str]] = field(default_factory=list)
    mismatches: list[tuple[int, str, str, int]] = field(default_factory=list)
    # each mismatch: (expected position, expected aa, observed aa, structure resnum)
    # Residues in the model that the expected sequence has nothing for, as
    # (structure resnum, aa). `extra` above says the same thing as text for
    # the page; this is the same information in a form the viewer can
    # select on, since a residue number cannot be recovered from "12-18"
    # once insertion codes are in play.
    extra_residues: list[tuple[int, str]] = field(default_factory=list)

    warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return _plain({
            "matched_against": self.matched_against,
            "chain_id": self.chain_id,
            "identity": round(100 * self.identity, 2),
            "coverage": round(100 * self.coverage, 1),
            "explained": round(100 * self.explained, 1),
            "missing_internal": [list(m) for m in self.missing_internal],
            "missing_nterm": list(self.missing_nterm) if self.missing_nterm else None,
            "missing_cterm": list(self.missing_cterm) if self.missing_cterm else None,
            "extra": [list(e) for e in self.extra],
            "extra_residues": [list(e) for e in self.extra_residues],
            "mismatches": [list(m) for m in self.mismatches],
            "warnings": self.warnings,
            "notes": self.notes,
        })


@dataclass
class StructureReport:
    format: str
    n_models: int
    chains: list[Chain]
    extra_chains: list[Chain]
    ligands: list[Ligand]
    comparison: Comparison | None
    warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return _plain({
            "format": self.format,
            "n_models": self.n_models,
            "chains": [{"id": c.chain_id, "length": len(c),
                        "first": c.residue_numbers[0] if c.residue_numbers else None,
                        "last": c.residue_numbers[-1] if c.residue_numbers else None}
                       for c in self.chains],
            "extra_chains": [{"id": c.chain_id, "length": len(c),
                              "sequence": c.sequence[:400]}
                             for c in self.extra_chains],
            "ligands": [{"resname": l.resname, "chain": l.chain_id,
                         "resnum": l.resnum, "n_atoms": l.n_atoms,
                         "kind": l.kind, "contacts": l.contacts,
                         "contact_chains": l.contact_chains}
                        for l in self.ligands],
            "comparison": self.comparison.as_dict() if self.comparison else None,
            "warnings": self.warnings,
            "notes": self.notes,
        })


# --------------------------------------------------------------------------
# parsing
# --------------------------------------------------------------------------

def detect_format(filename: str) -> str:
    name = filename.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    if name.endswith((".cif", ".mmcif")):
        return "cif"
    if name.endswith((".pdb", ".ent", ".pdb1", ".brk")):
        return "pdb"
    raise ValueError(
        "Unrecognised file type. Upload a .pdb or .cif file, optionally gzipped."
    )


def read_text(path: Path) -> str:
    data = path.read_bytes()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return data.decode("utf-8", errors="replace")


def parse(path: Path, fmt: str):
    """Parse a structure file, tolerating the usual irregularities.

    The text is read and decompressed first so that a gzipped upload works
    the same as a plain one.
    """
    text = read_text(path)
    parser = (MMCIFParser(QUIET=True) if fmt == "cif"
              else PDBParser(QUIET=True, PERMISSIVE=True))
    structure = parser.get_structure("model", io.StringIO(text))
    if not list(structure.get_atoms()):
        raise ValueError("The file contains no atoms.")
    return structure


def _one_letter(resname: str) -> str | None:
    resname = resname.strip().upper()
    if resname in MODIFIED_AA:
        return MODIFIED_AA[resname]
    letter = protein_letters_3to1_extended.get(resname.capitalize())
    if letter is None:
        letter = protein_letters_3to1_extended.get(resname.title())
    return letter


def chains_of(structure) -> list[Chain]:
    """Sequences actually present in the coordinates, per chain.

    Read from the atom records rather than SEQRES on purpose: what matters
    for checking a model is which residues were really built, and a gap
    here is exactly the disordered loop worth reporting.
    """
    model = next(structure.get_models())
    chains: list[Chain] = []
    for chain in model:
        seq, nums, icodes = [], [], []
        for residue in chain:
            het, resseq, icode = residue.id
            letter = _one_letter(residue.get_resname())
            if letter is None:
                continue
            # a standard residue, or one of the modified ones treated as part
            # of the chain; HETATM waters and ligands are excluded
            if het.strip() and residue.get_resname().upper() not in MODIFIED_AA:
                continue
            if not (is_aa(residue, standard=False)
                    or residue.get_resname().upper() in MODIFIED_AA):
                continue
            seq.append(letter)
            nums.append(resseq)
            icodes.append(icode.strip())
        if seq:
            chains.append(Chain(chain.id, "".join(seq), nums, icodes))
    return chains


def ligands_of(structure, contact_cutoff: float = 6.0) -> list[Ligand]:
    """Every non-solvent heterogen, with the residues lining it."""
    model = next(structure.get_models())
    protein_atoms = [a for a in model.get_atoms()
                     if a.get_parent().id[0].strip() == ""
                     or a.get_parent().get_resname().upper() in MODIFIED_AA]
    search = NeighborSearch(protein_atoms) if protein_atoms else None

    found: list[Ligand] = []
    for chain in model:
        for residue in chain:
            het, resseq, _ = residue.id
            resname = residue.get_resname().strip().upper()
            if not het.strip():
                continue                      # part of the chain
            if resname in WATER:
                continue
            if resname in MODIFIED_AA:
                continue                      # counted as part of the chain
            atoms = [a for a in residue]
            kind = ("ion" if resname in IONS or len(atoms) == 1
                    else "additive" if resname in CRYO
                    else "ligand")

            contacts: set[str] = set()
            contact_chains: set[str] = set()
            if search is not None:
                for atom in atoms:
                    for near in search.search(atom.coord, contact_cutoff):
                        parent = near.get_parent()
                        letter = _one_letter(parent.get_resname()) or "X"
                        near_chain = parent.get_parent().id
                        contact_chains.add(near_chain)
                        contacts.add(f"{letter}{parent.id[1]}"
                                     f"{'/' + near_chain if len(list(model)) > 1 else ''}")
            found.append(Ligand(
                resname=resname, chain_id=chain.id, resnum=resseq,
                n_atoms=len(atoms), kind=kind,
                contacts=sorted(contacts, key=_residue_sort_key),
                contact_chains=sorted(contact_chains),
            ))
    return found


def _residue_sort_key(label: str):
    m = re.match(r"([A-Z])(\d+)", label)
    return (int(m.group(2)), label) if m else (0, label)


# --------------------------------------------------------------------------
# comparing the model with the construct
# --------------------------------------------------------------------------

def _aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    # heavy gap opening, light extension, so an unmodelled loop comes out as
    # one gap rather than a scatter of small ones
    aligner.open_gap_score = -12.0
    aligner.extend_gap_score = -0.4
    # terminal gaps are free: a crystal structure routinely lacks a few
    # residues at each end, which is not a discrepancy worth shouting about
    aligner.end_gap_score = 0.0
    return aligner


def compare(expected: str, chain: Chain, label: str) -> Comparison:
    """Align one modelled chain against the expected protein sequence."""
    observed = chain.sequence
    alignment = _aligner().align(expected, observed)[0]

    aligned_pairs = 0
    identical = 0
    mismatches: list[tuple[int, str, str, int]] = []
    missing: list[tuple[int, int]] = []     # expected index ranges, 0-based
    extra_runs: list[tuple[int, int]] = []  # observed index ranges

    t_blocks, q_blocks = alignment.aligned
    # walk the alignment, filling in the gaps between aligned blocks
    prev_t = prev_q = 0
    for (ts, te), (qs, qe) in zip(t_blocks, q_blocks):
        if ts > prev_t:
            missing.append((prev_t, ts))
        if qs > prev_q:
            extra_runs.append((prev_q, qs))
        for k in range(te - ts):
            aligned_pairs += 1
            e, o = expected[ts + k], observed[qs + k]
            if e == o:
                identical += 1
            else:
                mismatches.append((ts + k + 1, e, o, chain.residue_numbers[qs + k]))
        prev_t, prev_q = te, qe
    if prev_t < len(expected):
        missing.append((prev_t, len(expected)))
    if prev_q < len(observed):
        extra_runs.append((prev_q, len(observed)))

    identity = identical / aligned_pairs if aligned_pairs else 0.0
    coverage = aligned_pairs / len(expected) if expected else 0.0

    result = Comparison(
        matched_against=label, chain_id=chain.chain_id,
        identity=identity, coverage=coverage,
        explained=aligned_pairs / len(observed) if observed else 0.0,
    )

    for start, end in missing:
        segment = expected[start:end]
        entry = (start + 1, end, segment if len(segment) <= 40 else
                 f"{segment[:18]}…{segment[-18:]} ({len(segment)} aa)")
        if start == 0:
            result.missing_nterm = entry
        elif end == len(expected):
            result.missing_cterm = entry
        else:
            result.missing_internal.append(entry)

    for start, end in extra_runs:
        segment = observed[start:end]
        first_num = chain.residue_numbers[start] if start < len(chain.residue_numbers) else "?"
        last_num = chain.residue_numbers[end - 1] if end - 1 < len(chain.residue_numbers) else "?"
        result.extra.append((f"{first_num}-{last_num}", segment))
        for k in range(start, min(end, len(chain.residue_numbers))):
            result.extra_residues.append(
                (chain.residue_numbers[k], observed[k]))

    result.mismatches = mismatches
    return result


def _describe(result: Comparison, expected_len: int) -> None:
    """Turn the raw differences into sentences someone can act on."""
    label = "mature protein" if result.matched_against == "mature" else "full fusion"

    if result.identity < 0.7 or result.coverage < 0.4:
        result.warnings.append(
            f"This model does not look like this construct. It accounts for "
            f"only {100 * result.coverage:.0f}% of the {label}, and "
            f"{100 * result.identity:.0f}% of the residues that could be "
            f"aligned match. Check that the file belongs to this construct."
        )
        return

    if result.mismatches:
        shown = ", ".join(
            f"{e}{pos}→{o} (residue {num} in the model)"
            for pos, e, o, num in result.mismatches[:8]
        )
        more = (f" and {len(result.mismatches) - 8} more"
                if len(result.mismatches) > 8 else "")
        result.warnings.append(
            f"{len(result.mismatches)} residue(s) differ from the {label}: "
            f"{shown}{more}. Either the model is of a different variant or the "
            "sequence in the database is not what was crystallised or predicted."
        )

    for start, end, segment in result.missing_internal:
        result.warnings.append(
            f"Residues {start}–{end} of the {label} are absent from the model "
            f"({segment}). In a crystal structure this is usually a disordered "
            "loop; in a predicted model it means the sequence that was "
            "submitted was not the full one."
        )

    if result.missing_nterm:
        start, end, segment = result.missing_nterm
        result.notes.append(
            f"The first {end} residue(s) of the {label} are not modelled "
            f"({segment})."
        )
    if result.missing_cterm:
        start, end, segment = result.missing_cterm
        result.notes.append(
            f"The last {end - start + 1} residue(s) of the {label} are not "
            f"modelled ({segment})."
        )

    for position, segment in result.extra:
        hint = ""
        if re.search(r"H{4,}", segment):
            hint = (" That looks like a His tag: the model is probably of the "
                    "tagged protein, so compare it with the full fusion rather "
                    "than the mature protein.")
        elif "ENLYFQ" in segment:
            hint = (" That contains a TEV site, so the model is of the uncleaved "
                    "fusion.")
        result.warnings.append(
            f"The model has {len(segment)} residue(s) at positions {position} "
            f"that are not in the {label}: {segment[:60]}"
            f"{'…' if len(segment) > 60 else ''}.{hint}"
        )

    if not result.warnings:
        result.notes.append(
            f"The model matches the {label} exactly over the "
            f"{int(result.coverage * expected_len)} residue(s) it contains."
        )


def analyse(path: Path, fmt: str, mature: str, full: str,
            candidates: list[tuple[str, str]] | None = None) -> StructureReport:
    """Parse a structure and check it against the construct's protein.

    `candidates` is the list of (label, sequence) the model might be of.
    It defaults to this construct's mature and full protein; a plasmid
    that carries two genes passes both cassettes' proteins, so a model of
    the second one is recognised as such instead of being reported as not
    matching the first.
    """
    structure = parse(path, fmt)
    n_models = len(list(structure.get_models()))
    chains = chains_of(structure)
    ligands = ligands_of(structure)

    report = StructureReport(format=fmt, n_models=n_models, chains=chains,
                             extra_chains=[], ligands=ligands, comparison=None)

    if n_models > 1:
        report.notes.append(
            f"The file holds {n_models} models; only the first is shown and checked."
        )
    if not chains:
        report.warnings.append(
            "No protein chain could be read from this file, so it cannot be "
            "checked against the construct."
        )
        return report

    candidates = [(label, seq) for label, seq in
                  (candidates or [("mature", mature), ("full", full)])
                  if seq]
    if not candidates:
        report.warnings.append(
            "This construct has no translated protein to compare against, so "
            "the model was stored without being checked."
        )
        return report

    # try every chain against both the mature protein and the full fusion,
    # and keep the single best fit; a dimer or a complex is handled by
    # treating the other chains separately
    # Scoring has to include how much of the MODEL each candidate accounts
    # for, not only how well it matches. Terminal gaps are free, so a model
    # of the tagged fusion matches the mature protein perfectly over the
    # mature part while quietly ignoring the tag; without the third term
    # that ties with the correct answer and can win.
    def score(result: Comparison) -> tuple[float, float, float]:
        return (round(result.identity, 6), round(result.explained, 6),
                round(result.coverage, 6))

    best: Comparison | None = None
    best_chain: Chain | None = None
    for chain in chains:
        for label, seq in candidates:
            result = compare(seq, chain, label)
            if best is None or score(result) > score(best):
                best, best_chain = result, chain

    expected_len = len(dict(candidates)[best.matched_against])
    _describe(best, expected_len)
    report.comparison = best

    for chain in chains:
        if best_chain is not None and chain.chain_id == best_chain.chain_id:
            continue
        same = chain.sequence == best_chain.sequence
        if same:
            report.notes.append(
                f"Chain {chain.chain_id} has the same sequence as chain "
                f"{best_chain.chain_id}: the file contains more than one copy "
                "of this protein."
            )
        else:
            report.extra_chains.append(chain)
            report.warnings.append(
                f"Chain {chain.chain_id} ({len(chain)} aa) is a different "
                "sequence from this construct. If the model is of a complex "
                "that is expected; otherwise the file may be the wrong one."
            )

    real_ligands = [l for l in ligands if l.kind == "ligand"]
    additives = [l for l in ligands if l.kind == "additive"]
    ions = [l for l in ligands if l.kind == "ion"]
    if real_ligands:
        report.notes.append(
            "Ligand(s): " + ", ".join(
                f"{l.resname} ({l.n_atoms} atoms, chain {l.chain_id} {l.resnum})"
                for l in real_ligands)
        )
    if ions:
        report.notes.append("Ion(s): " + ", ".join(
            f"{l.resname} {l.resnum}" for l in ions))
    if additives:
        report.notes.append(
            "Probable crystallisation additives, shown but unlikely to be "
            "meaningful: " + ", ".join(f"{l.resname} {l.resnum}" for l in additives)
        )
    return report


# --------------------------------------------------------------------------
# PROPKA, which only becomes possible once a structure exists
# --------------------------------------------------------------------------

def run_propka(path: Path, fmt: str) -> dict:
    """pKa values and a folded-state pI, computed from the coordinates.

    This is the calculation that could not be offered from sequence alone.
    It needs a PDB file, so an mmCIF upload is converted first. Residues
    whose predicted pKa has shifted far from the model value are the
    interesting output for an enzyme active site, so those are picked out.
    """
    import tempfile

    from propka.run import single

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "input.pdb"
        if fmt == "pdb":
            work.write_text(read_text(path))
        else:
            from Bio.PDB import PDBIO
            io_writer = PDBIO()
            io_writer.set_structure(parse(path, fmt))
            io_writer.save(str(work))

        # PROPKA reports structural complaints on stdout, which would end
        # up in the service log for every upload. The relevant ones surface
        # as a missing result, so they are captured rather than printed.
        chatter = io.StringIO()
        with contextlib.redirect_stdout(chatter), \
                contextlib.redirect_stderr(chatter):
            molecule = single(str(work), optargs=["--quiet"], write_pka=False)

        groups = []
        for group in molecule.conformations["AVR"].groups:
            if not getattr(group, "titratable", False):
                continue
            atom = group.atom
            model_pka = getattr(group, "model_pka", None)
            pka = getattr(group, "pka_value", None)
            if pka is None:
                continue
            shift = (pka - model_pka) if model_pka is not None else None
            groups.append({
                "residue": f"{atom.res_name.strip()}{atom.res_num}",
                # the number on its own as well, so the viewer can select
                # on it without picking the string apart
                "number": atom.res_num,
                "chain": atom.chain_id,
                "group": group.type,
                "pka": round(pka, 2),
                "model_pka": round(model_pka, 2) if model_pka is not None else None,
                "shift": round(shift, 2) if shift is not None else None,
            })

        pi_folded = pi_unfolded = None
        try:
            # get_pi lives on the molecule and returns folded, then unfolded
            with contextlib.redirect_stdout(chatter):
                pi_folded, pi_unfolded = molecule.get_pi()
        except Exception as exc:  # noqa: BLE001
            complaint = str(exc)

    shifted = sorted(
        (g for g in groups if g["shift"] is not None and abs(g["shift"]) >= 1.0),
        key=lambda g: -abs(g["shift"]),
    )
    complaints = _propka_complaints(chatter.getvalue())
    return _plain({
        "complaints": complaints,
        "pi_folded": round(pi_folded, 2) if pi_folded is not None else None,
        "pi_unfolded": round(pi_unfolded, 2) if pi_unfolded is not None else None,
        "n_titratable": len(groups),
        "shifted": shifted[:20],
        "note": (
            "PROPKA predicts pKa values from the three-dimensional structure, "
            "so these differ from the sequence-based pI values above and are "
            "only as good as the model. Residues listed below have a predicted "
            "pKa at least one unit from the usual solution value, which is "
            "what an active site tends to produce."
        ),
    })


def _propka_complaints(output: str) -> list[str]:
    """Summarise what PROPKA objected to, without reprinting all of it.

    A model missing side chain atoms, or one built from a prediction with
    no hydrogens, produces pages of these. The count matters more than the
    detail: it tells you whether to trust the numbers.
    """
    missing = len(re.findall(r"Missing atoms or failed protonation", output))
    complaints: list[str] = []
    if missing:
        complaints.append(
            f"PROPKA could not protonate {missing} residue(s) in this model. "
            "Values from an incomplete structure, such as a backbone-only or "
            "heavily truncated model, should not be relied on."
        )
    return complaints

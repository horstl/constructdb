"""Protein property calculation.

Isoelectric points are reported for several pKa sets at once, because they
genuinely disagree: for a typical protein the spread between the ExPASy
(Bjellqvist) and IPC2 values is a few tenths of a pH unit and can exceed
one unit for strongly charged sequences. Reporting a single number would
imply a precision that does not exist, so every value is stored with the
set it came from.

PROPKA is not available here: it derives pKa values from a three
dimensional structure and cannot be run on a bare sequence. If a model is
uploaded for a construct, `propka_available()` explains how to wire it in.

pKa sets
--------
Bjellqvist   as implemented by Biopython, i.e. the ExPASy ProtParam values,
             including the residue-specific terminal corrections
IPC2_protein Kozlowski 2021. Note that the terminal values in this set are
             fitted parameters, not physical pKa values.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from Bio.SeqUtils import molecular_weight
from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint
from Bio.SeqUtils.ProtParam import ProteinAnalysis

AA = "ACDEFGHIKLMNPQRSTVWY"

# pKa sets as (positive groups, negative groups)
PKA_SETS: dict[str, tuple[dict[str, float], dict[str, float]]] = {
    "IPC2_protein": (
        {"Nterm": 5.779, "K": 9.247, "R": 10.223, "H": 5.492},
        {"Cterm": 6.065, "D": 3.766, "E": 4.497, "C": 7.890, "Y": 11.491},
    ),
}

# The sets shown on a construct page, in this order. Constructs computed by
# an earlier version may still carry other sets in their stored properties;
# listing the ones to display here means those are ignored rather than
# appearing until everything happens to be recomputed.
PI_SETS_SHOWN = ["Bjellqvist", "IPC2_protein"]

EXT_TYR = 1490
EXT_TRP = 5500
EXT_CYSTINE = 125


@dataclass
class Properties:
    length: int
    mw: float                      # Da, average mass
    mw_monoisotopic: float
    pi: dict[str, float] = field(default_factory=dict)
    # The same protein without its initiator methionine, when the host
    # would take it off. Only the two masses: nothing else moves by more
    # than the rounding on the page. None when the rule does not apply.
    mw_met_removed: float | None = None
    mw_monoisotopic_met_removed: float | None = None
    met_note: str = ""
    ext_reduced: int = 0
    ext_oxidised: int = 0
    a280_reduced: float = 0.0      # A280 of a 1 mg/mL solution
    a280_oxidised: float = 0.0
    gravy: float = 0.0
    instability_index: float = 0.0
    aromaticity: float = 0.0
    charge_at_ph7: float = 0.0
    charge_ph: float = 7.0
    composition: dict[str, int] = field(default_factory=dict)
    composition_pct: dict[str, float] = field(default_factory=dict)
    n_cys: int = 0
    n_met: int = 0
    warnings: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "length": self.length,
            "mw": round(self.mw, 1),
            "mw_monoisotopic": round(self.mw_monoisotopic, 2),
            "pi": {k: round(v, 2) for k, v in self.pi.items()},
            "mw_met_removed": (round(self.mw_met_removed, 1)
                               if self.mw_met_removed else None),
            "mw_monoisotopic_met_removed": (
                round(self.mw_monoisotopic_met_removed, 2)
                if self.mw_monoisotopic_met_removed else None),
            "met_note": self.met_note,
            "ext_reduced": self.ext_reduced,
            "ext_oxidised": self.ext_oxidised,
            "a280_reduced": round(self.a280_reduced, 3),
            "a280_oxidised": round(self.a280_oxidised, 3),
            "gravy": round(self.gravy, 3),
            "instability_index": round(self.instability_index, 2),
            "aromaticity": round(self.aromaticity, 4),
            "charge_at_ph7": round(self.charge_at_ph7, 2),
            "charge_ph": self.charge_ph,
            "composition": self.composition,
            "composition_pct": {k: round(v, 2) for k, v in self.composition_pct.items()},
            "n_cys": self.n_cys,
            "n_met": self.n_met,
            "warnings": self.warnings,
        }


def _net_charge(seq: str, ph: float, pos: dict[str, float],
                neg: dict[str, float]) -> float:
    charge = 0.0
    # terminal groups
    charge += 1.0 / (1.0 + 10 ** (ph - pos["Nterm"]))
    charge -= 1.0 / (1.0 + 10 ** (neg["Cterm"] - ph))
    for aa, pka in pos.items():
        if aa == "Nterm":
            continue
        charge += seq.count(aa) / (1.0 + 10 ** (ph - pka))
    for aa, pka in neg.items():
        if aa == "Cterm":
            continue
        charge -= seq.count(aa) / (1.0 + 10 ** (pka - ph))
    return charge


def isoelectric_point(seq: str, pka_set: str) -> float:
    """pI by bisection on the net charge curve."""
    pos, neg = PKA_SETS[pka_set]
    lo, hi = 0.0, 14.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if _net_charge(seq, mid, pos, neg) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def net_charge(seq: str, ph: float = 7.0, pka_set: str = "IPC2_protein") -> float:
    pos, neg = PKA_SETS[pka_set]
    return _net_charge(seq, ph, pos, neg)


def analyse(protein: str, charge_ph: float = 7.0) -> Properties:
    """Compute all stored properties for one protein sequence."""
    seq = "".join(c for c in protein.upper() if c.isalpha())
    warnings: list[str] = []

    unknown = sorted(set(seq) - set(AA))
    if unknown:
        warnings.append(
            f"Non-standard residues ignored in the calculations: {', '.join(unknown)}"
        )
        clean = "".join(c for c in seq if c in AA)
    else:
        clean = seq

    if not clean:
        raise ValueError("Empty protein sequence.")

    pa = ProteinAnalysis(clean)
    counts = {aa: clean.count(aa) for aa in AA}
    n = len(clean)

    pi = {"Bjellqvist": IsoelectricPoint(clean).pi()}
    for name in PKA_SETS:
        pi[name] = isoelectric_point(clean, name)

    n_cys = counts["C"]
    ext_red = counts["Y"] * EXT_TYR + counts["W"] * EXT_TRP
    ext_ox = ext_red + (n_cys // 2) * EXT_CYSTINE

    mw = molecular_weight(clean, seq_type="protein")
    mw_mono = molecular_weight(clean, seq_type="protein", monoisotopic=True)

    # The mass the host is likely to hand you, alongside the mass this
    # sequence has. Imported here rather than at module scope because
    # processing imports assembly and this module is imported by both.
    from .processing import met_excision
    excised, met_note = met_excision(clean)
    mw_cut = mw_mono_cut = None
    if excised:
        mw_cut = molecular_weight(clean[1:], seq_type="protein")
        mw_mono_cut = molecular_weight(clean[1:], seq_type="protein",
                                       monoisotopic=True)

    if counts["W"] == 0 and counts["Y"] == 0:
        warnings.append(
            "No Trp or Tyr: A280 cannot be used to determine the concentration "
            "of this protein."
        )
    elif counts["W"] == 0:
        warnings.append(
            "No Trp: the A280 extinction coefficient is based on Tyr alone and "
            "carries a larger relative error."
        )

    return Properties(
        length=n,
        mw=mw,
        mw_monoisotopic=mw_mono,
        pi=pi,
        mw_met_removed=mw_cut,
        mw_monoisotopic_met_removed=mw_mono_cut,
        met_note=met_note,
        ext_reduced=ext_red,
        ext_oxidised=ext_ox,
        a280_reduced=ext_red / mw,
        a280_oxidised=ext_ox / mw,
        gravy=pa.gravy(),
        instability_index=pa.instability_index(),
        aromaticity=pa.aromaticity(),
        charge_at_ph7=net_charge(clean, charge_ph),
        charge_ph=charge_ph,
        composition=counts,
        composition_pct={aa: 100.0 * c / n for aa, c in counts.items()},
        n_cys=n_cys,
        n_met=counts["M"],
        warnings=warnings,
    )


def propka_available() -> tuple[bool, str]:
    """PROPKA needs a structure, so it is off by default."""
    try:
        import propka  # noqa: F401
    except ImportError:
        return False, (
            "PROPKA is not installed. It predicts pKa values from a 3D structure, "
            "so it cannot run on sequence alone. Install it with "
            "`pip install propka` and upload a PDB model to a construct to use it."
        )
    return True, "PROPKA is installed; upload a PDB model to a construct to run it."


def propka_pi(pdb_path: str) -> dict:
    """Run PROPKA on a structure and return the folded-state pI.

    Only called when a model has been uploaded for a construct.
    """
    from propka.run import single

    mol = single(pdb_path, optargs=["--quiet"], write_pka=False)
    profile = mol.getChargeProfile()
    pi_folded = mol.getPI()[0] if hasattr(mol, "getPI") else None
    return {"pi_folded": pi_folded, "charge_profile": profile}

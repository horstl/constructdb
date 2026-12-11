"""Structure upload, the sequence check, and what the viewer is told to draw."""

import io
import json
import os
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-struct-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/test.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient      # noqa: E402

from app.main import app                        # noqa: E402
from tests.build_fixtures import (              # noqa: E402
    END_ANCHOR_GG, PAYLOAD_PROTEIN, build_golden_gate_fixture,
)
from tests.build_structures import build        # noqa: E402

ORF_ANCHOR = "ATGGGTTCTTCTCACCACCACCACCACCAC"
TEV = '[{"name": "TEV", "motif": "ENLYFQ", "cut_after": 6, "terminus": "N"}]'

client = TestClient(app)
MATURE = PAYLOAD_PROTEIN


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        raise AssertionError(label)


def upload(pdb_text: str, name="model.pdb", label="", propka=False):
    data = {"label": label}
    if propka:
        data["run_propka"] = "1"
    return client.post(
        "/constructs/PET-0001/structures",
        files={"structure_file": (name, pdb_text.encode(), "chemical/x-pdb")},
        data=data, follow_redirects=False,
    )


def latest_report() -> dict:
    """The newest structure's stored report, read back through the database."""
    from sqlalchemy import select

    from app.db import SessionLocal
    from app.models import StructureFile

    session = SessionLocal()
    record = session.scalars(
        select(StructureFile).order_by(StructureFile.id.desc())
    ).first()
    out = {"report": record.report_json, "status": record.status,
           "id": record.id, "warnings": record.warnings,
           "notes": record.notes, "propka": record.propka_json,
           "drawable": record.drawable_ligands,
           "viewer_chains": record.viewer_chains,
           "sap": record.sap_json, "propka": record.propka_json,
           "differences": record.differences,
           "pka_sites": record.pka_sites}
    session.close()
    return out


def main() -> int:
    gg_vector, gg_insert, _ = build_golden_gate_fixture()
    client.post("/login", data={"password": "testpw"})
    client.post("/projects", data={"code": "pet", "name": "PETase"})
    client.post("/vectors", data={
        "name": "pET28-GG", "sequence": gg_vector, "method": "golden_gate",
        "enzyme": "BsaI", "orf_anchor": ORF_ANCHOR,
        "orf_end_anchor": END_ANCHOR_GG, "processing": TEV,
    })
    client.post("/constructs/new", data={
        "project_id": "1", "name": "TrCutinase",
        "insert_sequence": gg_insert, "vector_ids": ["1"],
    })
    page = client.get("/constructs/PET-0001").text
    check("the construct built", 'pill ok">ok' in page)
    check("the upload form is offered", "Upload a structure" in page)
    check("no structure yet", "No structure uploaded" in page)

    print("a model that matches the mature protein:")
    r = upload(build(MATURE, ligand=True, ion=True, additive=True, water=4),
               label="AF3 rank 1")
    check("accepted", r.status_code == 303, r.text[:120])
    got = latest_report()
    check("stored as ok", got["status"] == "ok", f"warnings: {got['warnings']}")
    cmp = got["report"]["comparison"]
    check("compared against the mature protein",
          cmp["matched_against"] == "mature")
    check("100% identity", cmp["identity"] == 100.0, f"{cmp['identity']}%")
    check("full coverage", cmp["coverage"] == 100.0, f"{cmp['coverage']}%")

    print("heterogens:")
    kinds = {l["resname"]: l["kind"] for l in got["report"]["ligands"]}
    check("the ligand is classified as a ligand", kinds.get("LIG") == "ligand")
    check("zinc is classified as an ion", kinds.get("ZN") == "ion")
    check("glycerol is flagged as an additive", kinds.get("GOL") == "additive")
    check("water is not listed at all", "HOH" not in kinds, f"{sorted(kinds)}")
    lig = next(l for l in got["report"]["ligands"] if l["resname"] == "LIG")
    check("the lining residues were found", len(lig["contacts"]) >= 3,
          f"{lig['contacts'][:6]}")
    check("all three heterogens are passed to the viewer",
          len(got["drawable"]) == 3)

    print("the page renders the viewer:")
    page = client.get("/constructs/PET-0001").text
    check("viewer element present", 'id="viewer-' in page)
    check("3Dmol is loaded locally, not from a CDN",
          "/static/3Dmol-min.js" in page and "cdn" not in page.lower())
    check("the ligand list is passed to the page", "data-ligands=" in page)
    check("the contact residues are listed", "Lining residues" in page)
    check("the viewer controls are there", 'data-view="pocket"' in page)

    r = client.get("/constructs/PET-0001/structures/%d/file" % got["id"])
    check("the coordinates are served", r.status_code == 200
          and r.text.startswith("HEADER"))
    r = client.get("/constructs/PET-0001/structures/%d/download" % got["id"])
    check("the original file downloads", r.status_code == 200)

    print("a model with a point mutation:")
    mutated = MATURE[:30] + ("W" if MATURE[30] != "W" else "A") + MATURE[31:]
    upload(build(mutated), label="wrong variant")
    got = latest_report()
    check("flagged", got["status"] == "warning")
    check("the differing residue is named",
          any("differ from the mature protein" in w for w in got["warnings"]),
          got["warnings"][0][:90] if got["warnings"] else "")
    check("the mismatch is tabulated",
          len(got["report"]["comparison"]["mismatches"]) == 1)

    # the same difference, handed to the viewer
    sid = got["id"]
    diff = got["differences"]
    check("the viewer is given the differing residue",
          [m["number"] for m in diff["mismatches"]] == [31],
          str(diff["mismatches"]))
    check("with both letters, so the label can read E31W",
          diff["mismatches"][0]["expected"] == MATURE[30]
          and diff["mismatches"][0]["observed"] == "W")
    check("and the chain it was compared against",
          diff["chain"] == "A")
    check("nothing is counted as extra here", not diff["extra"])
    page = client.get("/constructs/PET-0001").text
    check("the viewer offers the button",
          'data-view="diff"' in page and "Differences (1)" in page)
    check("and is handed the residues", "data-diff=" in page)

    print("a model carrying residues the plasmid does not encode:")
    upload(build("GGSGGS" + MATURE), label="with a linker")
    extra = latest_report()["differences"]
    check("the extra residues are listed",
          len(extra["extra"]) == 6, str(len(extra["extra"])))
    check("by their number in the model",
          [e["number"] for e in extra["extra"]] == [1, 2, 3, 4, 5, 6])
    check("counted apart from the mismatches, which are a different thing",
          not extra["mismatches"],
          "a point mutation and an added linker are not the same finding")

    print("a model that matches exactly:")
    upload(build(MATURE), label="clean")
    check("offers no differences button",
          not latest_report()["differences"])
    check("so the control is absent from the page",
          'data-view="diff"' not in client.get("/constructs/PET-0001").text
          .split("clean")[-1].split("</div>")[0])

    print("a model of the tagged fusion:")
    full = client.get("/constructs/PET-0001/fasta?what=full").text
    full_seq = "".join(full.splitlines()[1:])
    upload(build(full_seq), label="uncleaved fusion")
    got = latest_report()
    check("recognised as the full fusion, not an error",
          got["report"]["comparison"]["matched_against"] == "full",
          "terminal gaps are free, so this has to be scored by how much of "
          "the model is explained")
    check("accepted without warnings", got["status"] == "ok", str(got["warnings"]))

    print("a model missing an internal loop:")
    upload(build(MATURE, skip=set(range(40, 51))), label="disordered loop")
    got = latest_report()
    check("flagged", got["status"] == "warning")
    check("the missing range is named",
          any("are absent from the model" in w for w in got["warnings"]))
    check("coverage reflects it",
          got["report"]["comparison"]["coverage"] < 100)

    print("a model of a different protein:")
    upload(build("MKVLATTWPNQRSDEFGHIKLMNPQRSTVWYACDEFGHIKLMNP"),
           label="wrong file")
    got = latest_report()
    check("flagged", got["status"] == "warning")
    check("says plainly that it is the wrong construct",
          any("does not look like this construct" in w for w in got["warnings"]),
          got["warnings"][0][:80] if got["warnings"] else "")

    print("a complex, and a homodimer:")
    upload(build(MATURE, second_chain="MKWVTFISLLLLFSSAYSRGVFRR"), label="complex")
    got = latest_report()
    check("the partner chain is reported",
          any("different sequence from this construct" in w
              for w in got["warnings"]))
    upload(build(MATURE, second_chain=MATURE), label="dimer")
    got = latest_report()
    check("a second identical chain is a note, not a warning",
          got["status"] == "ok"
          and any("more than one copy" in n for n in got["notes"]),
          str(got["notes"])[:100])

    print("the upload form:")
    page = client.get("/constructs/PET-0001").text
    # only this form: the .ab1 upload now follows on the same page and
    # does still ask for a name
    form = page.split("Upload a structure")[1].split("</form>")[0]
    check("does not ask who is uploading",
          'name="uploaded_by"' not in form,
          "one shared login, so the field was never worth filling in")
    check("but still asks for a label", 'name="label"' in form)

    print("isolating one chain of a dimer:")
    # The ligand is filed under a chain of its own, as many deposited and
    # predicted files do, but its contacts are in chain A. Isolating A must
    # keep it and isolating B must not show it.
    upload(build(MATURE, second_chain=MATURE, ligand=True, ion=True,
                 ligand_chain="L"), label="dimer with ligand")
    got = latest_report()
    chains = got["viewer_chains"]
    check("both chains are offered", [c["id"] for c in chains] == ["A", "B"],
          str([c["id"] for c in chains]))
    check("the chain the protein matched comes first", chains[0]["matched"])
    check("the ligand goes with the chain it touches, not the chain it is "
          "filed under",
          {l["resname"] for l in chains[0]["ligands"]} == {"LIG", "ZN"}
          and chains[1]["ligands"] == [],
          f"A: {[l['resname'] for l in chains[0]['ligands']]}, "
          f"B: {[l['resname'] for l in chains[1]['ligands']]}")
    page = client.get("/constructs/PET-0001").text
    check("the viewer is given the chains",
          f"data-chains" in page and '&#34;id&#34;: &#34;B&#34;' in page
          or '"id": "B"' in page)
    check("and the button names the first chain",
          "Chain A only" in page)

    print("a single-chain model:")
    upload(build(MATURE, ligand=True), label="monomer")
    got = latest_report()
    check("one chain is offered", len(got["viewer_chains"]) == 1)
    check("with its ligand",
          [l["resname"] for l in got["viewer_chains"][0]["ligands"]] == ["LIG"])

    print("a report stored before contacts were recorded:")
    # Older rows have no contact_chains, so the ligand cannot be attributed
    # to a chain. It must still be drawn with every chain rather than
    # vanishing from all of them.
    from sqlalchemy import select

    from app.db import SessionLocal
    from app.models import StructureFile

    session = SessionLocal()
    record = session.scalars(
        select(StructureFile).order_by(StructureFile.id.desc())).first()
    report = json.loads(json.dumps(record.report_json))
    report["chains"] = [{"id": "A", "length": 10}, {"id": "B", "length": 10}]
    for ligand in report["ligands"]:
        ligand.pop("contact_chains", None)
        ligand["chain"] = "L"
    record.report_json = report
    session.commit()
    legacy = record.viewer_chains
    session.close()
    check("the ligand is kept on both chains rather than lost",
          all(any(l["resname"] == "LIG" for l in c["ligands"])
              for c in legacy),
          str([[l["resname"] for l in c["ligands"]] for c in legacy]))

    print("PROPKA on a model that is already here:")
    # the checkbox at upload is easy to miss, and a model uploaded before
    # PROPKA was installed never had the choice
    upload(build(MATURE), label="for PROPKA")
    sid = latest_report()["id"]
    page = client.get("/constructs/PET-0001").text
    check("the panel offers to run it",
          f"/structures/{sid}/propka" in page
          and "Calculate pKa values" in page)
    r = client.post(f"/constructs/PET-0001/structures/{sid}/propka",
                    follow_redirects=False)
    check("it runs", r.status_code == 303, r.text[:200])
    got = latest_report()
    pk = got["propka"]
    check("and produces numbers", "error" not in pk,
          str(pk.get("error"))[:200])
    # the fixture is a generated backbone, not a fold, so the numbers
    # themselves are meaningless — what is being tested here is that the
    # calculation runs on a stored file and the result is kept
    check("a folded pI is reported",
          isinstance(pk.get("pi_folded"), (int, float)),
          str(pk.get("pi_folded")))
    check("with the titratable groups counted",
          pk.get("n_titratable", 0) > 0, str(pk.get("n_titratable")))
    page = client.get("/constructs/PET-0001").text
    check("the numbers reach the page",
          "PROPKA, from these coordinates" in page
          and "pI, folded" in page)
    check("and it can be run again", "Recalculate" in page)
    sites = latest_report()["pka_sites"]
    if sites:
        check("the shifted residues reach the viewer",
              'data-view="pka"' in page and "data-pka=" in page)
        check("each carries a number to select on and a value to label",
              all(isinstance(r["number"], int) and r["pka"] is not None
                  for r in sites["residues"]),
              f"{len(sites['residues'])} residue(s)")
        check("and the number agrees with the name PROPKA gave it",
              all(str(r["number"]) in r["label"]
                  for r in sites["residues"]))
    else:
        check("no shifted residues, so no button",
              'data-view="pka"' not in page,
              "the fixture is a generated backbone; nothing is far from "
              "its solution value")
    r = client.post("/constructs/PET-0001/structures/9999/propka",
                    follow_redirects=False)
    check("a structure that is not this construct's is refused",
          r.status_code == 404)

    print("what the viewer is handed for pKa:")
    from app.models import StructureFile as SF
    made = SF(propka_json={"shifted": [
        {"residue": "ASP123", "number": 123, "chain": "A",
         "pka": 6.2, "shift": 2.4},
        {"residue": "LYS77", "chain": "A", "pka": 8.1, "shift": -2.3},
    ]})
    sites = made.pka_sites["residues"]
    check("both residues come through", len(sites) == 2)
    check("the stored number is used", sites[0]["number"] == 123)
    check("and an old record without one has it read off the name",
          sites[1]["number"] == 77,
          "records written before the number was stored still work")
    check("the direction of the shift is kept, since it is the point",
          sites[0]["shift"] > 0 > sites[1]["shift"])
    check("nothing to show means no button",
          not SF(propka_json={"shifted": []}).has_pka_sites
          and not SF(propka_json=None).has_pka_sites)

    print("aggregation propensity:")
    # The last upload was a monomer with a ligand, which is the interesting
    # case: SAP is a surface measure, so the heteroatoms have to stay in
    # place or the residues lining the site look exposed when they are not.
    upload(build(MATURE, ligand=True, water=6), label="for SAP")
    got = latest_report()
    sid = got["id"]
    page = client.get("/constructs/PET-0001").text
    check("the panel offers to calculate it",
          "Aggregation propensity (SAP)" in page and "Calculate SAP" in page)
    check("the aggregation view is not offered before it is calculated",
          'data-view="sap"' not in page)

    r = client.post("/constructs/PET-0001/structures/%d/sap" % sid,
                    follow_redirects=False)
    check("the calculation runs", r.status_code == 303, r.text[:160])
    got = latest_report()
    sp = got["sap"]
    check("no error", "error" not in sp, str(sp.get("error"))[:200])
    check("every residue is scored",
          sp["n_residues"] == len(MATURE) == len(sp["residues"]),
          f"{sp['n_residues']} scored, protein is {len(MATURE)} aa")
    check("the scores are ordered", sp["min"] <= sp["median"] <= sp["max"],
          f"{sp['min']} / {sp['median']} / {sp['max']}")
    check("the parameters are recorded with the result",
          sp["cutoff"] == 5.0 and sp["sap_threshold"] == 0.2
          and sp["surface_rsa"] == 0.2)
    check("waters were dropped but the ligand was kept",
          sp["heteroatoms_kept"] >= 1 and sp["waters_removed"] == 6,
          f"{sp['heteroatoms_kept']} kept, {sp['waters_removed']} waters")
    prone = {r["number"] for r in sp["prone"]}
    check("the prone list is the flagged subset of all residues",
          prone == {r["number"] for r in sp["residues"]
                    if r["aggregation_prone"]},
          f"{len(prone)} prone of {sp['n_residues']}")
    check("every prone residue is both exposed and above the threshold",
          all(r["surface"] and r["sap"] > sp["sap_threshold"]
              for r in sp["prone"]),
          "the surface filter is the whole point: a buried leucine scores "
          "high on hydrophobicity but cannot nucleate anything")
    check("worst first", [r["sap"] for r in sp["prone"]]
          == sorted((r["sap"] for r in sp["prone"]), reverse=True))
    check("the result survives a JSON round trip",
          json.loads(json.dumps(sp))["max"] == sp["max"],
          "numpy scalars from the SASA calculation are not serialisable")

    page = client.get("/constructs/PET-0001").text
    check("the numbers reach the page", "Highest SAP" in page)
    check("the aggregation view is now offered",
          'data-view="sap"' in page and "data-sap=" in page)
    check("the viewer is given the prone residues",
          '&#34;prone&#34;' in page or '"prone"' in page)
    check("the method is cited", "Chennamsetty" in page and "Tien" in page)
    if sp["prone"]:
        check("the prone residues are tabulated",
              f">{sp['prone'][0]['aa']}{sp['prone'][0]['number']}<" in page)

    r = client.get("/constructs/PET-0001/structures/%d/sap.csv" % sid)
    check("the CSV downloads", r.status_code == 200
          and "attachment" in r.headers["content-disposition"])
    rows = [line for line in r.text.strip().splitlines() if line]
    check("one row per residue plus a header",
          len(rows) == sp["n_residues"] + 1, f"{len(rows)} lines")
    check("the header names the columns",
          rows[0].startswith("residue,aa,sap,relative_sasa"))

    r = client.post("/constructs/PET-0001/structures/999/sap",
                    follow_redirects=False)
    check("a structure from another construct is refused",
          r.status_code == 404)

    print("rubbish input:")
    r = upload("this is not a structure at all\n", name="junk.pdb")
    check("kept rather than lost, so it can be replaced", r.status_code == 303)
    got = latest_report()
    check("flagged as an error", got["status"] == "error")
    check("the reason is recorded", bool(got["warnings"]))

    r = client.post("/constructs/PET-0001/structures",
                    files={"structure_file": ("notes.txt", b"ATOM", "text/plain")},
                    data={})
    check("an unsupported extension is refused", r.status_code == 400
          and "pdb" in r.text.lower())

    r = client.post("/constructs/PET-0001/structures",
                    files={"structure_file": ("empty.pdb", b"", "text/plain")},
                    data={})
    check("an empty file is refused", r.status_code == 400)

    print("gzipped upload:")
    import gzip
    gz = gzip.compress(build(MATURE, ligand=True).encode())
    r = client.post("/constructs/PET-0001/structures",
                    files={"structure_file": ("model.pdb.gz", gz,
                                              "application/gzip")},
                    data={"label": "gzipped"}, follow_redirects=False)
    check("accepted", r.status_code == 303)
    got = latest_report()
    check("parsed correctly", got["status"] == "ok", str(got["warnings"])[:120])
    r = client.get("/constructs/PET-0001/structures/%d/file" % got["id"])
    check("served to the viewer decompressed",
          r.status_code == 200 and r.text.startswith("HEADER"))

    print("mmCIF upload:")
    from Bio.PDB import MMCIFIO, PDBParser
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("m", io.StringIO(build(MATURE, ligand=True)))
    cif_out = io.StringIO()
    writer = MMCIFIO()
    writer.set_structure(structure)
    writer.save(cif_out)
    r = client.post("/constructs/PET-0001/structures",
                    files={"structure_file": ("model.cif",
                                              cif_out.getvalue().encode(),
                                              "chemical/x-cif")},
                    data={"label": "cif"}, follow_redirects=False)
    check("accepted", r.status_code == 303)
    got = latest_report()
    check("parsed as cif", got["report"]["format"] == "cif")
    check("checked against the construct",
          got["report"]["comparison"]["identity"] == 100.0)

    print("re-checking after the construct is corrected:")
    sid = got["id"]
    client.post("/constructs/PET-0001/correct", data={
        "insert_sequence": gg_insert, "vector_id": "1",
        "name": "TrCutinase", "changed_by": "HL",
    })
    r = client.post("/constructs/PET-0001/structures/%d/recheck" % sid,
                    follow_redirects=False)
    check("re-check runs", r.status_code == 303)

    print("removing a structure:")
    before = client.get("/constructs/PET-0001").text.count('id="viewer-')
    r = client.post("/constructs/PET-0001/structures/%d/delete" % sid,
                    follow_redirects=False)
    check("removed", r.status_code == 303)
    after = client.get("/constructs/PET-0001").text.count('id="viewer-')
    check("one fewer viewer on the page", after == before - 1,
          f"{before} -> {after}")
    check("the file is gone from disk",
          client.get("/constructs/PET-0001/structures/%d/file" % sid).status_code
          == 404)

    print("structures are not offered on a trashed construct:")
    client.post("/constructs/PET-0001/delete", data={"deleted_by": "HL"})
    page = client.get("/trash/PET-0001").text
    check("the viewer still renders", 'id="viewer-' in page)
    check("but upload is hidden", "Upload a structure" not in page)
    check("and removal is hidden", "/structures/" in page
          and "Remove</button>" not in page)

    print()
    print("all structure tests passed")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except AssertionError:
        sys.exit(1)

"""The downloadable recipe skill.

It is documentation that somebody will act on without checking, which
makes it the most dangerous kind: a recipe that cuts in the wrong place
gives a mature protein that is wrong by a few residues, and nothing
about the page will look broken. So every JSON block in the skill is
pulled out of the Markdown and run through the real engine here, against
the leader the skill itself claims it belongs to.
"""

import io
import json
import os
import re
import sys
import tempfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

TMP = tempfile.mkdtemp(prefix="constructdb-skill-")
os.environ["CONSTRUCTDB_DATA"] = TMP
os.environ["CONSTRUCTDB_DATABASE_URL"] = f"sqlite:///{TMP}/skill.sqlite3"
os.environ["CONSTRUCTDB_PASSWORD"] = "testpw"
os.environ["CONSTRUCTDB_SECRET_KEY"] = "0" * 64

from fastapi.testclient import TestClient          # noqa: E402

from app.main import app                            # noqa: E402
from app.processing import apply_processing         # noqa: E402

SKILL = (ROOT / "app" / "static" / "skills"
         / "constructdb-vector-recipe" / "SKILL.md")
PROTEIN = "ANPYERGPNPTDALLEARSGPFSVSEENVSRLSASGFGGGTIYYPRENNTYGAVAISPGY"
client = TestClient(app)
failures = []


def check(label, condition, detail=""):
    if condition:
        print(f"  ok   {label}" + (f" — {detail}" if detail else ""))
    else:
        print(f"  FAIL {label}" + (f" — {detail}" if detail else ""))
        failures.append(label)


def recipes():
    """Every JSON block in the skill, in the order it appears."""
    text = SKILL.read_text(encoding="utf-8")
    return [json.loads(b) for b in re.findall(r"```json\n(.*?)```", text,
                                              re.S)]


def run(recipe, protein):
    mature, steps, warnings = apply_processing(protein, recipe)
    return mature, steps, warnings


def main() -> int:
    client.post("/login", data={"password": "testpw"})
    text = SKILL.read_text(encoding="utf-8")

    print("the file itself:")
    check("has the frontmatter a skill needs",
          text.startswith("---\nname: constructdb-vector-recipe\n")
          and "\ndescription:" in text.split("---")[1])
    check("the description says when to use it",
          "ConstructDB" in text.split("description:")[1].split("\n")[0])

    blocks = recipes()
    check("it carries worked recipes", len(blocks) >= 5, str(len(blocks)))
    fields = {"name", "motif", "cut_after", "terminus", "required",
              "occurrence"}
    for i, recipe in enumerate(blocks):
        for step in recipe:
            check(f"recipe {i + 1}: only fields the engine reads",
                  set(step) <= fields, str(set(step) - fields))
            check(f"recipe {i + 1}: terminus is N or C",
                  step["terminus"] in ("N", "C"))

    print("each one cuts where the skill says it does:")
    # TEV, N-terminal: the His tag goes, the protein keeps what follows Q
    tev = next(r for r in blocks
               if r[0]["name"] == "TEV" and r[0]["terminus"] == "N")
    mature, steps, warn = run(tev, "MGSSHHHHHHENLYFQG" + PROTEIN)
    check("TEV leaves the residue after the Q on the protein",
          mature == "G" + PROTEIN and not warn, mature[:12])
    check("and reports the cut as N-terminal",
          steps[0].terminus == "N" and steps[0].removed == 16,
          f"{steps[0].terminus} {steps[0].removed}")
    mature, _, _ = run(tev, "MGSSHHHHHHENLYYQG" + PROTEIN)
    check("the character class covers the ENLYYQ variant too",
          mature == "G" + PROTEIN)

    # Thrombin, on both leaders the skill names
    thrombin = next(r for r in blocks if r[0]["name"] == "Thrombin")
    for leader, keeps in (("MGSSHHHHHHSSGLVPR", "GSHM"),
                          ("MKETAAAKFERQHMDSPDLGTLVPR", "GS")):
        mature, _, warn = run(thrombin, leader + keeps + PROTEIN)
        check(f"thrombin on {leader[:6]}… leaves {keeps}",
              mature == keeps + PROTEIN and not warn, mature[:10])

    # SUMO: the motif has to be long enough to occur once
    sumo = next(r for r in blocks if "SUMO" in r[0]["name"])
    check("the SUMO motif is long enough to be unique",
          len(sumo[0]["motif"]) >= 5, sumo[0]["motif"])
    leader = "MGSSHHHHHHGGSEKKQLGGQVLESD" + sumo[0]["motif"]
    mature, _, warn = run(sumo, leader + PROTEIN)
    check("it cuts at the junction, leaving no scar",
          mature == PROTEIN and not warn, mature[:10])
    check("the passenger protein contains a GG of its own",
          "GG" in PROTEIN,
          "which is the whole reason the motif is not just GG")
    bare = [dict(sumo[0], motif="GG", cut_after=2, occurrence="last")]
    wrong, _, _ = run(bare, leader + PROTEIN)
    check("a bare GG with occurrence last cuts inside the passenger",
          wrong != PROTEIN and len(wrong) < len(PROTEIN),
          "the trap the skill now warns about, rather than recommends")

    # The presets in the application, not the recipes in the skill.
    # These are what somebody ticks a box for, and for a long time the
    # SUMO one shipped the very trap the skill warns about: motif GG with
    # occurrence "last". The documentation was right and nothing checked
    # that the code agreed with it.
    from app.processing import CLEAVAGE_PRESETS

    for preset in CLEAVAGE_PRESETS:
        step = preset["step"]
        motif = step.get("motif", "")
        if step.get("terminus", "N").upper() != "N":
            continue
        if step.get("occurrence", "first") != "first":
            check(f"preset {preset['key']}: an N-terminal cut takes the "
                  "first copy", False,
                  f"occurrence {step.get('occurrence')!r} cuts into the "
                  "protein when the motif occurs again")
        check(f"preset {preset['key']}: motif {motif!r} is specific enough",
              len(motif.replace("^", "")) >= 2,
              f"{len(motif)} characters")

    sumo_preset = next(p for p in CLEAVAGE_PRESETS if p["key"] == "sumo")
    # The real C-termini, from UniProt: Smt3 Q12306, SUMO1 P63165,
    # SUMO2 P61956, SUMO3 P55854.
    for name, tail in [("Smt3", "DNDIIEAHREQIGG"),
                       ("SUMO1", "DVIEVYQEQTGG"),
                       ("SUMO2/3", "DTIDVFQQQTGG")]:
        # a passenger with a GS linker, which is what broke it in practice
        passenger = "HDELLKVVK" + "GGGGS" * 4 + "NLKVEFYNSNPSDTT"
        mature, _, warn = run([sumo_preset["step"]],
                              "MGHHHHHHHHHHGS" + tail + passenger)
        check(f"the SUMO preset cuts {name} at its diglycine",
              mature == passenger, f"{len(mature)} aa left")
        check(f"  and says nothing alarming about {name}", not warn,
              "; ".join(warn)[:70] if warn else "no warnings")

    # C-terminal
    ctag = next(r for r in blocks
                if r[0]["name"] == "TEV" and r[0]["terminus"] == "C")
    mature, steps, warn = run(ctag, "M" + PROTEIN + "ENLYFQGSHHHHHH")
    check("a C-terminal tag keeps what is upstream of the cut",
          mature == "M" + PROTEIN + "ENLYFQ" and not warn, mature[-14:])
    check("and is reported as C-terminal",
          steps[0].terminus == "C" and steps[0].removed == 8,
          f"{steps[0].terminus} {steps[0].removed}")

    # Pichia: two steps, in order, the second optional
    pichia = next(r for r in blocks if len(r) == 2)
    check("Kex2 first, then Ste13",
          [s["name"] for s in pichia] == ["Kex2", "Ste13"])
    check("and the trimming step is optional",
          pichia[1]["required"] is False)
    mature, steps, warn = run(pichia, "MRFPSIFTAVLFAASSALAKR" + "EAEA"
                              + PROTEIN)
    check("both cuts are made", mature == PROTEIN and len(steps) == 2,
          mature[:10])
    mature, steps, warn = run(pichia, "MRFPSIFTAVLFAASSALAKR" + PROTEIN)
    check("a missing EAEA spacer does not break the construct",
          mature == PROTEIN, mature[:10])
    check("though it is still said out loud",
          any("Optional step, skipped" in w for w in warn), str(warn))

    print("the other claims the skill makes:")
    empty, steps, warn = run([], "M" + PROTEIN)
    check("an empty recipe leaves the protein alone",
          empty == "M" + PROTEIN and not steps and not warn)
    # a step that would leave nothing behind is skipped and said so
    nothing = [{"name": "TEV", "motif": "^MGSS", "cut_after": 0,
                "terminus": "C", "required": True}]
    mature, steps, warn = run(nothing, "MGSSHHHHHHENLYFQG")
    check("a cut that would leave an empty product is refused",
          any("empty" in w for w in warn) and not steps
          and mature == "MGSSHHHHHHENLYFQG", str(warn))

    print("getting hold of it:")
    r = client.get("/vectors/recipe-skill.zip")
    check("the zip downloads", r.status_code == 200
          and "attachment" in r.headers["content-disposition"])
    archive = zipfile.ZipFile(io.BytesIO(r.content))
    check("laid out as a skill folder",
          archive.namelist() == ["constructdb-vector-recipe/SKILL.md"],
          str(archive.namelist()))
    check("and holds the same file",
          archive.read("constructdb-vector-recipe/SKILL.md").decode() == text)
    r = client.get("/vectors/recipe-skill.md")
    check("the plain text is served too",
          r.status_code == 200 and "markdown" in r.headers["content-type"])
    page = client.get("/vectors").text
    check("the vector form links both",
          "/vectors/recipe-skill.zip" in page
          and "/vectors/recipe-skill.md" in page)

    print()
    if failures:
        print(f"{len(failures)} failed: " + "; ".join(failures))
        return 1
    print("all skill tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())

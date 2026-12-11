/* Structure viewer, built on the vendored copy of 3Dmol.js.
 *
 * Styling follows what a PyMOL session for an active site tends to look
 * like: the protein as a cartoon, the ligand drawn small rather than at
 * full size, and the residues lining it as thin sticks so the pocket is
 * readable without the picture turning into a thicket.
 *
 * The three radii below are the ones worth tuning. They correspond to
 * PyMOL's sphere_scale and stick_radius; the defaults here are
 * deliberately below PyMOL's own defaults, which are too heavy once a
 * whole first shell of residues is shown.
 */

(function () {
"use strict";

// Everything below is kept out of the global scope on purpose. These
// files are plain <script> tags sharing one scope, and map.js and
// trace.js both defined a top-level draw(). Whichever loaded last
// silently replaced the other's, which left the plasmid map stuck on
// "Loading…" on any construct that had a sequencing read. Do not
// unwrap this.

const LIGAND_SPHERE_SCALE = 0.3;   // PyMOL: set sphere_scale, 0.3
const LIGAND_STICK_RADIUS = 0.15;  // PyMOL default is 0.25
const POCKET_STICK_RADIUS = 0.16;  // the lining residues, backbone included
const POCKET_RADIUS = 6.0;         // Angstrom, matches the contact list
const SURFACE_OPACITY = 0.7;   // less see-through than it was: at 0.6
                               // the shape was hard to read against the cartoon

const CARTOON_COLOR = "#8fa3b8";
const WATER_RESIDUES = ["HOH", "DOD", "WAT", "H2O"];
const viewers = {};
// exposed so the viewer can be inspected from the console
window.constructdbViewers = viewers;

function ligandSelection(ligands) {
  // one selection covering every drawable heterogen in the file
  if (!ligands || ligands.length === 0) return null;
  return {
    or: ligands.map((l) => ({
      resn: l.resname,
      chain: l.chain,
      resi: String(l.resnum),
    })),
  };
}

function applyStyle(entry, cartoon) {
  const { viewer } = entry;
  // "Chain X only" isolates one chain of a multimer together with the
  // ligands that chain binds, which is how you look at one subunit's active
  // site without the neighbouring subunit in front of it. With no chain
  // selected the whole file is drawn.
  const chain = entry.chain;                    // null means all of them
  const ligands = chain ? chain.ligands : entry.ligands;
  const ligSel = ligandSelection(ligands);
  // every selection is confined to the chosen chain, so the other subunits
  // are simply never given a style and therefore never drawn
  const scope = chain ? { chain: chain.id } : {};
  const polymer = Object.assign({ hetflag: false }, scope);

  viewer.setStyle({}, {});          // nothing is drawn unless asked for
  viewer.removeAllLabels();

  const cartoonStyle =
    cartoon === "spectrum"
      ? { cartoon: { color: "spectrum" } }
      : { cartoon: { color: CARTOON_COLOR } };

  // the chain itself; hetflag false excludes ligands, ions and water
  viewer.setStyle(polymer, cartoonStyle);

  if (ligSel) {
    // Residues lining the ligand keep their cartoon and gain sticks.
    // byres expands the selection from the individual atoms that fall
    // inside the cutoff to the whole residues they belong to, which is
    // what PyMOL's "byres" does; without it only the few atoms actually
    // within range are drawn and the backbone is missing.
    viewer.setStyle(
      Object.assign({}, polymer, {
        byres: true,
        within: { distance: POCKET_RADIUS, sel: ligSel },
      }),
      Object.assign({}, cartoonStyle, {
        stick: { radius: POCKET_STICK_RADIUS, colorscheme: "grayCarbon" },
      })
    );

    ligands.forEach((l) => {
      const sel = { resn: l.resname, chain: l.chain, resi: String(l.resnum) };
      if (l.kind === "ion") {
        // a lone metal has nothing to draw sticks between
        viewer.setStyle(sel, { sphere: { scale: LIGAND_SPHERE_SCALE } });
      } else {
        viewer.setStyle(sel, {
          stick: { radius: LIGAND_STICK_RADIUS, colorscheme: "greenCarbon" },
          sphere: { scale: LIGAND_SPHERE_SCALE, colorscheme: "greenCarbon" },
        });
      }
      viewer.addLabel(l.resname, {
        position: { resn: l.resname, chain: l.chain, resi: String(l.resnum) },
        fontSize: 11,
        fontColor: "#1d1c1a",
        backgroundColor: "#ffffff",
        backgroundOpacity: 0.7,
        borderThickness: 0,
        inFront: true,
      });
    });
  }

  viewer.render();
}

function toggleSurface(entry, button) {
  const { viewer } = entry;
  if (entry.surface !== undefined && entry.surface !== null) {
    try {
      viewer.removeSurface(entry.surface);
    } catch (err) {
      viewer.removeAllSurfaces();
    }
    entry.surface = null;
    button.classList.remove("active");
    viewer.render();
    return;
  }

  // The surface covers the whole chain, so that a ligand can be seen to
  // sit in a pocket, in a cleft, or on the outside. Heterogens are left
  // out of it: a surface drawn over the ligand would bury the very thing
  // the picture is about. With one chain isolated the surface follows it,
  // otherwise it would wrap subunits that are not being shown.
  const sel = Object.assign({ hetflag: false },
                            entry.chain ? { chain: entry.chain.id } : {});

  button.classList.add("active");
  button.disabled = true;
  // surface generation blocks, so let the button state paint first
  setTimeout(() => {
    // addSurface returns a promise in 3Dmol 2.x and a plain identifier in
    // older builds; removeSurface needs the identifier either way.
    Promise.resolve(
      viewer.addSurface(
        $3Dmol.SurfaceType.VDW,
        { opacity: SURFACE_OPACITY, color: "#cfd8e3" },
        sel
      )
    )
      .then((result) => {
        entry.surface =
          result && result.surfid !== undefined ? result.surfid : result;
        viewer.render();
      })
      .catch((err) => {
        entry.surface = null;
        button.classList.remove("active");
        console.error("surface failed", err);
      })
      .finally(() => {
        button.disabled = false;
      });
  }, 30);
}

// The residues PROPKA puts far from their solution pKa — the ones worth
// looking at in an active site. Sticks on a grey cartoon, warm where the
// pKa is raised and cool where it is lowered, because the direction is
// the point: a raised aspartate and a lowered lysine mean different
// things. The number and the value arrive on hover rather than as
// twenty permanent labels, which would hide the thing they describe.
function togglePka(entry, button) {
  const pka = entry.pka;
  if (!pka || !pka.residues || !pka.residues.length) return;

  entry.pkaOn = !entry.pkaOn;
  button.classList.toggle("active", entry.pkaOn);

  if (!entry.pkaOn) {
    entry.viewer.removeAllLabels();
    if (entry.viewer.setHoverable) {
      entry.viewer.setHoverable({}, false, function () {}, function () {});
    }
    applyStyle(entry, entry.cartoon);
    entry.viewer.render();
    return;
  }

  const scope = entry.chain ? { chain: entry.chain.id } : {};
  const polymer = Object.assign({ hetflag: false }, scope);

  entry.viewer.setStyle({}, {});
  entry.viewer.removeAllLabels();
  entry.viewer.removeAllSurfaces();
  entry.sapSurface = null;
  entry.viewer.setStyle(polymer, { cartoon: { color: "#c8c6c0" } });

  const ligSel = ligandSelection(entry.chain ? entry.chain.ligands
                                             : entry.ligands);
  if (ligSel) {
    entry.viewer.setStyle(ligSel, {
      stick: { radius: LIGAND_STICK_RADIUS, colorscheme: "default" },
      sphere: { scale: LIGAND_SPHERE_SCALE, colorscheme: "default" },
    });
  }

  const byNumber = {};
  pka.residues.forEach((r) => { byNumber[r.number] = r; });

  // two groups, so the direction of the shift is visible without
  // reading a single label
  const up = pka.residues.filter((r) => (r.shift || 0) > 0);
  const down = pka.residues.filter((r) => (r.shift || 0) <= 0);
  paintPka(entry, up, scope, "#b8332a");
  paintPka(entry, down, scope, "#2f6f8f");

  if (entry.viewer.setHoverable) {
    entry.viewer.setHoverable(
      Object.assign({ resi: pka.residues.map((r) => r.number) }, scope),
      true,
      function (atom, viewer) {
        if (!atom || atom.hoverLabel) return;
        const r = byNumber[atom.resi];
        if (!r) return;
        const shift = r.shift === null || r.shift === undefined
          ? "" : ` (${r.shift > 0 ? "+" : ""}${r.shift})`;
        atom.hoverLabel = viewer.addLabel(
          `${r.label}  pKa ${r.pka}${shift}`,
          { position: atom, fontSize: 12, backgroundColor: "#ffffff",
            backgroundOpacity: 0.85, fontColor: "#2b2b2b",
            borderThickness: 0 });
        viewer.render();
      },
      function (atom, viewer) {
        if (atom && atom.hoverLabel) {
          viewer.removeLabel(atom.hoverLabel);
          delete atom.hoverLabel;
          viewer.render();
        }
      });
  }

  // few enough to read at once: label them outright, so the picture
  // means something in a screenshot too
  if (pka.residues.length <= 8) {
    pka.residues.forEach((r) => {
      entry.viewer.addLabel(r.label, {
        fontSize: 11, backgroundColor: "#ffffff", backgroundOpacity: 0.75,
        fontColor: (r.shift || 0) > 0 ? "#b8332a" : "#2f6f8f",
        borderThickness: 0,
      }, Object.assign({ resi: r.number }, scope));
    });
  }

  entry.viewer.render();
}

function paintPka(entry, residues, scope, colour) {
  if (!residues.length) return;
  entry.viewer.setStyle(
    Object.assign({ resi: residues.map((r) => r.number) }, scope),
    { cartoon: { color: colour },
      stick: { radius: 0.22, color: colour } });
}

// Where the model disagrees with the construct's own protein. A plain
// grey cartoon so that the only coloured thing on the screen is the
// disagreement: red for a different amino acid at a position both
// sequences have, amber for a residue the model has and the plasmid's
// protein does not. Residues missing from the model cannot appear here,
// because there is nothing in the file to colour.
function toggleDiff(entry, button) {
  const diff = entry.diff;
  if (!diff) return;
  clearHover(entry);

  entry.diffOn = !entry.diffOn;
  button.classList.toggle("active", entry.diffOn);

  if (!entry.diffOn) {
    entry.viewer.removeAllLabels();
    applyStyle(entry, entry.cartoon);
    entry.viewer.render();
    return;
  }

  // the comparison was made against one chain, so that is the chain the
  // residue numbers belong to; an isolated chain keeps its own scope
  const scope = entry.chain ? { chain: entry.chain.id }
                            : (diff.chain ? { chain: diff.chain } : {});
  const polymer = Object.assign({ hetflag: false }, scope);

  entry.viewer.setStyle({}, {});
  entry.viewer.removeAllLabels();
  entry.viewer.removeAllSurfaces();
  entry.sapSurface = null;
  entry.sapOn = false;
  entry.viewer.setStyle(polymer, { cartoon: { color: "#c8c6c0" } });

  const ligSel = ligandSelection(entry.chain ? entry.chain.ligands
                                             : entry.ligands);
  if (ligSel) {
    entry.viewer.setStyle(ligSel, {
      stick: { radius: LIGAND_STICK_RADIUS, colorscheme: "default" },
      sphere: { scale: LIGAND_SPHERE_SCALE, colorscheme: "default" },
    });
  }

  paintDiff(entry, diff.mismatches, scope, "#b8332a", (r) =>
    `${r.expected}${r.position}${r.observed}`);
  // kept short: a long label on a residue at the edge of the canvas is
  // clipped, and the colour already says which kind of difference it is
  paintDiff(entry, diff.extra, scope, "#c98a1b", (r) =>
    `${r.observed}${r.number} extra`);

  entry.viewer.render();
  zoomToDiff(entry, diff, scope);
}

function paintDiff(entry, residues, scope, colour, label) {
  if (!residues || !residues.length) return;
  const numbers = residues.map((r) => r.number);
  const selection = Object.assign({ resi: numbers }, scope);
  entry.viewer.setStyle(selection, {
    cartoon: { color: colour },
    stick: { radius: 0.22, color: colour },
  });
  // Labels only while there are few enough to read. Twenty-odd floating
  // labels on a model is worse than none: they overlap each other and
  // hide the thing they point at.
  if (residues.length <= 12) {
    residues.forEach((r) => {
      entry.viewer.addLabel(label(r),
        { fontSize: 11, backgroundColor: "#ffffff", backgroundOpacity: 0.75,
          fontColor: colour, borderThickness: 0 },
        Object.assign({ resi: r.number }, scope));
    });
  }
}

// Frame the differences rather than the whole protein: one changed
// residue on a 400-residue model is invisible from the default view.
function zoomToDiff(entry, diff, scope) {
  const numbers = (diff.mismatches || []).concat(diff.extra || [])
    .map((r) => r.number);
  if (!numbers.length) return;
  try {
    entry.viewer.zoomTo(Object.assign({ resi: numbers }, scope), 400);
    entry.viewer.zoom(0.75, 400);
  } catch (err) {
    entry.viewer.zoomTo();
  }
}

// The aggregation view, the same arrangement as the lab's PyMOL scene: a
// grey cartoon under a half-transparent surface, with the exposed
// hydrophobic patches picked out in red sticks and spheres. Nothing else
// is coloured, because the point is to see where the red sits.
function toggleSap(entry, button) {
  const sap = entry.sap;
  if (!sap || !sap.prone) return;
  clearHover(entry);

  entry.sapOn = !entry.sapOn;
  button.classList.toggle("active", entry.sapOn);

  if (!entry.sapOn) {
    if (entry.sapSurface !== undefined && entry.sapSurface !== null) {
      try {
        entry.viewer.removeSurface(entry.sapSurface);
      } catch (err) {
        entry.viewer.removeAllSurfaces();
      }
      entry.sapSurface = null;
    }
    applyStyle(entry, entry.cartoon);
    entry.viewer.render();
    return;
  }

  const numbers = sap.prone.map((r) => r.number);
  const scope = entry.chain ? { chain: entry.chain.id } : { chain: sap.chain };
  const polymer = Object.assign({ hetflag: false }, scope);

  entry.viewer.setStyle({}, {});
  entry.viewer.removeAllLabels();
  entry.viewer.setStyle(polymer, { cartoon: { color: "#c8c6c0" } });

  // the ligands stay visible: an exposed patch beside a bound ligand is
  // worth seeing in context
  const ligands = entry.chain ? entry.chain.ligands : entry.ligands;
  const ligSel = ligandSelection(ligands);
  if (ligSel) {
    entry.viewer.setStyle(ligSel, {
      stick: { radius: LIGAND_STICK_RADIUS, colorscheme: "default" },
      sphere: { scale: LIGAND_SPHERE_SCALE, colorscheme: "default" },
    });
  }

  if (numbers.length) {
    const prone = Object.assign({ resi: numbers }, scope);
    entry.viewer.setStyle(prone, {
      cartoon: { color: "#c8c6c0" },
      stick: { radius: 0.2, color: "#b8332a" },
      sphere: { scale: 0.35, color: "#b8332a" },
    });
  }

  // 3Dmol 2.x returns a promise from addSurface
  Promise.resolve(
    entry.viewer.addSurface(
      window.$3Dmol.SurfaceType.VDW,
      { opacity: SURFACE_OPACITY, color: "#d8d5cf" },
      polymer
    )
  )
    .then((handle) => {
      entry.sapSurface = handle;
      entry.viewer.render();
    })
    .catch(() => entry.viewer.render());

  entry.viewer.render();
}

function framing(entry) {
  // What the camera is fitted to. Waters are excluded so the view is not
  // pulled back to take in a shell of invisible solvent, and an isolated
  // chain frames only itself.
  return Object.assign({ hetflag: false },
                       entry.chain ? { chain: entry.chain.id } : {});
}

function zoomToPocket(entry) {
  const ligSel = ligandSelection(
    entry.chain ? entry.chain.ligands : entry.ligands
  );
  if (ligSel) {
    entry.viewer.zoomTo(ligSel, 600);
  } else {
    entry.viewer.zoomTo(framing(entry), 600);
  }
}

async function initViewer(element) {
  const id = element.id.replace("viewer-", "");
  const url = element.dataset.url;
  const format = element.dataset.format === "cif" ? "cif" : "pdb";
  let ligands = [];
  try {
    ligands = JSON.parse(element.dataset.ligands || "[]");
  } catch (err) {
    ligands = [];
  }
  let chains = [];
  try {
    chains = JSON.parse(element.dataset.chains || "[]");
  } catch (err) {
    chains = [];
  }
  let sap = null;
  try {
    sap = element.dataset.sap ? JSON.parse(element.dataset.sap) : null;
  } catch (err) {
    sap = null;
  }
  let diff = null;
  try {
    diff = element.dataset.diff ? JSON.parse(element.dataset.diff) : null;
  } catch (err) {
    diff = null;
  }
  let pka = null;
  try {
    pka = element.dataset.pka ? JSON.parse(element.dataset.pka) : null;
  } catch (err) {
    pka = null;
  }

  element.textContent = "Loading…";
  let text;
  try {
    const response = await fetch(url, { credentials: "same-origin" });
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    text = await response.text();
  } catch (err) {
    element.textContent = `The coordinates could not be loaded: ${err.message}`;
    return;
  }
  element.textContent = "";
  // The placeholder text was centred with flexbox; 3Dmol positions its
  // canvas absolutely inside this element, and the flex context shifts it.
  element.classList.remove("loading");

  const viewer = $3Dmol.createViewer(element, {
    backgroundColor: "white",
    antialias: true,
  });
  viewer.addModel(text, format);

  // chain: the isolated chain, or null for the whole file. The button
  // steps through the chains and then back to null.
  const entry = { viewer, ligands, chains, chain: null, cartoon: "plain",
                  sap, sapOn: false, sapSurface: null,
                  diff, diffOn: false, pka, pkaOn: false };
  viewers[id] = entry;

  // Waters are simply never given a style, so they are not drawn. The view
  // is framed on the chain rather than on everything in the file, because
  // zooming to everything would pull the camera back to take in a shell of
  // invisible solvent. The ligands sit in or against the chain, so framing
  // the chain shows them too.
  applyStyle(entry, "plain");
  // The camera must be worked out only once the canvas has its real size.
  // Framing it before the panel has been laid out computes the projection
  // against a zero-height canvas, and the structure ends up as a speck in
  // the middle of the view.
  const frame = () => {
    viewer.resize();
    viewer.zoomTo(framing(entry));
    // zoomTo fits the whole bounding box including its depth, which leaves
    // a compact protein looking small in a wide panel
    viewer.zoom(1.15);
    viewer.render();
  };

  if (element.clientHeight > 0) {
    frame();
  }
  requestAnimationFrame(frame);

  // A panel inside a closed <details>, or one still being laid out, has no
  // height yet; frame it when it first becomes visible.
  if (typeof ResizeObserver !== "undefined") {
    let framed = element.clientHeight > 0;
    const observer = new ResizeObserver(() => {
      if (!framed && element.clientHeight > 0) {
        framed = true;
        frame();
      }
    });
    observer.observe(element);
  }

  window.addEventListener("resize", () => {
    viewer.resize();
    viewer.render();
  });
}

function cycleChain(entry, button) {
  const chains = entry.chains || [];
  if (chains.length === 0) return;

  // chain A → chain B → … → all of them → chain A again. The button always
  // names the chain it will show next, so what it does is readable without
  // clicking it.
  const current = entry.chain
    ? chains.findIndex((c) => c.id === entry.chain.id)
    : -1;
  const next = current + 1;
  entry.chain = next < chains.length ? chains[next] : null;

  const upcoming =
    entry.chain === null
      ? chains[0]
      : next + 1 < chains.length
      ? chains[next + 1]
      : null;
  button.textContent = upcoming
    ? `Chain ${upcoming.id} only`
    : "All chains";
  button.classList.toggle("active", entry.chain !== null);

  // A surface belongs to the chain it was built on, so drop it and let the
  // user ask again rather than leave the previous chain's shell floating
  // in front of this one.
  if (entry.surface !== undefined && entry.surface !== null) {
    try {
      entry.viewer.removeSurface(entry.surface);
    } catch (err) {
      entry.viewer.removeAllSurfaces();
    }
    entry.surface = null;
    const surfaceButton = document.querySelector(
      `[data-view="surface"][data-target="${button.dataset.target}"]`
    );
    if (surfaceButton) surfaceButton.classList.remove("active");
  }

  applyStyle(entry, entry.cartoon);
  entry.viewer.zoomTo(framing(entry), 400);
  entry.viewer.render();
}

// The pKa view leaves a hover handler behind; another overlay taking
// over the cartoon must not inherit it.
function clearHover(entry) {
  if (entry.viewer.setHoverable) {
    entry.viewer.setHoverable({}, false, function () {}, function () {});
  }
}

// Everything drawn on top of the plain cartoon: the surface and the
// three analysis overlays. Taking one of those off has to un-press its
// button too, or the row lies about what is on the screen.
function clearOverlays(entry, target) {
  if (entry.surface !== undefined && entry.surface !== null) {
    try {
      entry.viewer.removeSurface(entry.surface);
    } catch (err) {
      entry.viewer.removeAllSurfaces();
    }
    entry.surface = null;
  }
  if (entry.sapSurface !== undefined && entry.sapSurface !== null) {
    try {
      entry.viewer.removeSurface(entry.sapSurface);
    } catch (err) {
      entry.viewer.removeAllSurfaces();
    }
    entry.sapSurface = null;
  }
  clearHover(entry);
  entry.viewer.removeAllLabels();
  entry.sapOn = entry.diffOn = entry.pkaOn = false;
  ["surface", "sap", "diff", "pka"].forEach(
    (name) => dropOverlay(entry, target, name));
}

// Un-press the other overlay button for the same viewer.
function dropOverlay(entry, target, action) {
  document
    .querySelectorAll(`[data-view="${action}"][data-target="${target}"]`)
    .forEach((other) => other.classList.remove("active"));
}

function wireControls() {
  document.querySelectorAll("[data-view]").forEach((button) => {
    button.addEventListener("click", () => {
      const entry = viewers[button.dataset.target];
      if (!entry) return;
      const action = button.dataset.view;
      if (action === "reset") {
        clearOverlays(entry, button.dataset.target);
        applyStyle(entry, entry.cartoon);
        entry.viewer.zoomTo(framing(entry));
        entry.viewer.render();
      } else if (action === "pocket") {
        zoomToPocket(entry);
      } else if (action === "surface") {
        toggleSurface(entry, button);
      } else if (action === "chain") {
        cycleChain(entry, button);
      } else if (action === "sap") {
        // the overlays would otherwise all claim the cartoon, and every
        // button would look pressed while only one is drawn
        dropOverlay(entry, button.dataset.target, "diff");
        dropOverlay(entry, button.dataset.target, "pka");
        entry.diffOn = entry.pkaOn = false;
        toggleSap(entry, button);
      } else if (action === "diff") {
        dropOverlay(entry, button.dataset.target, "sap");
        dropOverlay(entry, button.dataset.target, "pka");
        entry.sapOn = entry.pkaOn = false;
        toggleDiff(entry, button);
      } else if (action === "pka") {
        dropOverlay(entry, button.dataset.target, "sap");
        dropOverlay(entry, button.dataset.target, "diff");
        entry.sapOn = entry.diffOn = false;
        togglePka(entry, button);
      } else {
        // Plain and Rainbow mean "show me the chain, nothing else on
        // top". Without this they redrew the cartoon underneath an
        // existing surface or overlay and nothing visible changed, so
        // the Plain button looked broken: it is the one you press to
        // get back to where you started.
        clearOverlays(entry, button.dataset.target);
        entry.cartoon = action;
        applyStyle(entry, action);
      }
    });
  });
}

document.addEventListener("DOMContentLoaded", () => {
  const panels = document.querySelectorAll(".viewer");
  if (panels.length === 0) return;
  if (typeof $3Dmol === "undefined") {
    panels.forEach((p) => {
      p.textContent = "The 3D viewer script did not load.";
    });
    return;
  }
  panels.forEach(initViewer);
  wireControls();
});
})();

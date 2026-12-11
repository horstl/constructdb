/* Plasmid map, built on the vendored copy of SeqViz.
 *
 * The map is fed the construct's annotated GenBank, the same file the
 * download button produces, so what is on screen and what someone opens
 * in SnapGene cannot drift apart. SeqViz parses GenBank itself, which is
 * why no parser lives here.
 */

(function () {
"use strict";

// Everything below is kept out of the global scope on purpose. These
// files are plain <script> tags sharing one scope, and map.js and
// trace.js both defined a top-level draw(). Whichever loaded last
// silently replaced the other's, which left the plasmid map stuck on
// "Loading…" on any construct that had a sequencing read. Do not
// unwrap this.

// Primer annotations clutter a map: a working vector carries a dozen and
// they bury the features people are looking for. They are removed from the
// file before it is handed over, and a control puts them back.
const NOISY_TYPES = ["primer", "primer_bind", "source"];

function stripFeatures(genbank, types) {
  // Remove whole feature blocks by type. A block starts with five spaces
  // and the type, and runs until the next such line or the ORIGIN section.
  const lines = genbank.split("\n");
  const out = [];
  let skipping = false;
  for (const line of lines) {
    const isEntry = /^ {5}\S/.test(line);
    if (isEntry) {
      const type = line.slice(5).split(/\s+/)[0];
      skipping = types.includes(type);
    } else if (/^[A-Z]/.test(line)) {
      skipping = false;          // ORIGIN, or anything else at column 0
    }
    if (!skipping) out.push(line);
  }
  return out.join("\n");
}

function draw(state) {
  const file = state.showPrimers
    ? state.genbank
    : stripFeatures(state.genbank, NOISY_TYPES);

  state.element.innerHTML = "";
  state.viewer = window.seqviz.Viewer(state.element, {
    file,
    viewer: state.view,
    showComplement: false,
    showIndex: true,
    style: { height: "520px", width: "100%" },
  });
  state.viewer.render();
}

async function initMap(element) {
  element.textContent = "Loading…";
  let genbank;
  try {
    const response = await fetch(element.dataset.url, {
      credentials: "same-origin",
    });
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    genbank = await response.text();
  } catch (err) {
    element.textContent = `The map could not be loaded: ${err.message}`;
    return null;
  }

  const state = {
    element,
    genbank,
    view: "circular",
    showPrimers: false,
    viewer: null,
  };
  try {
    draw(state);
  } catch (err) {
    element.textContent = `The map could not be drawn: ${err.message}`;
    return null;
  }
  return state;
}

document.addEventListener("DOMContentLoaded", async () => {
  const panels = document.querySelectorAll(".plasmid-map");
  if (panels.length === 0) return;
  if (typeof window.seqviz === "undefined") {
    panels.forEach((p) => {
      p.textContent = "The map viewer script did not load.";
    });
    return;
  }

  const state = await initMap(panels[0]);
  if (!state) return;

  document.querySelectorAll("[data-map]").forEach((button) => {
    button.addEventListener("click", () => {
      const action = button.dataset.map;
      if (action === "primers") {
        state.showPrimers = !state.showPrimers;
        button.classList.toggle("active", state.showPrimers);
        button.textContent = state.showPrimers
          ? "Hide primers"
          : "Show primers";
      } else {
        state.view = action;
        document
          .querySelectorAll('[data-map="circular"], [data-map="linear"]')
          .forEach((b) => b.classList.toggle("active", b === button));
      }
      draw(state);
    });
  });
});
})();

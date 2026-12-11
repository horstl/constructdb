/* Drag and drop onto a file field.
 *
 * Every <input type="file"> on the site is wrapped in a drop target: drop a
 * .pdb, an .ab1 or a GenBank file on it and it is picked up as if it had
 * been chosen through the dialog. The input is still there and still works,
 * because dropping is an alternative to clicking, not a replacement for it,
 * and the form submits exactly as it did before.
 *
 * A file that the field does not accept is refused with a reason rather
 * than silently ignored, since a silently empty field is how you end up
 * submitting a form that looks filled in.
 */

(function () {
"use strict";

// Everything below is kept out of the global scope on purpose. These
// files are plain <script> tags sharing one scope, and map.js and
// trace.js both defined a top-level draw(). Whichever loaded last
// silently replaced the other's, which left the plasmid map stuck on
// "Loading…" on any construct that had a sequencing read. Do not
// unwrap this.

function extensions(input) {
  // the accept attribute, as a list of lower-case suffixes
  return (input.accept || "")
    .split(",")
    .map((part) => part.trim().toLowerCase())
    .filter((part) => part.startsWith("."));
}

function accepts(input, file) {
  const allowed = extensions(input);
  if (!allowed.length) return true;
  const name = file.name.toLowerCase();
  // .pdb.gz and friends: a gzipped file is judged on what is under the .gz
  const bare = name.endsWith(".gz") ? name.slice(0, -3) : name;
  return allowed.some((suffix) => name.endsWith(suffix) || bare.endsWith(suffix));
}

function describe(input) {
  const files = Array.from(input.files || []);
  if (!files.length) return "";
  if (files.length === 1) return files[0].name;
  return `${files.length} files: ${files.map((f) => f.name).join(", ")}`;
}

function wrap(input) {
  if (input.dataset.dropzone) return;
  input.dataset.dropzone = "1";

  const zone = document.createElement("div");
  zone.className = "dropzone";
  input.parentNode.insertBefore(zone, input);
  zone.appendChild(input);

  const note = document.createElement("div");
  note.className = "dropzone-note";
  note.textContent = input.multiple
    ? "or drag files here"
    : "or drag a file here";
  zone.appendChild(note);

  const show = (text, bad) => {
    note.textContent = text;
    note.classList.toggle("err", Boolean(bad));
  };

  // dragenter and dragover must both be cancelled or the browser navigates
  // to the file instead of handing it over
  ["dragenter", "dragover"].forEach((name) => {
    zone.addEventListener(name, (event) => {
      event.preventDefault();
      event.stopPropagation();
      zone.classList.add("over");
    });
  });
  ["dragleave", "dragend"].forEach((name) => {
    zone.addEventListener(name, (event) => {
      if (event.target === zone || !zone.contains(event.relatedTarget)) {
        zone.classList.remove("over");
      }
    });
  });

  zone.addEventListener("drop", (event) => {
    event.preventDefault();
    event.stopPropagation();
    zone.classList.remove("over");

    const dropped = Array.from(
      (event.dataTransfer && event.dataTransfer.files) || []
    );
    if (!dropped.length) return;

    const good = dropped.filter((file) => accepts(input, file));
    const bad = dropped.filter((file) => !accepts(input, file));
    if (!good.length) {
      // the field keeps whatever was already in it, so say so rather than
      // leave a red line above a field that is in fact still filled
      const kept = describe(input);
      show(
        `${bad.map((f) => f.name).join(", ")} — this field takes ` +
          `${extensions(input).join(", ")}` +
          (kept ? `. Still holding ${kept}.` : ""),
        true
      );
      return;
    }

    // an input's file list can only be replaced wholesale, through a
    // DataTransfer; there is no way to append to it
    const carrier = new DataTransfer();
    (input.multiple ? good : good.slice(0, 1)).forEach((file) =>
      carrier.items.add(file)
    );
    input.files = carrier.files;
    // let anything watching the field know, exactly as a dialog would
    input.dispatchEvent(new Event("change", { bubbles: true }));

    let text = describe(input);
    if (bad.length) {
      text += ` — ignored ${bad.map((f) => f.name).join(", ")}`;
    }
    show(text, false);
    zone.classList.add("filled");
  });

  input.addEventListener("change", () => {
    const text = describe(input);
    show(text || (input.multiple ? "or drag files here" : "or drag a file here"),
         false);
    zone.classList.toggle("filled", Boolean(text));
  });
}

document.addEventListener("DOMContentLoaded", () => {
  document.querySelectorAll('input[type="file"]').forEach(wrap);
});

// Dropping a file anywhere else on the page would otherwise make the
// browser leave the site and open it, which loses whatever was typed into
// the form.
["dragover", "drop"].forEach((name) => {
  window.addEventListener(name, (event) => {
    if (event.target.closest && event.target.closest(".dropzone")) return;
    event.preventDefault();
  });
});

})();

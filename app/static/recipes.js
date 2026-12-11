// "use this" on the worked examples in the vector form: put the example
// recipe into the JSON box next to it, formatted, so it can be edited
// rather than retyped.
//
// Wrapped in an IIFE because every static script on a page shares one
// global scope and a bare top-level name here would silently overwrite
// one in another file. Do not unwrap this.
(function () {
  "use strict";

  function textareaFor(button) {
    // the box this example belongs to, by name, within the same form
    const name = button.dataset.recipe;
    const form = button.closest("form");
    const scope = form || document;
    return scope.querySelector(`textarea[name="${name}"]`);
  }

  function wire() {
    document.querySelectorAll("[data-recipe]").forEach((button) => {
      button.addEventListener("click", () => {
        const box = textareaFor(button);
        if (!box) return;
        let text = button.dataset.json || "[]";
        try {
          text = JSON.stringify(JSON.parse(text), null, 2);
        } catch (err) {
          // leave the raw attribute as it is; it is still valid JSON to
          // the server even if it did not parse here
        }
        if (box.value.trim() && box.value.trim() !== text
            && !window.confirm("Replace what is in the recipe box?")) {
          return;
        }
        box.value = text;
        // the box lives inside a <details>; opening it is the only way
        // the person sees what the button just did
        const fold = box.closest("details");
        if (fold) fold.open = true;
        box.focus();
        box.setSelectionRange(box.value.length, box.value.length);
      });
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", wire);
  } else {
    wire();
  }
})();

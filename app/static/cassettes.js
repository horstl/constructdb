/* Switching between the proteins of a two-cassette plasmid.
 *
 * A one-pot Golden Gate reaction with two enzymes puts two genes into one
 * plasmid, so the construct page has two sets of protein properties and
 * two sets of sequences. The tabs under the headline choose which is
 * shown, because the first thing to establish on such a page is which of
 * the two proteins you are reading about.
 *
 * Without JavaScript every cassette is simply visible one after the
 * other, which reads perfectly well — the tabs hide the others only once
 * they are working.
 */

(function () {
"use strict";

// Everything below is kept out of the global scope on purpose. These
// files are plain <script> tags sharing one scope, and map.js and
// trace.js both defined a top-level draw(). Whichever loaded last
// silently replaced the other's, which left the plasmid map stuck on
// "Loading…" on any construct that had a sequencing read. Do not
// unwrap this.

function show(which) {
  document.querySelectorAll("section.cassette").forEach(function (section) {
    section.hidden = section.dataset.cassette !== which;
  });
  document.querySelectorAll(".cassette-tab").forEach(function (tab) {
    var on = tab.dataset.cassetteTab === which;
    tab.classList.toggle("active", on);
    tab.setAttribute("aria-selected", on ? "true" : "false");
  });
  // the protein downloads at the top of the page belong to whichever
  // cassette is on screen, or they would quietly always give the first
  document.querySelectorAll('a[href*="/fasta"]').forEach(function (link) {
    try {
      var href = new URL(link.href);
      if (href.searchParams.get("what") === "plasmid") return;
      href.searchParams.set("cassette", which);
      link.href = href.toString();
    } catch (err) {
      /* leave the link alone if it will not parse */
    }
  });

  // so a link to a particular protein can be shared, and a reload keeps
  // the tab you were on
  try {
    var url = new URL(window.location.href);
    url.searchParams.set("cassette", which);
    window.history.replaceState({}, "", url);
  } catch (err) {
    /* an old browser, or a URL it will not parse; the tabs still work */
  }
}

document.addEventListener("DOMContentLoaded", function () {
  var tabs = document.querySelectorAll(".cassette-tab");
  if (!tabs.length) return;

  tabs.forEach(function (tab) {
    tab.addEventListener("click", function () {
      show(tab.dataset.cassetteTab);
    });
  });

  var wanted = null;
  try {
    wanted = new URL(window.location.href).searchParams.get("cassette");
  } catch (err) {
    wanted = null;
  }
  var known = Array.prototype.map.call(tabs, function (t) {
    return t.dataset.cassetteTab;
  });
  show(known.indexOf(wanted) >= 0 ? wanted : known[0]);
});

})();

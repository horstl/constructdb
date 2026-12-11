/* Interactive Sanger viewer.
 *
 * One canvas per read, showing, from the top down:
 *
 *   an overview of the whole read, with the window you are looking at
 *   the plasmid coordinate
 *   the expected sequence, from the construct
 *   the base calls the machine made
 *   the quality of each call, as a bar
 *   the chromatogram
 *
 * Everything shares one x axis, so a suspicious peak, the base called from
 * it, its quality and the base that was expected there all line up in a
 * column. The server has already oriented the read the way the construct
 * runs and put the expected base in every column, so nothing here has to
 * reason about strands or alignments: this file draws what it is given.
 *
 * Why a canvas and not DOM elements: a read is a thousand bases and a
 * chromatogram is ten thousand points, and a thousand absolutely positioned
 * spans per read is slow to lay out and slower to pan.
 */

(function () {
"use strict";

// Everything below is kept out of the global scope on purpose. These
// files are plain <script> tags sharing one scope, and map.js and
// trace.js both defined a top-level draw(). Whichever loaded last
// silently replaced the other's, which left the plasmid map stuck on
// "Loading…" on any construct that had a sequencing read. Do not
// unwrap this.

const MIN_LETTER_WIDTH = 8.5;  // px per base; below this, letters are dropped
const MIN_BAR_WIDTH = 1.4;     // px per base; below this, quality is an area
// Below this the peaks are narrower than a pixel and the chromatogram is a
// wall of spikes that says nothing. The panel is dropped rather than filled
// with noise, and the canvas shrinks to match.
const MIN_TRACE_WIDTH = 3;
const MAX_ZOOM_BASES = 14;     // the closest zoom, in bases across the canvas
const CANVAS_HEIGHT = 330;
const OVERVIEW_HEIGHT = 26;
// The left strip that holds the row labels. Everything else is drawn to the
// right of it and clipped, so a letter never lands under "expected".
const GUTTER = 58;

const BASE_COLOURS = {
  A: "#2f8f3e", C: "#2f6bb0", G: "#1d1c1a", T: "#b8332a", N: "#8a8782",
};
const INK = "#1d1c1a";
const MUTED = "#6a675f";
const LINE = "#ddd9d1";
const ERR = "#96342b";
const ERR_BG = "rgba(150, 52, 43, 0.13)";
const LOWQ = "#8a5a12";
const LOWQ_BG = "rgba(138, 90, 18, 0.12)";
const TRIM_BG = "rgba(0, 0, 0, 0.045)";
const ACCENT = "#38597a";

const views = {};
// exposed so a read can be driven from the console, and so the difference
// list can ask the viewer to jump to one
window.constructdbTraces = views;

function baseAtOverview(state, x) {
  // the overview spans the whole read across the plot area
  const fraction = (x - GUTTER) / plotWidth(state);
  return Math.min(Math.max(fraction, 0), 1) * state.data.n_bases;
}

function clamp(value, low, high) {
  return value < low ? low : value > high ? high : value;
}

function tall(state) {
  // is there room to draw peaks?
  return plotWidth(state) / state.span >= MIN_TRACE_WIDTH;
}

function canvasHeight(state) {
  return tall(state) ? CANVAS_HEIGHT : SHORT_HEIGHT;
}

function rows(height) {
  // Fixed-height rows from the top, the chromatogram taking what is left.
  let y = OVERVIEW_HEIGHT + 7;
  const out = { overview: { y: 0, h: OVERVIEW_HEIGHT } };
  const add = (name, h) => {
    out[name] = { y, h };
    y += h;
  };
  add("ruler", 13);
  add("expected", 17);
  add("read", 18);
  add("quality", 30);
  y += 3;
  out.trace = { y, h: Math.max(0, height - y - 2) };
  return out;
}

// the same canvas with the chromatogram dropped: exactly the rows above it
const SHORT_HEIGHT = rows(0).trace.y + 2;

function create(container, url) {
  const id = container.dataset.read;
  const canvas = document.createElement("canvas");
  canvas.className = "trace-canvas";
  canvas.tabIndex = 0;
  const readout = document.createElement("div");
  readout.className = "trace-readout";
  readout.textContent = "Loading the trace…";
  container.append(canvas, readout);

  const state = {
    id,
    canvas,
    readout,
    container,
    data: null,
    // the window: first base on screen, and how many bases are across it
    from: 0,
    span: 100,
    hover: null,
    drag: null,
    diffs: [],
    at: -1,            // which reported difference was last jumped to
    rows: rows(CANVAS_HEIGHT),
    height: CANVAS_HEIGHT,
    width: 0,
  };
  views[id] = state;

  fetch(url, { credentials: "same-origin" })
    .then(async (response) => {
      if (!response.ok) {
        // the server says why — an unreadable file, usually — and that is
        // more use than the status code
        let reason = `the server answered ${response.status}`;
        try {
          const body = await response.json();
          if (body && body.detail) reason = body.detail;
        } catch (err) {
          /* not JSON; the status will have to do */
        }
        throw new Error(reason);
      }
      return response.json();
    })
    .then((data) => {
      state.data = data;
      // The reported differences are the columns that disagree at or above
      // the quality threshold, in order. That is the same list, in the same
      // order, as the table of differences above the viewer, which is how
      // "show" on a table row can address one of them by index.
      state.diffs = data.columns.filter(
        (c) => c.k !== "m" && c.q >= data.min_quality
      );
      state.lowq = data.columns.filter(
        (c) => c.k !== "m" && c.q < data.min_quality
      );
      // Open on the trimmed, judged part of the read rather than on the
      // noisy lead-in, which is what you get if you start at base 1.
      fit(state, data.trimmed_from, data.trimmed_to);
      wire(state);
      resize(state);
      describe(state, null);
      container.classList.add("ready");
      if (container.dataset.focus) {
        focusDiff(state, parseInt(container.dataset.focus, 10));
      }
    })
    .catch((err) => {
      readout.textContent = `The trace could not be loaded: ${err.message}`;
      readout.classList.add("err");
    });
  return state;
}

function fit(state, from, to) {
  const n = state.data.n_bases;
  state.span = clamp(to - from, MAX_ZOOM_BASES, n);
  state.from = clamp(from, 0, Math.max(0, n - state.span));
}

function plotWidth(state) {
  return Math.max(10, state.width - GUTTER);
}

function xOfBase(state, index) {
  return GUTTER + ((index - state.from) * plotWidth(state)) / state.span;
}

function baseAtX(state, x) {
  return state.from + ((x - GUTTER) * state.span) / plotWidth(state);
}

function resize(state) {
  const { canvas } = state;
  const width = canvas.clientWidth || state.container.clientWidth || 900;
  const ratio = window.devicePixelRatio || 1;
  state.width = width;
  const height = canvasHeight(state);
  canvas.width = Math.round(width * ratio);
  canvas.height = Math.round(height * ratio);
  canvas.style.height = `${height}px`;
  const ctx = canvas.getContext("2d");
  ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
  state.height = height;
  state.rows = rows(height);
  draw(state);
}

// --------------------------------------------------------------------------
// drawing
// --------------------------------------------------------------------------

function draw(state) {
  const { canvas, data, width } = state;
  if (!data) return;
  if (state.height !== canvasHeight(state)) {
    // zoomed past the point where peaks are worth drawing, either way
    resize(state);
    return;
  }
  const ctx = canvas.getContext("2d");
  const height = state.height;
  const r = state.rows;
  ctx.clearRect(0, 0, width, height);
  ctx.textBaseline = "middle";

  ctx.save();
  ctx.beginPath();
  ctx.rect(GUTTER, 0, plotWidth(state), height);
  ctx.clip();
  drawOverview(state, ctx);
  drawBands(state, ctx);
  drawRuler(state, ctx);
  drawSequences(state, ctx);
  drawQuality(state, ctx);
  if (r.trace.h > 0) drawTrace(state, ctx);
  if (state.hover !== null) drawCrosshair(state, ctx);
  ctx.restore();

  drawGutter(state, ctx);

  if (r.trace.h > 0) {
    // a hairline under the sequence block, to separate it from the trace
    ctx.strokeStyle = LINE;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(GUTTER, r.trace.y - 2.5);
    ctx.lineTo(width, r.trace.y - 2.5);
    ctx.stroke();
  }
}

function drawGutter(state, ctx) {
  const r = state.rows;
  ctx.fillStyle = "#fff";
  ctx.fillRect(0, 0, GUTTER, state.height);
  ctx.strokeStyle = LINE;
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(GUTTER - 0.5, 0);
  ctx.lineTo(GUTTER - 0.5, state.height);
  ctx.stroke();

  ctx.font = "10px -apple-system, Segoe UI, sans-serif";
  ctx.textAlign = "right";
  const label = (row, text, colour) => {
    ctx.fillStyle = colour || MUTED;
    ctx.fillText(text, GUTTER - 6, r[row].y + r[row].h / 2);
  };
  label("overview", `${state.data.n_bases} bases`);
  label("ruler", "plasmid");
  label("expected", "expected", INK);
  label("read", "read", INK);
  label("quality", "quality", INK);
  ctx.fillStyle = MUTED;
  ctx.fillText(`Q${state.data.min_quality}`, GUTTER - 6,
               r.quality.y + r.quality.h - 6);
  if (r.trace.h > 0) label("trace", "trace");
  ctx.textAlign = "left";
}

function drawOverview(state, ctx) {
  const { data, width } = state;
  const { y, h } = state.rows.overview;
  const n = data.n_bases;
  const inner = plotWidth(state);
  const scale = inner / n;
  const at = (index) => GUTTER + index * scale;

  ctx.fillStyle = "#f4f2ee";
  ctx.fillRect(GUTTER, y, inner, h);

  // the part kept after trimming: what the verdict is actually based on
  ctx.fillStyle = "#fff";
  ctx.fillRect(at(data.trimmed_from), y,
               (data.trimmed_to - data.trimmed_from) * scale, h);

  // quality as a filled profile, one column per pixel
  ctx.fillStyle = "#c3cdd8";
  ctx.beginPath();
  ctx.moveTo(GUTTER, y + h);
  for (let px = 0; px < inner; px++) {
    const i = Math.floor((px / inner) * n);
    const q = data.quality[i] || 0;
    ctx.lineTo(GUTTER + px, y + h - (Math.min(q, 60) / 60) * (h - 2));
  }
  ctx.lineTo(GUTTER + inner, y + h);
  ctx.closePath();
  ctx.fill();

  // every difference, so a read with a problem looks wrong at a glance
  state.lowq.forEach((c) => {
    ctx.fillStyle = LOWQ;
    ctx.fillRect(Math.round(at(c.a)), y + h - 5, 1.5, 5);
  });
  state.diffs.forEach((c) => {
    ctx.fillStyle = ERR;
    ctx.fillRect(Math.round(at(c.a)) - 0.5, y, 2, h);
  });

  // the window
  const x0 = at(state.from);
  const x1 = at(state.from + state.span);
  ctx.fillStyle = "rgba(56, 89, 122, 0.13)";
  ctx.fillRect(x0, y, Math.max(2, x1 - x0), h);
  ctx.strokeStyle = ACCENT;
  ctx.lineWidth = 1;
  ctx.strokeRect(x0 + 0.5, y + 0.5, Math.max(2, x1 - x0) - 1, h - 1);

  ctx.strokeStyle = LINE;
  ctx.strokeRect(GUTTER + 0.5, y + 0.5, inner - 1, h - 1);
}

function drawBands(state, ctx) {
  // Background bands: the untrimmed ends, the coding sequence, and one band
  // per difference. Drawn behind everything so a flagged column is obvious
  // from the trace all the way up to the coordinate.
  const { data, width } = state;
  const r = state.rows;
  const top = r.ruler.y;
  const bottom = r.trace.y + Math.max(r.trace.h, 0);
  const height = bottom - top;

  const x0 = xOfBase(state, data.trimmed_from);
  const x1 = xOfBase(state, data.trimmed_to);
  ctx.fillStyle = TRIM_BG;
  if (x0 > GUTTER) ctx.fillRect(GUTTER, top, x0 - GUTTER, height);
  if (x1 < width) ctx.fillRect(x1, top, width - x1, height);

  const first = Math.max(0, Math.floor(state.from) - 1);
  const last = Math.min(data.n_bases, Math.ceil(state.from + state.span) + 1);
  const w = Math.max(1.5, plotWidth(state) / state.span);

  // Where the coding sequence runs, as a bar rather than a tint over the
  // whole panel: a difference inside it changes the protein, one outside it
  // usually does not, and that is worth showing without colouring
  // everything else.
  let cdsFrom = null;
  let cdsTo = null;
  data.columns.forEach((c) => {
    if (c.r === null || c.c === undefined) return;
    if (cdsFrom === null || c.r < cdsFrom) cdsFrom = c.r;
    if (cdsTo === null || c.r > cdsTo) cdsTo = c.r;
  });
  if (cdsFrom !== null) {
    const a = xOfBase(state, cdsFrom - 0.5);
    const b = xOfBase(state, cdsTo + 0.5);
    ctx.fillStyle = "rgba(56, 89, 122, 0.5)";
    ctx.fillRect(a, r.ruler.y + r.ruler.h - 2, Math.max(1, b - a), 2);
    // the label goes at the start of the reading frame, where it says
    // something, rather than floating in the middle over the coordinates
    if (cdsFrom >= state.from && cdsFrom <= state.from + state.span) {
      ctx.font = "9px -apple-system, Segoe UI, sans-serif";
      const text = "ORF starts";
      const w2 = ctx.measureText(text).width;
      ctx.fillStyle = "rgba(255, 255, 255, 0.85)";
      ctx.fillRect(a + 2, r.ruler.y, w2 + 4, r.ruler.h - 1);
      ctx.fillStyle = ACCENT;
      ctx.textAlign = "left";
      ctx.fillText(text, a + 4, r.ruler.y + r.ruler.h / 2);
    }
  }

  state.data.columns.forEach((c) => {
    if (c.k === "m") return;
    const index = c.r === null ? c.a + 0.5 : c.r;
    if (index < first || index > last) return;
    ctx.fillStyle = c.q >= data.min_quality ? ERR_BG : LOWQ_BG;
    ctx.fillRect(xOfBase(state, index) - w / 2, top, w, height);
  });
}

function drawRuler(state, ctx) {
  const { data, width } = state;
  const { y, h } = state.rows.ruler;
  const perBase = plotWidth(state) / state.span;
  // a label every 10, 50, 100 … bases, whichever keeps them 60 px apart
  const steps = [1, 5, 10, 25, 50, 100, 250, 500, 1000];
  const step = steps.find((s) => s * perBase >= 60) || 1000;

  ctx.font = "10px var(--mono), Menlo, monospace";
  ctx.fillStyle = MUTED;
  ctx.textAlign = "center";
  const first = Math.max(0, Math.floor(state.from));
  const last = Math.min(data.n_bases - 1, Math.ceil(state.from + state.span));
  for (let i = first; i <= last; i++) {
    const column = columnAtRead(state, i);
    const position = column ? column.p : null;
    if (position === null) continue;
    if (position % step !== 0) continue;
    const x = xOfBase(state, i);
    ctx.fillText(String(position), x, y + h / 2);
    ctx.strokeStyle = LINE;
    ctx.beginPath();
    ctx.moveTo(x, y + h - 1);
    ctx.lineTo(x, y + h + 1);
    ctx.stroke();
  }
}

function columnAtRead(state, index) {
  // The alignment column for a base call, or null where the read extends
  // past the alignment. Built once into an index for speed.
  if (!state.byRead) {
    state.byRead = new Map();
    state.data.columns.forEach((c) => {
      if (c.r !== null) state.byRead.set(c.r, c);
    });
  }
  return state.byRead.get(index) || null;
}

function drawSequences(state, ctx) {
  const { data, width } = state;
  const r = state.rows;
  const perBase = plotWidth(state) / state.span;
  const letters = perBase >= MIN_LETTER_WIDTH;
  const first = Math.max(0, Math.floor(state.from));
  const last = Math.min(data.n_bases - 1, Math.ceil(state.from + state.span));

  ctx.textAlign = "center";
  const size = clamp(Math.round(perBase * 0.95), 9, 14);

  if (!letters) {
    // Too dense for letters. Show the read as a coloured band per base so
    // the composition is still visible, and leave the expected row to the
    // difference bands drawn behind it.
    for (let i = first; i <= last; i++) {
      ctx.fillStyle = BASE_COLOURS[data.bases[i]] || MUTED;
      ctx.globalAlpha = 0.5;
      ctx.fillRect(xOfBase(state, i) - perBase / 2, r.read.y + 4,
                   Math.max(0.6, perBase), r.read.h - 8);
      ctx.globalAlpha = 1;
    }
    ctx.fillStyle = MUTED;
    ctx.font = "10px -apple-system, Segoe UI, sans-serif";
    ctx.textAlign = "right";
    ctx.fillText("zoom in for the sequence", width - 3,
                 r.expected.y + r.expected.h / 2);
    ctx.textAlign = "center";
    return;
  }

  ctx.font = `${size}px var(--mono), Menlo, monospace`;
  for (let i = first; i <= last; i++) {
    const x = xOfBase(state, i);
    const column = columnAtRead(state, i);
    const base = data.bases[i];
    const quality = data.quality[i] || 0;
    const bad = column && column.k !== "m";
    const reported = bad && quality >= data.min_quality;

    // the base the machine called
    ctx.fillStyle = reported
      ? ERR
      : bad
      ? LOWQ
      : BASE_COLOURS[base] || MUTED;
    if (quality < data.min_quality && !bad) ctx.globalAlpha = 0.45;
    ctx.fillText(base, x, r.read.y + r.read.h / 2);
    ctx.globalAlpha = 1;

    // and the base the construct says should be there
    if (!column) continue;
    if (column.k === "i") {
      // an extra base in the read: nothing is expected under it
      ctx.fillStyle = reported ? ERR : LOWQ;
      ctx.fillText("▽", x, r.expected.y + r.expected.h / 2);
    } else {
      ctx.fillStyle = bad ? ERR : MUTED;
      ctx.fillText(column.e, x, r.expected.y + r.expected.h / 2);
    }
  }

  // bases the read is missing sit between two peaks, so they are drawn in
  // the gap rather than in a column of their own
  data.columns.forEach((c) => {
    if (c.k !== "d") return;
    if (c.a < first - 1 || c.a > last) return;
    const x = xOfBase(state, c.a + 0.5);
    ctx.fillStyle = c.q >= data.min_quality ? ERR : LOWQ;
    ctx.font = `${size}px var(--mono), Menlo, monospace`;
    ctx.fillText(c.e, x, r.expected.y + r.expected.h / 2);
    ctx.font = "11px -apple-system, Segoe UI, sans-serif";
    ctx.fillText("▲", x, r.read.y + r.read.h / 2);
  });
}

function drawQuality(state, ctx) {
  const { data, width } = state;
  const { y, h } = state.rows.quality;
  const perBase = plotWidth(state) / state.span;
  const first = Math.max(0, Math.floor(state.from));
  const last = Math.min(data.n_bases - 1, Math.ceil(state.from + state.span));
  const scale = (q) => (Math.min(q, 60) / 60) * (h - 3);

  if (perBase >= MIN_BAR_WIDTH) {
    const w = Math.max(1, perBase - 1);
    for (let i = first; i <= last; i++) {
      const q = data.quality[i] || 0;
      const column = columnAtRead(state, i);
      const bad = column && column.k !== "m";
      ctx.fillStyle = bad
        ? q >= data.min_quality
          ? ERR
          : LOWQ
        : q >= data.min_quality
        ? "#8fa3b8"
        : "#cfd8e3";
      const height = Math.max(1, scale(q));
      ctx.fillRect(xOfBase(state, i) - w / 2, y + h - height, w, height);
    }
  } else {
    ctx.fillStyle = "#8fa3b8";
    ctx.beginPath();
    ctx.moveTo(xOfBase(state, first), y + h);
    for (let i = first; i <= last; i++) {
      ctx.lineTo(xOfBase(state, i), y + h - scale(data.quality[i] || 0));
    }
    ctx.lineTo(xOfBase(state, last), y + h);
    ctx.closePath();
    ctx.fill();
  }

}

function drawTrace(state, ctx) {
  const { data, width } = state;
  const { y, h } = state.rows.trace;
  const { locations, channels } = data;
  const step = data.point_step || 1;
  if (!locations.length || !Object.keys(channels).length) {
    ctx.fillStyle = MUTED;
    ctx.font = "11px -apple-system, Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("This file carries no chromatogram.", width / 2, y + h / 2);
    return;
  }

  const i0 = clamp(Math.floor(state.from) - 1, 0, data.n_bases - 1);
  const i1 = clamp(Math.ceil(state.from + state.span) + 1, 0, data.n_bases - 1);
  if (i1 <= i0) return;
  const p0 = Math.max(0, Math.floor(locations[i0] / step));
  const any = channels[Object.keys(channels)[0]];
  const p1 = Math.min(any.length - 1, Math.ceil(locations[i1] / step));
  if (p1 <= p0) return;

  // x of each trace point, by interpolating between the peaks it lies
  // between. The peaks are not evenly spaced, so a linear map from point
  // index to pixels would drift away from the base calls above.
  const xs = new Float32Array(p1 - p0 + 1);
  let base = i0;
  for (let p = p0; p <= p1; p++) {
    const point = p * step;
    while (base < i1 && locations[base + 1] <= point) base++;
    const a = locations[base];
    const b = locations[Math.min(base + 1, i1)];
    const t = b > a ? (point - a) / (b - a) : 0;
    xs[p - p0] = xOfBase(state, base + t);
  }

  // scale to the tallest peak in view, so a weak stretch is still readable
  let top = 1;
  Object.values(channels).forEach((values) => {
    for (let p = p0; p <= p1; p++) if (values[p] > top) top = values[p];
  });

  // no point drawing more than a couple of points per pixel
  const stride = Math.max(1, Math.floor((p1 - p0) / (2 * width)));

  ctx.lineWidth = 1.1;
  ctx.lineJoin = "round";
  Object.keys(channels).forEach((letter) => {
    const values = channels[letter];
    ctx.strokeStyle = BASE_COLOURS[letter] || MUTED;
    ctx.beginPath();
    let started = false;
    for (let p = p0; p <= p1; p += stride) {
      const x = xs[p - p0];
      const value = values[p] || 0;
      const py = y + h - (value / top) * (h - 4);
      if (started) ctx.lineTo(x, py);
      else {
        ctx.moveTo(x, py);
        started = true;
      }
    }
    ctx.stroke();
  });

  ctx.font = "10px -apple-system, Segoe UI, sans-serif";
  ctx.textAlign = "right";
  Object.keys(BASE_COLOURS).forEach((letter, index) => {
    if (letter === "N") return;
    ctx.fillStyle = BASE_COLOURS[letter];
    ctx.fillText(letter, width - 4 - (3 - index) * 11, y + 7);
  });
  ctx.textAlign = "left";
}

function drawCrosshair(state, ctx) {
  const r = state.rows;
  const x = xOfBase(state, state.hover);
  ctx.strokeStyle = "rgba(56, 89, 122, 0.5)";
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(x, r.ruler.y);
  ctx.lineTo(x, r.trace.y + Math.max(r.trace.h, 0));
  ctx.stroke();
}

// --------------------------------------------------------------------------
// the line under the canvas
// --------------------------------------------------------------------------

const AA = {
  A: "Ala", R: "Arg", N: "Asn", D: "Asp", C: "Cys", Q: "Gln", E: "Glu",
  G: "Gly", H: "His", I: "Ile", L: "Leu", K: "Lys", M: "Met", F: "Phe",
  P: "Pro", S: "Ser", T: "Thr", W: "Trp", Y: "Tyr", V: "Val", "*": "stop",
};

function describe(state, index) {
  const { data, readout } = state;
  if (index === null || index === undefined) {
    const parts = [];
    parts.push(
      data.aligned
        ? `${data.n_bases} bases, ${data.trimmed_from + 1}–${data.trimmed_to} kept after trimming`
        : `${data.n_bases} bases — this read is not aligned to the construct`
    );
    if (data.flipped) parts.push("reverse read, shown reverse-complemented");
    if (state.diffs.length) {
      parts.push(`${state.diffs.length} difference(s) at Q${data.min_quality} or better`);
    } else if (data.aligned) {
      parts.push("no difference above the quality threshold");
    }
    if (state.lowq.length) {
      parts.push(`${state.lowq.length} below it, not reported`);
    }
    readout.textContent = parts.join(" · ");
    return;
  }

  const i = Math.round(index);
  if (i < 0 || i >= data.n_bases) return;
  const column = columnAtRead(state, i);
  const quality = data.quality[i] || 0;
  const bits = [`base ${i + 1} of ${data.n_bases}`];
  if (column) bits.push(`plasmid ${column.p}`);
  bits.push(`read ${data.bases[i]}`);
  if (column && column.k !== "i") bits.push(`expected ${column.e}`);
  bits.push(`Q${quality}`);
  if (i < data.trimmed_from || i >= data.trimmed_to) bits.push("trimmed off");
  if (column && column.k === "s") {
    bits.push(
      quality >= data.min_quality
        ? "mismatch"
        : `mismatch below Q${data.min_quality}, not reported`
    );
    if (column.c !== undefined) bits.push(`codon ${column.c}`);
  } else if (column && column.k === "i") {
    bits.push("extra base in the read");
  }
  state.readout.textContent = bits.join(" · ");
}

// --------------------------------------------------------------------------
// interaction
// --------------------------------------------------------------------------

function zoomAt(state, factor, anchorBase) {
  const n = state.data.n_bases;
  const span = clamp(state.span * factor, MAX_ZOOM_BASES, n);
  // keep whatever is under the cursor where it is
  const fraction = (anchorBase - state.from) / state.span;
  state.from = clamp(anchorBase - fraction * span, 0, Math.max(0, n - span));
  state.span = span;
  draw(state);
}

function centreOn(state, baseIndex, span) {
  const n = state.data.n_bases;
  if (span) state.span = clamp(span, MAX_ZOOM_BASES, n);
  state.from = clamp(baseIndex - state.span / 2, 0,
                     Math.max(0, n - state.span));
  draw(state);
}

function focusDiff(state, which) {
  if (!state.diffs.length) return;
  const index = ((which % state.diffs.length) + state.diffs.length)
    % state.diffs.length;
  state.at = index;
  const column = state.diffs[index];
  const base = column.r === null ? column.a + 0.5 : column.r;
  centreOn(state, base, Math.min(state.span, 60));
  describe(state, base);
  state.canvas.focus({ preventScroll: true });
}

function savePng(state) {
  // The picture someone wants for a notebook or a report is the one they
  // have just framed, so it is saved from the canvas rather than drawn
  // again on the server. The canvas is transparent where nothing was
  // painted, which prints badly, so it is copied onto white first.
  const source = state.canvas;
  const out = document.createElement("canvas");
  out.width = source.width;
  out.height = source.height;
  const ctx = out.getContext("2d");
  ctx.fillStyle = "#ffffff";
  ctx.fillRect(0, 0, out.width, out.height);
  ctx.drawImage(source, 0, 0);

  const first = Math.round(state.from) + 1;
  const last = Math.round(state.from + state.span);
  const stem = state.data.filename.replace(/\.ab1$/i, "");
  const link = document.createElement("a");
  link.download = `${stem}_${first}-${last}.png`;
  link.href = out.toDataURL("image/png");
  link.click();
}

function wire(state) {
  const { canvas, container } = state;

  canvas.addEventListener("mousemove", (event) => {
    const box = canvas.getBoundingClientRect();
    const x = event.clientX - box.left;
    const y = event.clientY - box.top;
    if (state.drag) {
      if (state.drag.kind === "pan") {
        const moved = (x - state.drag.x) * (state.span / state.width);
        state.from = clamp(state.drag.from - moved, 0,
                           Math.max(0, state.data.n_bases - state.span));
        draw(state);
      } else {
        centreOn(state, baseAtOverview(state, x));
      }
      return;
    }
    if (y <= state.rows.overview.h) {
      state.hover = null;
      canvas.style.cursor = "pointer";
      draw(state);
      return;
    }
    canvas.style.cursor = "crosshair";
    state.hover = baseAtX(state, x);
    describe(state, state.hover);
    draw(state);
  });

  canvas.addEventListener("mouseleave", () => {
    state.hover = null;
    describe(state, null);
    draw(state);
  });

  canvas.addEventListener("mousedown", (event) => {
    const box = canvas.getBoundingClientRect();
    const x = event.clientX - box.left;
    const y = event.clientY - box.top;
    if (y <= state.rows.overview.h) {
      state.drag = { kind: "window" };
      centreOn(state, baseAtOverview(state, x));
    } else {
      state.drag = { kind: "pan", x, from: state.from };
      canvas.style.cursor = "grabbing";
    }
    // preventDefault stops the drag selecting the page, but it also stops
    // the canvas taking focus, and without focus the keyboard shortcuts do
    // nothing once you have clicked on the trace
    event.preventDefault();
    canvas.focus({ preventScroll: true });
  });

  window.addEventListener("mouseup", () => {
    if (state.drag) {
      state.drag = null;
      state.canvas.style.cursor = "crosshair";
    }
  });

  // A plain wheel still scrolls the page: a viewer that swallows the scroll
  // wheel makes a long construct page impossible to get past. Zooming is
  // ctrl or command held down, which is also what a trackpad pinch sends,
  // and shift scrolls sideways.
  canvas.addEventListener(
    "wheel",
    (event) => {
      if (event.ctrlKey || event.metaKey) {
        event.preventDefault();
        const box = canvas.getBoundingClientRect();
        const at = baseAtX(state, event.clientX - box.left);
        zoomAt(state, event.deltaY > 0 ? 1.15 : 1 / 1.15, at);
      } else if (event.shiftKey) {
        event.preventDefault();
        const n = state.data.n_bases;
        state.from = clamp(state.from + (event.deltaY > 0 ? 1 : -1) * state.span * 0.15,
                           0, Math.max(0, n - state.span));
        draw(state);
      }
    },
    { passive: false }
  );

  canvas.addEventListener("keydown", (event) => {
    const n = state.data.n_bases;
    const pan = (fraction) => {
      state.from = clamp(state.from + state.span * fraction, 0,
                         Math.max(0, n - state.span));
      draw(state);
    };
    if (event.key === "ArrowRight") pan(0.25);
    else if (event.key === "ArrowLeft") pan(-0.25);
    else if (event.key === "+" || event.key === "=") {
      zoomAt(state, 1 / 1.4, state.from + state.span / 2);
    } else if (event.key === "-") {
      zoomAt(state, 1.4, state.from + state.span / 2);
    } else if (event.key === "n") focusDiff(state, state.at + 1);
    else if (event.key === "p") focusDiff(state, state.at - 1);
    else return;
    event.preventDefault();
  });

  container.parentElement
    .querySelectorAll(`[data-trace-action][data-read="${state.id}"]`)
    .forEach((button) => {
      button.addEventListener("click", () => {
        const action = button.dataset.traceAction;
        const data = state.data;
        if (action === "in") zoomAt(state, 1 / 1.6, state.from + state.span / 2);
        else if (action === "out") zoomAt(state, 1.6, state.from + state.span / 2);
        else if (action === "all") fit(state, 0, data.n_bases);
        else if (action === "trimmed") fit(state, data.trimmed_from, data.trimmed_to);
        else if (action === "next") return focusDiff(state, state.at + 1);
        else if (action === "prev") return focusDiff(state, state.at - 1);
        else if (action === "png") return savePng(state);
        else if (action === "cds" && data.cds_start) {
          const column = data.columns.find((c) => c.c === 1 && c.r !== null);
          if (column) return centreOn(state, column.r, 90);
        }
        draw(state);
      });
    });

  if (typeof ResizeObserver !== "undefined") {
    const observer = new ResizeObserver(() => {
      if (state.canvas.clientWidth && state.canvas.clientWidth !== state.width) {
        resize(state);
      }
    });
    observer.observe(state.container);
  }
  window.addEventListener("resize", () => resize(state));
}

// --------------------------------------------------------------------------
// start-up: the data is fetched when the fold-out is first opened, because a
// construct with six reads would otherwise pull several megabytes of trace
// on page load for panels nobody has looked at
// --------------------------------------------------------------------------

function start(container) {
  if (container.dataset.started) return views[container.dataset.read];
  container.dataset.started = "1";
  return create(container, container.dataset.url);
}

document.addEventListener("DOMContentLoaded", () => {
  document.querySelectorAll(".trace-view").forEach((container) => {
    const details = container.closest("details");
    if (!details) {
      start(container);
      return;
    }
    if (details.open) start(container);
    details.addEventListener("toggle", () => {
      if (details.open) {
        const state = start(container);
        // a canvas laid out while its <details> was closed has no width
        if (state && state.data) resize(state);
      }
    });
  });

  // "show" beside a difference in the table opens the viewer and centres it
  document.querySelectorAll("[data-show-diff]").forEach((button) => {
    button.addEventListener("click", (event) => {
      event.preventDefault();
      const which = parseInt(button.dataset.showDiff, 10);
      const id = button.dataset.read;
      const container = document.querySelector(
        `.trace-view[data-read="${id}"]`
      );
      if (!container) return;
      const details = container.closest("details");
      if (details && !details.open) {
        // remember which difference to jump to: the data may not be here yet
        container.dataset.focus = String(which);
        details.open = true;
        return;
      }
      const state = start(container);
      if (state && state.data) focusDiff(state, which);
      else container.dataset.focus = String(which);
      container.scrollIntoView({ block: "nearest", behavior: "smooth" });
    });
  });
});
})();

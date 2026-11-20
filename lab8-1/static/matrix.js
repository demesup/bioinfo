/* Interactive DP matrix: colormap heatmap on a canvas, traceback path, zoom, pan, hover readout.
 * Data comes from <script id="matrix-data" type="application/json">, written by app.py:
 *   { rows, cols, values (flat, row-major), path ([[i,j], ...] from (0,0) to the corner),
 *     a (sequence 1), b (sequence 2), min, max }
 */
(function () {
  var dataEl = document.getElementById("matrix-data");
  var canvas = document.getElementById("matrix-canvas");
  if (!dataEl || !canvas) return;

  var M = JSON.parse(dataEl.textContent);
  var ROWS = M.rows, COLS = M.cols, VALUES = M.values;
  var SEQ_A = M.a, SEQ_B = M.b;
  var MIN = M.min, MAX = M.max;

  var onPath = new Uint8Array(ROWS * COLS);
  M.path.forEach(function (p) { onPath[p[0] * COLS + p[1]] = 1; });

  var ML = 44, MT = 36;          // margins for the letters, in CSS pixels
  var ZOOM_MAX = 40;
  var wrap = canvas.parentElement;
  var tip = document.getElementById("matrix-tip");
  var ctx = canvas.getContext("2d");

  var W = 0, H = 0;              // canvas size in CSS pixels
  var z = 1;                     // zoom factor relative to "fit whole matrix"
  var ox = ML, oy = MT;          // top-left corner of cell (0,0) on the canvas
  var hover = null;              // {i, j} of the cell under the pointer
  var drag = null;               // {x, y} of the last pointer position while panning

  // ---------- colormap: deep blue (low) -> cyan -> yellow -> orange -> red (high) ----------
  var STOPS = [
    [0.00, [31, 78, 160]],
    [0.25, [47, 163, 201]],
    [0.50, [245, 230, 99]],
    [0.75, [242, 154, 58]],
    [1.00, [196, 22, 28]]
  ];
  var PALETTE = [];
  for (var k = 0; k <= 255; k++) {
    var t = k / 255, s = STOPS[0], e = STOPS[STOPS.length - 1];
    for (var q = 0; q < STOPS.length - 1; q++) {
      if (t >= STOPS[q][0] && t <= STOPS[q + 1][0]) { s = STOPS[q]; e = STOPS[q + 1]; break; }
    }
    var f = (t - s[0]) / (e[0] - s[0] || 1);
    var rgb = [0, 1, 2].map(function (c) { return Math.round(s[1][c] + f * (e[1][c] - s[1][c])); });
    var lum = (0.299 * rgb[0] + 0.587 * rgb[1] + 0.114 * rgb[2]) / 255;
    PALETTE.push({ css: "rgb(" + rgb.join(",") + ")", dark: lum < 0.5 });
  }

  function colorIndex(v) {
    if (MAX === MIN) return 128;
    return Math.round(255 * (v - MIN) / (MAX - MIN));
  }

  // ---------- geometry ----------
  function fitCell() {
    return Math.min((W - ML - 6) / COLS, (H - MT - 6) / ROWS);
  }
  function cellSize() { return fitCell() * z; }

  function clampView() {
    var cell = cellSize(), gw = COLS * cell, gh = ROWS * cell;
    ox = gw <= W - ML ? ML : Math.min(ML, Math.max(W - gw, ox));
    oy = gh <= H - MT ? MT : Math.min(MT, Math.max(H - gh, oy));
  }

  function zoomAt(px, py, factor) {
    var before = cellSize();
    var gx = (px - ox) / before, gy = (py - oy) / before;
    z = Math.min(ZOOM_MAX, Math.max(1, z * factor));
    var after = cellSize();
    ox = px - gx * after;
    oy = py - gy * after;
    clampView();
    draw();
  }

  function resetView() {
    z = 1; ox = ML; oy = MT;
    draw();
  }

  // ---------- drawing ----------
  function cssVar(name, fallback) {
    var v = getComputedStyle(canvas).getPropertyValue(name).trim();
    return v || fallback;
  }

  function draw() {
    var cell = cellSize();
    var paperDark = cssVar("--paper-dark", "#e8dec5");
    var ink = cssVar("--ink", "#1b1915");
    var paper = cssVar("--paper", "#f3ecdb");

    ctx.setTransform(window.devicePixelRatio || 1, 0, 0, window.devicePixelRatio || 1, 0, 0);
    ctx.clearRect(0, 0, W, H);
    ctx.fillStyle = paper;
    ctx.fillRect(0, 0, W, H);

    // visible index range
    var j0 = Math.max(0, Math.floor((ML - ox) / cell));
    var j1 = Math.min(COLS - 1, Math.floor((W - ox) / cell));
    var i0 = Math.max(0, Math.floor((MT - oy) / cell));
    var i1 = Math.min(ROWS - 1, Math.floor((H - oy) / cell));

    ctx.save();
    ctx.beginPath();
    ctx.rect(ML, MT, W - ML, H - MT);
    ctx.clip();

    var showValues = cell >= 20;
    var fontPx = Math.min(cell * 0.42, 15);
    var gridLines = cell >= 6;

    for (var i = i0; i <= i1; i++) {
      var y = oy + i * cell;
      for (var j = j0; j <= j1; j++) {
        var x = ox + j * cell;
        var idx = i * COLS + j;
        var pal = PALETTE[colorIndex(VALUES[idx])];
        ctx.fillStyle = pal.css;
        ctx.fillRect(x, y, cell, cell);
        if (onPath[idx]) {
          ctx.fillStyle = "rgba(20,16,10,0.55)";
          ctx.fillRect(x, y, cell, cell);
        }
        if (gridLines) {
          ctx.strokeStyle = "rgba(0,0,0,0.12)";
          ctx.lineWidth = 1;
          ctx.strokeRect(x + 0.5, y + 0.5, cell - 1, cell - 1);
        }
      }
    }

    // traceback path as a line through the cell centres
    if (M.path.length > 1) {
      ctx.beginPath();
      M.path.forEach(function (p, n) {
        var px = ox + (p[1] + 0.5) * cell, py = oy + (p[0] + 0.5) * cell;
        if (n === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = "rgba(20,16,10,0.85)";
      ctx.lineWidth = Math.max(2, cell * 0.14);
      ctx.lineJoin = "round";
      ctx.stroke();
    }

    // hover crosshair: light bands along the row and column, outline on the cell
    if (hover) {
      var hx = ox + hover.j * cell, hy = oy + hover.i * cell;
      ctx.fillStyle = "rgba(40,120,255,0.12)";
      ctx.fillRect(ML, hy, W - ML, cell);
      ctx.fillRect(hx, MT, cell, H - MT);
      ctx.strokeStyle = ink;
      ctx.lineWidth = 2;
      ctx.strokeRect(hx + 1, hy + 1, cell - 2, cell - 2);
    }

    // numbers, once the cells are big enough to hold them
    if (showValues) {
      ctx.font = fontPx + "px ui-monospace, Consolas, 'Courier New', monospace";
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      for (i = i0; i <= i1; i++) {
        for (j = j0; j <= j1; j++) {
          var k2 = i * COLS + j;
          ctx.fillStyle = PALETTE[colorIndex(VALUES[k2])].dark ? "#fff" : "#1b1915";
          if (onPath[k2]) ctx.fillStyle = "#fff8e6";
          ctx.fillText(String(VALUES[k2]), ox + (j + 0.5) * cell, oy + (i + 0.5) * cell);
        }
      }
    }
    ctx.restore();

    // margins: sequence letters
    ctx.fillStyle = paperDark;
    ctx.fillRect(0, 0, W, MT);
    ctx.fillRect(0, 0, ML, H);
    ctx.fillStyle = ink;
    ctx.font = "bold " + Math.max(10, Math.min(cell * 0.6, 14)) + "px " +
               "'Libre Franklin', 'Helvetica Neue', Arial, sans-serif";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    if (cell >= 8) {
      for (j = j0; j <= j1; j++) {
        var label = j === 0 ? "∅" : SEQ_B[j - 1];
        ctx.fillText(label, ox + (j + 0.5) * cell, MT - 14);
      }
      for (i = i0; i <= i1; i++) {
        var rl = i === 0 ? "∅" : SEQ_A[i - 1];
        ctx.fillText(rl, ML - 14, oy + (i + 0.5) * cell);
      }
    }
    ctx.strokeStyle = ink;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(ML + 0.5, MT); ctx.lineTo(ML + 0.5, H);
    ctx.moveTo(ML, MT + 0.5); ctx.lineTo(W, MT + 0.5);
    ctx.stroke();
  }

  // ---------- pointer and tooltip ----------
  function cellAt(px, py) {
    if (px < ML || py < MT) return null;
    var cell = cellSize();
    var j = Math.floor((px - ox) / cell), i = Math.floor((py - oy) / cell);
    if (i < 0 || j < 0 || i >= ROWS || j >= COLS) return null;
    return { i: i, j: j };
  }

  function describe(c) {
    var idx = c.i * COLS + c.j;
    var left = c.i === 0 ? "empty prefix" : "first " + c.i + " of seq 1 (ends " + SEQ_A[c.i - 1] + ")";
    var top = c.j === 0 ? "empty prefix" : "first " + c.j + " of seq 2 (ends " + SEQ_B[c.j - 1] + ")";
    var lines = [
      "F[" + c.i + "][" + c.j + "] = " + VALUES[idx],
      left,
      top
    ];
    if (onPath[idx]) lines.push("on the traceback path");
    return lines;
  }

  function showTip(c, px, py) {
    if (!tip) return;
    if (!c) { tip.hidden = true; return; }
    tip.innerHTML = "";
    describe(c).forEach(function (line, n) {
      var div = document.createElement("div");
      if (n === 0) div.className = "tip-title";
      div.textContent = line;
      tip.appendChild(div);
    });
    tip.hidden = false;
    var tx = px + 14, ty = py + 14;
    if (tx + 220 > W) tx = px - 230;
    if (ty + 90 > H) ty = py - 90;
    tip.style.left = Math.max(0, tx) + "px";
    tip.style.top = Math.max(0, ty) + "px";
  }

  function localPoint(e) {
    var r = canvas.getBoundingClientRect();
    return { x: e.clientX - r.left, y: e.clientY - r.top };
  }

  canvas.addEventListener("pointermove", function (e) {
    var p = localPoint(e);
    if (drag) {
      ox += p.x - drag.x;
      oy += p.y - drag.y;
      drag = { x: p.x, y: p.y };
      clampView();
      hover = null;
      showTip(null);
      draw();
      return;
    }
    var c = cellAt(p.x, p.y);
    var changed = (c && hover) ? (c.i !== hover.i || c.j !== hover.j) : (!c !== !hover);
    hover = c;
    showTip(c, p.x, p.y);
    if (changed) draw();
  });

  canvas.addEventListener("pointerdown", function (e) {
    var p = localPoint(e);
    drag = { x: p.x, y: p.y };
    canvas.setPointerCapture(e.pointerId);
    canvas.style.cursor = "grabbing";
  });

  function endDrag(e) {
    drag = null;
    canvas.style.cursor = "crosshair";
    if (e && e.pointerId !== undefined) {
      try { canvas.releasePointerCapture(e.pointerId); } catch (err) { /* already released */ }
    }
  }
  canvas.addEventListener("pointerup", endDrag);
  canvas.addEventListener("pointercancel", endDrag);

  canvas.addEventListener("pointerleave", function () {
    if (drag) return;
    hover = null;
    showTip(null);
    draw();
  });

  canvas.addEventListener("wheel", function (e) {
    e.preventDefault();
    var p = localPoint(e);
    zoomAt(p.x, p.y, e.deltaY < 0 ? 1.25 : 1 / 1.25);
  }, { passive: false });

  canvas.addEventListener("dblclick", function (e) {
    var p = localPoint(e);
    zoomAt(p.x, p.y, 2);
  });

  function buttonZoom(factor) {
    zoomAt(ML + (W - ML) / 2, MT + (H - MT) / 2, factor);
  }
  var zin = document.getElementById("zoom-in");
  var zout = document.getElementById("zoom-out");
  var zreset = document.getElementById("zoom-reset");
  if (zin) zin.addEventListener("click", function () { buttonZoom(1.5); });
  if (zout) zout.addEventListener("click", function () { buttonZoom(1 / 1.5); });
  if (zreset) zreset.addEventListener("click", resetView);

  // Export the matrix exactly as it is drawn on screen.
  var exportBtn = document.getElementById("export-png");
  if (exportBtn) {
    exportBtn.addEventListener("click", function () {
      var a = document.createElement("a");
      a.href = canvas.toDataURL("image/png");
      a.download = "dp-matrix.png";
      document.body.appendChild(a);
      a.click();
      a.remove();
    });
  }

  // Fullscreen the whole canvas area (drawing, tooltip and legend stay in the same element).
  var fsBtn = document.getElementById("fullscreen-btn");
  if (fsBtn) {
    fsBtn.addEventListener("click", function () {
      if (document.fullscreenElement) {
        document.exitFullscreen();
      } else if (wrap.requestFullscreen) {
        wrap.requestFullscreen();
      }
    });
  }
  document.addEventListener("fullscreenchange", function () { resize(); });

  // ---------- legend ----------
  var bar = document.getElementById("legend-bar");
  if (bar) {
    var stops = STOPS.map(function (s) {
      return "rgb(" + s[1].join(",") + ") " + Math.round(s[0] * 100) + "%";
    });
    bar.style.background = "linear-gradient(to right, " + stops.join(", ") + ")";
    var lo = document.getElementById("legend-min"), hi = document.getElementById("legend-max");
    if (lo) lo.textContent = MIN;
    if (hi) hi.textContent = MAX;
  }

  // ---------- sizing ----------
  function resize() {
    var fullscreen = document.fullscreenElement === wrap;
    var cssW = wrap.clientWidth;
    W = Math.max(280, cssW);
    H = fullscreen ? Math.max(300, window.innerHeight - 60) : (W < 600 ? 360 : 480);
    var dpr = window.devicePixelRatio || 1;
    canvas.style.width = W + "px";
    canvas.style.height = H + "px";
    canvas.width = Math.round(W * dpr);
    canvas.height = Math.round(H * dpr);
    clampView();
    draw();
  }

  window.addEventListener("resize", resize);
  resize();
})();

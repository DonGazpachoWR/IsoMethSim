/*
 * hero.js
 *
 * Animated count matrix of the hero: a small two-group methylation
 * dataset drawn with the playground simulator, shown as y / m per CpG
 * and sample, with the truth of every row on the right.
 *
 * Version: 1.0
 * Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
 * Date: 2026-11-30
 */
(function (global) {
  "use strict";

  /** Rows (CpGs), replicates per group and true rows shown. */
  var N_ROWS = 12;
  var N_PER_GROUP = 5;
  var N_TRUE = 4;
  /** Milliseconds per column of the reveal, and pause before a new
   *  dataset. */
  var COL_MS = 170;
  var HOLD_MS = 3600;

  /**
   * Convert "#rrggbb" or "rgb(...)" to an rgba() string.
   * @param {string} colour CSS colour.
   * @param {number} alpha Opacity in [0, 1].
   * @returns {string} rgba() colour.
   */
  function withAlpha(colour, alpha) {
    var result = colour;
    if (colour.charAt(0) === "#" && colour.length === 7) {
      var r = parseInt(colour.slice(1, 3), 16);
      var g = parseInt(colour.slice(3, 5), 16);
      var b = parseInt(colour.slice(5, 7), 16);
      result = "rgba(" + r + "," + g + "," + b + "," + alpha + ")";
    }
    return result;
  }

  /**
   * Draw a dataset of rows to show.
   * @param {number} seed Seed of the simulation.
   * @returns {Object[]} Rows with y, m (per sample), dmc and delta.
   */
  function makeRows(seed) {
    var sim = global.IMSSim.simulate({
      n: N_PER_GROUP, regime: "bb", profile: "lr", logRhoMean: -3.39,
      logRhoSd: 1.08, dmcShare: 0.35, deltaMax: 0.45, nUnits: 120,
      minCoverage: 5, seed: seed
    });
    var ns = sim.nSamples;
    var trueRows = [];
    var nullRows = [];
    sim.kept.forEach(function (u) {
      var row = { y: [], m: [], dmc: sim.dmc[u],
                  delta: sim.muB[u] - sim.muA[u] };
      for (var s = 0; s < ns; s++) {
        row.y.push(sim.y[u * ns + s]);
        row.m.push(sim.m[u * ns + s]);
      }
      (row.dmc ? trueRows : nullRows).push(row);
    });
    var rows = trueRows.slice(0, N_TRUE)
      .concat(nullRows.slice(0, N_ROWS - N_TRUE));
    // Interleave the true rows with a seeded shuffle.
    var rng = new global.IMSStats.Rng(seed + 99);
    for (var i = rows.length - 1; i > 0; i--) {
      var j = Math.floor(rng.uniform() * (i + 1));
      var tmp = rows[i];
      rows[i] = rows[j];
      rows[j] = tmp;
    }
    return rows;
  }

  /**
   * Draw a rounded rectangle path.
   * @param {CanvasRenderingContext2D} ctx Context.
   * @param {number} x Left.
   * @param {number} y Top.
   * @param {number} w Width.
   * @param {number} h Height.
   * @param {number} r Corner radius.
   */
  function roundRect(ctx, x, y, w, h, r) {
    ctx.beginPath();
    ctx.moveTo(x + r, y);
    ctx.arcTo(x + w, y, x + w, y + h, r);
    ctx.arcTo(x + w, y + h, x, y + h, r);
    ctx.arcTo(x, y + h, x, y, r);
    ctx.arcTo(x, y, x + w, y, r);
    ctx.closePath();
  }

  /**
   * Render the matrix with the first `progress` columns revealed.
   * @param {HTMLCanvasElement} canvas Target.
   * @param {Object[]} rows Rows from makeRows().
   * @param {number} progress Revealed columns (fractional).
   */
  function render(canvas, rows, progress) {
    var fit = global.IMSSim.fitCanvas(canvas);
    var ctx = fit.ctx;
    var css = global.IMSSim.cssVar;
    var teal = css("--teal");
    var rose = css("--rose");
    var ink = css("--ink");
    var muted = css("--muted");
    var surface = css("--surface");
    var w = fit.w;
    var h = fit.h;
    var labelW = w * 0.1;
    var truthW = w * 0.15;
    var headH = 34;
    var nCols = 2 * N_PER_GROUP;
    var colW = (w - labelW - truthW) / nCols;
    var rowH = (h - headH - 4) / rows.length;
    var small = Math.max(8, Math.min(11, colW * 0.24));
    ctx.clearRect(0, 0, w, h);
    ctx.textBaseline = "middle";
    ctx.textAlign = "center";
    ctx.font = "600 " + (small + 1) + "px 'Space Grotesk', Inter, sans-serif";
    ctx.fillStyle = ink;
    ctx.fillText("group A", labelW + colW * N_PER_GROUP / 2, 10);
    ctx.fillText("group B", labelW + colW * N_PER_GROUP * 1.5, 10);
    ctx.fillText("truth", w - truthW / 2, 10);
    ctx.font = small + "px 'JetBrains Mono', monospace";
    ctx.fillStyle = muted;
    for (var c = 0; c < nCols; c++) {
      var name = (c < N_PER_GROUP ? "A" : "B") + ((c % N_PER_GROUP) + 1);
      ctx.fillText(name, labelW + colW * (c + 0.5), 26);
    }
    ctx.strokeStyle = muted;
    ctx.globalAlpha = 0.35;
    ctx.beginPath();
    ctx.moveTo(labelW + colW * N_PER_GROUP, 4);
    ctx.lineTo(labelW + colW * N_PER_GROUP, h - 2);
    ctx.stroke();
    ctx.globalAlpha = 1;
    rows.forEach(function (row, r) {
      var yTop = headH + r * rowH;
      var yMid = yTop + rowH / 2;
      ctx.textAlign = "right";
      ctx.fillStyle = muted;
      ctx.font = small + "px 'JetBrains Mono', monospace";
      ctx.fillText("CpG" + (r + 1), labelW - 6, yMid);
      for (var col = 0; col < nCols; col++) {
        var shown = Math.max(0, Math.min(1, progress - col));
        if (shown > 0) {
          var level = row.y[col] / row.m[col];
          ctx.globalAlpha = shown;
          roundRect(ctx, labelW + col * colW + 2, yTop + 2, colW - 4,
                    rowH - 4, 5);
          ctx.fillStyle = withAlpha(teal, 0.1 + 0.85 * level);
          ctx.fill();
          ctx.fillStyle = level > 0.55 ? surface : ink;
          ctx.textAlign = "center";
          ctx.fillText(row.y[col] + "/" + row.m[col],
                       labelW + (col + 0.5) * colW, yMid + 0.5);
          ctx.globalAlpha = 1;
        }
      }
      var truthShown = Math.max(0, Math.min(1, progress - nCols));
      if (truthShown > 0) {
        ctx.globalAlpha = truthShown;
        ctx.textAlign = "center";
        if (row.dmc) {
          roundRect(ctx, w - truthW + 6, yTop + 3, truthW - 10, rowH - 6, 8);
          ctx.fillStyle = withAlpha(rose, 0.16);
          ctx.fill();
          ctx.fillStyle = rose;
          ctx.font = "600 " + small + "px 'JetBrains Mono', monospace";
          ctx.fillText("Δ " + (row.delta > 0 ? "+" : "−") +
                       Math.abs(row.delta).toFixed(2),
                       w - truthW / 2 + 1, yMid + 0.5);
        } else {
          ctx.fillStyle = muted;
          ctx.font = small + "px 'JetBrains Mono', monospace";
          ctx.fillText("null", w - truthW / 2 + 1, yMid + 0.5);
        }
        ctx.globalAlpha = 1;
      }
    });
  }

  /** Start the animation loop. */
  function init() {
    var canvas = document.getElementById("hero-canvas");
    if (!canvas || !global.IMSSim) return;
    var reduce = global.matchMedia &&
      global.matchMedia("(prefers-reduced-motion: reduce)").matches;
    var seed = 3;
    var rows = makeRows(seed);
    var start = performance.now();
    var visible = true;
    var total = 2 * N_PER_GROUP + 1;
    var progress = reduce ? total : 0;

    /**
     * Animation frame: reveal, hold, then draw a new dataset.
     * @param {number} now Timestamp.
     */
    function frame(now) {
      if (visible && !document.hidden) {
        var elapsed = now - start;
        progress = Math.min(total, elapsed / COL_MS);
        render(canvas, rows, progress);
        if (elapsed > total * COL_MS + HOLD_MS) {
          seed += 1;
          rows = makeRows(seed);
          start = now;
        }
      } else {
        start = now - progress * COL_MS;
      }
      global.requestAnimationFrame(frame);
    }

    if (reduce) {
      render(canvas, rows, total);
    } else {
      if ("IntersectionObserver" in global) {
        new IntersectionObserver(function (entries) {
          visible = entries[0].isIntersecting;
        }).observe(canvas);
      }
      global.requestAnimationFrame(frame);
    }
    global.addEventListener("themechange", function () {
      render(canvas, rows, progress);
    });
    global.addEventListener("resize", function () {
      render(canvas, rows, progress);
    });
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})(window);

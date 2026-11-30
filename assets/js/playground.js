/*
 * playground.js
 *
 * Browser port of the two-group, independent-CpG case of
 * sim_methyl_counts() (IsoMethSim R/sim_methyl_counts.R), three
 * per-CpG tests (binomial likelihood ratio, quasi-binomial F, Welch t
 * on levels) and the playground that benchmarks them.
 *
 * Version: 1.0
 * Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
 * Date: 2026-11-30
 */
(function (global) {
  "use strict";

  var S = global.IMSStats;

  /* Constants copied from R/sim_methyl_counts.R. */
  /** Weights and beta shapes of the unmethylated, methylated and
   *  intermediate components of the level of group A. */
  var LEVEL_WEIGHTS = [0.25, 0.60, 0.15];
  var SHAPE_A = [1.0, 19.0, 2.0];
  var SHAPE_B = [19.0, 1.5, 2.0];
  /** Bounds of the level of group B. */
  var LEVEL_CLIP = [0.001, 0.999];
  /** Cap of rho, and rho of the bbconst regime. */
  var RHO_CAP = 0.5;
  var RHO_CONST = 0.034;
  /** Range of the mean PCR duplication lambda of every sample. */
  var DUP_RANGE = [0.25, 1.0];
  /** Coverage profiles: median and log-sd of the CpG level, range of
   *  the log-uniform library factor, CV of the local gamma noise and,
   *  for long reads, the range of the per-sample call error. */
  var PROFILES = {
    rrbs: { median: 25, logSd: 0.9, lib: [0.5, 2.0], cv: 0.3 },
    wgbs: { median: 15, logSd: 0.35, lib: [0.7, 1.4], cv: 0.15 },
    lr: { median: 20, logSd: 0.3, lib: [0.5, 2.0], cv: 0.2,
          error: [0.03, 0.07] }
  };
  /** Defaults of the playground (those of methyl_defaults(), with the
   *  long-read profile and fewer CpGs). */
  var DEFAULTS = {
    n: 6, regime: "bb", profile: "lr", logRhoMean: -3.39,
    logRhoSd: 1.08, dmcShare: 0.1, deltaMax: 0.3, nUnits: 5000,
    minCoverage: 5, seed: 1
  };
  /** Tests, in display order, with their colour token. */
  var TESTS = [
    { key: "binom", name: "Binomial LRT",
      note: "pooled counts, no biological variance", color: "--amber-2" },
    { key: "quasi", name: "Quasi-binomial F",
      note: "binomial GLM with estimated dispersion", color: "--teal" },
    { key: "welch", name: "Welch t on levels",
      note: "y / m per sample, unequal variances", color: "--violet" }
  ];

  /**
   * Simulate a two-group methylation experiment.
   * @param {Object} par Parameters (see DEFAULTS).
   * @returns {Object} y and m (Int32Array, units x samples, row-major),
   *   group (0/1 per sample), dmc, muA, muB, rho and kept units.
   */
  function simulate(par) {
    var rng = new S.Rng(par.seed * 2654435761 + 17);
    var nUnits = par.nUnits;
    var nSamples = 2 * par.n;
    var profile = PROFILES[par.profile];
    var muA = new Float64Array(nUnits);
    var muB = new Float64Array(nUnits);
    var dmc = new Uint8Array(nUnits);
    var rho = new Float64Array(nUnits);
    var level = new Float64Array(nUnits);
    var u;
    var s;
    for (u = 0; u < nUnits; u++) {
      var pick = rng.uniform();
      var comp = pick < LEVEL_WEIGHTS[0] ? 0 :
        (pick < LEVEL_WEIGHTS[0] + LEVEL_WEIGHTS[1] ? 1 : 2);
      muA[u] = rng.beta(SHAPE_A[comp], SHAPE_B[comp]);
      dmc[u] = rng.uniform() < par.dmcShare ? 1 : 0;
      var delta = 0.1 + (par.deltaMax - 0.1) * rng.uniform();
      // The shift moves the level towards the centre.
      var shifted = muA[u] < 0.5 ? muA[u] + delta : muA[u] - delta;
      muB[u] = dmc[u] ?
        Math.min(Math.max(shifted, LEVEL_CLIP[0]), LEVEL_CLIP[1]) : muA[u];
      if (par.regime === "bb" || par.regime === "mix") {
        rho[u] = Math.min(Math.exp(par.logRhoMean +
          par.logRhoSd * rng.normal()), RHO_CAP);
      } else if (par.regime === "bbconst") {
        rho[u] = RHO_CONST;
      }
      level[u] = profile.median * Math.exp(profile.logSd * rng.normal());
    }
    var group = new Uint8Array(nSamples);
    var library = new Float64Array(nSamples);
    var callError = new Float64Array(nSamples);
    var dup = new Float64Array(nSamples);
    var dupOn = par.regime === "flat" || par.regime === "mix";
    for (s = 0; s < nSamples; s++) {
      group[s] = s < par.n ? 0 : 1;
      library[s] = Math.exp(Math.log(profile.lib[0]) + rng.uniform() *
        (Math.log(profile.lib[1]) - Math.log(profile.lib[0])));
      if (profile.error) {
        callError[s] = profile.error[0] + rng.uniform() *
          (profile.error[1] - profile.error[0]);
      }
      if (dupOn) {
        dup[s] = DUP_RANGE[0] + rng.uniform() * (DUP_RANGE[1] - DUP_RANGE[0]);
      }
    }
    var shape = 1 / (profile.cv * profile.cv);
    var y = new Int32Array(nUnits * nSamples);
    var m = new Int32Array(nUnits * nSamples);
    var kept = [];
    for (u = 0; u < nUnits; u++) {
      var keep = true;
      for (s = 0; s < nSamples; s++) {
        var mu = group[s] ? muB[u] : muA[u];
        var depth = level[u] * (rng.gamma(shape) / shape) * library[s];
        var prob = mu;
        if (par.regime !== "flat") {
          var tau = (1 - rho[u]) / rho[u];
          prob = rng.beta(mu * tau, (1 - mu) * tau);
        }
        if (profile.error) {
          prob = prob * (1 - callError[s]) + (1 - prob) * callError[s];
        }
        var idx = u * nSamples + s;
        if (dupOn) {
          // Every molecule is read 1 + Poisson(lambda) times.
          var molecules = rng.poisson(depth / (1 + dup[s]));
          var meth = rng.binomial(molecules, prob);
          var unmeth = molecules - meth;
          y[idx] = meth + rng.poisson(dup[s] * meth);
          m[idx] = y[idx] + unmeth + rng.poisson(dup[s] * unmeth);
        } else {
          m[idx] = rng.poisson(depth);
          y[idx] = rng.binomial(m[idx], prob);
        }
        keep = keep && m[idx] >= par.minCoverage;
      }
      if (keep) kept.push(u);
    }
    return { y: y, m: m, group: group, nSamples: nSamples, dmc: dmc,
             muA: muA, muB: muB, rho: rho, kept: kept };
  }

  /**
   * Binomial deviance contribution of one sample, with 0 log 0 = 0.
   * @param {number} y Successes.
   * @param {number} m Trials.
   * @param {number} p Fitted probability.
   * @returns {number} Deviance term.
   */
  function devTerm(y, m, p) {
    var a = y > 0 ? y * Math.log(y / (m * p)) : 0;
    var b = m - y > 0 ? (m - y) * Math.log((m - y) / (m * (1 - p))) : 0;
    return 2 * (a + b);
  }

  /**
   * Test every kept CpG with the three tests.
   * @param {Object} sim Output of simulate().
   * @returns {Object} p values per test (Float64Array over kept units)
   *   and the mean level of each group.
   */
  function testAll(sim) {
    var nK = sim.kept.length;
    var ns = sim.nSamples;
    var nA = 0;
    for (var g = 0; g < ns; g++) nA += sim.group[g] === 0 ? 1 : 0;
    var nB = ns - nA;
    var pBinom = new Float64Array(nK);
    var pQuasi = new Float64Array(nK);
    var pWelch = new Float64Array(nK);
    var meanA = new Float64Array(nK);
    var meanB = new Float64Array(nK);
    for (var k = 0; k < nK; k++) {
      var base = sim.kept[k] * ns;
      var yA = 0, mA = 0, yB = 0, mB = 0;
      var sA = 0, sA2 = 0, sB = 0, sB2 = 0;
      var s;
      for (s = 0; s < ns; s++) {
        var yi = sim.y[base + s];
        var mi = sim.m[base + s];
        var lv = yi / mi;
        if (sim.group[s] === 0) {
          yA += yi; mA += mi; sA += lv; sA2 += lv * lv;
        } else {
          yB += yi; mB += mi; sB += lv; sB2 += lv * lv;
        }
      }
      var p0 = (yA + yB) / (mA + mB);
      var pA = yA / mA;
      var pB = yB / mB;
      var d0 = 0, d1 = 0, pearson = 0;
      for (s = 0; s < ns; s++) {
        var yy = sim.y[base + s];
        var mm = sim.m[base + s];
        var pg = sim.group[s] === 0 ? pA : pB;
        d0 += devTerm(yy, mm, p0);
        d1 += devTerm(yy, mm, pg);
        if (pg > 0 && pg < 1) {
          pearson += (yy - mm * pg) * (yy - mm * pg) / (mm * pg * (1 - pg));
        }
      }
      var lr = Math.max(d0 - d1, 0);
      pBinom[k] = S.pChisq1(lr);
      var phi = pearson / (ns - 2);
      pQuasi[k] = phi > 1e-12 ? S.pF(lr / phi, 1, ns - 2) :
        (lr > 1e-9 ? 0 : 1);
      var mAv = sA / nA;
      var mBv = sB / nB;
      var vA = Math.max((sA2 - nA * mAv * mAv) / (nA - 1), 0);
      var vB = Math.max((sB2 - nB * mBv * mBv) / (nB - 1), 0);
      var se2 = vA / nA + vB / nB;
      if (se2 > 1e-14) {
        var t = (mAv - mBv) / Math.sqrt(se2);
        var df = se2 * se2 / ((vA / nA) * (vA / nA) / (nA - 1) +
          (vB / nB) * (vB / nB) / (nB - 1));
        pWelch[k] = S.pT2(t, df);
      } else {
        pWelch[k] = Math.abs(mAv - mBv) > 1e-12 ? 0 : 1;
      }
      meanA[k] = mAv;
      meanB[k] = mBv;
    }
    return { p: { binom: pBinom, quasi: pQuasi, welch: pWelch },
             meanA: meanA, meanB: meanB };
  }

  /**
   * Benchmark metrics of one test.
   * @param {Float64Array} p Raw p values over kept units.
   * @param {Uint8Array} truth 1 for differential units (kept order).
   * @returns {Object} typeI, calls, fdp, tpr and the null p values.
   */
  function metrics(p, truth) {
    var adj = S.bh(p);
    var calls = 0, falseCalls = 0, truePos = 0, nTrue = 0;
    var nullP = [];
    var nullHits = 0;
    for (var i = 0; i < p.length; i++) {
      var call = adj[i] <= 0.05;
      calls += call ? 1 : 0;
      if (truth[i]) {
        nTrue++;
        truePos += call ? 1 : 0;
      } else {
        falseCalls += call ? 1 : 0;
        nullP.push(p[i]);
        nullHits += p[i] < 0.05 ? 1 : 0;
      }
    }
    return {
      typeI: nullP.length ? nullHits / nullP.length : NaN,
      calls: calls,
      fdp: calls ? falseCalls / calls : 0,
      tpr: nTrue ? truePos / nTrue : NaN,
      nullP: nullP
    };
  }

  /* ------------------------------------------------------------------ */
  /* Drawing                                                             */
  /* ------------------------------------------------------------------ */

  /**
   * Read a CSS custom property of the root element.
   * @param {string} name Property name, e.g. "--teal".
   * @returns {string} Its value.
   */
  function cssVar(name) {
    return getComputedStyle(document.documentElement)
      .getPropertyValue(name).trim();
  }

  /**
   * Size a canvas to its displayed width and the device pixel ratio.
   * @param {HTMLCanvasElement} canvas Canvas with width and height
   *   attributes that give its aspect ratio.
   * @returns {Object} 2D context (scaled to CSS pixels), w and h.
   */
  function fitCanvas(canvas) {
    var ratio = canvas.dataset.aspect ?
      Number(canvas.dataset.aspect) : canvas.height / canvas.width;
    canvas.dataset.aspect = ratio;
    var w = canvas.clientWidth || 400;
    var h = Math.round(w * ratio);
    var dpr = Math.min(global.devicePixelRatio || 1, 2);
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
    canvas.style.height = h + "px";
    var ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx: ctx, w: w, h: h };
  }

  /**
   * Draw axes with ticks and labels.
   * @param {CanvasRenderingContext2D} ctx Context.
   * @param {Object} box Plot box {x, y, w, h}.
   * @param {number[]} xt X tick values in [0, 1] of the box.
   * @param {string[]} xl X tick labels.
   * @param {number[]} yt Y tick values in [0, 1] of the box.
   * @param {string[]} yl Y tick labels.
   * @param {string} xlab X axis label.
   * @param {string} ylab Y axis label.
   */
  function drawAxes(ctx, box, xt, xl, yt, yl, xlab, ylab) {
    var muted = cssVar("--muted");
    var line = cssVar("--line");
    ctx.strokeStyle = line;
    ctx.lineWidth = 1;
    ctx.font = "11px Inter, system-ui, sans-serif";
    ctx.fillStyle = muted;
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    xt.forEach(function (t, i) {
      var x = box.x + t * box.w;
      ctx.beginPath();
      ctx.moveTo(x, box.y);
      ctx.lineTo(x, box.y + box.h);
      ctx.stroke();
      ctx.fillText(xl[i], x, box.y + box.h + 5);
    });
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    yt.forEach(function (t, i) {
      var yy = box.y + box.h - t * box.h;
      ctx.beginPath();
      ctx.moveTo(box.x, yy);
      ctx.lineTo(box.x + box.w, yy);
      ctx.stroke();
      ctx.fillText(yl[i], box.x - 6, yy);
    });
    ctx.textAlign = "center";
    ctx.textBaseline = "alphabetic";
    ctx.fillText(xlab, box.x + box.w / 2, box.y + box.h + 32);
    ctx.save();
    ctx.translate(12, box.y + box.h / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(ylab, 0, 0);
    ctx.restore();
  }

  /**
   * Scatter of the mean level of each group, nulls first.
   * @param {HTMLCanvasElement} canvas Target canvas.
   * @param {Object} res Output of testAll().
   * @param {Uint8Array} truth Truth in kept order.
   */
  function drawScatter(canvas, res, truth) {
    var c = fitCanvas(canvas);
    var ctx = c.ctx;
    ctx.clearRect(0, 0, c.w, c.h);
    var box = { x: 42, y: 8, w: c.w - 54, h: c.h - 50 };
    var ticks = [0, 0.25, 0.5, 0.75, 1];
    var labels = ticks.map(function (t) { return t.toFixed(2); });
    drawAxes(ctx, box, ticks, labels, ticks, labels,
             "mean level, group A", "mean level, group B");
    ctx.strokeStyle = cssVar("--muted");
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(box.x, box.y + box.h);
    ctx.lineTo(box.x + box.w, box.y);
    ctx.stroke();
    ctx.setLineDash([]);
    var colours = [cssVar("--null-dot"), cssVar("--rose")];
    for (var pass = 0; pass < 2; pass++) {
      ctx.fillStyle = colours[pass];
      for (var i = 0; i < truth.length; i++) {
        if (truth[i] === pass) {
          ctx.fillRect(box.x + res.meanA[i] * box.w - 1.3,
                       box.y + box.h - res.meanB[i] * box.h - 1.3,
                       2.6, 2.6);
        }
      }
    }
  }

  /**
   * Density histograms of the null p values of each test.
   * @param {HTMLCanvasElement} canvas Target canvas.
   * @param {Object} byTest Metrics per test key.
   */
  function drawHist(canvas, byTest) {
    var c = fitCanvas(canvas);
    var ctx = c.ctx;
    ctx.clearRect(0, 0, c.w, c.h);
    var bins = 20;
    var yMax = 4;
    var box = { x: 42, y: 8, w: c.w - 54, h: c.h - 50 };
    drawAxes(ctx, box, [0, 0.25, 0.5, 0.75, 1],
             ["0", "0.25", "0.5", "0.75", "1"],
             [0, 0.25, 0.5, 0.75, 1], ["0", "1", "2", "3", "≥4"],
             "p value (null CpGs)", "density");
    // Uniform reference.
    ctx.strokeStyle = cssVar("--ink");
    ctx.lineWidth = 1;
    ctx.setLineDash([3, 3]);
    ctx.beginPath();
    ctx.moveTo(box.x, box.y + box.h - box.h / yMax);
    ctx.lineTo(box.x + box.w, box.y + box.h - box.h / yMax);
    ctx.stroke();
    ctx.setLineDash([]);
    TESTS.forEach(function (test) {
      var nullP = byTest[test.key].nullP;
      var counts = new Array(bins).fill(0);
      nullP.forEach(function (p) {
        counts[Math.min(Math.floor(p * bins), bins - 1)]++;
      });
      var colour = cssVar(test.color);
      ctx.strokeStyle = colour;
      ctx.lineWidth = 2;
      ctx.beginPath();
      for (var b = 0; b < bins; b++) {
        var dens = nullP.length ? counts[b] * bins / nullP.length : 0;
        var yy = box.y + box.h - Math.min(dens, yMax) / yMax * box.h;
        var x0 = box.x + b / bins * box.w;
        var x1 = box.x + (b + 1) / bins * box.w;
        if (b === 0) {
          ctx.moveTo(x0, yy);
        } else {
          ctx.lineTo(x0, yy);
        }
        ctx.lineTo(x1, yy);
      }
      ctx.stroke();
    });
    // Legend.
    ctx.font = "11px Inter, system-ui, sans-serif";
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    TESTS.forEach(function (test, i) {
      var lx = box.x + box.w - 132;
      var ly = box.y + 12 + i * 16;
      ctx.fillStyle = cssVar(test.color);
      ctx.fillRect(lx, ly - 2, 14, 4);
      ctx.fillStyle = cssVar("--ink-2");
      ctx.fillText(test.name, lx + 20, ly);
    });
  }

  /* ------------------------------------------------------------------ */
  /* Controller                                                          */
  /* ------------------------------------------------------------------ */

  var REGIME_HINTS = {
    bb: "Beta-binomial: every CpG has its own ρ, log-normal across CpGs.",
    bbconst: "Beta-binomial with the same ρ = 0.034 for every CpG; the ρ slider does not apply.",
    flat: "No biological variation: only PCR duplicates inflate the variance, so the ρ slider does not apply.",
    mix: "Beta-binomial ρ plus PCR duplicates: both sources of extra variance."
  };

  /**
   * Format a share as a percentage.
   * @param {number} x Share in [0, 1].
   * @returns {string} Percentage with no decimals, or a dash.
   */
  function pct(x) {
    return isNaN(x) ? "–" : (100 * x).toFixed(x < 0.1 && x > 0 ? 1 : 0) + "%";
  }

  /**
   * Build the R call that runs the same simulation.
   * @param {Object} par Playground parameters.
   * @returns {string} R code.
   */
  function rCode(par) {
    var args = ['regime = "' + par.regime + '"',
                'profile = "' + par.profile + '"'];
    if (par.regime === "bb" || par.regime === "mix") {
      args.push("log_rho_mean = " + par.logRhoMean.toFixed(2));
    }
    args.push("dmc_share = " + par.dmcShare.toFixed(2));
    args.push("delta_range = c(0.10, " + par.deltaMax.toFixed(2) + ")");
    args.push("n_units = " + par.nUnits);
    var lines = ["library(IsoMethSim)", "dataset <- run_simulation(",
                 "  sim_methyl_counts(" + args.slice(0, 2).join(", ") + ","];
    var rest = args.slice(2);
    for (var i = 0; i < rest.length; i++) {
      lines.push("                    " + rest[i] +
                 (i < rest.length - 1 ? "," : "),"));
    }
    lines.push("  two_group_experiment(" + par.n + ", seed = " + par.seed + ")");
    lines.push(")");
    lines.push("rowData(dataset)  # dmc, mu_a, mu_b, rho: the truth");
    return lines.join("\n");
  }

  /** Start the playground once the DOM is ready. */
  function init() {
    var form = document.getElementById("pg-form");
    if (!form) return;
    var par = Object.assign({}, DEFAULTS);
    var last = null;
    var timer = null;
    var sliders = {
      n: { el: "pg-n", fmt: function (v) { return String(v); } },
      logRhoMean: { el: "pg-rho", fmt: function (v) {
        return v.toFixed(2).replace("-", "−");
      } },
      dmcShare: { el: "pg-dmc", fmt: function (v) {
        return Math.round(v * 100) + "%";
      } },
      deltaMax: { el: "pg-delta", fmt: function (v) { return v.toFixed(2); } },
      nUnits: { el: "pg-units", fmt: function (v) { return String(v); } }
    };

    /** Copy the parameters into the controls. */
    function syncControls() {
      Object.keys(sliders).forEach(function (key) {
        var input = document.getElementById(sliders[key].el);
        input.value = par[key];
        document.getElementById(sliders[key].el + "-out").textContent =
          sliders[key].fmt(par[key]);
      });
      form.querySelectorAll(".seg").forEach(function (seg) {
        var name = seg.dataset.name;
        seg.querySelectorAll("button").forEach(function (b) {
          b.setAttribute("aria-pressed", String(b.dataset.value === par[name]));
        });
      });
      var rhoInput = document.getElementById("pg-rho");
      rhoInput.disabled = !(par.regime === "bb" || par.regime === "mix");
      document.getElementById("pg-regime-hint").textContent =
        REGIME_HINTS[par.regime];
      document.getElementById("pg-seed").textContent = par.seed;
    }

    /** Draw the last results (also after a theme change or resize). */
    function draw() {
      if (!last) return;
      drawScatter(document.getElementById("pg-scatter"), last.res,
                  last.truth);
      drawHist(document.getElementById("pg-hist"), last.byTest);
    }

    /** Simulate, test and render everything. */
    function run() {
      var t0 = performance.now();
      var sim = simulate(par);
      var res = testAll(sim);
      var truth = new Uint8Array(sim.kept.length);
      var nTrue = 0;
      sim.kept.forEach(function (u, i) {
        truth[i] = sim.dmc[u];
        nTrue += sim.dmc[u];
      });
      var byTest = {};
      TESTS.forEach(function (test) {
        byTest[test.key] = metrics(res.p[test.key], truth);
      });
      last = { res: res, truth: truth, byTest: byTest };
      draw();
      var ms = Math.round(performance.now() - t0);
      document.getElementById("pg-kept").textContent =
        sim.kept.length.toLocaleString("en") + " CpGs kept · " +
        nTrue.toLocaleString("en") + " true · " + ms + " ms";
      var body = document.querySelector("#pg-table tbody");
      body.innerHTML = TESTS.map(function (test) {
        var r = byTest[test.key];
        var tI = r.typeI > 0.075 ? "bad" : "ok";
        var fd = r.fdp > 0.075 ? "bad" : "ok";
        return "<tr><td><span class=\"tname\"><i style=\"background:var(" +
          test.color + ")\"></i><span>" + test.name + "<small>" + test.note +
          "</small></span></span></td><td class=\"num " + tI + "\">" +
          pct(r.typeI) + "</td><td class=\"num\">" +
          r.calls.toLocaleString("en") + "</td><td class=\"num " +
          (r.calls ? fd : "") + "\">" + (r.calls ? pct(r.fdp) : "–") +
          "</td><td class=\"num\">" + pct(r.tpr) + "</td></tr>";
      }).join("");
      document.getElementById("pg-summary").innerHTML = summary(byTest, nTrue);
      var code = document.getElementById("pg-code");
      code.textContent = rCode(par);
      if (global.IMSHighlight) global.IMSHighlight(code);
    }

    /**
     * One-sentence reading of the results.
     * @param {Object} byTest Metrics per test.
     * @param {number} nTrue Number of true differential CpGs kept.
     * @returns {string} HTML sentence.
     */
    function summary(byTest, nTrue) {
      var b = byTest.binom;
      var q = byTest.quasi;
      var w = byTest.welch;
      var text;
      if (nTrue === 0) {
        text = "<strong>Null dataset:</strong> every call is false. The " +
          "binomial test makes " + b.calls + ", the quasi-binomial test " +
          q.calls + " and the Welch test " + w.calls + ".";
      } else if (b.fdp > 0.1) {
        text = "<strong>Ignoring biological variation is costly:</strong> " +
          pct(b.fdp) + " of the " + b.calls + " binomial calls are false";
        text += q.calls >= 10 ?
          ", against " + pct(q.fdp) + " for the quasi-binomial F test, " +
          "which estimates the extra variance from the replicates." :
          ". The quasi-binomial F test stays honest but, with " + par.n +
          " replicates per group, it makes only " + q.calls + " calls.";
      } else {
        text = "<strong>Little extra variance here:</strong> all tests are " +
          "close to their nominal error. Raise log ρ or switch to the " +
          "<code>mix</code> regime to see the binomial test break.";
      }
      if (nTrue > 0 && w.calls < 10) {
        text += " The Welch test, which ignores coverage, has almost no " +
          "power here (TPR " + pct(w.tpr) + ").";
      }
      return text;
    }

    /** Re-run shortly after the last change (slider drags). */
    function schedule() {
      clearTimeout(timer);
      timer = setTimeout(run, 90);
    }

    Object.keys(sliders).forEach(function (key) {
      var input = document.getElementById(sliders[key].el);
      input.addEventListener("input", function () {
        par[key] = Number(input.value);
        document.getElementById(sliders[key].el + "-out").textContent =
          sliders[key].fmt(par[key]);
        schedule();
      });
    });
    form.querySelectorAll(".seg button").forEach(function (button) {
      button.addEventListener("click", function () {
        par[button.parentElement.dataset.name] = button.dataset.value;
        syncControls();
        run();
      });
    });
    document.getElementById("pg-run").addEventListener("click", function () {
      par.seed += 1;
      syncControls();
      run();
    });
    document.getElementById("pg-reset").addEventListener("click", function () {
      par = Object.assign({}, DEFAULTS);
      syncControls();
      run();
    });
    global.addEventListener("themechange", draw);
    var resizeTimer = null;
    global.addEventListener("resize", function () {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(draw, 120);
    });

    syncControls();
    // Simulate when the playground first comes into view.
    if ("IntersectionObserver" in global) {
      var seen = false;
      var observer = new IntersectionObserver(function (entries) {
        if (!seen && entries.some(function (e) { return e.isIntersecting; })) {
          seen = true;
          observer.disconnect();
          run();
        }
      }, { rootMargin: "300px" });
      observer.observe(form);
    } else {
      run();
    }
  }

  global.IMSSim = { simulate: simulate, testAll: testAll, metrics: metrics,
                    PROFILES: PROFILES, fitCanvas: fitCanvas, cssVar: cssVar };
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})(window);

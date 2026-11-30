/*
 * site.js
 *
 * Interface of the IsoMethSim website: theme, navigation, tabs, copy
 * buttons, R syntax highlighting, the model explorer, the validation
 * plots and the release notes (from window.SITE_DATA).
 *
 * Version: 1.0
 * Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
 * Date: 2026-11-30
 */
(function (global) {
  "use strict";

  var DATA = global.SITE_DATA || null;
  var SVG_NS = "http://www.w3.org/2000/svg";

  /* ------------------------------------------------------------------ */
  /* Small helpers                                                       */
  /* ------------------------------------------------------------------ */

  /**
   * Escape text for HTML.
   * @param {string} text Raw text.
   * @returns {string} Escaped text.
   */
  function esc(text) {
    return String(text).replace(/[&<>"]/g, function (ch) {
      return { "&": "&amp;", "<": "&lt;", ">": "&gt;", "\"": "&quot;" }[ch];
    });
  }

  /**
   * Convert the inline markdown of NEWS items (code spans, emphasis).
   * @param {string} text Markdown text.
   * @returns {string} HTML.
   */
  function inlineMd(text) {
    return esc(text)
      .replace(/`([^`]+)`/g, "<code>$1</code>")
      .replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>");
  }

  /**
   * Read a CSS custom property of the root element.
   * @param {string} name Property name.
   * @returns {string} Value.
   */
  function cssVar(name) {
    return getComputedStyle(document.documentElement)
      .getPropertyValue(name).trim();
  }

  /**
   * Create an SVG element with attributes.
   * @param {string} tag Tag name.
   * @param {Object} attrs Attributes.
   * @returns {SVGElement} Element.
   */
  function svgEl(tag, attrs) {
    var el = document.createElementNS(SVG_NS, tag);
    Object.keys(attrs || {}).forEach(function (k) {
      el.setAttribute(k, attrs[k]);
    });
    return el;
  }

  /* ------------------------------------------------------------------ */
  /* Theme, header and navigation                                        */
  /* ------------------------------------------------------------------ */

  /** Toggle between light and dark and remember the choice. */
  function setupTheme() {
    var button = document.getElementById("theme-btn");
    if (!button) return;
    button.addEventListener("click", function () {
      var root = document.documentElement;
      var current = root.getAttribute("data-theme") ||
        (global.matchMedia("(prefers-color-scheme: dark)").matches ?
          "dark" : "light");
      var next = current === "dark" ? "light" : "dark";
      root.setAttribute("data-theme", next);
      try {
        localStorage.setItem("ims-theme", next);
      } catch (error) { /* Storage may be blocked. */ }
      global.dispatchEvent(new Event("themechange"));
    });
    global.matchMedia("(prefers-color-scheme: dark)")
      .addEventListener("change", function () {
        global.dispatchEvent(new Event("themechange"));
      });
  }

  /** Sticky header border, mobile menu and active section link. */
  function setupNav() {
    var header = document.querySelector(".site-header");
    var menu = document.getElementById("menu-btn");
    var links = document.getElementById("nav-links");
    global.addEventListener("scroll", function () {
      header.classList.toggle("scrolled", global.scrollY > 8);
    }, { passive: true });
    menu.addEventListener("click", function () {
      var open = links.classList.toggle("open");
      menu.setAttribute("aria-expanded", String(open));
    });
    links.addEventListener("click", function (event) {
      if (event.target.tagName === "A") {
        links.classList.remove("open");
        menu.setAttribute("aria-expanded", "false");
      }
    });
    if (!("IntersectionObserver" in global)) return;
    var anchors = {};
    links.querySelectorAll("a[href^='#']").forEach(function (a) {
      anchors[a.getAttribute("href").slice(1)] = a;
    });
    var observer = new IntersectionObserver(function (entries) {
      entries.forEach(function (entry) {
        var a = anchors[entry.target.id];
        if (a && entry.isIntersecting) {
          Object.keys(anchors).forEach(function (k) {
            anchors[k].classList.remove("active");
          });
          a.classList.add("active");
        }
      });
    }, { rootMargin: "-45% 0px -50% 0px" });
    Object.keys(anchors).forEach(function (id) {
      var section = document.getElementById(id);
      if (section) observer.observe(section);
    });
  }

  /** Fade sections in as they enter the viewport. */
  function setupReveal() {
    var items = document.querySelectorAll(".reveal");
    if (!("IntersectionObserver" in global)) {
      items.forEach(function (el) { el.classList.add("in"); });
      return;
    }
    var observer = new IntersectionObserver(function (entries) {
      entries.forEach(function (entry) {
        if (entry.isIntersecting) {
          entry.target.classList.add("in");
          observer.unobserve(entry.target);
        }
      });
    }, { rootMargin: "0px 0px -8% 0px" });
    items.forEach(function (el) { observer.observe(el); });
  }

  /**
   * Make a set of tab buttons switch their panels, with arrow keys.
   * @param {Element} list Element with role="tablist".
   * @param {Function} [onSelect] Called with the selected tab.
   */
  function setupTabs(list, onSelect) {
    var tabs = Array.prototype.slice.call(list.querySelectorAll("[role=tab]"));
    /**
     * Select one tab.
     * @param {Element} tab Tab to select.
     */
    function select(tab) {
      tabs.forEach(function (t) {
        var on = t === tab;
        t.setAttribute("aria-selected", String(on));
        t.tabIndex = on ? 0 : -1;
        var panel = document.getElementById(t.getAttribute("aria-controls"));
        if (panel && panel !== document.getElementById("model-panel")) {
          panel.hidden = !on;
        }
      });
      if (onSelect) onSelect(tab);
    }
    tabs.forEach(function (tab, i) {
      tab.tabIndex = tab.getAttribute("aria-selected") === "true" ? 0 : -1;
      tab.addEventListener("click", function () { select(tab); });
      tab.addEventListener("keydown", function (event) {
        var step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[event.key];
        if (step) {
          event.preventDefault();
          var next = tabs[(i + step + tabs.length) % tabs.length];
          next.focus();
          select(next);
        }
      });
    });
  }

  /* ------------------------------------------------------------------ */
  /* Code blocks                                                         */
  /* ------------------------------------------------------------------ */

  var R_KEYWORDS = /^(function|if|else|for|while|return|library|TRUE|FALSE|NULL|NA|Inf|in)$/;

  /**
   * Highlight R code in place (comments, strings, numbers, calls,
   * named arguments).
   * @param {Element} el Code element with plain text.
   */
  function highlightR(el) {
    var src = el.textContent;
    var out = "";
    var re = /(#[^\n]*)|("(?:[^"\\]|\\.)*")|(\b\d+(?:\.\d+)?(?:e-?\d+)?\b)|([A-Za-z_.][A-Za-z0-9_.]*)(\s*\()?|(\s*=(?!=))|([\s\S])/g;
    var match;
    while ((match = re.exec(src)) !== null) {
      if (match[1]) {
        out += "<span class=\"tok-c\">" + esc(match[1]) + "</span>";
      } else if (match[2]) {
        out += "<span class=\"tok-s\">" + esc(match[2]) + "</span>";
      } else if (match[3]) {
        out += "<span class=\"tok-n\">" + match[3] + "</span>";
      } else if (match[4]) {
        var word = match[4];
        if (match[5]) {
          var cls = R_KEYWORDS.test(word) ? "tok-k" : "tok-f";
          out += "<span class=\"" + cls + "\">" + esc(word) + "</span>" +
            esc(match[5]);
        } else if (R_KEYWORDS.test(word)) {
          out += "<span class=\"tok-k\">" + esc(word) + "</span>";
        } else {
          // A name followed by a single "=" is an argument name.
          var after = src.slice(re.lastIndex).match(/^\s*=(?!=)/);
          out += after ? "<span class=\"tok-a\">" + esc(word) + "</span>" :
            esc(word);
        }
      } else {
        out += esc(match[6] || match[7]);
      }
    }
    el.innerHTML = out;
  }

  /** Copy buttons: data-copy, or the code block they belong to. */
  function setupCopy() {
    document.addEventListener("click", function (event) {
      var button = event.target.closest(".copy-btn");
      if (!button) return;
      var text = button.dataset.copy;
      if (!text) {
        var code = button.closest(".code").querySelector("code");
        text = code.textContent;
      }
      var done = function () {
        button.textContent = "Copied";
        button.classList.add("done");
        setTimeout(function () {
          button.textContent = "Copy";
          button.classList.remove("done");
        }, 1600);
      };
      if (navigator.clipboard && global.isSecureContext) {
        navigator.clipboard.writeText(text).then(done, function () {});
      } else {
        var area = document.createElement("textarea");
        area.value = text;
        document.body.appendChild(area);
        area.select();
        try {
          document.execCommand("copy");
          done();
        } catch (error) { /* Copy not allowed. */ }
        area.remove();
      }
    });
  }

  /* ------------------------------------------------------------------ */
  /* Model explorer                                                      */
  /* ------------------------------------------------------------------ */

  var MODEL_STEPS = [
    {
      title: "Depth",
      html: "<p>Every unit has a typical depth, every sample a library " +
        "factor and every unit and sample a local noise term. For " +
        "isoforms the trials are the reads of the gene; for CpGs, the " +
        "reads that cover it, optionally inflated by PCR duplicates that " +
        "carry no new information.</p>" +
        "<div class=\"formula\">m<sub>us</sub> ~ Poisson(level<sub>u</sub> · " +
        "library<sub>s</sub> · noise<sub>us</sub>)</div>" +
        "<p>The three coverage profiles of the methylation simulator differ " +
        "mainly in their spread across CpGs: RRBS is skewed, WGBS narrow, " +
        "long reads in between with a per-sample call error.</p>",
      viz: "<canvas id=\"mv-depth\" width=\"420\" height=\"260\" role=\"img\" aria-label=\"Distribution of the coverage per CpG and sample for the RRBS, WGBS and long-read profiles.\"></canvas>"
    },
    {
      title: "Biological variation",
      html: "<p>Samples of one group do not share one proportion: each " +
        "draws its own around the group mean. The intra-class correlation " +
        "ρ sets how far, and it is what a test must estimate from the " +
        "replicates. It can be constant, log-normal across units or fitted " +
        "to a real dataset. Isoforms of a gene draw a Dirichlet instead of " +
        "a beta.</p>" +
        "<div class=\"formula\">p<sub>us</sub> ~ Beta(μ(1−ρ)/ρ, (1−μ)(1−ρ)/ρ) · " +
        "y<sub>us</sub> ~ Binomial(m<sub>us</sub>, p<sub>us</sub>)</div>" +
        "<div class=\"formula\">Var(y/m) = μ(1−μ) [ρ + (1−ρ)/m]</div>" +
        "<p id=\"mv-rho-note\"></p>",
      viz: "<canvas id=\"mv-beta\" width=\"420\" height=\"260\" role=\"img\" aria-label=\"Beta density of the sample proportions for the chosen rho, with eight simulated samples.\"></canvas>" +
        "<div class=\"viz-ctrl\"><label for=\"mv-rho\">ρ</label>" +
        "<input type=\"range\" id=\"mv-rho\" min=\"-3\" max=\"-0.3\" step=\"0.01\" value=\"-1.47\">" +
        "<output id=\"mv-rho-out\">0.034</output></div>"
    },
    {
      title: "Design",
      html: "<p>Design effects act on the logit of every unit. Two groups " +
        "need nothing more; a paired design adds a donor effect shared by " +
        "the conditions of a donor, a block design a block effect and an " +
        "optional depth factor, and a time course a linear and quadratic " +
        "trend over scaled time.</p>" +
        "<div class=\"formula\">logit μ<sub>us</sub> = logit μ<sub>u,g(s)</sub> + " +
        "d<sub>donor(s)</sub> + b<sub>block(s)</sub> + β<sub>1</sub>t<sub>s</sub> + " +
        "β<sub>2</sub>t<sub>s</sub><sup>2</sup></div>" +
        "<p>On the right, a paired design: donors start at different " +
        "levels, and the condition effect is the same within each donor. " +
        "A test that ignores the pairing sees the donor spread as noise. " +
        "<a href=\"#designs\">All designs</a>.</p>",
      viz: "<svg id=\"mv-paired\" viewBox=\"0 0 420 260\" role=\"img\" aria-label=\"Paired design: five donors, each with a level in condition A and a higher level in condition B.\"></svg>"
    },
    {
      title: "Signal and truth",
      html: "<p>The simulator decides which units change before drawing " +
        "any count, and returns that decision with the data. Isoform usage " +
        "changes by swapping the two main isoforms of a gene or by shifting " +
        "the odds of one; CpG levels shift towards the centre by Δ ~ " +
        "U(0.1, 0.3); time courses store their slope and curve.</p>" +
        "<p>Null units can still carry individual-level heterogeneity or " +
        "quantification ambiguity, so a benchmark can ask which method is " +
        "fooled by them. The truth lands in <code>rowData()</code>, the " +
        "design in <code>colData()</code>, and the seed and parameters in " +
        "<code>metadata()</code>.</p>",
      viz: "<div class=\"table-scroll\"><table class=\"recovery\" id=\"mv-truth\"></table></div>" +
        "<p style=\"font-size:.8rem;color:var(--muted);margin:8px 0 0\">First CpGs of a simulated dataset (browser port).</p>"
    }
  ];

  /**
   * Draw the depth distributions of the three coverage profiles.
   * @param {HTMLCanvasElement} canvas Target.
   */
  function drawDepth(canvas) {
    var fit = global.IMSSim.fitCanvas(canvas);
    var ctx = fit.ctx;
    var box = { x: 40, y: 10, w: fit.w - 52, h: fit.h - 52 };
    var profiles = [["rrbs", "RRBS", "--amber-2"], ["wgbs", "WGBS", "--violet"],
                    ["lr", "long reads", "--teal"]];
    var rng = new global.IMSStats.Rng(11);
    var bins = 40;
    var logMax = Math.log10(400);
    var curves = profiles.map(function (pr) {
      var p = global.IMSSim.PROFILES[pr[0]];
      var shape = 1 / (p.cv * p.cv);
      var counts = new Array(bins).fill(0);
      var n = 12000;
      for (var i = 0; i < n; i++) {
        var lib = Math.exp(Math.log(p.lib[0]) + rng.uniform() *
          (Math.log(p.lib[1]) - Math.log(p.lib[0])));
        var depth = p.median * Math.exp(p.logSd * rng.normal()) *
          rng.gamma(shape) / shape * lib;
        var b = Math.floor(Math.log10(Math.max(depth, 1)) / logMax * bins);
        counts[Math.min(Math.max(b, 0), bins - 1)]++;
      }
      return counts.map(function (c) { return c / n; });
    });
    var yMax = Math.max.apply(null, curves.map(function (c) {
      return Math.max.apply(null, c);
    }));
    ctx.clearRect(0, 0, fit.w, fit.h);
    ctx.font = "11px Inter, system-ui, sans-serif";
    ctx.fillStyle = cssVar("--muted");
    ctx.strokeStyle = cssVar("--line");
    ctx.textAlign = "center";
    [1, 10, 100].forEach(function (v) {
      var x = box.x + Math.log10(v) / logMax * box.w;
      ctx.beginPath();
      ctx.moveTo(x, box.y);
      ctx.lineTo(x, box.y + box.h);
      ctx.stroke();
      ctx.fillText(String(v), x, box.y + box.h + 15);
    });
    ctx.fillText("expected coverage per CpG and sample (log scale)",
                 box.x + box.w / 2, box.y + box.h + 34);
    curves.forEach(function (curve, k) {
      ctx.strokeStyle = cssVar(profiles[k][2]);
      ctx.fillStyle = ctx.strokeStyle;
      ctx.lineWidth = 2.2;
      ctx.beginPath();
      curve.forEach(function (v, b) {
        var x = box.x + (b + 0.5) / bins * box.w;
        var y = box.y + box.h - v / yMax * box.h * 0.95;
        if (b === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      });
      ctx.stroke();
      ctx.textAlign = "left";
      ctx.font = "600 11px Inter, system-ui, sans-serif";
      ctx.fillText(profiles[k][1], box.x + 6, box.y + 12 + k * 16);
    });
  }

  /**
   * Draw the beta density for the chosen rho and eight samples.
   * @param {HTMLCanvasElement} canvas Target.
   * @param {number} rho Intra-class correlation.
   */
  function drawBeta(canvas, rho) {
    var fit = global.IMSSim.fitCanvas(canvas);
    var ctx = fit.ctx;
    var mu = 0.3;
    var a = mu * (1 - rho) / rho;
    var b = (1 - mu) * (1 - rho) / rho;
    var lg = global.IMSStats.lgamma;
    var norm = lg(a + b) - lg(a) - lg(b);
    var box = { x: 16, y: 10, w: fit.w - 32, h: fit.h - 80 };
    var pts = [];
    var yMax = 0;
    for (var i = 1; i < 200; i++) {
      var x = i / 200;
      var d = Math.exp(norm + (a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x));
      pts.push([x, d]);
      yMax = Math.max(yMax, d);
    }
    yMax = Math.min(yMax, 40);
    ctx.clearRect(0, 0, fit.w, fit.h);
    var teal = cssVar("--teal");
    ctx.fillStyle = cssVar("--teal-soft");
    ctx.strokeStyle = teal;
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(box.x, box.y + box.h);
    pts.forEach(function (p) {
      ctx.lineTo(box.x + p[0] * box.w,
                 box.y + box.h - Math.min(p[1], yMax) / yMax * box.h);
    });
    ctx.lineTo(box.x + box.w, box.y + box.h);
    ctx.fill();
    ctx.stroke();
    ctx.strokeStyle = cssVar("--muted");
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(box.x, box.y + box.h);
    ctx.lineTo(box.x + box.w, box.y + box.h);
    ctx.stroke();
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(box.x + mu * box.w, box.y);
    ctx.lineTo(box.x + mu * box.w, box.y + box.h);
    ctx.stroke();
    ctx.setLineDash([]);
    ctx.font = "11px Inter, system-ui, sans-serif";
    ctx.fillStyle = cssVar("--muted");
    ctx.textAlign = "center";
    ["0", "0.25", "0.5", "0.75", "1"].forEach(function (lab, k) {
      ctx.fillText(lab, box.x + k / 4 * box.w, box.y + box.h + 14);
    });
    ctx.fillText("μ = 0.3", box.x + mu * box.w + 26, box.y + 10);
    // Eight samples with 30 reads each.
    var rng = new global.IMSStats.Rng(5);
    var stripY = box.y + box.h + 42;
    ctx.textAlign = "left";
    ctx.fillText("8 samples, m = 30 reads:", box.x, stripY - 14);
    ctx.fillStyle = cssVar("--rose");
    for (var s = 0; s < 8; s++) {
      var p = rng.beta(a, b);
      var y = rng.binomial(30, p);
      ctx.beginPath();
      ctx.arc(box.x + y / 30 * box.w, stripY + 6, 5, 0, 2 * Math.PI);
      ctx.fill();
    }
    var sd = Math.sqrt(mu * (1 - mu) * (rho + (1 - rho) / 30));
    var bin = Math.sqrt(mu * (1 - mu) / 30);
    var note = document.getElementById("mv-rho-note");
    if (note) {
      note.innerHTML = "With 30 reads, the sd of a sample level is <strong>" +
        sd.toFixed(3) + "</strong>, against " + bin.toFixed(3) +
        " if the reads were binomial: " + (sd / bin).toFixed(1) +
        "× wider. The DSS prior used by default has a median ρ of 0.034.";
    }
  }

  /** Draw the paired-design sketch. */
  function drawPaired() {
    var svg = document.getElementById("mv-paired");
    if (!svg) return;
    svg.innerHTML = "";
    var donors = [-0.9, -0.35, 0.05, 0.5, 1.0];
    var effect = 0.9;
    var y = function (v) { return 220 - (v + 1.6) / 3.8 * 190; };
    svg.appendChild(svgEl("line", { x1: 110, y1: 18, x2: 110, y2: 226, class: "st-muted", "stroke-dasharray": "3 3" }));
    svg.appendChild(svgEl("line", { x1: 310, y1: 18, x2: 310, y2: 226, class: "st-muted", "stroke-dasharray": "3 3" }));
    [["condition A", 110], ["condition B", 310]].forEach(function (t) {
      var text = svgEl("text", { x: t[1], y: 248, class: "svg-text-b", "text-anchor": "middle" });
      text.textContent = t[0];
      svg.appendChild(text);
    });
    var label = svgEl("text", { x: 14, y: 16, class: "svg-text" });
    label.textContent = "logit level";
    svg.appendChild(label);
    donors.forEach(function (d, i) {
      svg.appendChild(svgEl("line", { x1: 110, y1: y(d), x2: 310, y2: y(d + effect), class: "st-muted", "stroke-width": 1.6, opacity: 0.7 }));
      svg.appendChild(svgEl("circle", { cx: 110, cy: y(d), r: 7, class: "s-teal" }));
      svg.appendChild(svgEl("circle", { cx: 310, cy: y(d + effect), r: 7, class: "s-rose" }));
      var t = svgEl("text", { x: 96, y: y(d) + 4, class: "svg-text", "text-anchor": "end" });
      t.textContent = "donor " + (i + 1);
      svg.appendChild(t);
    });
  }

  /** Fill the truth table with simulated CpGs. */
  function fillTruth() {
    var table = document.getElementById("mv-truth");
    if (!table || !global.IMSSim) return;
    var sim = global.IMSSim.simulate({
      n: 3, regime: "bb", profile: "lr", logRhoMean: -3.39, logRhoSd: 1.08,
      dmcShare: 0.3, deltaMax: 0.3, nUnits: 40, minCoverage: 5, seed: 8
    });
    var rows = sim.kept.slice(0, 7);
    var head = "<thead><tr><th></th><th>dmc</th><th>mu_a</th><th>mu_b</th><th>rho</th></tr></thead>";
    var body = rows.map(function (u, i) {
      var cls = sim.dmc[u] ? " style=\"color:var(--rose);font-weight:700\"" : "";
      return "<tr><td style=\"font-family:var(--font-mono);font-size:.8rem;color:var(--muted)\">cpg" +
        (i + 1) + "</td><td class=\"num\"" + cls + ">" +
        (sim.dmc[u] ? "TRUE" : "FALSE") + "</td><td class=\"num\">" +
        sim.muA[u].toFixed(3) + "</td><td class=\"num\"" + cls + ">" +
        sim.muB[u].toFixed(3) + "</td><td class=\"num\">" +
        sim.rho[u].toFixed(3) + "</td></tr>";
    }).join("");
    table.innerHTML = head + "<tbody>" + body + "</tbody>";
  }

  /** Model explorer: one panel per layer. */
  function setupModel() {
    var panel = document.getElementById("model-panel");
    var list = document.querySelector(".model-steps");
    if (!panel || !list) return;
    var current = 0;

    /**
     * Render the panel of one layer.
     * @param {number} step Layer index.
     */
    function show(step) {
      current = step;
      var s = MODEL_STEPS[step];
      panel.setAttribute("aria-labelledby", "ms-" + step);
      panel.innerHTML = "<div class=\"panel-grid\"><div><h3>" + s.title +
        "</h3>" + s.html + "</div><div class=\"viz\">" + s.viz +
        "</div></div>";
      redraw();
      var slider = document.getElementById("mv-rho");
      if (slider) {
        slider.addEventListener("input", function () {
          var rho = Math.pow(10, Number(slider.value));
          document.getElementById("mv-rho-out").textContent = rho.toFixed(3);
          drawBeta(document.getElementById("mv-beta"), rho);
        });
      }
    }

    /** Redraw the visual of the current layer. */
    function redraw() {
      if (!global.IMSSim) return;
      if (current === 0) {
        drawDepth(document.getElementById("mv-depth"));
      } else if (current === 1) {
        var slider = document.getElementById("mv-rho");
        drawBeta(document.getElementById("mv-beta"),
                 Math.pow(10, Number(slider.value)));
      } else if (current === 2) {
        drawPaired();
      } else {
        fillTruth();
      }
    }

    setupTabs(list, function (tab) { show(Number(tab.dataset.step)); });
    show(0);
    global.addEventListener("themechange", redraw);
    var timer = null;
    global.addEventListener("resize", function () {
      clearTimeout(timer);
      timer = setTimeout(redraw, 150);
    });
  }

  /* ------------------------------------------------------------------ */
  /* Validation                                                          */
  /* ------------------------------------------------------------------ */

  /** How the scenario names of each table read. */
  var SCENARIO_KEYS = {
    usage: "replicates · dispersion · ambiguity",
    apa: "replicates · artefact rate · APA",
    pseudobulk: "donors per group",
    methyl: "replicates · regime · profile",
    paired: "donors · conditions · ρ"
  };

  var tooltip = null;

  /**
   * Show the tooltip next to the pointer.
   * @param {MouseEvent} event Pointer event.
   * @param {string} html Content.
   */
  function showTip(event, html) {
    tooltip.innerHTML = html;
    tooltip.classList.add("show");
    var x = Math.min(event.clientX + 14, global.innerWidth - 290);
    tooltip.style.left = x + "px";
    tooltip.style.top = (event.clientY + 14) + "px";
  }

  /** Hide the tooltip. */
  function hideTip() {
    tooltip.classList.remove("show");
  }

  /**
   * Format a number for the tooltip.
   * @param {number} v Value.
   * @returns {string} Formatted value.
   */
  function fmtNum(v) {
    var a = Math.abs(v);
    return a >= 1000 ? v.toLocaleString("en", { maximumFractionDigits: 0 }) :
      (a >= 1 ? v.toFixed(2) : v.toPrecision(3));
  }

  /**
   * Draw the matrix of intervals of one validation table.
   * @param {Object} table Entry of SITE_DATA.validation.
   */
  function drawForest(table) {
    var host = document.getElementById("forest-plot");
    var scenarios = [];
    var stats = [];
    var cell = {};
    table.rows.forEach(function (r) {
      if (scenarios.indexOf(r.scenario) < 0) scenarios.push(r.scenario);
      if (stats.indexOf(r.statistic) < 0) stats.push(r.statistic);
      cell[r.scenario + "|" + r.statistic] = r;
    });
    // Shared symmetric axis, clipped so one wide interval does not
    // flatten the others.
    var lim = 0;
    table.rows.forEach(function (r) {
      lim = Math.max(lim, Math.abs(r.lo), Math.abs(r.hi));
    });
    lim = Math.min(Math.max(lim, 0.02), 0.25);
    var labelW = 230;
    var colW = 170;
    var rowH = 20;
    var headH = 46;
    var width = labelW + scenarios.length * colW + 10;
    var height = headH + stats.length * rowH + 30;
    var svg = svgEl("svg", { viewBox: "0 0 " + width + " " + height,
                             role: "img",
                             "aria-label": "Relative difference between the R port and the Python generator for every statistic and scenario of the " + table.label + " table." });
    svg.style.minWidth = Math.min(width, 640) + "px";
    var teal = cssVar("--teal");
    var rose = cssVar("--rose");
    var muted = cssVar("--muted");
    var line = cssVar("--line");
    var keyText = svgEl("text", { x: 0, y: 14, class: "row-label" });
    keyText.textContent = "scenario: " + (SCENARIO_KEYS[table.key] || "");
    svg.appendChild(keyText);
    scenarios.forEach(function (sc, j) {
      var cx = labelW + j * colW + colW / 2;
      var t = svgEl("text", { x: cx, y: 36, class: "scen-label", "text-anchor": "middle" });
      t.textContent = sc.replace(/_/g, " · ");
      svg.appendChild(t);
      svg.appendChild(svgEl("line", { x1: cx, y1: headH - 4, x2: cx, y2: headH + stats.length * rowH, stroke: muted, "stroke-dasharray": "3 3", opacity: 0.6 }));
      [[-lim, "start"], [0, "middle"], [lim, "end"]].forEach(function (tick) {
        var half = colW / 2 - 14;
        var tx = svgEl("text", { x: cx + tick[0] / lim * half, y: height - 8, class: "row-label", "text-anchor": tick[1] });
        tx.textContent = tick[0] === 0 ? "0" : (tick[0] > 0 ? "+" : "−") +
          Math.round(Math.abs(tick[0]) * 100) + "%";
        svg.appendChild(tx);
      });
    });
    stats.forEach(function (st, i) {
      var y = headH + i * rowH + rowH / 2;
      if (i % 2 === 0) {
        svg.appendChild(svgEl("rect", { x: 0, y: y - rowH / 2, width: width, height: rowH, fill: line, opacity: 0.35 }));
      }
      var lab = svgEl("text", { x: labelW - 10, y: y + 4, class: "row-label", "text-anchor": "end" });
      lab.textContent = st.length > 32 ? st.slice(0, 31) + "…" : st;
      svg.appendChild(lab);
      scenarios.forEach(function (sc, j) {
        var r = cell[sc + "|" + st];
        if (!r) return;
        var cx = labelW + j * colW + colW / 2;
        var half = colW / 2 - 14;
        var pos = function (v) {
          return cx + Math.max(-1, Math.min(1, v / lim)) * half;
        };
        var colour = r.pass ? teal : rose;
        svg.appendChild(svgEl("line", { x1: pos(r.lo), y1: y, x2: pos(r.hi), y2: y, stroke: colour, "stroke-width": 2.4, "stroke-linecap": "round" }));
        if (Math.abs(r.hi) > lim || Math.abs(r.lo) > lim) {
          var edge = r.hi > lim ? 1 : -1;
          var ex = cx + edge * (half + 6);
          svg.appendChild(svgEl("path", { d: "M" + (ex - edge * 5) + " " + (y - 4) + " L" + ex + " " + y + " L" + (ex - edge * 5) + " " + (y + 4) + "z", fill: colour }));
        }
        svg.appendChild(svgEl("circle", { cx: pos(r.rel), cy: y, r: 3.6, fill: colour }));
        var hit = svgEl("rect", { x: labelW + j * colW, y: y - rowH / 2, width: colW, height: rowH, fill: "transparent", class: "row-hit" });
        hit.addEventListener("mousemove", function (event) {
          showTip(event, "<strong>" + esc(st) + "</strong><br>" + esc(sc) +
            "<br>Python " + fmtNum(r.py) + " · R " + fmtNum(r.r) +
            "<br>difference " + (r.rel * 100).toFixed(2) + "% [" +
            (r.lo * 100).toFixed(2) + ", " + (r.hi * 100).toFixed(2) + "]" +
            "<br>" + (r.pass ? "interval contains 0" : "interval misses 0"));
        });
        hit.addEventListener("mouseleave", hideTip);
        svg.appendChild(hit);
      });
    });
    host.innerHTML = "";
    var wrap = document.createElement("div");
    wrap.className = "table-scroll";
    wrap.appendChild(svg);
    host.appendChild(wrap);
  }

  /** Validation tabs, totals and recovery table. */
  function setupValidation() {
    tooltip = document.getElementById("tooltip");
    if (!DATA || !DATA.validation) return;
    var tabs = document.getElementById("forest-tabs");
    var total = 0;
    var passed = 0;
    DATA.validation.forEach(function (t, i) {
      var p = t.rows.filter(function (r) { return r.pass; }).length;
      total += t.rows.length;
      passed += p;
      var b = document.createElement("button");
      b.className = "tab";
      b.setAttribute("role", "tab");
      b.setAttribute("aria-selected", String(i === 0));
      b.setAttribute("aria-controls", "forest-plot");
      b.dataset.index = i;
      b.innerHTML = esc(t.label) + " <span class=\"badge\">" + p + "/" +
        t.rows.length + "</span>";
      tabs.appendChild(b);
    });
    var text = passed + "/" + total;
    document.getElementById("val-total").textContent = text;
    document.getElementById("stat-pass").textContent = text;
    var current = 0;
    setupTabs(tabs, function (tab) {
      current = Number(tab.dataset.index);
      drawForest(DATA.validation[current]);
    });
    drawForest(DATA.validation[0]);
    global.addEventListener("themechange", function () {
      drawForest(DATA.validation[current]);
    });

    var rec = document.getElementById("recovery");
    var names = {
      "slope.reg_slope": "slope β₁", "curve.reg_slope": "curve β₂",
      "group.reg_slope": "group", "b2.reg_slope": "block 2",
      "b3.reg_slope": "block 3", "slope.cor": "slope β₁, correlation",
      "curve.cor": "curve β₂ (correlation)"
    };
    var rows = DATA.recovery.filter(function (r) {
      return r.statistic.indexOf(".reg_slope") > 0 || r.statistic === "slope.cor";
    });
    rec.innerHTML = "<thead><tr><th>Simulation</th><th>Coefficient</th><th class=\"num\">Fitted ~ true</th></tr></thead><tbody>" +
      rows.map(function (r) {
        var isCor = r.statistic.indexOf(".cor") > 0;
        var w = Math.round(Math.max(0, Math.min(1, r.mean)) * 48);
        return "<tr><td>" + (r.sim === "usage" ? "Usage" : "Methylation") +
          ", " + (r.check.indexOf("time") === 0 ? "time course" : "blocks") +
          "</td><td>" + esc(names[r.statistic] || r.statistic) +
          "</td><td class=\"num\">" + (isCor ? "r = " : "") +
          r.mean.toFixed(3) + "<span class=\"bar-mini\" style=\"width:" + w +
          "px\"></span></td></tr>";
      }).join("") + "</tbody>";
  }

  /* ------------------------------------------------------------------ */
  /* Release notes, version, misc                                        */
  /* ------------------------------------------------------------------ */

  /** Timeline of releases from NEWS.md. */
  function setupNews() {
    var host = document.getElementById("timeline");
    if (!host || !DATA || !DATA.news) return;
    host.innerHTML = DATA.news.map(function (rel, i) {
      return "<div class=\"release\"><details class=\"card\"" +
        (i === 0 ? " open" : "") + "><summary><h3>IsoMethSim " +
        esc(rel.version) + "</h3>" + (i === 0 ? "<span class=\"badge\">latest</span>" : "") +
        "<span class=\"count\">" + rel.items.length + " change" +
        (rel.items.length === 1 ? "" : "s") + "</span>" +
        "<svg class=\"chev\" width=\"18\" height=\"18\" viewBox=\"0 0 24 24\" fill=\"none\" stroke=\"currentColor\" stroke-width=\"2\" aria-hidden=\"true\"><path d=\"M6 9l6 6 6-6\"/></svg>" +
        "</summary><ul>" + rel.items.map(function (item) {
          return "<li>" + inlineMd(item) + "</li>";
        }).join("") + "</ul></details></div>";
    }).join("");
  }

  /** Version strings, BibTeX version and build date. */
  function setupVersion() {
    if (!DATA) return;
    document.querySelectorAll("[data-version]").forEach(function (el) {
      el.textContent = DATA.version;
    });
    var bib = document.getElementById("bibtex");
    if (bib) {
      bib.textContent = bib.textContent.replace("version = {0.99}",
                                                "version = {" + DATA.version + "}");
    }
    var built = document.getElementById("built");
    if (built) built.textContent = "site built " + DATA.built;
  }

  /** Cells of the SummarizedExperiment diagram. */
  function drawSeCells() {
    var g = document.getElementById("se-cells");
    if (!g) return;
    var rng = new global.IMSStats.Rng(4);
    for (var r = 0; r < 7; r++) {
      for (var c = 0; c < 6; c++) {
        var level = r === 4 ? (c < 3 ? 0.15 : 0.7) : 0.15 + 0.7 * rng.uniform();
        g.appendChild(svgEl("rect", {
          x: 162 + c * 32, y: 140 + r * 18, width: 28, height: 14, rx: 3,
          class: "s-teal", opacity: (0.15 + 0.8 * level).toFixed(2)
        }));
      }
    }
  }

  /** Start everything. */
  function init() {
    setupTheme();
    setupNav();
    setupReveal();
    setupCopy();
    document.querySelectorAll("code.lang-r").forEach(highlightR);
    var simTabs = document.querySelector("#simulators [role=tablist]");
    if (simTabs) setupTabs(simTabs);
    setupModel();
    setupValidation();
    setupNews();
    setupVersion();
    drawSeCells();
  }

  global.IMSHighlight = highlightR;
  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})(window);

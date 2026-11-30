/*
 * stats.js
 *
 * Seeded random number generation and the distribution functions used
 * by the playground of the IsoMethSim website: uniform, normal, gamma,
 * beta, Poisson and binomial draws, the regularised incomplete beta
 * function, and the p values of the t, F and chi-squared tests.
 *
 * Version: 1.0
 * Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
 * Date: 2026-11-30
 */
(function (global) {
  "use strict";

  /** Lanczos coefficients (g = 7, n = 9) for log-gamma. */
  var LANCZOS = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
  ];

  /**
   * Log of the gamma function.
   * @param {number} x Positive argument.
   * @returns {number} log Gamma(x).
   */
  function lgamma(x) {
    var result;
    if (x < 0.5) {
      // Reflection formula keeps the series accurate near zero.
      result = Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) -
        lgamma(1 - x);
    } else {
      var z = x - 1;
      var sum = LANCZOS[0];
      var t = z + 7.5;
      for (var i = 1; i < 9; i++) {
        sum += LANCZOS[i] / (z + i);
      }
      result = 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) -
        t + Math.log(sum);
    }
    return result;
  }

  /**
   * Continued fraction of the incomplete beta function (Lentz).
   * @param {number} a First shape.
   * @param {number} b Second shape.
   * @param {number} x Point in (0, 1).
   * @returns {number} Value of the continued fraction.
   */
  function betacf(a, b, x) {
    var tiny = 1e-300;
    var qab = a + b;
    var qap = a + 1;
    var qam = a - 1;
    var c = 1;
    var d = 1 - qab * x / qap;
    if (Math.abs(d) < tiny) d = tiny;
    d = 1 / d;
    var h = d;
    var converged = false;
    for (var m = 1; m <= 300 && !converged; m++) {
      var m2 = 2 * m;
      var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < tiny) d = tiny;
      c = 1 + aa / c;
      if (Math.abs(c) < tiny) c = tiny;
      d = 1 / d;
      h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < tiny) d = tiny;
      c = 1 + aa / c;
      if (Math.abs(c) < tiny) c = tiny;
      d = 1 / d;
      var step = d * c;
      h *= step;
      converged = Math.abs(step - 1) < 3e-14;
    }
    return h;
  }

  /**
   * Regularised incomplete beta function I_x(a, b).
   * @param {number} x Point in [0, 1].
   * @param {number} a First shape.
   * @param {number} b Second shape.
   * @returns {number} I_x(a, b).
   */
  function ibeta(x, a, b) {
    var result;
    if (x <= 0) {
      result = 0;
    } else if (x >= 1) {
      result = 1;
    } else {
      var front = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) +
        a * Math.log(x) + b * Math.log(1 - x));
      // Use the expansion that converges fastest on each side.
      result = x < (a + 1) / (a + b + 2) ?
        front * betacf(a, b, x) / a :
        1 - front * betacf(b, a, 1 - x) / b;
    }
    return result;
  }

  /**
   * Two-sided p value of a Student t statistic.
   * @param {number} t Statistic.
   * @param {number} df Degrees of freedom.
   * @returns {number} P(|T| > |t|).
   */
  function pT2(t, df) {
    return ibeta(df / (df + t * t), df / 2, 0.5);
  }

  /**
   * Upper-tail p value of an F statistic.
   * @param {number} f Statistic (>= 0).
   * @param {number} d1 Numerator degrees of freedom.
   * @param {number} d2 Denominator degrees of freedom.
   * @returns {number} P(F > f).
   */
  function pF(f, d1, d2) {
    return f <= 0 ? 1 : ibeta(d2 / (d2 + d1 * f), d2 / 2, d1 / 2);
  }

  /**
   * Upper-tail p value of a chi-squared statistic with one degree of
   * freedom, as erfc(sqrt(x / 2)) (Numerical Recipes erfc, rel. error
   * below 1.2e-7).
   * @param {number} x Statistic (>= 0).
   * @returns {number} P(X > x).
   */
  function pChisq1(x) {
    var z = Math.sqrt(Math.max(x, 0) / 2);
    var t = 1 / (1 + 0.5 * z);
    var poly = -z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 +
      t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 +
      t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 +
      t * 0.17087277))))))));
    return t * Math.exp(poly);
  }

  /**
   * Benjamini-Hochberg adjusted p values.
   * @param {Float64Array|number[]} p Raw p values.
   * @returns {Float64Array} Adjusted p values in the input order.
   */
  function bh(p) {
    var n = p.length;
    var order = Array.from({ length: n }, function (_, i) { return i; });
    order.sort(function (i, j) { return p[j] - p[i]; });
    var adjusted = new Float64Array(n);
    var running = 1;
    for (var r = 0; r < n; r++) {
      var i = order[r];
      running = Math.min(running, p[i] * n / (n - r));
      adjusted[i] = running;
    }
    return adjusted;
  }

  /**
   * Seeded generator (mulberry32) with the draws the simulator needs.
   * @param {number} seed Integer seed.
   * @constructor
   */
  function Rng(seed) {
    this.state = seed >>> 0;
    this.spare = null;
  }

  /** @returns {number} Uniform draw in (0, 1). */
  Rng.prototype.uniform = function () {
    this.state = (this.state + 0x6D2B79F5) >>> 0;
    var t = this.state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return (((t ^ (t >>> 14)) >>> 0) + 0.5) / 4294967296;
  };

  /** @returns {number} Standard normal draw (Box-Muller). */
  Rng.prototype.normal = function () {
    var result;
    if (this.spare !== null) {
      result = this.spare;
      this.spare = null;
    } else {
      var r = Math.sqrt(-2 * Math.log(this.uniform()));
      var theta = 2 * Math.PI * this.uniform();
      this.spare = r * Math.sin(theta);
      result = r * Math.cos(theta);
    }
    return result;
  };

  /**
   * Gamma draw with unit rate (Marsaglia and Tsang).
   * @param {number} shape Shape (> 0).
   * @returns {number} Draw.
   */
  Rng.prototype.gamma = function (shape) {
    var result = NaN;
    if (shape < 1) {
      result = this.gamma(shape + 1) * Math.pow(this.uniform(), 1 / shape);
    } else {
      var d = shape - 1 / 3;
      var c = 1 / Math.sqrt(9 * d);
      while (isNaN(result)) {
        var x = this.normal();
        var v = Math.pow(1 + c * x, 3);
        if (v > 0) {
          var u = this.uniform();
          if (u < 1 - 0.0331 * x * x * x * x ||
              Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) {
            result = d * v;
          }
        }
      }
    }
    return result;
  };

  /**
   * Beta draw as a ratio of gamma draws.
   * @param {number} a First shape.
   * @param {number} b Second shape.
   * @returns {number} Draw in (0, 1).
   */
  Rng.prototype.beta = function (a, b) {
    var x = this.gamma(a);
    var y = this.gamma(b);
    return x / (x + y);
  };

  /**
   * Poisson draw: multiplication method below 10, PTRS (Hormann 1993)
   * above.
   * @param {number} lambda Mean (>= 0).
   * @returns {number} Draw.
   */
  Rng.prototype.poisson = function (lambda) {
    var result = -1;
    if (lambda <= 0) {
      result = 0;
    } else if (lambda < 10) {
      var limit = Math.exp(-lambda);
      var prod = this.uniform();
      var k = 0;
      while (prod > limit) {
        prod *= this.uniform();
        k++;
      }
      result = k;
    } else {
      var slam = Math.sqrt(lambda);
      var loglam = Math.log(lambda);
      var b = 0.931 + 2.53 * slam;
      var a = -0.059 + 0.02483 * b;
      var invalpha = 1.1239 + 1.1328 / (b - 3.4);
      var vr = 0.9277 - 3.6224 / (b - 2);
      while (result < 0) {
        var u = this.uniform() - 0.5;
        var v = this.uniform();
        var us = 0.5 - Math.abs(u);
        var kk = Math.floor((2 * a / us + b) * u + lambda + 0.43);
        if (us >= 0.07 && v <= vr) {
          result = kk;
        } else if (kk >= 0 && !(us < 0.013 && v > us) &&
            Math.log(v * invalpha / (a / (us * us) + b)) <=
            -lambda + kk * loglam - lgamma(kk + 1)) {
          result = kk;
        }
      }
    }
    return result;
  };

  /**
   * Binomial draw: inversion when n p < 10, BTRS (Hormann 1993)
   * otherwise.
   * @param {number} n Trials (integer >= 0).
   * @param {number} p Success probability.
   * @returns {number} Draw.
   */
  Rng.prototype.binomial = function (n, p) {
    var result;
    if (n <= 0 || p <= 0) {
      result = 0;
    } else if (p >= 1) {
      result = n;
    } else if (p > 0.5) {
      result = n - this.binomial(n, 1 - p);
    } else if (n * p < 10) {
      var q = 1 - p;
      var s = p / q;
      var a = (n + 1) * s;
      var r = Math.pow(q, n);
      var u = this.uniform();
      var x = 0;
      while (u > r && x < n) {
        u -= r;
        x++;
        r *= a / x - s;
      }
      result = x;
    } else {
      result = this.btrs(n, p);
    }
    return result;
  };

  /**
   * BTRS binomial sampler for n p >= 10 and p <= 0.5.
   * @param {number} n Trials.
   * @param {number} p Success probability.
   * @returns {number} Draw.
   */
  Rng.prototype.btrs = function (n, p) {
    var spq = Math.sqrt(n * p * (1 - p));
    var b = 1.15 + 2.53 * spq;
    var a = -0.0873 + 0.0248 * b + 0.01 * p;
    var c = n * p + 0.5;
    var vr = 0.92 - 4.2 / b;
    var alpha = (2.83 + 5.1 / b) * spq;
    var lpq = Math.log(p / (1 - p));
    var m = Math.floor((n + 1) * p);
    var h = lgamma(m + 1) + lgamma(n - m + 1);
    var result = -1;
    while (result < 0) {
      var u = this.uniform() - 0.5;
      var v = this.uniform();
      var us = 0.5 - Math.abs(u);
      var k = Math.floor((2 * a / us + b) * u + c);
      if (k >= 0 && k <= n) {
        if (us >= 0.07 && v <= vr) {
          result = k;
        } else if (Math.log(v * alpha / (a / (us * us) + b)) <=
            h - lgamma(k + 1) - lgamma(n - k + 1) + (k - m) * lpq) {
          result = k;
        }
      }
    }
    return result;
  };

  global.IMSStats = {
    Rng: Rng,
    lgamma: lgamma,
    ibeta: ibeta,
    pT2: pT2,
    pF: pF,
    pChisq1: pChisq1,
    bh: bh
  };
})(window);

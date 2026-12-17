/*!
 * Delta Method in Metric Analytics
 * 参考：Deng, Knoblich, Lu. "Applying the Delta Method in Metric Analytics:
 * A Practical Guide with Novel Ideas". KDD 2018.
 *
 * 纯 JS 实现，无任何依赖。浏览器中挂载为全局 `DeltaMethod`，Node 中通过 `module.exports` 引入。
 *
 * 对应论文章节：
 *   §2  ratioInference  比率 / 百分比变化：Delta 法 (4)、偏差校正 (Alg.1)、Edgeworth、Fieller (2)
 *   §3  clusterInference 集群随机化：把 Ȳ = ΣS/ΣN 写成 S̄/N̄，用 (6) 估计方差
 *   §4  quantileCI      分位数：outer CI 的 pre-adjust / post-adjust
 *   §5  trackingCI      缺失数据：数据增广 (I, X) + Delta 法估计两个比率的协方差
 *       crossoverCI     交叉设计：μ(θ) = (θ1+Δ, θ2, θ1, θ2+Δ)，GLS 估计 (8)
 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.DeltaMethod = factory();
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

  var SQRT2PI = Math.sqrt(2 * Math.PI);

  // ---------------------------------------------------------------------------
  // 基础统计量
  // ---------------------------------------------------------------------------

  function isNum(v) { return typeof v === 'number' && Number.isFinite(v); }

  function mean(a) {
    var s = 0;
    for (var i = 0; i < a.length; i++) s += a[i];
    return a.length ? s / a.length : NaN;
  }

  /** 样本方差（无偏，分母 n−1）。 */
  function variance(a) {
    var n = a.length;
    if (n < 2) return NaN;
    var m = mean(a), s = 0;
    for (var i = 0; i < n; i++) s += (a[i] - m) * (a[i] - m);
    return s / (n - 1);
  }

  /** 样本协方差（分母 n−1）。 */
  function covariance(a, b) {
    var n = Math.min(a.length, b.length);
    if (n < 2) return NaN;
    var ma = 0, mb = 0, i;
    for (i = 0; i < n; i++) { ma += a[i]; mb += b[i]; }
    ma /= n; mb /= n;
    var s = 0;
    for (i = 0; i < n; i++) s += (a[i] - ma) * (b[i] - mb);
    return s / (n - 1);
  }

  /** 样本三阶中心矩 m3 = Σ(x−x̄)³/n。 */
  function thirdCentralMoment(a) {
    var n = a.length, m = mean(a), s = 0;
    for (var i = 0; i < n; i++) s += Math.pow(a[i] - m, 3);
    return s / n;
  }

  /** 样本偏度 κ = m3 / m2^{3/2}（总体矩形式，分母 n）。 */
  function skewness(a) {
    var n = a.length, m = mean(a), s2 = 0, s3 = 0;
    for (var i = 0; i < n; i++) {
      var d = a[i] - m;
      s2 += d * d; s3 += d * d * d;
    }
    return s2 > 0 ? (s3 / n) / Math.pow(s2 / n, 1.5) : 0;
  }

  // ---------------------------------------------------------------------------
  // 正态分布
  // ---------------------------------------------------------------------------

  function normalPdf(x) { return Math.exp(-0.5 * x * x) / SQRT2PI; }

  /** 标准正态 CDF，基于 erfc 的有理逼近（相对误差 < 1.2e-7）。 */
  function normalCdf(x) {
    var z = Math.abs(x) / Math.SQRT2, t = 1 / (1 + 0.5 * z);
    var tau = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 +
      t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 +
      t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    // Φ(x) = 1 − erfc(x/√2)/2；上面按 |x| 算的是 erfc(|x|/√2)
    return x >= 0 ? 1 - 0.5 * tau : 0.5 * tau;
  }

  /** 标准正态分位数（Wichura AS241，PPND16，全精度）。 */
  function normalQuantile(p) {
    if (!(p > 0 && p < 1)) return p <= 0 ? -Infinity : Infinity;
    var q = p - 0.5, r, val;
    if (Math.abs(q) <= 0.425) {
      r = 0.180625 - q * q;
      return q * (((((((2509.0809287301226727 * r + 33430.575583588128105) * r + 67265.770927008700853) * r +
        45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065544427) * r +
        133.14166789178437745) * r + 3.387132872796366608) /
        (((((((5226.495278852854561 * r + 28729.085735721942674) * r + 39307.89580009271061) * r +
        21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r +
        42.313330701600911252) * r + 1);
    }
    r = q < 0 ? p : 1 - p;
    r = Math.sqrt(-Math.log(r));
    if (r <= 5) {
      r -= 1.6;
      val = (((((((7.7454501427834140764e-4 * r + 0.0227238449892691845833) * r + 0.24178072517745061177) * r +
        1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r +
        4.6303378461565452959) * r + 1.42343711074968357734) /
        (((((((1.05075007164441684324e-9 * r + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r +
        0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r +
        2.05319162663775882187) * r + 1);
    } else {
      r -= 5;
      val = (((((((2.01033439929228813265e-7 * r + 2.71155556874348757815e-5) * r + 0.001242660947388078439) * r +
        0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r +
        5.4637849111641143699) * r + 6.6579046435011037772) /
        (((((((2.04426310338993978564e-15 * r + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r +
        7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r +
        0.59983220655588793769) * r + 1);
    }
    return q < 0 ? -val : val;
  }

  // ---------------------------------------------------------------------------
  // t 分布（Fieller 区间需要）
  // ---------------------------------------------------------------------------

  /** Lanczos 近似的 ln Γ(x)。 */
  function logGamma(x) {
    var c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155,
      0.1208650973866179e-2, -0.5395239384953e-5];
    var y = x, tmp = x + 5.5, ser = 1.000000000190015;
    tmp -= (x + 0.5) * Math.log(tmp);
    for (var j = 0; j < 6; j++) ser += c[j] / ++y;
    return -tmp + Math.log(2.5066282746310005 * ser / x);
  }

  function betaContinuedFraction(a, b, x) {
    var qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap, m, aa, del;
    if (Math.abs(d) < 1e-300) d = 1e-300;
    d = 1 / d;
    var h = d;
    for (m = 1; m <= 300; m++) {
      var m2 = 2 * m;
      aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = 1 + aa / c; if (Math.abs(c) < 1e-300) c = 1e-300;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = 1 + aa / c; if (Math.abs(c) < 1e-300) c = 1e-300;
      d = 1 / d; del = d * c;
      h *= del;
      if (Math.abs(del - 1) < 1e-14) break;
    }
    return h;
  }

  /** 正则化不完全贝塔函数 I_x(a, b)。 */
  function betaInc(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    var bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2)
      ? bt * betaContinuedFraction(a, b, x) / a
      : 1 - bt * betaContinuedFraction(b, a, 1 - x) / b;
  }

  /** t 分布 CDF。 */
  function tCdf(t, df) {
    if (!isNum(t)) return NaN;
    if (df > 1e8) return normalCdf(t);
    var tail = 0.5 * betaInc(df / 2, 0.5, df / (df + t * t));
    return t >= 0 ? 1 - tail : tail;
  }

  /** t 分布分位数：以正态分位数为初值，牛顿迭代 + 二分保护。 */
  function tQuantile(p, df) {
    if (!(p > 0 && p < 1)) return p <= 0 ? -Infinity : Infinity;
    if (p === 0.5) return 0;
    if (p < 0.5) return -tQuantile(1 - p, df);
    var t = normalQuantile(p), lo = 0, hi = NaN;
    for (var i = 0; i < 100; i++) {
      var f = tCdf(t, df) - p;
      if (Math.abs(f) < 1e-15) return t;
      if (f > 0) hi = t; else lo = t;
      var h = 1e-4 * Math.max(1, Math.abs(t));
      var d = (tCdf(t + h, df) - tCdf(t - h, df)) / (2 * h);
      var next = t - f / d;
      if (!(next > lo && next < (isNum(hi) ? hi : Infinity))) {
        next = isNum(hi) ? 0.5 * (lo + hi) : lo + 2 * Math.max(1, Math.abs(t));
      }
      if (Math.abs(next - t) < 1e-13 * Math.max(1, Math.abs(t))) return next;
      t = next;
    }
    return t;
  }

  // ---------------------------------------------------------------------------
  // Edgeworth 展开（§2.2）
  //   F(t) = Φ(t) − κ/(6√n) · (t² − 1) φ(t)
  // ---------------------------------------------------------------------------

  function edgeworthCdf(t, skew, n) {
    return normalCdf(t) - (skew / (6 * Math.sqrt(n))) * (t * t - 1) * normalPdf(t);
  }

  /** Edgeworth 校正后分布的分位数（二分法）。 */
  function edgeworthQuantile(p, skew, n) {
    if (!(p > 0 && p < 1)) return NaN;
    var lo = -40, hi = 40, mid;
    for (var i = 0; i < 200; i++) {
      mid = 0.5 * (lo + hi);
      if (edgeworthCdf(mid, skew, n) < p) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
  }

  // ---------------------------------------------------------------------------
  // 小型矩阵工具（§5 交叉设计）
  // ---------------------------------------------------------------------------

  function matMul(a, b) {
    var n = a.length, m = b[0].length, k = b.length, out = [], i, j, l;
    for (i = 0; i < n; i++) {
      out[i] = [];
      for (j = 0; j < m; j++) {
        var s = 0;
        for (l = 0; l < k; l++) s += a[i][l] * b[l][j];
        out[i][j] = s;
      }
    }
    return out;
  }

  function matT(a) {
    var out = [], i, j;
    for (j = 0; j < a[0].length; j++) {
      out[j] = [];
      for (i = 0; i < a.length; i++) out[j][i] = a[i][j];
    }
    return out;
  }

  /** 高斯消元（列主元）求解 A x = b，A 为 n×n，b 为向量。 */
  function solve(A, b) {
    var n = A.length, M = [], i, j, k;
    for (i = 0; i < n; i++) { M[i] = A[i].slice(); M[i][n] = b[i]; }
    for (k = 0; k < n; k++) {
      var piv = k;
      for (i = k + 1; i < n; i++) if (Math.abs(M[i][k]) > Math.abs(M[piv][k])) piv = i;
      var tmp = M[k]; M[k] = M[piv]; M[piv] = tmp;
      if (Math.abs(M[k][k]) < 1e-300) throw new Error('矩阵奇异，无法求解');
      for (i = k + 1; i < n; i++) {
        var f = M[i][k] / M[k][k];
        for (j = k; j <= n; j++) M[i][j] -= f * M[k][j];
      }
    }
    var x = new Array(n);
    for (i = n - 1; i >= 0; i--) {
      var s = M[i][n];
      for (j = i + 1; j < n; j++) s -= M[i][j] * x[j];
      x[i] = s / M[i][i];
    }
    return x;
  }

  function matInverse(A) {
    var n = A.length, cols = [], i, j;
    for (j = 0; j < n; j++) {
      var e = [];
      for (i = 0; i < n; i++) e[i] = i === j ? 1 : 0;
      cols[j] = solve(A, e);
    }
    return matT(cols);
  }

  // ---------------------------------------------------------------------------
  // 比率的共同内核：R = Ȳ/X̄，一阶 Taylor 展开式 (3)
  //   R − μy/μx ≈ (Ȳ − μy)/μx − μy·(X̄ − μx)/μx² = a·Ȳ + b·X̄ + 常数，a = 1/x̄，b = −ȳ/x̄²
  // ---------------------------------------------------------------------------

  /**
   * 比率 R = Ȳ/X̄ 的推断。
   * @param den 分母样本 X，num 分子样本 Y
   * @param opts.paired  为 true 时 X_i、Y_i 是同一单元的配对观测（sxy 用样本协方差），长度必须相等；
   *                     否则视为两组独立样本，允许长度不等，sxy = 0
   * @param opts.alpha   显著性水平
   */
  function ratioInference(den, num, opts) {
    opts = opts || {};
    var paired = !!opts.paired, alpha = opts.alpha === undefined ? 0.05 : opts.alpha;
    var nx = den.length, ny = num.length, i;
    if (nx < 2 || ny < 2) throw new Error('样本量至少为 2');
    if (paired && nx !== ny) throw new Error('配对样本要求两组长度相等');
    var xbar = mean(den), ybar = mean(num);
    if (xbar === 0) throw new Error('分母均值为 0，比率无定义');
    var sx2 = variance(den), sy2 = variance(num);
    var sxy = paired ? covariance(den, num) : 0;
    var ratio = ybar / xbar;
    var a = 1 / xbar, b = -ratio / xbar;

    var varianceRatio, bc, skew, nEff;
    if (paired) {
      varianceRatio = (a * a * sy2 + 2 * a * b * sxy + b * b * sx2) / nx;
      // Alg.1 第 4 行：bc = ȳ/x̄³·s²x/n − sxy/(x̄²·n)
      bc = (ratio * sx2 - sxy) / (nx * xbar * xbar);
      var w = [];
      for (i = 0; i < nx; i++) w.push(a * num[i] + b * den[i]);
      skew = skewness(w);                      // W_i = Y_i/μx − μy·X_i/μx² 的样本偏度 κw
      nEff = nx;
    } else {
      varianceRatio = a * a * sy2 / ny + b * b * sx2 / nx;
      bc = ratio * sx2 / (xbar * xbar * nx);
      // 独立时 R 近似为两组标准化观测之和：二阶、三阶累量分别相加
      var k2 = ny * a * a * sy2 + nx * b * b * sx2;
      var k3 = ny * a * a * a * thirdCentralMoment(num) + nx * b * b * b * thirdCentralMoment(den);
      skew = k2 > 0 ? k3 / Math.pow(k2, 1.5) : 0;
      nEff = 1 / (1 / ny + 1 / nx);            // Edgeworth 的 1/√n 因子取有效样本量
    }

    var se = Math.sqrt(Math.max(varianceRatio, 0));
    var z = normalQuantile(1 - alpha / 2);
    var nuLo = edgeworthQuantile(alpha / 2, skew, nEff);
    var nuHi = edgeworthQuantile(1 - alpha / 2, skew, nEff);
    var est = ratio - 1, estBC = est + bc;     // 百分比变化 Δ̂% = Ȳ/X̄ − 1

    // Fieller 区间 (2)：g = t²_{α/2}(r)·s²x/(n·x̄²)，r = n−1（两组独立时 sxy = 0）
    var fieller = null;
    if (nx === ny) {
      var t = tQuantile(1 - alpha / 2, nx - 1), g = t * t * sx2 / (nx * xbar * xbar);
      var inner = sy2 - 2 * ratio * sxy + ratio * ratio * sx2 - g * (sy2 - sxy * sxy / sx2);
      var ci = g < 1 && inner >= 0 ? [
        (ratio - g * sxy / sx2 - t / (xbar * Math.sqrt(nx)) * Math.sqrt(inner)) / (1 - g),
        (ratio - g * sxy / sx2 + t / (xbar * Math.sqrt(nx)) * Math.sqrt(inner)) / (1 - g)
      ] : null;
      fieller = { t: t, g: g, ciRatio: ci, ci: ci ? [ci[0] - 1, ci[1] - 1] : null };
    }

    return {
      n: nEff, nx: nx, ny: ny, paired: paired, alpha: alpha, z: z,
      xbar: xbar, ybar: ybar, sx2: sx2, sy2: sy2, sxy: sxy, skew: skew, nu: [nuLo, nuHi],
      ratio: ratio, ratioBC: ratio + bc, biasCorrection: bc,
      variance: varianceRatio, se: se,
      est: est, estBC: estBC,
      // 以下区间均为“百分比变化”（比率 − 1）
      ci: [est - z * se, est + z * se],                                  // Delta 法 (4)
      ciBC: [estBC - z * se, estBC + z * se],                            // Alg.1：Delta + 偏差校正
      ciEdgeworth: [est + nuLo * se, est + nuHi * se],
      ciEdgeworthBC: [estBC + nuLo * se, estBC + nuHi * se],
      fieller: fieller, ciFieller: fieller ? fieller.ci : null
    };
  }

  /** 论文 Algorithm 1：Delta 法 + 偏差校正的百分比变化置信区间（X、Y 来自独立两组）。 */
  function deltaci(X, Y, alpha) {
    var r = ratioInference(X, Y, { paired: false, alpha: alpha });
    return { est: r.estBC, ci: r.ciBC, se: r.se, bc: r.biasCorrection };
  }

  // ---------------------------------------------------------------------------
  // §3 集群随机化
  // ---------------------------------------------------------------------------

  /** 把观测级数据汇总为集群级 (N_i, S_i, SS_i)。 */
  function summarizeClusters(ids, values) {
    var map = {}, order = [], i;
    for (i = 0; i < ids.length; i++) {
      var k = String(ids[i]);
      if (!(k in map)) { map[k] = { id: ids[i], n: 0, sum: 0, sumSq: 0 }; order.push(k); }
      var c = map[k];
      c.n++; c.sum += values[i]; c.sumSq += values[i] * values[i];
    }
    return order.map(function (k) { return map[k]; });
  }

  /**
   * 集群数据上的均值 Ȳ = ΣS/ΣN = S̄/N̄，Delta 法 (6) 估计方差，并与把观测当 i.i.d. 的朴素方法比较。
   * @param clusters [{n, sum, sumSq}]
   */
  function clusterInference(clusters, alpha) {
    var K = clusters.length, i;
    if (K < 2) throw new Error('至少需要 2 个集群');
    var sizes = [], sums = [], N = 0, S = 0, SS = 0;
    for (i = 0; i < K; i++) {
      sizes.push(clusters[i].n); sums.push(clusters[i].sum);
      N += clusters[i].n; S += clusters[i].sum; SS += clusters[i].sumSq;
    }
    var r = ratioInference(sizes, sums, { paired: true, alpha: alpha });
    var est = S / N;
    var s2 = (SS - N * est * est) / (N - 1);           // 把全部观测当 i.i.d. 的样本方差
    var naive = { variance: s2 / N, se: Math.sqrt(s2 / N) };
    naive.ci = [est - r.z * naive.se, est + r.z * naive.se];
    return {
      K: K, N: N, est: est, alpha: alpha, z: r.z,
      variance: r.variance, se: r.se,
      ci: [est - r.z * r.se, est + r.z * r.se],
      biasCorrection: r.biasCorrection, estBC: r.ratioBC,
      naive: naive,
      // (6) 中的各分量
      meanS: r.ybar, meanN: r.xbar, varS: r.sy2, varN: r.sx2, covSN: r.sxy,
      sizeCV: r.xbar > 0 ? Math.sqrt(r.sx2) / r.xbar : NaN,
      seRatio: naive.se > 0 ? r.se / naive.se : NaN
    };
  }

  // ---------------------------------------------------------------------------
  // §4 分位数
  // ---------------------------------------------------------------------------

  function orderAt(sorted, rank) { // rank 从 1 开始，越界取端点
    return sorted[Math.min(sorted.length, Math.max(1, rank)) - 1];
  }

  /**
   * 分位数及其 outer CI（i.i.d. / pre-adjust / post-adjust）。
   * @param values 观测值
   * @param ids    每条观测的集群 id；省略或为 null 时按 i.i.d. 处理
   * @param p      分位数水平，默认 0.95
   * @param alpha  显著性水平，默认 0.05
   */
  function quantileCI(values, ids, p, alpha) {
    if (typeof ids === 'number') { alpha = p; p = ids; ids = null; }       // quantileCI(values, p[, alpha])
    else if (ids === undefined) { alpha = p; p = undefined; ids = null; } // quantileCI(values[, alpha])
    p = p === undefined ? 0.95 : p;
    alpha = alpha === undefined ? 0.05 : alpha;
    var n = values.length, i;
    if (n < 2) throw new Error('样本量至少为 2');
    if (!(p > 0 && p < 1)) throw new Error('p 须在 (0, 1) 内');
    var sorted = values.slice().sort(function (a, b) { return a - b; });
    var z = normalQuantile(1 - alpha / 2);
    var rank = Math.floor(n * p);
    var q = orderAt(sorted, rank);                                // X_(⌊np⌋)

    // i.i.d. outer CI：σ²/n = p(1−p)/n
    var seIid = Math.sqrt(p * (1 - p) / n);
    var L = n * (p - z * seIid), U = n * (p + z * seIid) + 1;
    var loIid = orderAt(sorted, Math.floor(L)), hiIid = orderAt(sorted, Math.ceil(U));

    var out = {
      n: n, p: p, alpha: alpha, z: z, quantile: q, rank: rank,
      ciIid: [loIid, hiIid], L: L, U: U,
      clustered: null, sigma: null, correction: null, ciPre: null, ciPost: null, LPre: null, UPre: null
    };
    if (!ids) return out;

    // 集群：Y_i = I{X_i ≤ q}，按集群求和得 (N_i, S_i)，(6) 给出 Var(Ȳ)，σ² = n·Var(Ȳ)
    var map = {}, K = 0, sizes = [], sums = [];
    for (i = 0; i < n; i++) {
      var k = String(ids[i]);
      if (!(k in map)) { map[k] = K++; sizes.push(0); sums.push(0); }
      sizes[map[k]]++;
      if (values[i] <= q) sums[map[k]]++;
    }
    if (K < 2) return out;
    var r = ratioInference(sizes, sums, { paired: true, alpha: alpha });
    var varY = Math.max(r.variance, 0), se = Math.sqrt(varY), sigma = Math.sqrt(n * varY);
    // pre-adjust：用 σ 重算 L、U，再取两个秩
    var Lp = n * (p - z * se), Up = n * (p + z * se) + 1;
    // post-adjust：对 i.i.d. 的 X(L)、X(U) 以 q 为中心乘上修正因子 σ/√(p(1−p))
    var c = sigma / Math.sqrt(p * (1 - p));
    out.clustered = { K: K, variance: varY, sigma: sigma };
    out.sigma = sigma;
    out.correction = c;
    out.LPre = Lp; out.UPre = Up;
    out.ciPre = [orderAt(sorted, Math.floor(Lp)), orderAt(sorted, Math.ceil(Up))];
    out.ciPost = [q - c * (q - loIid), q + c * (hiIid - q)];
    return out;
  }

  // ---------------------------------------------------------------------------
  // §5 缺失数据 / 被试内设计
  // ---------------------------------------------------------------------------

  /** 行 → 增广向量 [I1, X1, I2, X2]；两期都缺失的行不计入（它们不改变任一比率）。 */
  function augmentRows(rows) {
    var out = [];
    for (var i = 0; i < rows.length; i++) {
      var a = rows[i][0], b = rows[i][1];
      var ia = isNum(a), ib = isNum(b);
      if (ia || ib) out.push([ia ? 1 : 0, ia ? a : 0, ib ? 1 : 0, ib ? b : 0]);
    }
    return out;
  }

  /** 多维样本协方差矩阵。 */
  function covarianceMatrix(rows) {
    var d = rows[0].length, n = rows.length, cols = [], S = [], i, j;
    for (j = 0; j < d; j++) { cols[j] = []; for (i = 0; i < n; i++) cols[j].push(rows[i][j]); }
    for (i = 0; i < d; i++) {
      S[i] = [];
      for (j = 0; j < d; j++) S[i][j] = i === j ? variance(cols[i]) : covariance(cols[i], cols[j]);
    }
    return S;
  }

  /**
   * 一组用户的两个时期（已增广）：返回 (X̄_1, X̄_2) 的均值、2×2 协方差矩阵（Delta 法）及用户数。
   *   X̄_t = X̄_t/Ī_t，梯度 g_t = (−X̄_t/Ī_t², 1/Ī_t)，Σ_(X̄1,X̄2) = G Σ Gᵀ
   */
  function twoPeriodStats(aug) {
    var n = aug.length, m = [0, 0, 0, 0], i;
    for (i = 0; i < n; i++) for (var j = 0; j < 4; j++) m[j] += aug[i][j];
    for (i = 0; i < 4; i++) m[i] /= n;
    var G = [
      [-m[1] / (m[0] * m[0]), 1 / m[0], 0, 0],
      [0, 0, -m[3] / (m[2] * m[2]), 1 / m[2]]
    ];
    // Σ_T 是均值向量 (Ī1, X̄1, Ī2, X̄2) 的协方差 = 样本协方差矩阵 / n
    var S = covarianceMatrix(aug);
    for (i = 0; i < 4; i++) for (j = 0; j < 4; j++) S[i][j] /= n;
    var Sigma = matMul(matMul(G, S), matT(G));
    return {
      n: n, meanI: [m[0], m[2]], meanX: [m[1], m[3]],
      ratio: [m[1] / m[0], m[3] / m[2]],
      sigma: Sigma, rawSigma: S
    };
  }

  /**
   * 跨期追踪：指标 X̄_t = ΣX/ΣI 的变化 X̄_2 − X̄_1 及其置信区间，缺失机制未知时适用。
   * 同时给出“只用两期都出现的用户”的朴素协方差估计作对照。
   * @param rows [[x_1, x_2], ...]，缺失填 null
   */
  function trackingCI(rows, alpha) {
    alpha = alpha === undefined ? 0.05 : alpha;
    var aug = augmentRows(rows);
    if (aug.length < 3) throw new Error('至少需要 3 个在任一期出现的用户');
    var s = twoPeriodStats(aug);
    var v1 = s.sigma[0][0], v2 = s.sigma[1][1], c = s.sigma[0][1];
    var se = Math.sqrt(Math.max(v1 + v2 - 2 * c, 0));
    var z = normalQuantile(1 - alpha / 2);

    var complete = [];
    for (var i = 0; i < rows.length; i++) if (isNum(rows[i][0]) && isNum(rows[i][1])) complete.push(rows[i]);
    var naive = null;
    if (complete.length >= 3) {
      var a = complete.map(function (r) { return r[0]; }), b = complete.map(function (r) { return r[1]; });
      var nc = complete.length, cv = covariance(a, b);
      var nv1 = variance(a) / nc, nv2 = variance(b) / nc;
      var nse = Math.sqrt(Math.max(nv1 + nv2 - 2 * cv / nc, 0));
      naive = { n: nc, var1: nv1, var2: nv2, covariance: cv / nc, se: nse,
        ci: [s.ratio[1] - s.ratio[0] - z * nse, s.ratio[1] - s.ratio[0] + z * nse] };
    }
    var change = s.ratio[1] - s.ratio[0];
    return {
      n: s.n, alpha: alpha, z: z,
      mean1: s.ratio[0], mean2: s.ratio[1], change: change,
      percentChange: s.ratio[0] !== 0 ? change / s.ratio[0] : NaN,
      var1: v1, var2: v2, covariance: c, variance: v1 + v2 - 2 * c, se: se,
      ci: [change - z * se, change + z * se],
      // 忽略协方差（视为两期独立）时的区间，用来直观看出协方差项的作用
      ciNoCov: [change - z * Math.sqrt(v1 + v2), change + z * Math.sqrt(v1 + v2)],
      sigma: s.sigma, rawSigma: s.rawSigma, naive: naive
    };
  }

  /**
   * 交叉设计（§5.2）：组 I 第 1 期实验、第 2 期对照；组 II 相反。
   *   X = (X̄11, X̄12, X̄21, X̄22)，μ(θ) = (θ1+Δ, θ2, θ1, θ2+Δ)，ΣX = diag(Σ, Σ)
   *   θ̂ = (MᵀΣX⁻¹M)⁻¹ MᵀΣX⁻¹ X，Var(θ̂) = (MᵀΣX⁻¹M)⁻¹
   * @param group1 组 I 的 [第1期, 第2期] 行，缺失填 null
   * @param group2 组 II 的 [第1期, 第2期] 行
   */
  function crossoverCI(group1, group2, alpha) {
    alpha = alpha === undefined ? 0.05 : alpha;
    var s1 = twoPeriodStats(augmentRows(group1)), s2 = twoPeriodStats(augmentRows(group2));
    if (s1.n < 3 || s2.n < 3) throw new Error('每组至少需要 3 个在任一期出现的用户');
    // 两组同分布：按自由度合并 Σ
    var df1 = s1.n - 1, df2 = s2.n - 1, df = df1 + df2, Sigma = [[0, 0], [0, 0]], i, j;
    for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) Sigma[i][j] = (s1.sigma[i][j] * df1 + s2.sigma[i][j] * df2) / df;
    var SigmaX = [
      [Sigma[0][0], Sigma[0][1], 0, 0], [Sigma[1][0], Sigma[1][1], 0, 0],
      [0, 0, Sigma[0][0], Sigma[0][1]], [0, 0, Sigma[1][0], Sigma[1][1]]
    ];
    var X = [s1.ratio[0], s1.ratio[1], s2.ratio[0], s2.ratio[1]];
    var M = [[1, 0, 1], [0, 1, 0], [1, 0, 0], [0, 1, 1]];
    var MtSi = matMul(matT(M), matInverse(SigmaX));
    var info = matMul(MtSi, M), infoInv = matInverse(info);
    var Xcol = X.map(function (v) { return [v]; });                 // 列向量
    var theta = [];
    for (i = 0; i < 3; i++) theta.push(matMul(infoInv, matMul(MtSi, Xcol))[i][0]);
    var z = normalQuantile(1 - alpha / 2);
    var se = [Math.sqrt(infoInv[0][0]), Math.sqrt(infoInv[1][1]), Math.sqrt(infoInv[2][2])];
    var names = ['theta1', 'theta2', 'delta'];
    var result = { alpha: alpha, z: z, sigma: Sigma, group: [s1, s2], X: X, info: info, cov: infoInv };
    for (i = 0; i < 3; i++) {
      result[names[i]] = { est: theta[i], se: se[i], ci: [theta[i] - z * se[i], theta[i] + z * se[i]] };
    }
    result.ate = result.delta;
    // 各组内“实验期 − 对照期”的简单差分，供对照
    result.groupDiff = [
      { est: X[0] - X[1], se: Math.sqrt(Math.max(s1.sigma[0][0] + s1.sigma[1][1] - 2 * s1.sigma[0][1], 0)) },
      { est: X[3] - X[2], se: Math.sqrt(Math.max(s2.sigma[0][0] + s2.sigma[1][1] - 2 * s2.sigma[0][1], 0)) }
    ];
    return result;
  }

  // ---------------------------------------------------------------------------
  // 可复现的随机数与论文中的数据生成过程（用于演示与模拟）
  // ---------------------------------------------------------------------------

  /** mulberry32 + Box–Muller。 */
  function makeRng(seed) {
    var s = (seed >>> 0) || 1, cache = NaN;
    function next() {
      s = (s + 0x6D2B79F5) >>> 0;
      var t = s;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    }
    function normal(mu, sigma) {
      mu = mu || 0; sigma = sigma === undefined ? 1 : sigma;
      if (isNum(cache)) { var v = cache; cache = NaN; return mu + sigma * v; }
      var u1 = next(), u2 = next(), r = Math.sqrt(-2 * Math.log(u1)), th = 2 * Math.PI * u2;
      cache = r * Math.sin(th);
      return mu + sigma * r * Math.cos(th);
    }
    function poisson(lambda) {
      var L = Math.exp(-lambda), k = 0, p = 1;
      do { k++; p *= next(); } while (p > L);
      return k - 1;
    }
    return {
      next: next,
      normal: normal,
      bernoulli: function (p) { return next() < p ? 1 : 0; },
      poisson: poisson,
      lognormal: function (mu, sigma) { return Math.exp(normal(mu, sigma)); }
    };
  }

  var RATIO_MODELS = {
    normal: { label: 'Normal：X~N(1, 0.1)，Y~N(1.1, 0.1)', truth: 0.1 },
    poisson: { label: 'Poisson：X~Pois(1)，Y~Pois(1.1)', truth: 0.1 },
    bernoulli: { label: 'Bernoulli：X~Bern(0.5)，Y~Bern(0.6)', truth: 0.2 }
  };

  /** §2.3 的三个模拟模型，返回 {control, treatment}。 */
  function generateRatio(n, model, seed) {
    var rng = makeRng(seed), x = [], y = [], i;
    if (model === 'normal') {
      for (i = 0; i < n; i++) { x.push(rng.normal(1, 0.1)); y.push(rng.normal(1.1, 0.1)); }
    } else if (model === 'poisson') {
      for (i = 0; i < n; i++) { x.push(rng.poisson(1)); y.push(rng.poisson(1.1)); }
    } else if (model === 'bernoulli') {
      for (i = 0; i < n; i++) { x.push(rng.bernoulli(0.5)); y.push(rng.bernoulli(0.6)); }
    } else throw new Error('未知模型：' + model);
    return { control: x, treatment: y, truth: RATIO_MODELS[model].truth };
  }

  /** §3.3 的集群数据：K 个集群，小/中/大三类，返回 {ids, values}，真值 E(Ȳ) = 0.667。 */
  function generateCluster(K, seed) {
    var rng = makeRng(seed), ids = [], values = [], i, j;
    for (i = 0; i < K; i++) {
      var u = rng.next(), lambda, mu, sd;
      if (u < 1 / 3) { lambda = 2; mu = 0.3; sd = 0.05; }
      else if (u < 5 / 6) { lambda = 5; mu = 0.5; sd = 0.1; }
      else { lambda = 30; mu = 0.8; sd = 0.05; }
      var size = rng.poisson(lambda), p = Math.min(1, Math.max(0, rng.normal(mu, sd)));
      for (j = 0; j < size; j++) { ids.push('c' + i); values.push(rng.bernoulli(p)); }
    }
    return { ids: ids, values: values, truth: 0.667 };
  }

  /** §4.3 的分位数数据：Nu 个用户，每个 1~10 条观测，观测 = X_i + X_u。返回 {ids, values}。 */
  function generateQuantile(Nu, dist, seed) {
    var rng = makeRng(seed), ids = [], values = [], i, j;
    for (i = 0; i < Nu; i++) {
      var count = 1 + Math.floor(rng.next() * 10);
      var xu = dist === 'lognormal' ? rng.lognormal(0, 1) : rng.normal(0, 1);
      for (j = 0; j < count; j++) {
        var xi = dist === 'lognormal' ? rng.lognormal(0, 1) : rng.normal(0, 1);
        ids.push('u' + i); values.push(xi + xu);
      }
    }
    return { ids: ids, values: values };
  }

  /**
   * §5.3 的交叉设计数据：每组 n 个用户，u~N(10,3)，ε~N(0,2)，
   * 参与度 l = P(U < u) = Φ((u−10)/3)，Δ~N(10, 0.3)·l，每期缺失概率 1 − max(0.1, l)。
   * 返回 {group1, group2, truth}，行格式 [第1期, 第2期]，缺失为 null。
   */
  function generateCrossover(n, seed) {
    var rng = makeRng(seed);
    function group(treatFirst) {
      var rows = [];
      for (var i = 0; i < n; i++) {
        var u = rng.normal(10, 3), l = normalCdf((u - 10) / 3);
        var delta = rng.normal(10, 0.3) * l, miss = 1 - Math.max(0.1, l), row = [];
        for (var t = 0; t < 2; t++) {
          var treated = treatFirst ? t === 0 : t === 1;
          var value = u + rng.normal(0, 2) + (treated ? delta : 0);
          row.push(rng.next() < miss ? null : value);
        }
        rows.push(row);
      }
      return rows;
    }
    return { group1: group(true), group2: group(false), truth: 6.592 };
  }

  return {
    // 基础
    isNum: isNum, mean: mean, variance: variance, covariance: covariance, skewness: skewness,
    normalPdf: normalPdf, normalCdf: normalCdf, normalQuantile: normalQuantile,
    tCdf: tCdf, tQuantile: tQuantile, edgeworthCdf: edgeworthCdf, edgeworthQuantile: edgeworthQuantile,
    solve: solve, matInverse: matInverse, matMul: matMul, matT: matT,
    // 论文方法
    ratioInference: ratioInference, deltaci: deltaci,
    summarizeClusters: summarizeClusters, clusterInference: clusterInference,
    quantileCI: quantileCI,
    augmentRows: augmentRows, trackingCI: trackingCI, crossoverCI: crossoverCI,
    // 模拟
    makeRng: makeRng, generateRatio: generateRatio, generateCluster: generateCluster,
    generateQuantile: generateQuantile, generateCrossover: generateCrossover, RATIO_MODELS: RATIO_MODELS
  };
});

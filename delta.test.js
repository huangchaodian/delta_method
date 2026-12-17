'use strict';
// 运行：node --test
const test = require('node:test');
const assert = require('node:assert/strict');
const D = require('./delta.js');

const approx = (a, b, tol, msg) =>
  assert.ok(Math.abs(a - b) <= tol, `${msg || ''} 期望 ${b}，实际 ${a}（容差 ${tol}）`);

test('正态 / t 分布函数与标准表一致', () => {
  approx(D.normalQuantile(0.975), 1.959964, 1e-6, 'z(0.975)');
  approx(D.normalQuantile(0.95), 1.644854, 1e-6, 'z(0.95)');
  approx(D.normalQuantile(0.005), -2.575829, 1e-6, 'z(0.005)');
  approx(D.normalCdf(1.959964), 0.975, 1e-6, 'Φ(1.96)');
  approx(D.normalCdf(-1), 0.158655, 1e-6, 'Φ(-1)');
  approx(D.normalCdf(1e-9), 0.5, 1e-7, 'Φ(0)');
  approx(D.tQuantile(0.975, 10), 2.228139, 1e-5, 't(0.975, 10)');
  approx(D.tQuantile(0.975, 1), 12.706205, 1e-5, 't(0.975, 1)');
  approx(D.tQuantile(0.975, 1e9), 1.959964, 1e-6, 't(0.975, ∞)');
  approx(D.tQuantile(0.025, 19), -2.093024, 1e-5, 't(0.025, 19)');
  approx(D.tCdf(2.228139, 10), 0.975, 1e-5, 't 分布 CDF');
});

test('Edgeworth 分位数：κ = 0 时退化为正态，正偏时上分位数右移', () => {
  approx(D.edgeworthQuantile(0.975, 0, 20), D.normalQuantile(0.975), 1e-6);
  const lo = D.edgeworthQuantile(0.025, 1, 20), hi = D.edgeworthQuantile(0.975, 1, 20);
  assert.ok(hi > D.normalQuantile(0.975) && lo > D.normalQuantile(0.025), '正偏：两个分位数都右移');
  approx(D.edgeworthCdf(lo, 1, 20), 0.025, 1e-6);
  approx(D.edgeworthCdf(hi, 1, 20), 0.975, 1e-6);
  const neg = D.edgeworthQuantile(0.975, -1, 20);
  assert.ok(neg < D.normalQuantile(0.975), '负偏：上分位数左移');
});

test('随机数：正态 / 泊松 / 对数正态的均值与方差', () => {
  const rng = D.makeRng(42), n = 200000, a = [], b = [];
  for (let i = 0; i < n; i++) { a.push(rng.normal(10, 3)); b.push(rng.poisson(5)); }
  approx(D.mean(a), 10, 0.03, 'N(10,3) 均值');
  approx(Math.sqrt(D.variance(a)), 3, 0.03, 'N(10,3) 标准差');
  approx(D.mean(b), 5, 0.03, 'Pois(5) 均值');
  approx(D.variance(b), 5, 0.1, 'Pois(5) 方差');
  assert.deepEqual(D.makeRng(7).normal(0, 1), D.makeRng(7).normal(0, 1), '同种子可复现');
});

// 手算用的小数据
const X = [1.0, 1.2, 0.8, 1.1, 0.9, 1.3, 0.7, 1.05];
const Y = [1.1, 1.3, 0.95, 1.25, 1.0, 1.4, 0.8, 1.15];

test('比率推断：Delta 法方差、偏差校正与论文公式逐项一致', () => {
  const r = D.ratioInference(X, Y, { alpha: 0.05 });
  const xb = D.mean(X), yb = D.mean(Y), sx2 = D.variance(X), sy2 = D.variance(Y), n = X.length;
  approx(r.ratio, yb / xb, 1e-12, 'Ȳ/X̄');
  // 独立两组：(4) 中 sxy = 0 → Var = (s²y/x̄² + (ȳ/x̄)²·s²x/x̄²)/n
  approx(r.variance, (sy2 / xb / xb + (yb / xb) * (yb / xb) * sx2 / xb / xb) / n, 1e-12, 'Var(Δ̂%)');
  approx(r.se, Math.sqrt(r.variance), 1e-12, 'SE');
  approx(r.biasCorrection, (yb / Math.pow(xb, 3)) * sx2 / n, 1e-12, 'bc（Alg.1 第 4 行，sxy = 0）');
  approx(r.estBC, yb / xb - 1 + r.biasCorrection, 1e-12, 'pest（Alg.1 第 5 行）');
  approx(r.ciBC[0], r.estBC - D.normalQuantile(0.975) * r.se, 1e-12, 'CI 下限');
  approx(r.ciBC[1], r.estBC + D.normalQuantile(0.975) * r.se, 1e-12, 'CI 上限');
  // Fieller：中心与 Delta 相同方向，小样本下用 t 并含 g 的放大，区间更宽且包含 Delta 区间
  approx(r.fieller.g, Math.pow(D.tQuantile(0.975, n - 1), 2) * sx2 / (n * xb * xb), 1e-15, 'g');
  assert.ok(r.ciFieller[1] - r.ciFieller[0] > r.ci[1] - r.ci[0], 'Fieller 区间略宽于 Delta');
  assert.ok(r.ciFieller[0] < r.ci[0] && r.ciFieller[1] > r.ci[1], 'Fieller 区间包含 Delta 区间');
  // deltaci 即 Algorithm 1
  const a1 = D.deltaci(X, Y, 0.05);
  assert.deepEqual(a1.ci, r.ciBC);
  approx(a1.est, r.estBC, 0, 'deltaci 点估计');
});

test('比率推断：配对样本时协方差进入方差和偏差校正', () => {
  const r = D.ratioInference(X, Y, { paired: true });
  const xb = D.mean(X), yb = D.mean(Y), sxy = D.covariance(X, Y), n = X.length;
  const a = 1 / xb, b = -yb / xb / xb;
  approx(r.sxy, sxy, 1e-12);
  approx(r.variance, (a * a * D.variance(Y) + 2 * a * b * sxy + b * b * D.variance(X)) / n, 1e-12, '配对方差');
  approx(r.biasCorrection, ((yb / Math.pow(xb, 3)) * D.variance(X) - sxy / (xb * xb)) / n, 1e-12, '配对 bc');
  assert.ok(r.variance < D.ratioInference(X, Y).variance, 'X、Y 正相关时配对方差更小');
  assert.throws(() => D.ratioInference(X, Y.slice(0, 5), { paired: true }), /长度相等/);
  assert.throws(() => D.ratioInference([0, 0, 0], Y), /分母均值为 0/);
  assert.throws(() => D.ratioInference([1], [1, 2]), /样本量/);
});

test('比率推断：不等样本量的两组独立样本', () => {
  const r = D.ratioInference(X, Y.slice(0, 5));
  const xb = D.mean(X), yb = D.mean(Y.slice(0, 5)), ratio = yb / xb;
  approx(r.variance, D.variance(Y.slice(0, 5)) / xb / xb / 5 + ratio * ratio * D.variance(X) / xb / xb / 8, 1e-12);
  assert.equal(r.fieller, null, '两组样本量不等时不给 Fieller 区间');
});

test('百分比变化：Delta(BC) 区间覆盖率接近名义水平 95%', () => {
  const reps = 3000; let cov = 0;
  for (let m = 0; m < reps; m++) {
    const g = D.generateRatio(200, 'poisson', 101 * m + 5), r = D.ratioInference(g.control, g.treatment);
    if (g.truth >= r.ciBC[0] && g.truth <= r.ciBC[1]) cov++;
  }
  const rate = cov / reps;
  assert.ok(Math.abs(rate - 0.95) < 0.015, `覆盖率 ${rate} 应在 0.95 ± 0.015 内`);
});

test('集群随机化：(6) 的方差大于把观测当 i.i.d. 的方差，估计值无偏', () => {
  const g = D.generateCluster(3000, 1);
  const r = D.clusterInference(D.summarizeClusters(g.ids, g.values));
  approx(r.est, 0.667, 0.01, 'E(Ȳ)');
  assert.ok(r.se > r.naive.se * 1.5, `Delta SE ${r.se} 应明显大于朴素 SE ${r.naive.se}`);
  // (6)：Var = (σ²S − 2(μS/μN)σSN + (μS/μN)²σ²N) / (K μN²)
  const K = r.K;
  approx(r.variance, (r.varS - 2 * (r.meanS / r.meanN) * r.covSN + Math.pow(r.meanS / r.meanN, 2) * r.varN) / (K * r.meanN * r.meanN), 1e-15);
  // 无集群效应（观测 i.i.d.）时两者应当接近
  const rng = D.makeRng(1), ids = [], vals = [];
  for (let i = 0; i < 2000; i++) { const k = 1 + Math.floor(rng.next() * 10); for (let j = 0; j < k; j++) { ids.push('u' + i); vals.push(rng.bernoulli(0.3)); } }
  const r0 = D.clusterInference(D.summarizeClusters(ids, vals));
  approx(r0.se / r0.naive.se, 1, 0.05, 'i.i.d. 时 Delta SE / 朴素 SE');
  assert.throws(() => D.clusterInference([{ n: 1, sum: 1, sumSq: 1 }]), /至少需要 2 个集群/);
});

test('分位数：点估计、秩，以及单观测集群时 pre/post 调整退化为 i.i.d. 区间', () => {
  const rng = D.makeRng(1), values = [], ids = [];
  for (let i = 0; i < 4000; i++) { values.push(rng.normal(0, 1)); ids.push('u' + i); }
  const r = D.quantileCI(values, ids, 0.95);
  const sorted = values.slice().sort((a, b) => a - b);
  assert.equal(r.quantile, sorted[Math.floor(4000 * 0.95) - 1], 'X_(⌊np⌋)');
  approx(r.quantile, 1.645, 0.06, 'N(0,1) 的 95% 分位数');
  approx(r.correction, 1, 0.06, '修正因子 σ/√(p(1−p))');
  approx(r.ciPost[0], r.ciIid[0], 0.08, 'post 下限');
  approx(r.ciPost[1], r.ciIid[1], 0.08, 'post 上限');
  assert.ok(r.ciPre[0] <= r.quantile && r.ciPre[1] >= r.quantile, 'pre 区间包含点估计');
  assert.ok(r.ciIid[0] < 1.645 && r.ciIid[1] > 1.645, 'i.i.d. 区间覆盖真值');
  // 显式传 null 与省略 ids 等价
  assert.deepEqual(D.quantileCI(values, null, 0.95), D.quantileCI(values, 0.95));
  assert.throws(() => D.quantileCI([1, 2, 3], 1.2), /\(0, 1\)/);
  assert.throws(() => D.quantileCI([1]), /样本量/);
});

test('分位数：集群内相关时调整后的区间比 i.i.d. 区间更宽', () => {
  const g = D.generateQuantile(2000, 'lognormal', 5);
  const r = D.quantileCI(g.values, g.ids, 0.95);
  assert.ok(r.correction > 1.1, `修正因子 ${r.correction} 应大于 1`);
  assert.ok(r.ciPost[1] - r.ciPost[0] > r.ciIid[1] - r.ciIid[0], 'post-adjust 区间更宽');
  assert.ok(r.ciPre[1] - r.ciPre[0] >= r.ciIid[1] - r.ciIid[0], 'pre-adjust 区间更宽');
  assert.equal(r.clustered.K, 2000);
});

test('缺失数据：增广与两期比率的 Delta 法协方差', () => {
  assert.deepEqual(D.augmentRows([[1, null], [null, 2], [3, 4], [null, null]]), [[1, 1, 0, 0], [0, 0, 1, 2], [1, 3, 1, 4]]);
  // 无缺失时：Cov(X̄1, X̄2) = s12/n，Var = s²/n
  const rng = D.makeRng(4), rows = [];
  for (let i = 0; i < 2000; i++) { const u = rng.normal(10, 3); rows.push([u + rng.normal(0, 2), 1.1 * u + rng.normal(0, 2)]); }
  const r = D.trackingCI(rows);
  const a = rows.map(x => x[0]), b = rows.map(x => x[1]), n = rows.length;
  approx(r.var1, D.variance(a) / n, 1e-9, 'Var(X̄1)');
  approx(r.var2, D.variance(b) / n, 1e-9, 'Var(X̄2)');
  approx(r.covariance, D.covariance(a, b) / n, 1e-9, 'Cov');
  approx(r.se, Math.sqrt((D.variance(a) + D.variance(b) - 2 * D.covariance(a, b)) / n), 1e-9, 'SE');
  approx(r.se, r.naive.se, 1e-9, '无缺失时与朴素方法一致');
  assert.ok(r.ci[1] - r.ci[0] < r.ciNoCov[1] - r.ciNoCov[0], '正协方差使区间变窄');
  approx(r.mean1, D.mean(a), 1e-12);
  approx(r.change, D.mean(b) - D.mean(a), 1e-12);
  // 有缺失时：用完整用户子集手工复算朴素估计
  const miss = rows.map((x, i) => (i % 3 === 0 ? [null, x[1]] : x));
  const m = D.trackingCI(miss);
  assert.equal(m.naive.n, 2000 - Math.ceil(2000 / 3));
  const comp = miss.filter(x => x[0] !== null);
  approx(m.naive.covariance, D.covariance(comp.map(x => x[0]), comp.map(x => x[1])) / comp.length, 1e-12);
  assert.ok(m.se > 0 && isFinite(m.se));
  assert.throws(() => D.trackingCI([[null, null], [1, null]]), /至少需要 3/);
});

test('交叉设计：GLS 解满足正规方程 MᵀΣ⁻¹(X − Mθ) = 0，方差为 Fisher 信息的逆', () => {
  const g = D.generateCrossover(800, 2);
  const r = D.crossoverCI(g.group1, g.group2);
  const [x11, x12, x21, x22] = r.X;
  // 独立实现：4×4 矩阵逐项算 ΣX⁻¹(X − Mθ)，再左乘 Mᵀ
  const theta = [r.theta1.est, r.theta2.est, r.delta.est];
  const mu = [theta[0] + theta[2], theta[1], theta[0], theta[1] + theta[2]];
  const resid = r.X.map((x, i) => x - mu[i]);
  const Si = D.matInverse(r.sigma);
  const w = [0, 0, 0, 0];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) { w[i] += Si[i][j] * resid[j]; w[2 + i] += Si[i][j] * resid[2 + j]; }
  approx(w[0] + w[2], 0, 1e-6, 'θ1 的正规方程');
  approx(w[1] + w[3], 0, 1e-6, 'θ2 的正规方程');
  approx(w[0] + w[3], 0, 1e-6, 'Δ 的正规方程');
  // 两组估计接近：组 I 的差分 x11 − x12 与组 II 的差分 x22 − x21 都应接近 Δ̂
  const avgDiff = ((x11 - x12) + (x22 - x21)) / 2;
  approx(r.delta.est, avgDiff, 0.05, 'GLS 估计接近两组差分的平均');
  // Var(θ̂) = (MᵀΣX⁻¹M)⁻¹ 的对角元
  const parts = [r.theta1, r.theta2, r.delta];
  for (let i = 0; i < 3; i++) approx(Math.pow(parts[i].se, 2), r.cov[i][i], 1e-15, 'Var(θ̂_i) = 信息矩阵逆的对角元');
  assert.ok(r.delta.ci[0] < r.delta.est && r.delta.ci[1] > r.delta.est);
  assert.throws(() => D.crossoverCI([[1, 2]], g.group2), /至少需要 3/);
});

test('交叉设计：论文 §5.3 数据下 ATE 估计接近真值 6.59，估计标准误接近真实标准差', () => {
  const reps = 200, est = [], se = [];
  for (let m = 0; m < reps; m++) {
    const g = D.generateCrossover(400, 613 * m + 1), r = D.crossoverCI(g.group1, g.group2);
    est.push(r.ate.est); se.push(r.ate.se);
  }
  approx(D.mean(est), 6.59, 0.12, '平均 ATE 估计');
  approx(D.mean(se), Math.sqrt(D.variance(est)), 0.02, '平均 SE vs 真实 SD');
});

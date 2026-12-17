'use strict';
// 复现论文 Table 1–4 的模拟（Node）：node simulate.js [--quick] [--M 10000] [--only 1,2,3,4]
// --quick 使用较小的重复次数，几十秒内跑完；默认按论文的重复次数。
// Table 3 的 bootstrap 每次重排全部观测，Nu = 10000 时计算量过大，只对 Nu ≤ 1000 运行。
const D = require('./delta.js');

const args = process.argv.slice(2);
const quick = args.includes('--quick');
const M = Number(args[args.indexOf('--M') + 1]) || 10000;
const only = (args.includes('--only') ? args[args.indexOf('--only') + 1] : '1,2,3,4').split(',').map(Number);
const pct = x => x.toFixed(1).padStart(6) + '%';
const num = (x, d) => (isFinite(x) ? x.toFixed(d) : 'n/a').padStart(8);
const between = (lo, hi, t) => t >= lo && t <= hi;

// ---------------------------------------------------------------------------
// Table 1：百分比变化置信区间的覆盖率
// ---------------------------------------------------------------------------
function table1() {
  console.log('\nTable 1  95% CI coverage（论文值：Normal 20 = 0.9563/0.9421/0.9422/0.9426/0.9426，Poisson 20 = 0.9400/0.9322/0.9370/0.9341/0.9396）');
  console.log('Model      n   Fieller   Delta  Delta(BC) Edgeworth Edgeworth(BC)');
  for (const model of ['normal', 'poisson', 'bernoulli']) {
    for (const n of [20, 50, 200, 2000]) {
      const reps = quick ? Math.min(M, 2000) : M, cov = [0, 0, 0, 0, 0];
      for (let m = 0; m < reps; m++) {
        const g = D.generateRatio(n, model, 7919 * m + 17), r = D.ratioInference(g.control, g.treatment);
        const t = g.truth;
        cov[0] += r.ciFieller && between(r.ciFieller[0], r.ciFieller[1], t);
        cov[1] += between(r.ci[0], r.ci[1], t);
        cov[2] += between(r.ciBC[0], r.ciBC[1], t);
        cov[3] += between(r.ciEdgeworth[0], r.ciEdgeworth[1], t);
        cov[4] += between(r.ciEdgeworthBC[0], r.ciEdgeworthBC[1], t);
      }
      console.log(`${model.padEnd(9)} ${String(n).padStart(4)}  ${cov.map(c => pct(100 * c / reps)).join(' ')}`);
    }
  }
}

// ---------------------------------------------------------------------------
// Table 2：集群随机化，方差估计的对比（论文：Delta SD 0.00895 / SE 0.00908；Naive SE 0.00522）
// ---------------------------------------------------------------------------
function table2() {
  const reps = quick ? 300 : 1000, K = 1000;
  const est = { naive: [], delta: [] }, se = { naive: [], delta: [] };
  for (let m = 0; m < reps; m++) {
    const g = D.generateCluster(K, 1103 * m + 3);
    const r = D.clusterInference(D.summarizeClusters(g.ids, g.values));
    est.delta.push(r.est); se.delta.push(r.se);
    est.naive.push(r.est); se.naive.push(r.naive.se);
  }
  console.log(`\nTable 2  集群随机化，K = ${K}，${reps} 次重复（真值 0.667；论文：Naive SD 0.00895 SE 0.00522；Delta SD 0.00895 SE 0.00908）`);
  console.log('Method        Estimate   SD(True)  Avg. SE');
  for (const k of ['naive', 'delta']) {
    console.log(`${k.padEnd(12)} ${num(D.mean(est[k]), 3)}    ${num(Math.sqrt(D.variance(est[k])), 5)}   ${num(D.mean(se[k]), 5)}`);
  }
}

// ---------------------------------------------------------------------------
// Table 3：分位数 outer CI 的覆盖率（论文：Normal 100/1000/10000 = 0.9465/0.9549/0.9500 (pre)，0.9369/0.9506/0.9482 (post)；
//          Log-normal = 0.9198/0.9474/0.9482 (pre)，0.9049/0.9421/0.9479 (post)）
// ---------------------------------------------------------------------------
function trueQuantile(dist) {
  if (dist === 'normal') return Math.SQRT2 * D.normalQuantile(0.95);     // X_i + X_u ~ N(0, 2)
  const g = D.generateQuantile(1000000, 'lognormal', 2024);                // 10^7 观测的经验分位数
  return D.quantileCI(g.values, null, 0.95).quantile;
}

function table3() {
  // 默认 2000 次：bootstrap 每次重排全部观测，按论文的 10000 次要跑数小时；--M 可调
  const reps = quick ? 300 : Math.min(M, 2000), NB = quick ? 100 : 1000;
  console.log(`\nTable 3  95% 分位数 CI 覆盖率，${reps} 次重复，bootstrap ${NB} 次（大样本估计真值）`);
  console.log('Distribution   Nu  Bootstrap  Outer(pre)  Outer(post)');
  for (const dist of ['normal', 'lognormal']) {
    const truth = trueQuantile(dist);
    for (const Nu of [100, 1000, 10000]) {
      const repsN = Nu >= 10000 ? Math.round(reps / 2.5) : reps;
      const rng = D.makeRng(99 + Nu);
      let cb = 0, cpre = 0, cpost = 0;
      for (let m = 0; m < repsN; m++) {
        const g = D.generateQuantile(Nu, dist, 7919 * m + Nu);
        const r = D.quantileCI(g.values, g.ids, 0.95);
        if (r.ciPre) cpre += between(r.ciPre[0], r.ciPre[1], truth);
        cpost += between(r.ciPost[0], r.ciPost[1], truth);
        // 非参数 bootstrap：有放回重抽用户
        if (Nu > 1000) continue;
        const users = {};
        g.ids.forEach((id, i) => { (users[id] = users[id] || []).push(g.values[i]); });
        const keys = Object.keys(users), boots = [];
        for (let b = 0; b < NB; b++) {
          const sample = [];
          for (let u = 0; u < keys.length; u++) {
            const obs = users[keys[Math.floor(rng.next() * keys.length)]];
            for (const v of obs) sample.push(v);
          }
          boots.push(D.quantileCI(sample, null, 0.95).quantile);
        }
        boots.sort((a, b) => a - b);
        const lo = boots[Math.floor(NB * 0.025)], hi = boots[Math.floor(NB * 0.975)];
        cb += between(lo, hi, truth);
      }
      const boot = Nu > 1000 ? '    n/a' : pct(100 * cb / repsN);
      console.log(`${dist.padEnd(12)} ${String(Nu).padStart(5)}  ${boot}    ${pct(100 * cpre / repsN)}    ${pct(100 * cpost / repsN)}`);
    }
  }
}

// ---------------------------------------------------------------------------
// Table 4：交叉设计（论文：Delta 行 真值 6.592，SD 0.1573，估计 6.593，SE 0.1568）
// ---------------------------------------------------------------------------
function table4() {
  const reps = quick ? 300 : 1000, est = [], se = [];
  for (let m = 0; m < reps; m++) {
    const g = D.generateCrossover(1000, 3301 * m + 11);
    const r = D.crossoverCI(g.group1, g.group2);
    est.push(r.ate.est); se.push(r.ate.se);
  }
  console.log(`\nTable 4  交叉设计，每组 1000 用户，${reps} 次重复（论文：Ground Truth 6.592，SD 0.1573，Estimate 6.593，SE 0.1568）`);
  console.log(`Delta method   Estimate ${num(D.mean(est), 3)}   SD(True) ${num(Math.sqrt(D.variance(est)), 4)}   Avg. SE ${num(D.mean(se), 4)}`);
}

if (only.includes(1)) table1();
if (only.includes(2)) table2();
if (only.includes(3)) table3();
if (only.includes(4)) table4();

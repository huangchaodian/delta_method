(function () {
  'use strict';
  var D = window.DeltaMethod;
  var $ = function (id) { return document.getElementById(id); };
  var state = { tab: 'ratio' };

  // ---------------------------------------------------------------------------
  // 格式化
  // ---------------------------------------------------------------------------
  function fmt(x, d) {
    if (x === null || x === undefined || !isFinite(x)) return '—';
    if (d === undefined) d = 4;
    if (x !== 0 && Math.abs(x) < 1e-4) return x.toExponential(2);
    return x.toFixed(d);
  }
  function pct(x, d) { return isFinite(x) ? (100 * x).toFixed(d === undefined ? 2 : d) + '%' : '—'; }
  function ci(a) { return a ? '[' + a.map(function (v) { return fmt(v, 4); }).join(', ') + ']' : '—'; }
  function esc(s) { return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;'); }

  // ---------------------------------------------------------------------------
  // 解析
  // ---------------------------------------------------------------------------
  function splitLine(line) {
    var sep = /\t/.test(line) ? /\t+/ : /[,，;；]/.test(line) ? /[,，;；]+/ : /\s+/;
    return line.split(sep).map(function (s) { return s.trim(); });
  }
  function isBlankToken(s) { return s === '' || /^(na|n\/a|null|nan|-|—|\?)$/i.test(s); }

  /** 每行一个数 → 数字数组（跳过非数字行，如表头）。 */
  function parseList(text) {
    var out = [], skipped = 0, lines = text.split(/\r?\n/);
    for (var i = 0; i < lines.length; i++) {
      var line = lines[i].trim();
      if (!line) continue;
      var v = Number(line.replace(/,/g, ''));
      if (isFinite(v)) out.push(v); else skipped++;
    }
    return { values: out, skipped: skipped };
  }

  /** 每行若干列 → 二维数组，空单元格为 null（表示缺失）。 */
  function parseRows(text, minCols, maxCols) {
    var rows = [], skipped = 0, lines = text.split(/\r?\n/), header = null;
    for (var i = 0; i < lines.length; i++) {
      var line = lines[i].trim();
      if (!line) continue;
      var cells = splitLine(line);
      if (cells.length > maxCols) cells = cells.slice(0, maxCols);
      while (cells.length < maxCols) cells.push('');
      var nonEmpty = cells.filter(function (c) { return c !== ''; });
      var allNumeric = nonEmpty.every(function (c) { return isBlankToken(c) || isFinite(Number(c)); });
      if (!allNumeric) {
        if (header === null && rows.length === 0) { header = cells; skipped++; continue; }
        skipped++; continue;
      }
      rows.push(cells.map(function (c) { return isBlankToken(c) ? null : Number(c); }));
    }
    return { rows: rows, skipped: skipped };
  }

  /** 首列是集群 id（字符串或数字），其余列是数值。 */
  function parseClustered(text) {
    var lines = text.split(/\r?\n/), ids = [], values = [], skipped = 0;
    for (var i = 0; i < lines.length; i++) {
      var line = lines[i].trim();
      if (!line) continue;
      var cells = splitLine(line);
      var v = cells.length >= 2 ? Number(cells[1]) : Number(cells[0]);
      if (!isFinite(v)) { skipped++; continue; }
      ids.push(cells.length >= 2 ? cells[0] : null);
      values.push(v);
    }
    return { ids: ids, values: values, skipped: skipped };
  }

  function showMsg(text) {
    var el = $('parseMsg');
    if (!text) { el.hidden = true; return; }
    el.textContent = text; el.hidden = false;
  }
  function showError(text) {
    var el = $('error');
    if (!text) { el.hidden = true; return; }
    el.textContent = text; el.hidden = false;
    $('results').hidden = true; $('empty').hidden = true;
  }

  // ---------------------------------------------------------------------------
  // 四个页签
  // ---------------------------------------------------------------------------
  var TABS = {
    ratio: {
      title: '样本数据', hint: '对照组、实验组各一个文本框，每行一个观测值。支持逗号 / 空格 / Tab 分隔，可带表头。',
      inputs: [
        { key: 'control', label: '对照组 X', cls: 'control', placeholder: 'x\n1.02\n0.98\n1.10' },
        { key: 'treatment', label: '实验组 Y', cls: 'treatment', placeholder: 'y\n1.12\n1.05\n1.21' }
      ],
      fields: { paired: true },
      sim: {
        desc: '§2.3：n 个 i.i.d. 观测，对照组 X 与实验组 Y',
        grid: [
          { id: 'simN', label: '每组样本量 n', value: 200 },
          { id: 'simModel', label: '分布模型', type: 'select', options: [['normal', 'Normal(1, 0.1) vs Normal(1.1, 0.1)'], ['poisson', 'Poisson(1) vs Poisson(1.1)'], ['bernoulli', 'Bernoulli(0.5) vs Bernoulli(0.6)']] }
        ],
        truth: '真实百分比变化 Δ%：Normal / Poisson = 10%，Bernoulli = 20%',
        generate: function (seed) {
          var g = D.generateRatio(num('simN', 200), $('simModel').value, seed);
          return { control: g.control, treatment: g.treatment };
        }
      },
      example: function () {
        return {
          control: [1.02, 0.98, 1.10, 0.95, 1.07, 0.99, 1.03, 0.96, 1.08, 1.01, 0.97, 1.04],
          treatment: [1.12, 1.05, 1.21, 1.04, 1.17, 1.08, 1.13, 1.06, 1.18, 1.10, 1.05, 1.15]
        };
      },
      run: runRatio
    },
    cluster: {
      title: '样本数据', hint: '每行一条观测：<code>集群 id, 观测值</code>。随机化单元是集群（用户 / 组织），分析单元是其内部的观测（页面 / 请求）。',
      inputs: [
        { key: 'cluster', label: '观测', cls: 'control', placeholder: 'cluster,value\nu1,1\nu1,0\nu2,1' }
      ],
      fields: {},
      sim: {
        desc: '§3.3：K 个集群分小 / 中 / 大三类，观测为 Bernoulli',
        grid: [{ id: 'simK', label: '集群数 K', value: 300 }],
        truth: '真值 E(Ȳ) = 0.667',
        generate: function (seed) {
          var g = D.generateCluster(num('simK', 300), seed);
          return { cluster: g.ids.map(function (id, i) { return id + ',' + g.values[i]; }).join('\n') };
        }
      },
      example: function () {
        var rows = [];
        var data = [['u1', [1, 0, 1]], ['u2', [0, 0, 0, 0]], ['u3', [1, 1, 1, 1, 1, 1]], ['u4', [0, 1]], ['u5', [1, 1, 1, 1, 1, 1, 1, 1]], ['u6', [0, 0, 0]]];
        data.forEach(function (c) { c[1].forEach(function (v) { rows.push(c[0] + ',' + v); }); });
        return { cluster: rows.join('\n') };
      },
      run: runCluster
    },
    quantile: {
      title: '样本数据', hint: '每行一个观测值（i.i.d.），或 <code>集群 id, 观测值</code>（随机化单元高于分析单元时，自动做集群调整）。',
      inputs: [
        { key: 'quantile', label: '观测', cls: 'control', placeholder: 'value 或 cluster,value\n212.4\nu1,198.0\nu1,240.1' }
      ],
      fields: { p: true },
      sim: {
        desc: '§4.3：Nu 个用户各 1~10 条观测，观测 = X_i + X_u',
        grid: [
          { id: 'simNu', label: '用户数 Nu', value: 500 },
          { id: 'simDist', label: '分布', type: 'select', options: [['normal', 'Normal'], ['lognormal', 'Log-normal（重尾）']] }
        ],
        truth: 'Normal 时观测 ~ N(0, 2)，95% 分位数真值 = 2.326',
        generate: function (seed) {
          var g = D.generateQuantile(num('simNu', 500), $('simDist').value, seed);
          return { quantile: g.ids.map(function (id, i) { return id + ',' + g.values[i].toFixed(3); }).join('\n') };
        }
      },
      example: function () {
        var rows = [], data = [['u1', [198.0, 240.1]], ['u2', [205.5]], ['u3', [180.2, 310.7, 222.9]], ['u4', [201.3, 195.8]], ['u5', [250.0, 219.4, 187.6]]];
        data.forEach(function (c) { c[1].forEach(function (v) { rows.push(c[0] + ',' + v.toFixed(1)); }); });
        return { quantile: rows.join('\n') };
      },
      run: runQuantile
    },
    missing: {
      title: '样本数据', hint: '每行一个用户：<code>第 1 期, 第 2 期</code>，缺失的格子留空（或写 NA）。',
      inputs: [
        { key: 'g1', label: '组 I（第 1 期实验）', cls: 'treatment', placeholder: 'period1,period2\n12.3,13.1\n,14.0' },
        { key: 'g2', label: '组 II（第 2 期实验）', cls: 'control', placeholder: 'period1,period2\n11.9,13.5\n10.2,' }
      ],
      fields: { mode: true },
      sim: {
        desc: '§5.3：用户效应 u~N(10,3)，处理效应与参与度相关，缺失概率与参与度相关',
        grid: [{ id: 'simUsers', label: '每组用户数', value: 300 }],
        truth: '真值 ATE ≈ 6.59（完整数据下为 5，缺失机制使观测到的效应偏大）',
        generate: function (seed) {
          var g = D.generateCrossover(num('simUsers', 300), seed);
          return { g1: rowsToText(g.group1), g2: rowsToText(g.group2) };
        }
      },
      example: function () {
        return {
          g1: [[12.3, 13.1], [null, 14.0], [9.8, 11.2], [15.1, 14.6], [10.4, null], [13.3, 15.0], [8.9, 10.1], [null, 12.7], [11.6, 13.8], [14.2, 15.9]],
          g2: [[11.9, 13.5], [10.2, null], [12.6, 14.4], [null, 11.8], [9.1, 10.3], [15.3, 17.1], [10.8, 12.0], [13.5, null], [11.1, 12.6], [14.8, 16.2]]
        };
      },
      run: runMissing
    }
  };

  function num(id, fallback) { var v = Number($(id).value); return isFinite(v) ? v : fallback; }
  function rowsToText(rows) {
    return rows.map(function (r) { return [(r[0] === null ? '' : r[0].toFixed(2)), (r[1] === null ? '' : r[1].toFixed(2))].join(','); }).join('\n');
  }
  function listToText(a) { return a.map(function (v) { return String(v); }).join('\n'); }
  function fillInputs(obj) {
    Object.keys(obj).forEach(function (key) {
      var el = $('in_' + key);
      if (el) el.value = Array.isArray(obj[key]) ? listToText(obj[key]) : obj[key];
    });
  }

  // ---------------------------------------------------------------------------
  // 渲染
  // ---------------------------------------------------------------------------
  function kpi(label, value, sub, solid) {
    return '<div class="kpi"><div class="kpi-label">' + label + '</div><div class="kpi-value' + (solid ? ' solid' : '') + '">' + value + '</div><div class="kpi-label">' + (sub || '') + '</div></div>';
  }
  function table(title, columns, rows, highlight) {
    var html = '<h3>' + title + '</h3><table class="' + (highlight !== undefined ? 'compare' : '') + '"><thead><tr>';
    columns.forEach(function (c) { html += '<th>' + c + '</th>'; });
    html += '</tr></thead><tbody>';
    rows.forEach(function (r) {
      html += '<tr>' + r.map(function (cell, j) { return '<td' + (j === highlight ? ' class="hl"' : '') + '>' + cell + '</td>'; }).join('') + '</tr>';
    });
    return html + '</tbody></table>';
  }
  function step(title, lines) {
    return '<div class="fx-step"><div class="fx-title">' + title + '</div>' +
      lines.map(function (l) { return '<div class="mono">' + l + '</div>'; }).join('') + '</div>';
  }
  function render(res) {
    showError('');
    $('empty').hidden = true;
    $('results').hidden = false;
    $('kpis').className = 'kpis' + (res.kpis.length === 3 ? ' three' : '');
    $('kpis').innerHTML = res.kpis.join('');
    $('tables').innerHTML = res.tables.join('');
    $('stepsBody').innerHTML = res.steps.join('');
  }

  // ---------------------------------------------------------------------------
  // §2 百分比变化
  // ---------------------------------------------------------------------------
  function runRatio() {
    var c = parseList($('in_control').value), t = parseList($('in_treatment').value);
    var paired = $('paired').value === '1';
    if (c.values.length < 2 || t.values.length < 2) throw new Error('对照组和实验组各至少需要 2 个样本');
    if (paired && c.values.length !== t.values.length) throw new Error('配对样本要求两组长度相等');
    var r = D.ratioInference(c.values, t.values, { paired: paired, alpha: num('alpha', 0.05) });
    var skipped = c.skipped + t.skipped;
    showMsg(skipped ? '已跳过 ' + skipped + ' 行非数值内容（如表头）' : '');

    var methods = [
      ['Delta 法 (4)', r.est, r.ci, false],
      ['Delta + 偏差校正（Alg.1，推荐）', r.estBC, r.ciBC, true],
      ['Edgeworth 展开', r.est, r.ciEdgeworth, false],
      ['Edgeworth + 偏差校正', r.estBC, r.ciEdgeworthBC, false]
    ];
    if (r.ciFieller) methods.unshift(['Fieller 区间 (2)', (r.ciFieller[0] + r.ciFieller[1]) / 2, r.ciFieller, false]);
    var rows = methods.map(function (m) {
      var w = m[2][1] - m[2][0];
      return [m[0], pct(m[1]), '[' + pct(m[2][0]) + ', ' + pct(m[2][1]) + ']', fmt(w, 4)];
    });
    return {
      kpis: [
        kpi('百分比变化 Δ̂%', pct(r.est), 'Ȳ/X̄ − 1 = ' + fmt(r.ratio, 4) + ' − 1', true),
        kpi('偏差校正后', pct(r.estBC), 'bc = ' + fmt(r.biasCorrection, 5)),
        kpi('标准误', fmt(r.se, 5), '95% CI 宽度 ' + fmt(2 * r.z * r.se, 5)),
        kpi('样本量', r.nx + ' / ' + r.ny, paired ? '配对，ρ = ' + fmt(r.sxy / Math.sqrt(r.sx2 * r.sy2), 3) : '对照组 / 实验组，独立')
      ],
      tables: [
        table('百分比变化的 100(1−α)% 置信区间', ['方法', '点估计', '区间', '区间宽度'], rows),
        r.ciFieller ? '' : table('Fieller 区间', ['说明'], [['两组样本量不等时不计算 Fieller 区间（论文公式要求两组等长）']])
      ],
      steps: [
        step('1. 样本统计量', [
          'x̄ = ' + fmt(r.xbar, 5) + '，ȳ = ' + fmt(r.ybar, 5),
          's²x = ' + fmt(r.sx2, 6) + '，s²y = ' + fmt(r.sy2, 6) + (paired ? '，sxy = ' + fmt(r.sxy, 6) : '，sxy = 0（两组独立）')
        ]),
        step('2. Delta 法方差 (4)：W = Y/μx − μy·X/μx²，Var(Δ̂%) = Var(W)/n', [
          'Var(W) = s²y/x̄² − 2·(ȳ/x̄)·sxy/x̄² + (ȳ/x̄)²·s²x/x̄² = ' + fmt(r.se * r.se * r.n, 6),
          'SE = √(Var(W)/' + r.n + ') = ' + fmt(r.se, 6) + '，z(1−α/2) = ' + fmt(r.z, 4)
        ]),
        step('3. Delta 法区间 (4)：Δ̂% ± z·SE', ['[' + pct(r.ci[0]) + ', ' + pct(r.ci[1]) + ']']),
        step('4. 偏差校正（Alg.1）：bc = (ȳ/x̄³·s²x − sxy/x̄²)/n', [
          'bc = ' + fmt(r.biasCorrection, 6) + '，校正后点估计 = ' + pct(r.estBC),
          '[' + pct(r.ciBC[0]) + ', ' + pct(r.ciBC[1]) + ']'
        ]),
        step('5. Edgeworth 展开：F(t) = Φ(t) − κw/(6√n)·(t²−1)φ(t)', [
          'κw = ' + fmt(r.skew, 4) + '，ν(α/2) = ' + fmt(r.nu[0], 4) + '，ν(1−α/2) = ' + fmt(r.nu[1], 4) + '（正态：' + fmt(-r.z, 4) + ', ' + fmt(r.z, 4) + '）',
          '区间 = [' + pct(r.ciEdgeworthBC[0]) + ', ' + pct(r.ciEdgeworthBC[1]) + ']'
        ]),
        r.fieller ? step('6. Fieller 区间 (2)', [
          't(1−α/2, n−1) = ' + fmt(r.fieller.t, 4) + '，g = t²·s²x/(n·x̄²) = ' + fmt(r.fieller.g, 4) + (r.ciFieller ? '' : '（g ≥ 1，区间无界）'),
          r.ciFieller ? '区间 = [' + pct(r.ciFieller[0]) + ', ' + pct(r.ciFieller[1]) + ']' : ''
        ]) : ''
      ]
    };
  }

  // ---------------------------------------------------------------------------
  // §3 集群随机化
  // ---------------------------------------------------------------------------
  function runCluster() {
    var d = parseClustered($('in_cluster').value);
    if (d.values.length < 2) throw new Error('至少需要 2 条观测');
    var clusters = D.summarizeClusters(d.ids, d.values);
    var alpha = num('alpha', 0.05), r = D.clusterInference(clusters, alpha);
    showMsg(d.skipped ? '已跳过 ' + d.skipped + ' 行非数值内容' : '');
    return {
      kpis: [
        kpi('指标 Ȳ = ΣS/ΣN', fmt(r.est, 4), '点估计', true),
        kpi('Delta 法 SE', fmt(r.se, 5), alphaPct(alpha) + '% CI [' + fmt(r.ci[0], 4) + ', ' + fmt(r.ci[1], 4) + ']'),
        kpi('朴素 SE', fmt(r.naive.se, 5), '把观测当 i.i.d.'),
        kpi('集群数 K / 观测数 N', r.K + ' / ' + r.N, '集群规模 CV = ' + fmt(r.sizeCV, 3))
      ],
      tables: [
        table('方差估计对比', ['方法', '标准误', '95% 置信区间', '方差'], [
          ['朴素（观测 i.i.d.）', fmt(r.naive.se, 5), ci(r.naive.ci), fmt(r.naive.variance, 8)],
          ['Delta 法 (6)', fmt(r.se, 5), ci(r.ci), fmt(r.variance, 8)]
        ], 1),
        r.seRatio > 1 ? '<p class="notice">集群内相关使真实方差是朴素估计的 ' + fmt(r.seRatio * r.seRatio, 2) + ' 倍（标准误 ' + fmt(r.seRatio, 2) + ' 倍）——朴素方法会高估显著性。</p>' : '',
        table('集群规模分布', ['统计量', '值'], [
          ['平均规模 N̄', fmt(r.meanN, 3)], ['规模方差 s²N', fmt(r.varN, 3)], ['集群内和 S 的方差 s²S', fmt(r.varS, 4)], ['Cov(S, N)', fmt(r.covSN, 4)]
        ])
      ],
      steps: [
        step('1. 把指标写成集群级量的比率：Ȳ = ΣS/ΣN = S̄/N̄', [
          'S̄ = ' + fmt(r.meanS, 5) + '，N̄ = ' + fmt(r.meanN, 5) + '，Ȳ = ' + fmt(r.est, 5)
        ]),
        step('2. 集群级的样本方差与协方差（K = ' + r.K + '）', [
          's²S = ' + fmt(r.varS, 6) + '，s²N = ' + fmt(r.varN, 6) + '，sSN = ' + fmt(r.covSN, 6)
        ]),
        step('3. Delta 法 (6)：Var(Ȳ) = (s²S − 2·(S̄/N̄)·sSN + (S̄/N̄)²·s²N) / (K·N̄²)', [
          'Var(Ȳ) = ' + fmt(r.variance, 8) + '，SE = ' + fmt(r.se, 6) + '，z = ' + fmt(r.z, 4),
          '95% CI = [' + fmt(r.ci[0], 5) + ', ' + fmt(r.ci[1], 5) + ']'
        ]),
        step('4. 对照：把全部 N 条观测当作 i.i.d.', [
          's² = ' + fmt(r.naive.variance * r.N, 6) + '，Var = s²/N = ' + fmt(r.naive.variance, 8) + '，SE = ' + fmt(r.naive.se, 6)
        ])
      ]
    };
  }

  // ---------------------------------------------------------------------------
  // §4 分位数
  // ---------------------------------------------------------------------------
  function runQuantile() {
    var text = $('in_quantile').value, d = parseClustered(text), p = num('p', 0.95);
    var hasIds = d.ids.some(function (id) { return id !== null; });
    if (hasIds && !d.ids.every(function (id) { return id !== null; })) throw new Error('请统一使用 cluster,value 两列格式');
    if (d.values.length < 2) throw new Error('至少需要 2 个观测');
    var r = D.quantileCI(d.values, hasIds ? d.ids : null, p, num('alpha', 0.05));
    showMsg(d.skipped ? '已跳过 ' + d.skipped + ' 行非数值内容' : '');
    var alphaPct = Math.round(100 * (1 - r.alpha));
    var rows = [['i.i.d. outer CI', fmt(r.L, 1) + ' / ' + fmt(r.U, 1), ci(r.ciIid), fmt(r.ciIid[1] - r.ciIid[0], 3)]];
    if (r.ciPre) {
      rows.push(['outer CI + pre-adjust（推荐，小样本）', fmt(r.LPre, 1) + ' / ' + fmt(r.UPre, 1), ci(r.ciPre), fmt(r.ciPre[1] - r.ciPre[0], 3)]);
      rows.push(['outer CI + post-adjust（一次取三个 ntile）', fmt(r.L, 1) + ' / ' + fmt(r.U, 1) + ' × ' + fmt(r.correction, 3), ci(r.ciPost), fmt(r.ciPost[1] - r.ciPost[0], 3)]);
    }
    return {
      kpis: [
        kpi('p = ' + r.p + ' 分位数', fmt(r.quantile, 4), '第 ' + r.rank + ' 个次序统计量 X_(⌊np⌋)', true),
        kpi(alphaPct + '% 置信区间', ci(r.ciPre || r.ciIid), hasIds ? 'pre-adjust' : 'i.i.d.'),
        kpi('观测数 n', String(r.n), hasIds ? '集群数 K = ' + r.clustered.K : '无集群 id，按 i.i.d. 处理'),
        kpi('修正因子 σ/√(p(1−p))', r.correction ? fmt(r.correction, 3) : '—', r.correction ? '> 1 表示存在集群内相关' : '')
      ],
      tables: [table('分位数的 outer CI：先定秩 L、U，再取 X(L)、X(U)', ['方法', '秩 L / U', '置信区间', '宽度'], rows, 1)],
      steps: [
        step('1. 点估计：X_(⌊np⌋)', ['n·p = ' + fmt(r.n * r.p, 2) + ' → 秩 ' + r.rank + '，q̂ = ' + fmt(r.quantile, 5)]),
        step('2. i.i.d. outer CI：σ² = p(1−p)，L = n(p − z·σ/√n)，U = n(p + z·σ/√n) + 1', [
          'z = ' + fmt(r.z, 4) + '，L = ' + fmt(r.L, 2) + '，U = ' + fmt(r.U, 2) + ' → [' + fmt(r.ciIid[0], 4) + ', ' + fmt(r.ciIid[1], 4) + ']'
        ]),
        r.ciPre ? step('3. 集群调整：Y_i = I{X_i ≤ q̂}，按集群求和得 (N_i, S_i)，用 (6) 算 Var(Ȳ)，σ² = n·Var(Ȳ)', [
          'Var(Ȳ) = ' + fmt(r.clustered.variance, 8) + '，σ = ' + fmt(r.sigma, 4) + '，修正因子 = ' + fmt(r.correction, 4),
          'pre-adjust：L = ' + fmt(r.LPre, 2) + '，U = ' + fmt(r.UPre, 2) + ' → [' + fmt(r.ciPre[0], 4) + ', ' + fmt(r.ciPre[1], 4) + ']',
          'post-adjust：以 q̂ 为中心把 X(L)、X(U) 拉伸 ' + fmt(r.correction, 4) + ' 倍 → [' + fmt(r.ciPost[0], 4) + ', ' + fmt(r.ciPost[1], 4) + ']'
        ]) : ''
      ]
    };
  }

  // ---------------------------------------------------------------------------
  // §5 缺失数据 / 被试内
  // ---------------------------------------------------------------------------
  function runMissing() {
    var mode = $('mode').value, alpha = num('alpha', 0.05);
    if (mode === 'tracking') {
      var d = parseRows($('in_g1').value, 2, 2);
      var r = D.trackingCI(d.rows, alpha);
      showMsg(d.skipped ? '已跳过 ' + d.skipped + ' 行非数值内容' : '');
      return {
        kpis: [
          kpi('变化 X̄₂ − X̄₁', fmt(r.change, 4), pct(r.percentChange) + '（相对）', true),
          kpi('Delta 法 SE', fmt(r.se, 5), '含协方差项', true),
          kpi(alphaPct(alpha) + '% 置信区间', ci(r.ci), ''),
          kpi('用户数', String(r.n), '两期都出现的 ' + (r.naive ? r.naive.n : 0) + ' 人')
        ],
        tables: [
          table('协方差的处理方式对比', ['方法', '标准误', '置信区间'], [
            ['Delta 法（数据增广，用全部用户）', fmt(r.se, 5), ci(r.ci)],
            r.naive ? ['只用两期都出现的用户估计协方差', fmt(r.naive.se, 5), ci(r.naive.ci)] : '',
            ['忽略协方差（视为两期独立）', fmt(Math.sqrt(r.var1 + r.var2), 5), ci(r.ciNoCov)]
          ].filter(Boolean), 1),
          table('增广后均值向量的协方差（Delta 法）', ['', 'X̄₁', 'X̄₂'], [
            ['X̄₁', fmt(r.sigma[0][0], 7), fmt(r.sigma[0][1], 7)],
            ['X̄₂', fmt(r.sigma[1][0], 7), fmt(r.sigma[1][1], 7)]
          ])
        ],
        steps: [
          step('1. 数据增广：每行 (I₁, X₁, I₂, X₂)，缺失时 I = 0、X = 0', ['共 ' + r.n + ' 个用户；X̄₁ = ' + fmt(r.mean1, 4) + '，X̄₂ = ' + fmt(r.mean2, 4)]),
          step('2. 一阶展开：X̄_t/Ī_t ≈ 常数 + (X̄_t − μXt)/μIt − μXt·(Ī_t − μIt)/μIt²', [
            'Var(X̄₁) = ' + fmt(r.var1, 7) + '，Var(X̄₂) = ' + fmt(r.var2, 7) + '，Cov(X̄₁, X̄₂) = ' + fmt(r.covariance, 7)
          ]),
          step('3. Var(X̄₂ − X̄₁) = Var₁ + Var₂ − 2·Cov', [
            '= ' + fmt(r.variance, 7) + '，SE = ' + fmt(r.se, 6) + '，z = ' + fmt(r.z, 4) + ' → [' + fmt(r.ci[0], 4) + ', ' + fmt(r.ci[1], 4) + ']'
          ])
        ]
      };
    }
    var d1 = parseRows($('in_g1').value, 2, 2), d2 = parseRows($('in_g2').value, 2, 2);
    var r = D.crossoverCI(d1.rows, d2.rows, alpha);
    showMsg((d1.skipped + d2.skipped) ? '已跳过 ' + (d1.skipped + d2.skipped) + ' 行非数值内容' : '');
    function row(name, o) { return [name, fmt(o.est, 4), fmt(o.se, 4), ci(o.ci)]; }
    return {
      kpis: [
        kpi('处理效应 Δ̂', fmt(r.ate.est, 4), 'GLS，交叉设计', true),
        kpi('标准误', fmt(r.ate.se, 4), ''),
        kpi(alphaPct(alpha) + '% 置信区间', ci(r.ate.ci), ''),
        kpi('用户数', r.group[0].n + ' / ' + r.group[1].n, '组 I / 组 II')
      ],
      tables: [
        table('交叉设计：μ(θ) = (θ₁+Δ, θ₂, θ₁, θ₂+Δ)', ['参数', '估计', '标准误', '置信区间'], [
          row('θ₁（第 1 期基线）', r.theta1), row('θ₂（第 2 期基线）', r.theta2), row('Δ（处理效应）', r.delta)
        ], 1),
        table('对照：各组的简单差分', ['组', '实验期 − 对照期', '标准误'], [
          ['组 I（第 1 期实验）', fmt(r.groupDiff[0].est, 4), fmt(r.groupDiff[0].se, 4)],
          ['组 II（第 2 期实验）', fmt(r.groupDiff[1].est, 4), fmt(r.groupDiff[1].se, 4)]
        ])
      ],
      steps: [
        step('1. 每组每期指标仍是比率 X̄_it = ΣX/ΣI（缺失用增广处理），Delta 法给出 2×2 协方差矩阵', [
          '组 I：X̄₁₁ = ' + fmt(r.X[0], 4) + '，X̄₁₂ = ' + fmt(r.X[1], 4) + '；组 II：X̄₂₁ = ' + fmt(r.X[2], 4) + '，X̄₂₂ = ' + fmt(r.X[3], 4),
          '合并 Σ = [[' + fmt(r.sigma[0][0], 5) + ', ' + fmt(r.sigma[0][1], 5) + '], [' + fmt(r.sigma[1][0], 5) + ', ' + fmt(r.sigma[1][1], 5) + ']]，ΣX = diag(Σ, Σ)'
        ]),
        step('2. 线性模型 μ(θ) = Mθ，M = [[1,0,1],[0,1,0],[1,0,0],[0,1,1]]', ['X = (' + r.X.map(function (x) { return fmt(x, 3); }).join(', ') + ')']),
        step('3. GLS：θ̂ = (MᵀΣX⁻¹M)⁻¹ MᵀΣX⁻¹X，Var(θ̂) = (MᵀΣX⁻¹M)⁻¹', [
          'θ̂ = (' + fmt(r.theta1.est, 4) + ', ' + fmt(r.theta2.est, 4) + ', ' + fmt(r.delta.est, 4) + ')，SE(Δ̂) = ' + fmt(r.ate.se, 5)
        ])
      ]
    };
  }
  function alphaPct(alpha) { return Math.round(100 * (1 - alpha)); }

  // ---------------------------------------------------------------------------
  // 页签切换与输入框
  // ---------------------------------------------------------------------------
  function renderTab(name) {
    state.tab = name;
    var t = TABS[name];
    document.querySelectorAll('.tab').forEach(function (b) { b.classList.toggle('active', b.dataset.tab === name); });
    $('inputTitle').textContent = t.title;
    $('inputHint').innerHTML = t.hint;
    $('fieldPaired').hidden = !t.fields.paired;
    $('fieldP').hidden = !t.fields.p;
    $('fieldMode').hidden = !t.fields.mode;
    var body = '<div class="groups' + (t.inputs.length === 1 ? ' single' : '') + '">';
    t.inputs.forEach(function (inp) {
      body += '<div class="group"><div class="group-head"><span class="tag ' + inp.cls + '">' + inp.label + '</span><span class="count" id="count_' + inp.key + '">0 条</span></div>' +
        '<textarea id="in_' + inp.key + '" spellcheck="false" autocomplete="off" placeholder="' + esc(inp.placeholder).replace(/\n/g, '&#10;') + '"></textarea></div>';
    });
    $('inputBody').innerHTML = body + '</div>';
    var grid = '';
    t.sim.grid.forEach(function (f) {
      grid += '<label class="field"><span>' + f.label + '</span>';
      if (f.type === 'select') {
        grid += '<select id="' + f.id + '">' + f.options.map(function (o) { return '<option value="' + o[0] + '">' + o[1] + '</option>'; }).join('') + '</select>';
      } else {
        grid += '<input type="number" id="' + f.id + '" value="' + f.value + '" min="2" step="1">';
      }
      grid += '</label>';
    });
    grid += '<label class="field"><span>随机种子</span><input type="number" id="simSeed" value="7" min="0" step="1"></label>';
    $('simGrid').innerHTML = grid;
    $('simDesc').textContent = t.sim.desc;
    $('simTruth').textContent = t.sim.truth;
    showError(''); showMsg('');
    $('results').hidden = true; $('empty').hidden = false;
    t.inputs.forEach(function (inp) {
      var el = $('in_' + inp.key);
      el.addEventListener('input', update);
    });
    if (name === 'missing') updateGroupVisibility();
    update();
  }

  function updateGroupVisibility() {
    var crossover = $('mode').value === 'crossover';
    var g2 = $('in_g2').closest('.group');
    g2.hidden = !crossover;
    $('in_g1').closest('.group').querySelector('.tag').textContent = crossover ? '组 I（第 1 期实验）' : '用户';
  }

  function update() {
    var t = TABS[state.tab];
    t.inputs.forEach(function (inp) {
      var lines = $('in_' + inp.key).value.split(/\r?\n/).filter(function (l) { return l.trim(); }).length;
      $('count_' + inp.key).textContent = lines + ' 条';
    });
    try { render(t.run()); } catch (e) { showError(e.message); }
  }

  $('tabs').addEventListener('click', function (e) {
    var b = e.target.closest('.tab');
    if (b) renderTab(b.dataset.tab);
  });
  ['alpha', 'paired', 'p', 'mode'].forEach(function (id) { $(id).addEventListener('change', function () { if (id === 'mode') updateGroupVisibility(); update(); }); });
  $('btnExample').addEventListener('click', function () { fillInputs(TABS[state.tab].example()); update(); });
  function simulate() { fillInputs(TABS[state.tab].sim.generate(num('simSeed', 7))); update(); }
  $('btnSim').addEventListener('click', simulate);
  $('btnSim2').addEventListener('click', simulate);
  $('fileInput').addEventListener('change', function () {
    var file = this.files[0];
    if (!file) return;
    var reader = new FileReader();
    reader.onload = function () {
      var text = String(reader.result), t = TABS[state.tab];
      if (state.tab === 'ratio' || state.tab === 'missing') {
        // 两列 CSV → 按列拆到两个文本框
        var rows = parseRows(text, 2, 2).rows;
        if (rows.length && rows[0].length === 2) {
          fillInputs(state.tab === 'ratio'
            ? { control: rows.map(function (r) { return r[0]; }).filter(isFinite), treatment: rows.map(function (r) { return r[1]; }).filter(isFinite) }
            : { g1: rowsToText(rows), g2: $('in_g2').value });
        } else fillInputs(t.inputs.reduce(function (o, inp) { o[inp.key] = text; return o; }, {}));
      } else fillInputs(t.inputs.reduce(function (o, inp) { o[inp.key] = text; return o; }, {}));
      update();
    };
    reader.readAsText(file);
  });

  renderTab('ratio');
  fillInputs(TABS.ratio.example());
  update();
})();

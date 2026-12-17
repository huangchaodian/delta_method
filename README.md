# Delta Method in Metric Analytics 复现（纯 JavaScript）

复现论文 *Deng, Knoblich, Lu. "Applying the Delta Method in Metric Analytics: A Practical Guide with Novel Ideas". KDD 2018* 中的四个应用，并提供一个可输入样本数据的网页。

## 使用

```bash
node serve.js          # 打开 http://127.0.0.1:8080
node --test            # 运行单元测试
node simulate.js       # 复现论文 Table 1–4 的模拟（Table 3 的 bootstrap 较慢，可用 --only 1,2,4 或 --quick）
```

也可以直接用浏览器打开 `index.html`（无需服务器、无任何依赖）。

### 页面功能

四个页签对应论文的四节，每个页签都可以粘贴 / 导入自己的样本：

| 页签 | 输入格式 | 输出 |
|---|---|---|
| **1. 百分比变化**（§2） | 对照组、实验组各一列，每行一个数；可切换为配对样本 | Delta 法 (4)、Delta + 偏差校正（Alg.1）、Edgeworth 展开、Fieller 区间 (2) 的置信区间对比 |
| **2. 集群随机化**（§3） | 每行 `集群 id, 观测值` | Ȳ = ΣS/ΣN 的 Delta 法 (6) 标准误，与把观测当 i.i.d. 的朴素标准误对比 |
| **3. 分位数指标**（§4） | 每行一个观测值，或 `集群 id, 观测值`；分位数水平 p | X_(⌊np⌋) 及其 outer CI：i.i.d.、pre-adjust、post-adjust |
| **4. 缺失数据 / 被试内**（§5） | 每行 `第 1 期, 第 2 期`，缺失留空 | 跨期追踪：X̄₂ − X̄₁ 的区间（数据增广 + Delta 法协方差）；交叉设计：GLS 估计 θ₁、θ₂、处理效应 Δ |

- 支持逗号 / 空格 / Tab / 分号分隔，可带表头，非数值行自动跳过
- 「导入 CSV / TXT」把文件内容填入当前页签（百分比变化页签的两列 CSV 会拆成对照组 / 实验组）
- 「载入示例」是手写的小样本；「生成模拟数据」按论文各节的数据生成过程产生数据（可设随机种子），便于和论文的数值对照
- 「计算过程与公式」把当前数据代入论文公式逐步列出，可手工核对

## 方法

核心都是对比率 R = Ȳ/X̄ 做一阶 Taylor 展开（论文式 (3)）：

```
R − μy/μx ≈ (Ȳ − μy)/μx − μy·(X̄ − μx)/μx²
Var(R)   ≈ (s²y/x̄² − 2·(ȳ/x̄)·sxy/x̄² + (ȳ/x̄)²·s²x/x̄²) / n
```

| 章节 | 做法 |
|---|---|
| §2 百分比变化 | Δ̂% = Ȳ/X̄ − 1。偏差校正 bc = (ȳ/x̄³·s²x − sxy/x̄²)/n；Edgeworth 展开把 ±z 换成 F(t) = Φ(t) − κw/(6√n)(t²−1)φ(t) 的分位数（κw 为 W = Y/μx − μy·X/μx² 的偏度）；Fieller 区间按式 (2) |
| §3 集群随机化 | Ȳ = ΣS/ΣN = S̄/N̄ 是集群级 (N_i, S_i) 的比率，直接套上式，Var(Ȳ) = (s²S − 2(S̄/N̄)sSN + (S̄/N̄)²s²N)/(K·N̄²)（式 (6)） |
| §4 分位数 | Y_i = I{X_i ≤ q̂} 按集群求和，用 (6) 得 Var(Ȳ)，σ² = n·Var(Ȳ)。pre-adjust 用 σ 重算秩 L、U；post-adjust 用修正因子 σ/√(p(1−p)) 拉伸 i.i.d. 的 X(L)、X(U) |
| §5 缺失数据 | 每行增广为 (I₁, X₁, I₂, X₂)，缺失时 I = 0、X = 0；两期指标 X̄_t = ΣX/ΣI 仍是比率，梯度 g = (−X̄/Ī², 1/Ī)，协方差 = g'Σg。交叉设计用 μ(θ) = (θ₁+Δ, θ₂, θ₁, θ₂+Δ) 做 GLS |

## 与论文数值的对照

`node simulate.js` 按论文的模拟设置复现（括号内为论文值）：

| 表 | 指标 | 复现结果 |
|---|---|---|
| Table 1 | Delta / Delta(BC) / Edgeworth / Edgeworth(BC) 的 95% 覆盖率（n = 20~2000，M = 10000） | 如 Normal n=20：0.944 / 0.944 / 0.943 / 0.944（0.9421 / 0.9422 / 0.9426 / 0.9426）；Poisson n=20：0.932 / 0.937 / 0.933 / 0.938（0.9322 / 0.9370 / 0.9341 / 0.9396） |
| Table 2 | 集群随机化，K = 1000，1000 次重复 | Delta 法平均 SE 0.00909（0.00908），朴素 SE 0.00522（0.00522），真实 SD 0.00905（0.00895），估计 0.667（0.667） |
| Table 3 | 分位数 CI 覆盖率（500 次重复） | Log-normal Nu=100：bootstrap 0.858、pre 0.920、post 0.898（0.8551 / 0.9198 / 0.9049）；Normal Nu=1000：0.950 / 0.948 / 0.956（0.9500 / 0.9549 / 0.9506） |
| Table 4 | 交叉设计 ATE，每组 1000 用户 | 估计 6.603（6.593），真实 SD 0.154（0.1573），平均 SE 0.157（0.1568） |

与论文不一致之处：

- **Fieller 区间在 Poisson 小样本下覆盖率偏高**：n=20 时为 0.960，论文为 0.940（Normal n=20 为 0.957，论文 0.9563）。这里实现的是式 (2) 的标准形式（g = t²·s²x/(n·x̄²)，自由度 n−1）；论文的原始代码未能取得，差异可能来自其实现细节。论文本身推荐的是 Algorithm 1，不受影响。
- Table 2、Table 4 中混合效应模型（mixed effect）的行需要拟合 `lme4` 模型，未复现。
- Table 3 的 bootstrap 需要反复重排全部观测：Nu = 10000 时不运行，默认重复 2000 次（论文为 10000 次，可用 `--M` 调整）。

## 文件

| 文件 | 说明 |
|---|---|
| `delta.js` | 核心算法（浏览器全局 `DeltaMethod` / Node `require('./delta.js')`），含正态 / t 分布函数、Edgeworth 分位数、论文的数据生成过程 |
| `delta.test.js` | 单元测试：分布函数查表、公式逐项核对、覆盖率模拟、GLS 正规方程 |
| `simulate.js` | 复现论文 Table 1–4 |
| `index.html` `app.js` `styles.css` | 网页 |
| `serve.js` | 可选的本地静态服务器 |

### 在 Node 中使用

```js
const D = require('./delta.js');

// §2 Algorithm 1：百分比变化及其置信区间
const r = D.ratioInference(control, treatment, { alpha: 0.05 });
console.log(r.estBC, r.ciBC);

// §3 集群随机化：ids 为每条观测的集群 id
const c = D.clusterInference(D.summarizeClusters(ids, values));
console.log(c.est, c.se, c.naive.se);

// §4 分位数
const q = D.quantileCI(values, ids, 0.95);
console.log(q.quantile, q.ciPre, q.ciPost);

// §5 缺失数据：[第 1 期, 第 2 期]，缺失为 null
const t = D.trackingCI([[12.3, 13.1], [null, 14.0]]);
const x = D.crossoverCI(group1Rows, group2Rows);
console.log(t.change, t.ci, x.ate.est, x.ate.ci);
```

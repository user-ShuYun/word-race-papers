# Mathematical Research Drafts: Word Races, Prefix Matching, and Bernoulli Factories

本仓库收录了三篇相互关联的数学研究草稿（预印稿）及其 LaTeX 源码、数学附录、可复现 Python 验证脚本和离线交互演示页面。

> **声明 / Status Notice**
> 当前稿件为**研究草稿（Research Drafts）**，尚未正式投稿或完成同行评议。研究、证明、写作与验证程序主要由 AI 辅助/完成，公开前已剔除内部审稿材料、投稿信草稿、临时编译产物以及第三方受限模板文件。正式引用或投稿前，仍需人工独立核验全文与代码。

## 仓库目录 / Contents

| 目录 | 论文标题 | 核心内容 |
|---|---|---|
| [`01-waiting-time-reversals/`](01-waiting-time-reversals/) | *Waiting-time reversals in word races and their arithmetic fluctuations*<br>（词竞争中的等待时间逆序及其算术波动） | 通用版 PDF/LaTeX、复现脚本（`verify.py`、`check_excess.py`、`period_check.py`）与核验输出 |
| [`02-optimal-prefix-matching/`](02-optimal-prefix-matching/) | *Optimal prefix matching for Markov sources and finite partitions in word races*<br>（马尔可夫源的最优前缀匹配与词竞争中的有限分组） | 通用版 PDF/LaTeX、18 页数学附录（`boundary-note.pdf`/`.tex`）、复现脚本与核验输出 |
| [`03-prefix-couplings/`](03-prefix-couplings/) | *Optimal prefix couplings of finite-state Bernoulli factories*<br>（有限状态伯努利工厂最优前缀耦合的三分律） | 英文版与中文版 PDF/LaTeX、图表文件（`profiles.pdf`）、离线交互页（`experiment.html`）、复现脚本与说明 |

## 复现验证 / Reproducibility

所有验证脚本仅依赖 Python 标准库（参考环境：CPython 3.12，需 Python 3.9+），运行请勿添加 `-O` / `-OO` 以保留断言检查。

### 1. 逆序与算术波动 (`01-waiting-time-reversals`)

```bash
cd 01-waiting-time-reversals
python -I -B verify.py
python -I -B check_excess.py
python -I -B period_check.py
```

详情见 [`01-waiting-time-reversals/supplement-readme.txt`](01-waiting-time-reversals/supplement-readme.txt)。

### 2. 最优前缀匹配与有限分组 (`02-optimal-prefix-matching`)

```bash
cd 02-optimal-prefix-matching
python -I -B check_matching.py
python -I -B check_parts.py
python -I -B finite_parts.py --test
python -I -B finite_parts.py --stages 5 --list 35
python -I -B series_audit.py
python -I -B boundary_counts.py
python -I -B cutoffs.py
python -I -B rate.py
```

详情见 [`02-optimal-prefix-matching/supplement-readme.txt`](02-optimal-prefix-matching/supplement-readme.txt)。

### 3. 有限状态伯努利工厂最优前缀耦合 (`03-prefix-couplings`)

- 用浏览器直接打开 [`03-prefix-couplings/experiment.html`](03-prefix-couplings/experiment.html) 可离线体验算例。
- 详细阅读导引见 [`03-prefix-couplings/README.md`](03-prefix-couplings/README.md)。
- 复现实验可运行该目录下的 `python -I -B reproduce.py` 或 `python -I -B verify.py`。

## 编译 LaTeX / Building PDFs

各目录中的 `.tex` 源码均为自包含文件（使用 AMS 标准排版），可用 [Tectonic](https://tectonic-typesetting.github.io/) 或连续运行两次 `pdflatex` / `xelatex` 编译：

- `01-waiting-time-reversals/reversals.tex`：`pdflatex` 编译两次或 `tectonic reversals.tex`
- `02-optimal-prefix-matching/matching.tex`、`boundary-note.tex`：`pdflatex` 编译两次或 `tectonic`
- `03-prefix-couplings/prefix.tex`、`prefix-zh.tex`：推荐 `xelatex` 编译两次或 `tectonic`

## 已排除的内容 / Excluded Files

为保持仓库整洁并遵守许可与隐私原则，以下内容未包含在本仓库中：

- 内部审稿核查报告、人工复核表、词组比对记录、作者与来源工作记录
- 期刊投稿信草稿、资格咨询草稿、表单字段文件
- 第三方版权受限模板（如 Cambridge `cpc.cls`）
- 历史旧版本草稿、中间工作目录（`work/`、`tmp/`）、重复 `.zip` 压缩包与 `.log` 编译日志

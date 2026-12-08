# 单细胞研究中的统计单位：子宫内膜异位症免疫微环境

[English](README.md)

对子宫内膜异位症公开单细胞与空间数据所做的供者层面再分析的代码与派生结果，
并包含对同一统计问题的跨疾病校准研究。

作者：X. Wang, D. Yang, K. Liang, B. Xiong, J. Liao, Z. Wang —
遵义医科大学附属医院妇产科，贵州遵义。

---

## 要问的问题

同一供者的细胞并非彼此独立的观测，但病例—对照单细胞比较常以细胞而非供者为统计单位，而子宫内膜异位症研究
往往不报告统计单位。本工作测量合并细胞在公开病例—对照数据中对细胞类型组成的显著性夸大到什么程度，
并在事先确定的分析方案（`docs/ANALYSIS_PLAN_revision.md`；两份补充说明与偏离清单见 `docs/`）下，
以供者为单位重新分析子宫内膜异位症的免疫区室。

当前稿件摘要中的结果与结论：

> **结果：** 在打乱病例—对照标签时，合并细胞检验的假阳性率中位数为 84%，供者层面检验为 4%。
> 在供者层面检验有可能达到显著的情形中，合并细胞检验显著的结果有 68%（5,034 个中的 3,425 个）
> 在供者层面不成立；每组至少十名供者时为 61.5%。在子宫内膜异位症中，合并细胞在三个病例—对照队列中
> 均得到显著的 Treg 差异，但方向相反（比值比 1.84、1.27 与 0.63）。以供者为单位时没有一个队列存在差异，
> 合并比值比为 1.25（95% CI 0.96–1.62；P = 0.094）；这些数据只对至少 1.47 或至多 0.68 的比值有 80% 把握度。
> 十种免疫状态中只有肥大细胞通过多重校正，且该结果依赖单一队列。在同一女性内部，病灶中 NK 细胞占免疫细胞
> 的比例低于在位内膜（15 位中 12 位；q = 0.034）。病灶中较高的 M2 样巨噬细胞评分，在原作者的分割段质控后
> （三对；P = 0.25）或校正巨噬细胞含量后（P = 0.44）均不再成立。
>
> **结论：** 在病例—对照单细胞数据中，合并细胞检验存在系统性的校准失效。以供者为单位时，现有公开数据
> 无法证明子宫内膜异位症中存在 Treg 或巨噬细胞的改变；要确立这类改变，需要供者层面的检验和更多对照供者。

首次投稿时的分析以样本而非供者为单位，并报告了一项病灶巨噬细胞发现，当前版本已撤回该发现。
其脚本仍保留在 `scripts/` 以便对照；当前分析在 `scripts/revision/`。

---

## 目录结构

```
.
├── scripts/
│   ├── revision/                当前分析；运行顺序见 scripts/revision/README.md
│   └── ...                      首次投稿时的分析（已被取代）
├── results/
│   ├── tables/revision/         当前稿件中每个数字对应的源表
│   ├── figures/revision/final/  当前的图
│   └── tables/、figures/        首次投稿的输出
├── docs/                        分析方案、偏离清单与各分析报告
├── data/
│   ├── README.md                数据清单：登录号、用途、获取方式
│   ├── interim/                 派生中间文件，包括供者表
│   └── bulk/                    bulk 表达与生存矩阵
├── UNIT_OF_REPLICATION.md       可复用诊断工具的说明
├── environment.yml              conda 环境（python 3.11）
└── requirements.txt             pip 等价清单
```

## 如何运行

```bash
conda env create -f environment.yml && conda activate endo
export EAOC_SCRATCH_ROOT=/path/with/space   # 大型中间文件；默认 ./scratch
```

当前分析从仓库根目录按 `scripts/revision/README.md` 给出的顺序运行：数据获取、图谱、注释、供者层面检验、
GeoMx 再分析、校准基准、文献调查，以及图与补充表。

首次投稿时的分析（已被取代）运行方式如下；`scripts/run_all.py --list` 列出其步骤。

```bash
python scripts/00_download_data.py           # 将公开矩阵下载到 data/raw
python scripts/01_load_qc_integrate.py       # 质控、Harmony 整合、谱系注释
python scripts/05_statistics.py --part all   # 样本层面检验、把握度、方法比较
```

## 那个诊断工具

`scripts/unit_of_replication.py` 可把同一套检验用到任何数据集上。给它一张供者 × 细胞类型的表和一个分组标签，
它会同时跑合并细胞检验与供者层面检验，通过在供者层面置换分组标签来校准，并报告哪些"合并显著"的结果能够存活：

```python
from unit_of_replication import diagnose, risk_note
res = diagnose(df, donor="donor_id", group="group", cell_type="cell_type", case="case")
print(risk_note(res))
```

`UNIT_OF_REPLICATION.md` 说明了各个参数与小样本组所用的确切 Mann–Whitney 零分布。

## 数据

所有原始数据均为公开数据。`data/README.md` 列出每个登记号在分析中的用途与获取命令；
`scripts/00_download_data.py` 会从原始数据库获取。

## 许可与引用

代码以 MIT 许可发布（见 `LICENSE`）。第三方数据集仍受其原始提交者设定的条款约束。
若使用本代码，请按 `CITATION.cff` 引用。修订稿所对应的代码快照已在 Zenodo 存档：
https://doi.org/10.5281/zenodo.24976407。

## 字体

图件使用 Arial、11/10/9 pt 三级字号。Arial 需单独授权，此处不包含；
请把 `ARIAL.TTF`、`ARIALBD.TTF`、`ARIALI.TTF`、`ARIALBI.TTF` 放入 `assets/fonts/` 以完全复现排版。

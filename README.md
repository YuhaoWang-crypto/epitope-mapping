# EpiFunnel Platform (skeleton)

这是一个**“四级漏斗”线性表位 mapping**的“集成平台骨架”，目标是把你提到的几类开源/可安装工具串成一个可复现的端到端流程：

- ColabFold / localcolabfold：负责 **结构采样（pose generation）** 与 scFv:peptide 高通量扫描  
- DiscoTope-3.0：负责 **结构驱动的抗原表位倾向粗筛**（可直接用 AlphaFold 预测结构）  
- AbEpiTope-1.0：负责对 AlphaFold 预测的 Ab–Ag 复合物做 **后验界面可信度打分（rescoring）**  
- （可选）IEDB B-cell standalone：包含 **BepiPred-2.0** 的离线实现，但需要额外依赖 NetSurfP 1.0d（见下文）

> 说明：此仓库是一个“可落地的工程化起点”，并不是开箱即用的一键安装包。真正的一键平台通常需要你在目标机器上安装/容器化 ColabFold 与 PyTorch Geometric 生态（两套 CUDA/依赖），再用工作流管理器（Snakemake/Nextflow）串起来。

---

## 为什么推荐“两套环境 + 一个调度器”的集成方式？

- **ColabFold**（JAX/AlphaFold2）与 **AbEpiTope/DiscoTope**（PyTorch + PyG）对 CUDA / Python / 库版本的要求差异很大。  
- AbEpiTope 官方 README 明确要求 Python 3.9 / PyTorch 1.11 / CUDA 11.3 / PyG，并强调不要随意升级版本，否则会破坏兼容性。  
- DiscoTope-3.0 也提供了与 AbEpiTope 类似的推荐环境（Python 3.9 / PyTorch 1.11 / CUDA 11.3 / PyG）。  
- 因此工程上最稳妥的方式是：**colabfold_env**（JAX） + **inverse_env**（PyTorch/PyG），然后用 Snakemake/Nextflow/脚本做 orchestration。  

---

## 你可以用它做什么？

### 1) 生成 scFv:peptide 扫描用 FASTA（Level B）
```bash
pip install -e .

epifunnel prep \
  --antigen examples/antigen.fasta \
  --antibody examples/scfv.fasta \
  --out runs/demo \
  --length 15 \
  --stride 5
```

会生成：
- `runs/demo/levelB_peptides.fasta`：每条记录是 `scFv:PEPTIDE`（用冒号分隔链，供 ColabFold multimer）
- `runs/demo/levelB_peptides_meta.csv`：窗口坐标等元数据
- `runs/demo/annotations.json`：例如 NXS/T 糖基化基序注释

### 2) 调用 ColabFold 跑扫描（你需要自己安装 colabfold_batch）
```bash
epifunnel run-colabfold \
  --fasta runs/demo/levelB_peptides.fasta \
  --out runs/demo/colabfold_levelB \
  --model-type AlphaFold2-multimer-v2 \
  --msa-mode single_sequence \
  --num-models 5 \
  --num-recycle 3
```

### 3) 解析 ColabFold 输出并做最基础的窗口打分
```bash
epifunnel score-colabfold \
  --colabfold-out runs/demo/colabfold_levelB \
  --meta-csv runs/demo/levelB_peptides_meta.csv \
  --out-csv runs/demo/levelB_scores.csv
```

> 注意：当前 scorer 只做了“能跑通工程”的最小实现（使用 rank1/model1 的 pLDDT/iptm 等），并未完整复刻 PAbFold 的 per-residue pLDDT 传播与多模型 consensus；你可以在此基础上扩展。

---

## 可选：离线 BepiPred-2.0（IEDB B-cell standalone）

IEDB 的 Antibody Epitope Prediction standalone 包含 `Bepipred-2.0` 方法，但 README 指出它依赖 **NetSurfP 1.0d**（外部二进制）。  
详见 IEDB 下载页与 README。  

---

## Snakemake 示例

见 `workflow/Snakefile`（非常简化的骨架）。

---

## 下一步建议

1) 把 DiscoTope-3.0 与 AbEpiTope-1.0 的“运行封装”做成 Snakemake rule  
2) Level B 扫描改为：  
   - coarse scan（stride 5）→ 选 top 区域  
   - fine scan（stride 1）→ 精确定位  
3) 引入 AbEpiTope 的 interface.csv 来计算：  
   - epitope 覆盖度（peptide 有多少残基真的进入 4Å 界面）  
   - paratope 是否集中在 CDR（可加 ANARCI 编号）  
4) 输出一份统一的 `report.html`：  
   - top peptides 表格  
   - per-residue hotspot 图  
   - 抗原结构上着色（DiscoTope + scan hit overlay）

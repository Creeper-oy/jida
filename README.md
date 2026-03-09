# AMF-植物互作网络海拔梯度分析（R）

本仓库提供一个完整R脚本：`amf_altitude_network_analysis.R`，用于完成以下分析：

1. AMF β多样性分解（turnover / nestedness）
2. NMDS + PERMANOVA
3. 互作重排（rewiring）
4. `bipartite` 网络指标（模块化、H2、嵌套）+ `r2dtable` 零模型
5. `bmotif` 的 motif 频次与节点位置频次
6. 植物嵌套贡献/特化贡献与 motif 节点频次回归
7. motif 百分位（相对零模型）与 jackknife 关键 AMF 识别

## 输入数据格式

`data/network_data.csv`，至少包含以下列：

- `plot_id`
- `altitude`
- `plant`
- `amf_asv`
- `abundance`

## 运行

```bash
Rscript amf_altitude_network_analysis.R
```

结果将输出至 `results/` 目录。

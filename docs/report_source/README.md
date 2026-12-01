# Report source（匿名版报告渲染源）

本目录是 GitHub Pages 首页 `docs/index.html` 的渲染源。

## 数据
`EV_PC_corona_dataset.xlsx` —— 匿名化的 Fig. 5a 工作表
（5,284 proteins；18 个 `Unique peptides` 列来自配套 MaxQuant 主表）。
该文件**不入库**（体积大），渲染前放在 Rmd 同目录即可。

## 渲染方法

```r
setwd("docs/report_source")   # Rmd 与数据所在目录
rmarkdown::render("SerumSourceAnalysis.Rmd",
                  knit_root_dir = getwd())
```

渲染完成后把生成的 `SerumSourceAnalysis.html` 复制/重命名为
`docs/index.html` 即可。

## 匿名化约定
- 数据路径一律用相对路径（`EV_PC_corona_dataset.xlsx`、`output/`）；
- 数据文件名、真实项目路径不得出现在 Rmd 或渲染产物中。

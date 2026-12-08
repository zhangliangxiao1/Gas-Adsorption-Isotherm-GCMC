# 中英双语学习路线 | Bilingual learning guide

先解压项目，在终端进入项目根目录。按 README.md 安装环境。运行 `python run_project.py`，然后打开 `notebooks/Gas_Adsorption_Learning.ipynb`。从第一格开始逐格运行（Shift+Enter）。GitHub 只能预览 Notebook，不能直接执行；可在本地 Jupyter 或下载后在 Colab 运行（需保留项目目录结构）。

| Lesson | 中文学习目标 | English learning objective | 检查点 |
|---|---|---|---|
| 1 | 吸附与13X、数据来源、单位 | Understand equilibrium uptake and provenance | 272 rows, 9 groups |
| 2 | 数据处理、压力分组与绘图 | Clean repeated pressures and define holdout | 253 rows |
| 3 | 三种等温线与最小二乘拟合 | Fit and compare Langmuir, Freundlich, Sips | 27 fits |
| 4 | RMSE、残差、参数敏感性 | Diagnose error and identifiability | CO2 Sips wins this split |
| 5 | 温度与等量吸附热 | Estimate isosteric heat without extrapolation | 35.24–43.02 kJ/mol |
| 6 | LJ 势、静电作用 | Understand pair potentials | LJ minimum at 2^(1/6) sigma |
| 7 | GCMC 插入删除、平衡、验证 | Verify independent-site GCMC | 33 conditions, max error <0.025 |

每节先读解释，再运行代码，最后回答 Notebook 中的问题。不要只背结果：尝试自己修改参数、预测结果、验证解释。

## 面试项目故事（复现后使用）

I wanted to understand how gas adsorption can be predicted from experimental data and statistical mechanics. I used published equilibrium measurements of CO2, N2 and O2 on zeolite 13X, fitted three isotherm models, and compared their errors on held-out pressure points. For CO2, Sips gave the lowest test errors. I also estimated isosteric heat from three temperature-dependent isotherms. To understand GCMC, I implemented a simple independent-site lattice model and checked its equilibrium occupancy against an analytical result. I did not perform atomistic simulations or fit a real zeolite force field.

我想理解如何用实验数据和统计力学预测气体吸附。我使用公开的13X沸石数据拟合三个等温线模型，并对留出压力点进行误差比较。CO2 的 Sips 模型在这次划分中表现最好。我还用三个温度的等温线估算了等量吸附热。为了理解 GCMC，我实现了一个独立位点的晶格模型，并与解析解比较。我没有完成原子级模拟或真实沸石力场拟合。

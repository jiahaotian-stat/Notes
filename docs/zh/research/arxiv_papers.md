# 🛰️ Research Frontier

这是我通过脚本制作的论文速递版面，它将在北京时间每天早上八点调用 GitHub 机器人自动扫描 [arXiv](https://arxiv.org/) 上的关于 Knockoff 与 Conformal Prediction 的统计学论文。


> 更新于: 2027-01-02

---
### E-Value Aggregation for Robust GhostKnockoff Inference under Covariance Misspecification 

- [ ] **分类**: Knockoff | **日期**: 2026-12-30
- **链接**: [PDF](http://arxiv.org/abs/2612.48027v1)

!!! note "AI 核心解读"

    该论文将GhostKnockoff的多次随机实现转化为e值并进行聚合，通过e-BH过程在协方差近似误差与生成随机性并存时实现FDR控制，并推导出工作协方差固定或独立估计情形下高斯协方差误设的FDR上界。其理论刻画了误设导致的FDR膨胀与弱信号下功效骤降的权衡，为基于汇总统计量的稳健变量选择提供了可证明的统计保证。

### Learning from Few Extremes: Conformal Prediction Using L-Moments 

- [ ] **分类**: Conformal | **日期**: 2026-12-28
- **链接**: [PDF](http://arxiv.org/abs/2612.44624v1)

!!! note "AI 核心解读"

    该论文基于广义帕累托分布的L-矩估计构造极端分位数上界，将估计值按依赖于估计形状参数、尾部观测数与目标置信水平的乘数向上调整，并通过大规模数值计算预先制表以供查表快速计算。理论性质上，该查表界在保持目标覆盖率的条件下克服了基于最大似然估计的剖面似然与自助法界过度保守的缺陷，在满足覆盖率的各方法中给出最短预测区间。

### Localized Conformal Risk Control 

- [ ] **分类**: Conformal | **日期**: 2026-12-28
- **链接**: [PDF](http://arxiv.org/abs/2612.44381v1)

!!! note "AI 核心解读"

    该论文将Guan的局部化共形预测从零一误覆盖损失推广至一般有界单调损失，通过成对局部化器估计条件风险并构造候选补全损失曲线与无候选双包络规则（下包络认证局部风险容差、上包络给出部署阈值）两种互补程序。理论上利用中心对称化局部化证明两种程序均保持有限样本边际有效性，并在正则条件下推导出预测集的条件风险收敛至目标水平α。

### Learning Output Partitions for Interpretable and Efficient Multivariate Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-12-15
- **链接**: [PDF](http://arxiv.org/abs/2612.24683v2)

!!! note "AI 核心解读"

    该论文在椭圆分布假设下严格推导出使预测区域体积最小化的成对输出划分等价于最大化各输出对条件互信息之和，从而为输出坐标划分提供了信息论准则。基于此，作者构造了分别依赖椭圆性和无分布假设的两种FMCP评分与校准方案，并建立了oracle有限样本覆盖保证、高斯情形下参数估计的覆盖界以及最优划分恢复的有限样本理论保证。


### Multilayer False Discovery Rate Control for the Cox Model via Data-splitting-based e-values 

- [ ] **分类**: Knockoff | **日期**: 2026-12-27
- **链接**: [PDF](http://arxiv.org/abs/2612.43257v1)

!!! note "AI 核心解读"

    该论文在Cox模型下基于数据分拆构造去偏Lasso镜像统计量，并将其跨重复分拆转化为去随机化的复合e值，进而通过e-filter实现跨层级的错误率控制。理论上在标准正则条件下证明了所提eDS方法对所有层级的错误发现率具有渐近控制性质。

### When Does Conformal Recalibration Improve Proper Scores? Exact MCB-DSC Decomposition, Break-Even Thresholds, Score-Guided Conformalization, and Cross-Modality Regimes 

- [ ] **分类**: Conformal | **日期**: 2026-12-27
- **链接**: [PDF](http://arxiv.org/abs/2612.43267v1)

!!! note "AI 核心解读"

    该论文严格推导了保形重校准改进恰当评分规则的充要条件，即精确的MCB-DSC分解判据ΔMCB > ΔDSC，并证明局部归一化评分可将同方差单形状下界I(R;X)替换为I(Z;X)且消除参数误设的KL散度项。论文进一步导出分裂CQR的精确盈亏阈值律G_IS = ((b−τ)²−D_n)/α（覆盖误差超过√D_n时区间评分才改善），并给出Venn-Abers的有限样本oracle不等式（对数损失≤2√(2/N)、Brier≤√(2/N)）与O(n⁻²)的ROC AUC界，同时构造了在保持精确分裂有效性的前提下防止双峰分布ΔDSC坍塌的ScoreGuidedConformal评分函数。

### Robust Empirical Bayes for Subgroup Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-12-25
- **链接**: [PDF](http://arxiv.org/abs/2612.41729v1)

!!! note "AI 核心解读"

    该论文基于源亚组估计先验参数，并在源与目标冲突时收缩借用权重，构造了具有有限样本覆盖保证的Subgroup-REB共形评分程序。理论上给出了源均值足够准确时预测集期望长度有限样本缩减的充分条件，并在正则条件下证明即使源与目标存在差异，该方法仍可渐近达到oracle预测集长度。

### When Should Models Adapt? Risk-Controlled Test-Time Adaptation for Out-of-Distribution (OOD) Generalization via Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-12-21
- **链接**: [PDF](http://arxiv.org/abs/2612.34865v2)

!!! note "AI 核心解读"

    该论文将TTA的部署决策形式化为对翻转集（flip set）中修正与错误翻转的二元划分学习问题，构造了基于域级共形预测的CAG-Nest评分与校准机制，在可交换性假设下给出了无论学习到的划分质量如何、新域上劣于部署模型的比例至多为α的分布无关理论保证。其进一步表明简单的逐点增益回归器与CAG-Nest性能差距在0.2个点以内，从统计上论证了“学习保留哪些翻转”而非更新本身构成了增益的主要来源。


### Cross-conformal Gaussian process regression with locally adaptive prediction intervals for reliable data-driven electric motor design 

- [ ] **分类**: Conformal | **日期**: 2026-12-24
- **链接**: [PDF](http://arxiv.org/abs/2612.41079v1)

!!! note "AI 核心解读"

    该论文将GP回归与基于CV+（含jackknife+特例）的交叉共形预测结合，在超参数独立于训练数据估计时推导出闭式折外表达式，并证明对独立估计超参数与学生化残差，jackknife+与全共形预测重合从而改进覆盖保证。其构造以GP预测标准差或嵌套交叉验证残差学习的尺度函数归一化非一致性评分以实现局部自适应区间，并在保持覆盖保证的设置下给出有限样本无分布覆盖的理论性质。

### Beyond Exchangeability: A Comprehensive Benchmark of Conformal Prediction Under Covariate Shifts 

- [ ] **分类**: Conformal | **日期**: 2026-12-24
- **链接**: [PDF](http://arxiv.org/abs/2612.40461v1)

!!! note "AI 核心解读"

    该论文通过系统基准测试揭示了基于密度比加权、估计方程校准、条件保证与分布鲁棒四类共形预测方法在协变量偏移下的理论假设差异，并量化了倾向得分模型误设与鲁棒半径选择对目标覆盖率和区间效率的敏感性。其核心贡献在于构建了统一框架下跨低维与高维模拟及真实数据的比较基准，证明现有方法在高维和重叠不足情形下均无法同时保证近名义覆盖与信息性区间，并开源了可复现的全部方法实现。

### When Should Models Adapt? Calibrated Point-wise Gains from the Flip Set 

- [ ] **分类**: Conformal | **日期**: 2026-12-21
- **链接**: [PDF](http://arxiv.org/abs/2612.34865v1)

!!! note "AI 核心解读"

    该论文将TTA的部署决策形式化为对翻转集（flip set）中修正与错误翻转的划分学习问题，构造了基于逐点增益的评分函数以仅保留期望为修正的翻转，并利用域级共形预测对决策进行校准，从而在可交换性假设下给出新域上劣于原模型的比例不超过α的理论保证。其核心统计推导在于将不可观测的翻转正确性分解通过标注偏移域学习，并证明无论所学划分质量如何，共形校准均能控制域级伤害率。

### Reflected Fenchel-Young Conformal Calibration for Decision-Aware Contextual Robust Optimization 

- [ ] **分类**: Conformal | **日期**: 2026-12-18
- **链接**: [PDF](http://arxiv.org/abs/2612.30058v1)

!!! note "AI 核心解读"

    该论文揭示了直接校准遗憾集会导致鲁棒优化唯一恢复名义决策的自中心现象，并构造了反射Fenchel-Young共形评分函数，将其精确分解为名义遗憾、预测下事后优化器的次优性及反射稳定性间隙三项。基于分裂共形校准给出了有限样本边际保证，并刻画了校准集改进最坏情况遗憾的条件及带最优性证书的主-定价算法。

### Conformal Prediction for Time-Series Forecasting: A Large-Scale Empirical Study 

- [ ] **分类**: Conformal | **日期**: 2026-12-01
- **链接**: [PDF](http://arxiv.org/abs/2612.37053v1)

!!! note "AI 核心解读"

    该论文首次在统一滚动原点协议下对33种共58种配置的共形预测方法进行大规模实证比较，并构造了相对共形加权区间评分（rcWIS）这一以同序列上分割共形预测为参照的归一化评分函数，其补量PFVA直接度量方法相对分割共形的改进比例。研究进一步将缺失、无穷或倒置预测及被拒绝的置信水平计为失败而非剔除，揭示了失败评分规则对方法排名的决定性影响，并发现65/66种配置在90%水平下覆盖不足（中位覆盖84%）以及免训练的季节池共形方法排名第一。


### Distribution-free disk regression (DFDR) with the Poincaré metric: applications to astigmatism data 

- [ ] **分类**: Conformal | **日期**: 2026-12-13
- **链接**: [PDF](http://arxiv.org/abs/2612.20990v1)

!!! note "AI 核心解读"

    该论文将预测变量与响应变量嵌入庞加莱圆盘使双曲距离等于幅值，并以实线性变换加Möbius平移构造条件Fréchet中位数的回归模型，其中实线性部分分解为各向同性传递与依赖方向的反射分量；估计通过最小化未平方双曲距离实现且无需误差密度假设，在误差方向均值为零时模型中心化，并证明了可识别性与存在性条件、圆盘等距变换下的等变性、相合性、带几何三明治协方差的渐近正态性、配对自助法相合性及受限损失对比的极限分布。


### Halfspace Depth on Metric Spaces: Axioms and Geometry 

- [ ] **分类**: Conformal | **日期**: 2026-12-17
- **链接**: [PDF](http://arxiv.org/abs/2612.28949v1)

!!! note "AI 核心解读"

    该论文在一般度量空间上构建了不依赖线性或测地结构的深度公理体系，通过角对称性与Pareto介于性刻画统计深度，并证明自由站点度量半空间深度可能对两个任意接近等权观测的唯一中点赋予零深度，从而引出将度量半空间一个站点锚定于待评点的锚定半空间深度。论文进一步在唯一测地Polish空间与完备连通无边界黎曼流形上建立角中心处的极大性及锚定深度等于1/2的理论性质，证明锚定与自由站点深度对全体等权两点分布一致当且仅当空间（在缩放意义下）为欧氏空间、圆球面或实双曲空间，并给出样本锚定深度期望一致误差的n^{-1/2}阶上界与加性崩溃点的尖锐下界。

### Conformal Prediction of Complier Individual Treatment Effects with Survival Data 

- [ ] **分类**: Conformal | **日期**: 2026-12-15
- **链接**: [PDF](http://arxiv.org/abs/2612.25390v1)

!!! note "AI 核心解读"

    该论文针对依从者个体处理效应（ITE）的共形推断中存在的概念偏移问题，提出了一种新颖的依从者靶向自助重采样程序并结合右删失调整，在工具变量框架下无需无未测混杂假设即可构造具有显式覆盖保证的预测区间。理论上建立了所提方法的覆盖保证与渐近性质（包括双稳健性），并通过专门的ITE采样程序同时处理两个反事实结果的删失，从而为潜在依从者群体的ITE提供个体化推断。

### Learning Output Partitions for Interpretable and Efficient Multivariate Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-12-15
- **链接**: [PDF](http://arxiv.org/abs/2612.24683v1)

!!! note "AI 核心解读"

    该论文在椭圆分布假设下证明了最小化预测区域体积的成对输出划分等价于最大化各输出对条件互信息之和，并据此构造了基于椭圆性和无分布假设的两种FMCP评分与划分学习方案。理论上建立了oracle设定下的有限样本联合覆盖保证、高斯情形下基于估计参数的覆盖界以及最优划分恢复的有限样本保证，同时揭示了分组非一致性评分与联合校准对分组平衡的影响并统一了现有方法。

### Bootstrap Localized Conformal Prediction: Decoupling Response Noise from Sample-Induced Uncertainty 

- [ ] **分类**: Conformal | **日期**: 2026-12-15
- **链接**: [PDF](http://arxiv.org/abs/2612.23997v1)

!!! note "AI 核心解读"

    该论文在条件正态近似下识别了bootstrap预测中位绝对偏差（MAD）的统计目标，并推导出固定尺度映射可实现局部覆盖的充要判据，进而刻画了全局偏移量所诱导的覆盖再分配机制。其核心创新在于将训练离散度估计、宽度表示变换与区间选择目标三层解耦，证明仅精确估计bootstrap离散度不足以消除局部欠覆盖，必须同时评估允许的宽度约束与选择目标。

### ConformalEDA: Coverage-Guaranteed ML Predictors and Risk-Controlled Decisions in the Physical Design Flow 

- [ ] **分类**: Conformal | **日期**: 2026-12-15
- **链接**: [PDF](http://arxiv.org/abs/2612.23665v1)

!!! note "AI 核心解读"

    该论文针对物理设计数据中样本呈精确重复簇、设计族数量有限且标签为分布而非单点的非可交换结构，推导了样本级校准的泄漏下界与族极大规则的置信上限K/(K+1)，并构造了(τ, α)标签分布覆盖准则及多样本抽取校准方法以在有限样本下认证该覆盖性质。其理论性质表明单次抽取校准在单位仅含一个输入时低于目标而抽取平均校准在各计数基准上均失效，唯有基于设计级单元分数的多样本校准能在新设计上认证(0.75, 0.1)覆盖并将热点漏检率与误中止率分别控制在0.091与0.088（预算0.1）。


### Population Gradient Equilibrium under Distribution Drift 

- [ ] **分类**: Conformal | **日期**: 2026-12-10
- **链接**: [PDF](http://arxiv.org/abs/2612.17612v1)

!!! note "AI 核心解读"

    该论文针对分布漂移下的部署期种群梯度均衡，通过精确有限时间恒等式将检查点采样的期望部署梯度分解为端点项与场失配项，并构造弱/强种群恢复性条件以控制端点贡献、给出逻辑损失、分位数损失和平方损失下强恢复性的充分条件。同时，论文对滚动批优化建立残差、估计项与场失配的分解恒等式，在时间依赖下界定估计项并导出三种损失下两种部署规则的精确失配公式，进而证明对典型广义线性模型平均检查点均值可在无需随机化的情况下保持残差矩且不增加凸损失。


### Instance-Dependent Conformal Prediction with Temporal Adaptation for Time-Series Forecasting 

- [ ] **分类**: Conformal | **日期**: 2026-12-09
- **链接**: [PDF](http://arxiv.org/abs/2612.15806v1)

!!! note "AI 核心解读"

    该论文通过将残差按模型预测不确定性进行归一化，构造了依赖实例的评分函数，使共形分位数能够反映每个预测实例的难度差异；同时引入持续更新的校准窗口实现时间自适应，并基于该评分函数给出有限样本下覆盖保证的理论推导。其核心创新在于将实例依赖归一化与时间自适应校准相结合，在非可交换时间序列下维持接近目标水平的经验覆盖率并显著收窄预测区间宽度。


### Conformal Uncertainty Calibration for 3D Gaussian Splatting 

- [ ] **分类**: Conformal | **日期**: 2026-12-09
- **链接**: [PDF](http://arxiv.org/abs/2612.15426v1)

!!! note "AI 核心解读"

    该论文将共形预测引入3D高斯泼溅的不确定性校准，在预测图像空间中对任意不确定性评分构造像素级预测集，并给出有限样本、分布无关的覆盖保证。其核心在于以共形推断统一校准各类评分函数，使不确定性图具备可证明的统计有效性并支撑风险受控的决策。

### Hierarchical Rank Aggregation: A Unified Framework for Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-12-09
- **链接**: [PDF](http://arxiv.org/abs/2612.14238v1)

!!! note "AI 核心解读"

    HRA通过逐层坐标层级上的局部化差异算子构建秩共识，替代传统将多维结构压缩为标量评分的做法，在无分布假设下实现有限样本精确覆盖，并从理论上证明了包络保真性与局部序稳定性，规避了样本增广下Arrow不可能定理所隐含的秩波动。其分层设计保证无论采用何种差异度量都能防止预测区域向零密度空域过度扩张，从而构造出解耦且几何透明的超矩形预测集。


### A Nonparametric Statistics Approach to Feature Selection in Deep Neural Networks with Theoretical Guarantees 

- [ ] **分类**: Knockoff | **日期**: 2025-12-15
- **链接**: [PDF](http://arxiv.org/abs/2512.13565v2)

!!! note "AI 核心解读"

    该论文将深度前馈网络重构为多指标模型，利用二阶Stein公式的一步谱分解构造特征选择估计量，在神经网络与Hölder光滑函数两类非参数设定下分别建立了n=Ω(p^{3/2})的选取相合性及高维迭代筛选-选择下n=Õ(log p)的样本量保证。进一步将该估计量嵌入Model-X knockoff框架，在高斯设计下提出最大化增广协方差矩阵最小特征值的闭式CSO knockoff构造，实现无需阈值校准的有限样本FDR控制，并证明当p^{3/2}/n→0时渐近功效趋于1。

### GeoUniCP: Geographic Conformal Prediction Whose Validity Follows the Observation Design 

- [ ] **分类**: Conformal | **日期**: 2026-12-08
- **链接**: [PDF](http://arxiv.org/abs/2612.12519v1)

!!! note "AI 核心解读"

    该论文将地理局部性建模与观测设计驱动的有效性分离，在单位概率抽样下借助加权共形构造使解释向量的边缘区间与联合箱在有限样本中达到名义覆盖率且不依赖空间相依结构，并对整群抽样给出期望遗漏上界、对固定权重筛选控制FDR。针对非随机站点，论文构造了可诊断设计偏离的检验量，并证明简单随机审计可恢复精确有限样本保证，且其精确分布可反向确定审计样本量。


### PRISM Knockoff Importance Measures for Heterogeneous Data 

- [ ] **分类**: Knockoff | **日期**: 2026-12-04
- **链接**: [PDF](http://arxiv.org/abs/2612.08374v1)

!!! note "AI 核心解读"

    针对混合连续与分类输入，该论文构造了PRISM评分：连续变量基于导数或有限差分，分类变量基于拟合预测在各水平上的频率加权标准差且对参考编码不变，并在正则化训练路径上平均神经网络得分。理论上证明了在可加线性模型中PRISM评分可量化每个预测变量（含连续与分类）的拟合贡献，为knockoff滤波提供了具有编码不变性的预测变量级重要性度量。


### Conformal Predictive Recognition for Goodness of Fit 

- [ ] **分类**: Conformal | **日期**: 2026-12-02
- **链接**: [PDF](http://arxiv.org/abs/2612.04605v1)

!!! note "AI 核心解读"

    该论文构造了基于预测区域边界Hausdorff距离的拟合优度评分统计量，通过比较假设分布下的预测区域边界与由观测数据构建的共形预测集边界来量化模型失配程度，并允许通过选择不同评分函数、目标分布和投影方向同时探测模型设定的多个方面。理论上在高斯模型下刻画了该诊断量的性质，将其推广至评分函数集合的情形，并发展了适用于高维观测的投影实现方法。


### A local knockoff filter for controlling the boundary false discovery rate 

- [ ] **分类**: Knockoff | **日期**: 2026-12-01
- **链接**: [PDF](http://arxiv.org/abs/2612.00666v1)

!!! note "AI 核心解读"

    该论文在knockoff框架下构造了局部knockoff过滤器，仅依赖零假设W统计量的对称性进行统计推导，从而在保持knockoff变量构造与特征重要性统计量选择灵活性的同时实现边界错误发现率（bFDR）控制。其理论性质在于直接约束决策边界处最弱被选变量的零假设风险，避免了标准FDR控制中弱选择“搭便车”的问题，并兼容固定X与模型X两种knockoff设定。

### Controlling the bFDR in a Two-Groups Model with an Unknown Symmetric Null 

- [ ] **分类**: Knockoff | **日期**: 2026-11-30
- **链接**: [PDF](http://arxiv.org/abs/2612.00481v1)

!!! note "AI 核心解读"

    该论文在零分布未知但关于零对称的两组模型下，利用统计量符号（按绝对值排序）构造类似SeqStep+的序贯截断规则，并通过有限样本下的单调性假设推导出对bFDR（即最差被选者局部FDR的期望最大值）的非渐近控制。其核心创新在于将bFDR控制从已知均匀零分布推广至仅需对称零分布的情形，并给出该符号型评分/截断程序的有限样本理论保证。


### Select-then-Knock: Multi-Split Feature Selection for Compact Biomarker Nomination 

- [ ] **分类**: Knockoff | **日期**: 2026-11-15
- **链接**: [PDF](http://arxiv.org/abs/2611.37993v1)

!!! note "AI 核心解读"

    该论文将弹性网稳定性选择与近似Model-X knockoff滤波结合为多分裂选择-检验流程，并针对基于频率的聚合推导了分裂间一致性与保留特征数之间的确定性界，以及在固定数据集独立同分布重复下期望误选数的条件界，从而刻画了频率聚合何时抑制误选、何时强化持续性错误。其构造的评分/筛选机制通过样本子集间选择与检验的分离及预设保留频率阈值实现紧凑特征提名，理论上明确了该聚合策略的误选控制边界与无FDR保证的局限。

### Online Conformal Prediction Methods for Sequential Loss Minimization 

- [ ] **分类**: Conformal | **日期**: 2026-11-27
- **链接**: [PDF](http://arxiv.org/abs/2611.38217v1)

!!! note "AI 核心解读"

    提出决策感知的在线共形预测（DCP）：构造与下游动作和损失耦合的预测集序列，并基于该集合以稳健方式选取动作，而非依赖可能失准的概率分类器计算期望损失。理论上证明该方法满足长期经验覆盖率保证，并给出有界的遗憾（regret）界。


### Releasing Low-Carbon Concrete Mixes on Model Predictions: A Case Study of Miscalibration at the Selected Mix and of Release Protocols with a Guaranteed Failure Rate 

- [ ] **分类**: Conformal | **日期**: 2026-11-26
- **链接**: [PDF](http://arxiv.org/abs/2611.35497v1)

!!! note "AI 核心解读"

    该论文通过重复抽样揭示了在模型预测下选取最优配合比时存在的系统性误校准：高斯过程强度模型虽RMSE仅0.9 MPa，但在其判定合规的最便宜配合比处报告0.985的合规概率而实际仅0.727，从统计上刻画了“择优选择”对模型高估强度的选择性偏差。论文进一步构造了以校准试验设计固定似然比的加权保形预测释放协议，在有限样本、不假定模型正确的条件下给出释放强度不合格配合比的失败率上界，并证明该界在各碳预算下均成立，但同时从期望损失比较中区分了“保证失败率”与“有用释放策略”这两个常被混淆的统计目标。


### probly: Uncertainty-Aware Machine Learning 

- [ ] **分类**: Conformal | **日期**: 2026-11-22
- **链接**: [PDF](http://arxiv.org/abs/2611.29762v1)

!!! note "AI 核心解读"

    该论文构建了统一的模块化不确定性表示框架，将二阶分布、可信集与保形预测纳入同一体系，并给出对应的量化测度与可任意组合的评估协议。其创新在于引入一阶数据（目标本身为结果分布）上的基准评估，使不同不确定性建模方法可在统计上可比较的推导与评分体系下系统检验。

### Is It Worth Collecting Additional Covariates? 

- [ ] **分类**: Conformal | **日期**: 2026-11-18
- **链接**: [PDF](http://arxiv.org/abs/2611.24031v2)

!!! note "AI 核心解读"

    该论文以预测区间宽度的缩减量为准则，分别在边际与给定可观测特征的条件层面构造并检验额外协变量带来的增益，条件形式可刻画亚组异质性并支持个体化数据采集决策。作者在无模型框架下提出基于有效影响函数的估计与检验方法，证明其在较宽松的 nuisance 收敛速率下具有理论性质，并揭示基于 conformal prediction 的自然方法在边际情形失效且对 nuisance 估计提出更严苛甚至不可行的要求。

### Distribution-free predictive inference with instrumental variables 

- [ ] **分类**: Conformal | **日期**: 2026-10-26
- **链接**: [PDF](http://arxiv.org/abs/2610.35605v2)

!!! note "AI 核心解读"

    该论文在无分布框架下引入工具变量，提出以“识别指数”刻画IV预测推断可行性的理论边界，并证明识别指数不足时任何无分布方法均无法给出有信息量的推断。对于识别指数充分大的情形，作者推导缺失结果分位数sharp IV界的识别泛函的有效影响函数，构造出具有双重稳健覆盖保证的半参数预测推断方法。


### CoCoNet: Convex Conformal Network for Multi-Dimensional Uncertainty Regions 

- [ ] **分类**: Conformal | **日期**: 2026-10-16
- **链接**: [PDF](http://arxiv.org/abs/2610.24246v3)

!!! note "AI 核心解读"

    该论文提出以输入为条件、对残差保持凸性的评分函数，并通过在留出数据上直接最小化其下水平集体积进行端到端学习，使预测区域天然为凸且数据自适应。基于此构造的CoCoNet-Spline（分段线性分数经ℓ∞或ℓ1范数聚合，分别诱导超矩形与多面体区域）与CoCoNet-ICNN（基于输入凸神经网络诱导更灵活的凸区域）在分裂共形校准下保持有限样本覆盖保证。


### The stable false discovery rate 

- [ ] **分类**: Knockoff | **日期**: 2026-11-14
- **链接**: [PDF](http://arxiv.org/abs/2611.19585v1)

!!! note "AI 核心解读"

    该论文将FDR连续化为sFDR，通过为每个假设分配0到1的配额并以零假设配额期望占比定义误差率，证明在多次依赖分析下sFDR恰等于各次普通FDR的均值，从而在原有FDR控制假设下保持控制。进一步基于e-value表示刻画了可控制误差的配额规则，并直接从p值、e值或knockoff统计量构造stable-BH、stable e-BH与stable knockoff程序以优化配额分配。

### When Features Beat Noise: A Noise-Driven Hypothesis Testing Method for Feature Selection 

- [ ] **分类**: Knockoff | **日期**: 2025-11-25
- **链接**: [PDF](http://arxiv.org/abs/2511.20851v4)

!!! note "AI 核心解读"

    该论文引入多个随机噪声特征并以噪声特征重要性的最大值作为参照阈值，构造了基于非参数自助法的假设检验框架，通过统计推导确立了算法的设计原理与理论合理性。其核心创新在于建立了具有明确统计决策准则的特征重要性评分与检验机制，使特征选择具备可量化的显著性判断依据而非依赖启发式停止规则。

### Is It Worth Collecting Additional Covariates? 

- [ ] **分类**: Conformal | **日期**: 2026-11-18
- **链接**: [PDF](http://arxiv.org/abs/2611.24031v1)

!!! note "AI 核心解读"

    该论文以预测区间宽度的缩减量为准则，分别在边际与给定可观测特征的条件层面构造并检验新增协变量带来的增益，其中条件形式刻画子群体异质性并支撑个体化数据采集决策。作者在无模型框架下提出基于有效影响函数的估计与检验方法，证明其在宽松的 nuisance 收敛速率下具有理论性质，并揭示基于 conformal prediction 的自然方法在边际情形失效且对 nuisance 估计提出更严苛甚至不可行的要求。

### The Price of Hard Coverage Constraints in Online Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-11-17
- **链接**: [PDF](http://arxiv.org/abs/2611.22646v1)

!!! note "AI 核心解读"

    该论文在覆盖与预测集大小的正则条件下，推导出满足硬覆盖约束的任意在线方法所需的最小累积超额预测集大小，分别达到Θ(log T)、Θ(T^{1/3})与Θ(√T)的下界。作者进一步构造仅依赖历史分数的在线算法达到这些速率，从而证明即使已知分数分布与总体最优预测集，序贯可靠性仍须付出不可避免的效率代价。

### The cost of enforcing long-run coverage: a phase transition in online conformal prediction 

- [ ] **分类**: Conformal | **日期**: 2026-11-16
- **链接**: [PDF](http://arxiv.org/abs/2611.21542v1)

!!! note "AI 核心解读"

    该论文在理论上刻画了长程经验覆盖率约束强度与瞬时条件覆盖率最优性之间的相变现象：当约束偏差阶数为O(T^{-β})且β∈[0,1/2]时，可构造同时满足对抗场景下长程覆盖约束与i.i.d.场景下split conformal瞬时覆盖最优性的算法，而β∈(1/2,1]时该约束必然导致最优性损失。其核心贡献在于通过统计推导严格证明了这一相变边界，揭示了长程覆盖约束的代价存在明确的理论阈值。

### Anytime Valid Conformal Prediction on Streaming Time Series 

- [ ] **分类**: Conformal | **日期**: 2026-11-16
- **链接**: [PDF](http://arxiv.org/abs/2611.20905v1)

!!! note "AI 核心解读"

    该论文将ACI的自适应更新与任意时间有效置信序列相结合，构造出能在任意停时上以高概率一致控制真实运行平均误覆盖率不超过目标水平的评分函数，并进一步证明真实滚动平均误覆盖率对任意窗口规则同样成立。理论分析还刻画了滚动平均的效率损失在窗口增长足够快时趋于消失、而对固定窗口则不然的相变性质。

### Weighted conformal prediction under covariate shift: process limits, estimated weights and efficiency 

- [ ] **分类**: Conformal | **日期**: 2026-11-15
- **链接**: [PDF](http://arxiv.org/abs/2611.20052v1)

!!! note "AI 核心解读"

    该论文在χ²(Q‖P)<∞的充要条件下建立了自归一化加权经验过程√m(F̂_m−F_Q)在ℓ^∞中收敛到高斯过程W(G(t))−F_Q(t)W(K²)的完整极限理论，并给出跨水平覆盖率的联合分布、相合bootstrap及Berry–Esseen型速率；在估计权重时证明校准协变量上的均匀展开仍成立、估计误差经协方差项可降低方差并由pairs bootstrap复现，同时刻画了已知比值下加权保形阈值的半参数有效性充要条件（比值与覆盖指示在检验分布下不相关）及显式有效修正，并在χ²(Q‖P)=∞时给出比值的正则变尾指数p∈(1,2)下有限维极限为m^{1−1/p}速率的p-稳定分布。


### Conformal prediction for censored life history data 

- [ ] **分类**: Conformal | **日期**: 2026-11-11
- **链接**: [PDF](http://arxiv.org/abs/2611.15724v1)

!!! note "AI 核心解读"

    该论文将删失指示的逆概率加权与未解历史的条件覆盖概率相结合，构造出对删失模型和条件覆盖模型均双重稳健、且在两者按合适速率一致时达到半参数效率界的覆盖估计量。针对校准后的预测区域，论文进一步给出有限样本覆盖概率下界，并证明只要任一模型正确即具有渐近有效性。


### Beyond Interaction Scores: Selecting Feature Interactions via Independent Replication 

- [ ] **分类**: Knockoff | **日期**: 2026-11-10
- **链接**: [PDF](http://arxiv.org/abs/2611.13765v1)

!!! note "AI 核心解读"

    LENS通过在同一学习算法下对不相交数据训练的两个模型仅用预测值进行独立复制检验，对每个特征对先从联合效应曲面剔除主效应以分离交互模式，再以强度排序并检验第二模型是否在有效强度下复现，最终用单次多重检验校正确定保留对，且仅需两次模型拟合。理论上证明了仅用复制比率会保留任意微弱的共享模式，而引入强度下限可恢复选择一致性，并刻画了Friedman H²中归一化导致交互排序反转的条件。

### Prediction Inference for Hybrid Models on Realized Volatility Forecasting 

- [ ] **分类**: Conformal | **日期**: 2026-11-09
- **链接**: [PDF](http://arxiv.org/abs/2611.13212v1)

!!! note "AI 核心解读"

    该论文将GARCH-LSTM混合模型的条件均值扩展为ARMA结构，并基于前向bootstrap构造多步预测区间，通过从经验残差分布抽取新息以刻画金融序列的厚尾性。其进一步引入保形预测原则系统性地扩展区间长度，以纠正预测区间的欠覆盖问题，并在重尾与时变GARCH过程的模拟中验证了所提区间最接近名义置信水平。

### A Black-Box Reduction from Regret to Multi-Level Coverage 

- [ ] **分类**: Conformal | **日期**: 2026-11-09
- **链接**: [PDF](http://arxiv.org/abs/2611.12059v1)

!!! note "AI 核心解读"

    该论文将等渗投影推广至任意在线学习算法，并通过Fenchel对偶建立黑盒归约，证明算法自身的线性化遗憾可同时控制逐层覆盖与多层预测的分布一致性。基于加权区间评分（WIS）的评分函数分析进一步证明该投影能同时缩小区间集尺寸并降低欠覆盖，且所构造的p-范数在线镜像下降与逐坐标通用投资组合实例将层数依赖从√d改进至√log d。

### Conformal Prediction for Multi-Step Forecasting: Conditional Coverage and Sharp Score Calibration Rates 

- [ ] **分类**: Conformal | **日期**: 2026-11-09
- **链接**: [PDF](http://arxiv.org/abs/2611.12004v1)

!!! note "AI 核心解读"

    该论文在时间序列共形预测中引入基于核的残差条件分位数估计框架TRACK，针对滚动窗口预测器推导了显式刻画时间依赖与重叠评分窗口影响的有限样本校准与覆盖界，并进一步给出条件分位数估计及逐点条件覆盖偏差的理论界。论文还针对已知评分函数类建立了匹配的极小极大下界，从理论上阐明了重叠评分窗口如何影响校准精度，且允许预测器记忆与预测步长随样本量增长。

### Matchability-Aware Conformal Prediction for Open-Ended Language Model Generation 

- [ ] **分类**: Conformal | **日期**: 2026-11-07
- **链接**: [PDF](http://arxiv.org/abs/2611.10738v1)

!!! note "AI 核心解读"

    该论文将非一致性评分构造为经分裂保形校准的实例加权形式 w_λ(x)=1+U_ale(x)+λU_epi(x)，其中基于核的von Neumann熵分别估计偶然与认知不确定性分量，并通过最小化预测集大小拟合λ*，从而在评分函数层面显式分离两类不确定性。理论上证明了保形覆盖率受“可匹配性”（参考答案落入任一采样簇的比例）上界约束，并据此用轻量分类器预测可匹配性划分分层，推导出分层内的保形覆盖界。

### Selected-Risk Calibration for Feasibility at Returned Decisions 

- [ ] **分类**: Conformal | **日期**: 2026-11-05
- **链接**: [PDF](http://arxiv.org/abs/2611.10050v1)

!!! note "AI 核心解读"

    SRC通过将校准对象从随机输入覆盖转为优化器返回决策的选中风险，构造了在留出目标上以至少1−δ概率保证选中风险不超过γ的评分函数与校准程序，并严格证明了split conformal的随机输入覆盖保证无法界定选中风险、似然比重加权在学习约束于返回决策处活跃时失效。该框架给出了选中风险的可证明有限样本上界这一理论性质，且其校准修正不增加成本。


### Response-guided knockoffs for prespecified directional FDR control in linear models 

- [ ] **分类**: Knockoff | **日期**: 2026-08-29
- **链接**: [PDF](http://arxiv.org/abs/2608.29083v2)

!!! note "AI 核心解读"

    该论文在固定设计高斯线性模型（噪声方差未知）下严格定义了预指定方向FDR，并证明直接改造knockoff滤波即可实现有限样本控制；进而构造响应引导的knockoff评分机制，利用噪声扰动响应指导knockoff变量生成以偏向目标符号特征，在保持有限样本预指定方向FDR保证的同时将样本量要求从n≥2p放宽至n>p+2。

### Locally Adaptive Conformal Prediction for Polynomial Chaos Expansions 

- [ ] **分类**: Conformal | **日期**: 2026-11-06
- **链接**: [PDF](http://arxiv.org/abs/2611.09579v1)

!!! note "AI 核心解读"

    该论文将jackknife+保形预测的非一致性得分用辅助多项式混沌展开归一化，该辅助模型在基模型留一残差的对数变换上训练，并证明当辅助模型基于嵌套留一残差训练时，jackknife+的覆盖保证可推广至自适应区间。对于最小二乘拟合的固定基多项式混沌展开，所有量均以闭式导出且仅需单次模型拟合即可获得保持覆盖保证的自适应区间，同时针对稀疏情形提出以放弃形式化覆盖保证为代价限制自适应计算开销的启发式简化。

### Conformal Prediction for Time-Dependent PDEs 

- [ ] **分类**: Conformal | **日期**: 2026-11-05
- **链接**: [PDF](http://arxiv.org/abs/2611.08409v2)

!!! note "AI 核心解读"

    该论文在函数空间框架下证明了任意接近时刻的分布可互奇异，从而揭示时变PDE代理模型中精确覆盖保证的不可能性，并刻画了离散化下总变差距离随网格分辨率指数饱和的现象，给出了保证覆盖所需的空间离散限制。针对特定情形，论文构造了基于加权共形预测的评分机制，推导出在增长时间域上的有限样本覆盖保证。


### Conformal Prediction for Time-Dependent PDEs 

- [ ] **分类**: Conformal | **日期**: 2026-11-05
- **链接**: [PDF](http://arxiv.org/abs/2611.08409v1)

!!! note "AI 核心解读"

    该论文在函数空间框架下证明了任意接近时刻的分布可相互奇异，从而严格揭示了时变PDE代理模型中精确覆盖保证的不可能性，并进一步推导出离散化下总变差距离随网格分辨率指数饱和的速率，给出了保证覆盖所需的空间离散约束。针对特定情形，论文构造了基于加权共形预测的评分机制，在增长的时间horizon上建立了有限样本覆盖保证。


### From Type to Token: Petri Nets, Individual Token Philosophy, and Individualized Causal Effects 

- [ ] **分类**: Conformal | **日期**: 2026-11-03
- **链接**: [PDF](http://arxiv.org/abs/2611.05703v1)

!!! note "AI 核心解读"

    该论文将贝叶斯网络形式化翻译为个体令牌哲学下的Petri网，把因果机制从分布层面的类型级估计量重构为不依赖分布假设的令牌级结构表示。其构造的共形预测层为个体因果效应提供有限样本覆盖保证，从而在结构表示与效应量化之间建立两层个体化因果推断框架。

### Generalized Hyperrectangular Prediction Sets in Multivariate Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-11-03
- **链接**: [PDF](http://arxiv.org/abs/2611.05543v1)

!!! note "AI 核心解读"

    提出矩形化框架，将任意连续多元非一致性评分或条件密度转化为可构造广义超矩形预测集的评分函数，并证明其满足有限样本覆盖保证；建立表示定理，证明基于最大聚合坐标评分的一大类超矩形共形方法可解释为隐式条件密度的矩形化，同时刻画该框架的关键几何性质。


### Graph-Localized Coverage for Conformal Prediction on Inductive Graphs 

- [ ] **分类**: Conformal | **日期**: 2026-11-02
- **链接**: [PDF](http://arxiv.org/abs/2611.04066v1)

!!! note "AI 核心解读"

    GLocalCP提出了一种基于MC-dropout互信息的不确定性自适应非一致性评分函数，将全局在线阈值与核化局部校正相结合，在相似图查询间传播覆盖反馈以实现图局部化校准。理论上在无需可交换性或平稳性假设下建立了路径式O(N^{-1/2})边际校准误差界，并对精确核形式给出了显式的O(N^{-1/2})图局部化校准保证。

### Beyond Imputation: Mask-Adaptive Conformal Prediction via Tree Embeddings on General Missing Data Mechanisms 

- [ ] **分类**: Conformal | **日期**: 2026-11-01
- **链接**: [PDF](http://arxiv.org/abs/2611.01724v1)

!!! note "AI 核心解读"

    该论文将缺失掩码与树嵌入联合构造为增广表示，并学习带正则项的分位数评分函数，从而在不插补协变量的前提下实现缺失模式自适应的共形预测。理论上刻画了坐标级精确有效性、观测掩码上的精确有效性以及一般缺失机制（MCAR/MAR/MNAR）下的近似缺失条件覆盖三层保证。

### Conformal prediction regions for dependent censored lifetimes 

- [ ] **分类**: Conformal | **日期**: 2026-10-17
- **链接**: [PDF](http://arxiv.org/abs/2610.24911v2)

!!! note "AI 核心解读"

    该论文通过刻画可实现从多元到一元有效投影的函数类，将联合生存下界构造转化为单变量保形预测问题，并证明在个体可不同时删失的情形下，仅“每条生命均超过各自下界”的联合陈述可精确实现，而共同删失时间才允许对第二死亡时间给出界。其基于逆观测概率对至少存活固定期限的合同加权校准，在给定协变量下删失独立于寿命时，已知权重下对任意样本量保证覆盖，权重或条件分位数相合估计下大样本近似成立。


### Conformal ordering: Distribution-free predictive inference for orders and ranks 

- [ ] **分类**: Conformal | **日期**: 2026-10-29
- **链接**: [PDF](http://arxiv.org/abs/2610.40340v2)

!!! note "AI 核心解读"

    该论文将多对象排序问题重构为图推断问题，基于多重检验思想构造不确定性图，每条边表示一个置信的成对次序关系，并发展了在控制族错误率或错误发现率下构建相合不确定性图的无分布程序。论文进一步证明所构造的图自然产生对结果秩次的风险控制预测区间，从而为预测排序提供具有可解释保证的无分布不确定性量化。


### Conformal ordering: Distribution-free predictive inference for orders and rank 

- [ ] **分类**: Conformal | **日期**: 2026-10-29
- **链接**: [PDF](http://arxiv.org/abs/2610.40340v1)

!!! note "AI 核心解读"

    该论文将多对象排序问题重构为图推断问题，基于多重检验思想构造不确定性图，每条边表示一个置信的成对顺序，并给出无分布假设下控制FWER或FDR的一致性图构造程序。进一步证明所得图自然产生对结果秩的風險控制预测区间，实现了排序推断的可解释统计保证。

### Conformal Predictive Distributions for Contextual Order Fulfillment Optimization 

- [ ] **分类**: Conformal | **日期**: 2026-10-27
- **链接**: [PDF](http://arxiv.org/abs/2610.38046v1)

!!! note "AI 核心解读"

    该论文基于共形预测系统与交叉Venn-Abers预测器构造订单履约的共形预测分布，并推导出决策遗憾由预测误差、情景评估误差与候选生成差距三项共同界定，其中预测项显式依赖于校准残差或类概率对当前订单的刻画程度。其构造的分位数加权切分共形预测评分函数对延迟误差赋予更高权重，使点估计的延迟交付检出率大幅提升，同时基于残差的共形分布达到或略超名义区间覆盖目标。

### Finite-Sample Optimal Conformal Prediction Sets under Covariate Shift 

- [ ] **分类**: Conformal | **日期**: 2026-10-27
- **链接**: [PDF](http://arxiv.org/abs/2610.37866v1)

!!! note "AI 核心解读"

    该论文在已知协变量密度比下证明，将逆条件密度评分与随机加权保形校准相结合的规则，在任意校准样本量下于整个加权可交换类中一致最小化目标分布的期望预测集长度。作者进一步用分位数与核直方图（含森林加权估计）逼近该oracle，并在有界响应域上以固定校准量将超额长度线性界定于密度的L¹误差，无需真实密度的一致正下界。

### CoCoNet: Convex Conformal Network for Multi-Dimensional Uncertainty Regions 

- [ ] **分类**: Conformal | **日期**: 2026-10-16
- **链接**: [PDF](http://arxiv.org/abs/2610.24246v2)

!!! note "AI 核心解读"

    提出以残差为变量的凸一致性评分函数学习框架，通过样条分段线性与输入凸神经网络两种参数化构造，在保持split-conformal有限样本覆盖保证的同时优化预测区域效率。理论推导表明凸性约束使评分诱导的预测区域为凸集且校准后仍满足边际覆盖下界，并给出效率最优性随输出维度增长的统计刻画。


### Distribution-free predictive inference with instrumental variables 

- [ ] **分类**: Conformal | **日期**: 2026-10-26
- **链接**: [PDF](http://arxiv.org/abs/2610.35605v1)

!!! note "AI 核心解读"

    该论文在无分布框架下引入工具变量，提出以识别指数刻画IV预测推断的理论可行性，并证明识别指数不足时任何无分布方法均无法给出有信息量的推断。对于识别指数充分的情形，作者推导缺失结果分位数sharp IV界的识别泛函的有效影响函数，构造基于半参数效率理论的评分函数，使所提预测推断的覆盖保证具备双稳健性。

### Macro Mondrian Conformal Risk Control 

- [ ] **分类**: Conformal | **日期**: 2026-10-26
- **链接**: [PDF](http://arxiv.org/abs/2610.35035v1)

!!! note "AI 核心解读"

    该论文将Mondrian共形预测与宏平均思想引入共形风险控制，通过对每个样本的风险按其所属组别概率的倒数进行加权，构造出组别加权的评分函数，使稀有组样本在经验风险中贡献更大。理论上证明了该加权构造在用户定义的域分组上实现宏平均意义下的风险控制，即各组风险的平均值而非样本边际风险被控制在目标水平。

### Conformal Prediction with Stable Measurement Mechanisms 

- [ ] **分类**: Conformal | **日期**: 2026-10-25
- **链接**: [PDF](http://arxiv.org/abs/2610.34204v1)

!!! note "AI 核心解读"

    该论文在测量机制稳定的稀疏联合偏移假设下，推导了高斯模型中大校准极限下保持目标无标签样本有限时的精确覆盖公式，刻画了测量稳定性对结果变化识别与区间长度的影响。其构造的加权保形校准与预测调整方案通过理论分析揭示了跨上下文共享校正优于分别拟合的条件，并解释了结果变异性估计对弱信息测量的敏感性。

### Metric Conformal Prediction via the Conditional Expected Local Radius 

- [ ] **分类**: Conformal | **日期**: 2026-10-22
- **链接**: [PDF](http://arxiv.org/abs/2610.31336v2)

!!! note "AI 核心解读"

    该论文提出条件期望局部半径（CELR）以刻画度量空间中响应的局部条件概率集中程度，并基于其条件分布构造了跨协变量值可比较的非一致性评分函数，无需密度估计或向量空间结构且避免了距离剖面间的昂贵传输比较。理论层面建立了估计量的一致相合性与正则条件下的渐近条件有效性，并在可交换性下给出有限样本边际覆盖保证。


### Metric Conformal Prediction via the Conditional Expected Local Radius 

- [ ] **分类**: Conformal | **日期**: 2026-10-22
- **链接**: [PDF](http://arxiv.org/abs/2610.31336v1)

!!! note "AI 核心解读"

    该论文提出条件期望局部半径（CELR）以刻画度量空间中响应的局部条件概率集中程度，并由此构造可在不同协变量取值间比较的非一致性评分函数，无需密度或向量空间结构且避免了距离剖面间的昂贵传输比较。论文进一步给出估计量的一致收敛性与渐近条件有效性等理论保证，并在可交换性下建立有限样本边际覆盖。

### Auditing Conformal Prediction for Language Models Under Inference-Time Model Shift 

- [ ] **分类**: Conformal | **日期**: 2026-10-20
- **链接**: [PDF](http://arxiv.org/abs/2610.28937v1)

!!! note "AI 核心解读"

    该论文将推理配置变化导致的一致性分数分布偏移形式化为“推理时模型偏移”，并从理论上刻画了即使在任务分布与训练模型不变时，该偏移如何破坏split-conformal的可交换性假设。基于此，论文构造了以推理配置为轴的评估框架，系统量化了匹配协议下部署覆盖率被高估的程度及其跨模型、跨数据集的异质性。

### Practical Advantages of Online Conformal Prediction for Data Streams 

- [ ] **分类**: Conformal | **日期**: 2026-10-20
- **链接**: [PDF](http://arxiv.org/abs/2610.27740v1)

!!! note "AI 核心解读"

    该论文通过构造结合普通/遗忘因子最小二乘与均匀/指数加权经验残差分位数或在线梯度分位数跟踪的四种序贯保形回归流程，在分布漂移下从统计上推导并比较其经验覆盖率与区间宽度的权衡。其核心理论性质在于分位数跟踪流程每观测仅需O(p²)时间与内存且不随流长度增长，但 abrupt change 后覆盖率可能退化。


### DR-Learners for Generalizing CATEs from a Randomized Controlled Trial 

- [ ] **分类**: Conformal | **日期**: 2026-10-18
- **链接**: [PDF](http://arxiv.org/abs/2610.25405v1)

!!! note "AI 核心解读"

    该论文提出gDR-Learner，通过交叉拟合机器学习 nuisance 估计构造广义CATE评分函数，并推导出 nuisance 误差仅以乘积形式进入的 excess-risk 界，证明在个体 nuisance 收敛较慢时仍可达 oracle 收敛速率。针对协变量不完整情形，论文进一步构造加权保形预测区间以校正试验与目标人群间的协变量偏移，并给出相应的理论保证。

### Conformal prediction regions for dependent censored lifetimes 

- [ ] **分类**: Conformal | **日期**: 2026-10-17
- **链接**: [PDF](http://arxiv.org/abs/2610.24911v1)

!!! note "AI 核心解读"

    该论文刻画了使分量删失转化为普通右删失的约简映射类（坐标非减变换的极小值，以上象限为预测区域），并证明对约简结果施加单变量加权split-conformal校准可在条件独立删失下获得有限样本边际覆盖与已知保留概率。论文进一步通过删失copula量化保留概率，并在权重或分位数估计一致的条件下建立渐近有效性。

### Tilted Mondrian: Triage and Mitigation of Fine-grained Disparities in Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-10-17
- **链接**: [PDF](http://arxiv.org/abs/2610.24813v1)

!!! note "AI 核心解读"

    提出倾向性标准化以剥离群体构成对聚合差异的混杂影响，并推导出与具体方法无关的界，量化细分层覆盖差异的可缩减幅度。构造Tilted Mondrian评分函数，在保留群体覆盖保证的同时缓解细分层内覆盖与预测集大小的差异。

### CoCoNet: Convex Conformal Network for Multi-Dimensional Uncertainty Regions 

- [ ] **分类**: Conformal | **日期**: 2026-10-16
- **链接**: [PDF](http://arxiv.org/abs/2610.24246v1)

!!! note "AI 核心解读"

    该论文将共形预测的评分函数学习转化为在残差上施加凸性约束的效率优化问题，并证明该构造经分裂共形校准后仍保持有限样本覆盖保证。论文提出基于分段线性样条与输入凸神经网络的两种凸评分函数实现，从理论上刻画了凸性约束下预测区域的几何结构与统计有效性。

### Adaptive conformal prediction on the Grassmannian 

- [ ] **分类**: Conformal | **日期**: 2026-10-16
- **链接**: [PDF](http://arxiv.org/abs/2610.23508v1)

!!! note "AI 核心解读"

    该论文以基不变的Grassmann流形几何距离构造非一致性评分，并通过学习到的预测难度估计器对评分进行缩放，从而在流形上直接构建随输入局部自适应的度量球预测区域。理论证明该构造在可交换性下保持split conformal的有限样本边际覆盖保证，且局部自适应机制能改善不同难度水平下的经验覆盖均匀性。


### Backward Conformal Prediction under Covariate Shift 

- [ ] **分类**: Conformal | **日期**: 2026-10-12
- **链接**: [PDF](http://arxiv.org/abs/2610.16048v1)

!!! note "AI 核心解读"

    该论文将BCP推广至协变量偏移场景，通过重要性加权在密度比已知时保持误覆盖率保证，并证明BCP的紧致误覆盖率报告仅依赖于分配给被漏检校准样本的相对权重，从而解释了更优域分类器有时反而导致更差估计的现象。进一步地，论文提出在排序后的非一致性得分向量上估计密度比而非高维输入，并在可解释条件下证明该做法渐近恢复相同报告，同时刻画了非此情形下的偏差。

### Moment-Calibrated Conformal Prediction with Side Information 

- [ ] **分类**: Conformal | **日期**: 2026-10-11
- **链接**: [PDF](http://arxiv.org/abs/2610.15268v1)

!!! note "AI 核心解读"

    该论文通过经验似然权重将协变量、响应或其联合的矩约束嵌入校准分数的加权经验分布，在不改变评分函数的前提下构造矩校准分位数，并推导出训练条件覆盖与边际覆盖的有限样本界及渐近分布，证明其渐近方差严格不大于标准分裂共形预测且刻画了严格缩减的条件。在半监督设定下，论文识别出给定协变量表示下的最优矩函数，并量化未标记样本量对覆盖与预测集大小的影响，同时通过加权分位数回归将方法推广至以协变量函数类索引的覆盖条件。

### Minimum Volume Optimal Transport for Multivariate Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-10-10
- **链接**: [PDF](http://arxiv.org/abs/2610.14907v1)

!!! note "AI 核心解读"

    该论文通过度量Brenier表示将预测区域体积显式表达为Mahalanobis代价矩阵的函数，并联合优化该代价矩阵与传输映射以直接最小化预测集体积，同时建立了有限样本边际覆盖保证与体积度量最优性。其个体化扩展进一步学习依赖于协变量的传输度量以适配异质条件分布，并给出了该方法的渐近条件覆盖理论保证。

### Sequential Conformal Calibration under Recursive Selection 

- [ ] **分类**: Conformal | **日期**: 2026-10-09
- **链接**: [PDF](http://arxiv.org/abs/2610.12937v2)

!!! note "AI 核心解读"

    该论文在每阶段使用独立新折的条件下，证明了条件于先前折时被选折分数与幸存测试分数仍可交换，从而给出决策序列任意前缀的有限样本覆盖保证；并针对无原子幸存分数分布推导出覆盖过程的普适二项稀疏Beta链，其分布仅依赖折大小与目标水平，精确刻画了覆盖松弛、弃权概率及校准条件保证。论文进一步从理论上区分了新鲜折与数据复用的权衡：固定分数下严格幸存者复用精确有效，而基于历史校准数据重拟合的自适应分数复用会产生最坏情形秩损失，分块设计则提供介于完全复用与逐阶段新鲜折之间的中间方案。

### PICPIs: Prediction-Interval-Conditional Prediction Intervals 

- [ ] **分类**: Conformal | **日期**: 2026-09-21
- **链接**: [PDF](http://arxiv.org/abs/2609.25388v2)

!!! note "AI 核心解读"

    提出以预测值为条件的自洽区间准则 E[Y | p(X)∈I]∈I，将区间同时作为预测值分层与均值认证，在不改变原预测的前提下构造数据自适应分层；在预测分布正则性下证明所构区间覆盖除任意小比例外的预测值，宽度以 n^{-1/3} 速率收缩（至对数因子与预测误差），并给出概率预测与多分类下的推断程序及理论保证。


### SelectPFN: Amortized Bayesian Variable Selection for Sparse Nonlinear Regression with Prior-Data Fitted Networks 

- [ ] **分类**: Knockoff | **日期**: 2026-10-15
- **链接**: [PDF](http://arxiv.org/abs/2610.21950v1)

!!! note "AI 核心解读"

    SelectPFN 将组 spike-and-slab 稀疏输入神经网络嵌入 PFN 元先验，通过列置换等变性与原始/knockoff 列随机交织构造出具有精确有限样本 FDR 控制的 knockoff 统计量，即使元先验设定错误该性质仍成立。理论方面，作者建立了摊销中位概率模型的 Bayes-regret 界，刻画了检测某变量所需信息量随其可用结构先验权重 ω 以 (2/λ)log(1/ω) 增长的规律（λ≤1 为效率因子），并给出平均情形训练无法迁移为固定真值下频率派保证的否定性结论。

### Controlling the False Discovery Rate via Model-Agnostic Importance Measures 

- [ ] **分类**: Knockoff | **日期**: 2026-10-15
- **链接**: [PDF](http://arxiv.org/abs/2610.21360v1)

!!! note "AI 核心解读"

    该论文在总体层面将agent-X重要性定义为原始分布与引入agent变量后分布上oracle预测性能之差，并通过将agent变量取常数与cross-fitting策略实现高效估计。基于该重要性度量，作者结合样本分割、逐协变量重拆分与数据聚合构造MAS评分与选择流程，并在温和条件下建立了渐近FDR控制的理论保证。

### Compound p-values for competition-based testing 

- [ ] **分类**: Knockoff | **日期**: 2026-10-14
- **链接**: [PDF](http://arxiv.org/abs/2610.20411v1)

!!! note "AI 核心解读"

    该论文提出“复合p值”这一仅在聚合层面满足超均匀性的统计量，并基于Bonferroni与Benjamini-Hochberg程序构造了适用于异构竞争结构的多重检验方法，其中Bonferroni型方法实现了族错误率的精确控制，而BH型方法则推导出错误发现率膨胀因子的上界。

### conformalForecast: An R package for sequential conformal prediction in time series 

- [ ] **分类**: Conformal | **日期**: 2026-10-15
- **链接**: [PDF](http://arxiv.org/abs/2610.21648v1)

!!! note "AI 核心解读"

    该包将点预测与校准解耦，通过保留各预测原点与预测步长下的校准状态及历史区间，实现了在不重算早期结果的前提下对新观测进行增量式共形校准更新。其构造的评分与校准机制涵盖经验分位数、反馈驱动和依赖性感知三类方案，并支持跨预测步长的覆盖率、区间宽度与区间评分评估。

### Selection-Safe Conformal Early Exit: Distribution-Free Coverage under Adaptive Depth 

- [ ] **分类**: Conformal | **日期**: 2026-10-14
- **链接**: [PDF](http://arxiv.org/abs/2610.20773v1)

!!! note "AI 核心解读"

    该论文通过前缀最大值构造单一终端路径评分，并仅校准一个分裂共形分位数，从而在不需 α/L 校正的情况下实现选择安全的分布无关覆盖，且该保证对所有保持终端集包含关系的无标签停止策略同时成立。作者进一步用早退与终端评分超额的经验尾部界定了路径最大值带来的效率损失，给出了该构造的理论性质与效率代价刻画。

### State-Matched Sequence Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-10-14
- **链接**: [PDF](http://arxiv.org/abs/2610.19484v1)

!!! note "AI 核心解读"

    该论文构造了基于目标前信息的单侧局部线性状态，并以状态相似度筛选历史校准分数形成匹配参考集，再施加普通无权共形顺序统计量，从而将校准集选择转化为对目标分数分位数的状态匹配问题。理论分析在时间相依下建立了所得共形截断的控制，并刻画了所选状态未能捕获的预测信息。

### Conformalized Physics-Informed Weak Regression for Parameter Estimation in Epidemic Models 

- [ ] **分类**: Conformal | **日期**: 2026-10-13
- **链接**: [PDF](http://arxiv.org/abs/2610.19058v1)

!!! note "AI 核心解读"

    该论文将系数线性的传染病仓室模型转化为闭式最小二乘估计，并构造物理信息弱回归（PIWR）：通过对模型在时间上积分而非对数据做有限差分，避免使用数据导数、可联合估计初始状态且具有高阶精度。其进一步用分裂保形预测包裹PIR与PIWR，以物理模型自身生成校准总体，给出所有参数的有限样本同时覆盖区间，并引入无需真值的残差自适应因子按数据集缩放区间。

### Rational Quadratic Kriging 

- [ ] **分类**: Conformal | **日期**: 2026-10-13
- **链接**: [PDF](http://arxiv.org/abs/2610.18077v1)

!!! note "AI 核心解读"

    该论文基于有理二次核将有理二次克里金与核回归建立等价联系，并由此推导出估计量的理论性质及利用核回归因子权重的新估计流程。其还给出高效留一估计与共形预测的解析表达式，从而在预测与不确定性量化上改进现有方法。


### Probabilistic Forecasting of Electric Vehicle Charging in a Time-varying Hierarchical Infrastructure 

- [ ] **分类**: Conformal | **日期**: 2026-10-09
- **链接**: [PDF](http://arxiv.org/abs/2610.13588v1)

!!! note "AI 核心解读"

    该论文将分层预测与含缺失数据的共形预测相结合，构造了在层级各节点均具有有效覆盖率的预测区间，并证明CP-MNR-Nested算法能够处理时变层级结构下的缺失节点问题。其核心创新在于通过嵌套式共形评分机制，在层级结构动态增删时仍保证预测区间的有限样本有效性。

### Sequential Conformal Calibration under Recursive Selection 

- [ ] **分类**: Conformal | **日期**: 2026-10-09
- **链接**: [PDF](http://arxiv.org/abs/2610.12937v1)

!!! note "AI 核心解读"

    该论文在每阶段使用独立新折的条件下，证明了条件于先前折时被选折分数与存活测试分数仍可交换，从而给出决策序列任意前缀的有限样本覆盖保证；对无原子存活分数分布，进一步推导出实现覆盖过程的普适二项稀疏 Beta 链，其分布仅依赖折大小与目标水平，并精确刻画覆盖松弛、弃权概率及校准条件保证。针对自适应重拟合分数，论文还刻画了新鲜度与数据复用之间的权衡：严格存活者复用在固定分数下精确有效，而自适应分数复用存活者可能产生最坏情形秩损失，分块设计则提供介于完全复用与逐阶段新折之间的中间方案。


### Sample-Efficient Generative Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-10-08
- **链接**: [PDF](http://arxiv.org/abs/2610.11349v1)

!!! note "AI 核心解读"

    CASA通过刻画每增加一个生成样本对条件分位数半径的边际缩减价值，将采样预算在输入间自适应分配以最小化期望集合大小，其理论分析证明在相同平均预算下自适应分配严格优于固定采样数——遗漏一个模态会使半径被迫跨越模态间隙，即使使用最优半径也无法弥补。

### Conformal Prediction under Partial Verification 

- [ ] **分类**: Conformal | **日期**: 2026-10-07
- **链接**: [PDF](http://arxiv.org/abs/2610.10829v1)

!!! note "AI 核心解读"

    该论文刻画了决定共形阈值的充分验证信息（校准证书），并据此构造协调多个校准样本验证过程的程序，在有限阈值高覆盖下其验证代价不超过按序检查时最小证书代价的两倍。由此在保证与完全验证产生完全相同预测集的前提下，将验证代价较逐个验证降低15–82%。


### Conformal Prediction for Spatially Dependent Data via Sequential Whitening 

- [ ] **分类**: Conformal | **日期**: 2026-10-07
- **链接**: [PDF](http://arxiv.org/abs/2610.10168v1)

!!! note "AI 核心解读"

    该论文通过序贯条件化校准残差构造评分函数，在正确工作协方差与椭圆残差律下实现了任意空间设计下的精确有限样本覆盖，并进一步给出渐近Oracle效率。作者还推导了协方差误设下的覆盖损失上界，并据此构建了识别欠覆盖风险区域的诊断统计量。

### Sketched Calibration for Conformal Prediction under Covariate Shift 

- [ ] **分类**: Conformal | **日期**: 2026-10-06
- **链接**: [PDF](http://arxiv.org/abs/2610.09208v1)

!!! note "AI 核心解读"

    该论文将加权共形预测的校准权重改为压缩协变量 \(Z=T(X)\) 的似然比，证明压缩不会增加依赖偏移的校准成本，并给出目标覆盖率至少为 \(1-\alpha-\Delta_T\) 的理论下界，其中泄漏项 \(\Delta_T\) 刻画被丢弃的偏移在给定 \(Z\) 时重新表现为响应或评分函数条件分布变化的协方差。作者进一步证明该泄漏在草图充分或保留偏移时为零，并通过极小极大构造表明固定评分函数的任何阈值规则都无法避免该泄漏。

### COINS: Any-Stage-Valid and Utility-Oriented Sequential Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-09-07
- **链接**: [PDF](http://arxiv.org/abs/2609.07112v2)

!!! note "AI 核心解读"

    该论文建立了刻画所有嵌套、校准对称且任意阶段有效的预测序列之共同排除结构的普适性定理，并据此构造了以过程级效用最大化为目标、在任意阶段有效性约束下可数据驱动优化评分序列的共形框架。其进一步提出的分支与局部化扩展在保持任意阶段有效性的同时实现了面向个体的采集与校准。


### When does conformal calibration need censoring weights? Cause-of-failure prediction sets under competing risks 

- [ ] **分类**: Conformal | **日期**: 2026-10-06
- **链接**: [PDF](http://arxiv.org/abs/2610.08602v1)

!!! note "AI 核心解读"

    该论文在竞争风险下将Yi等（2025）的论证推广至原因标签，建立了有限样本覆盖下界，并显式给出删失模型误差的惩罚项。其核心统计构造是以原因别Nelson-Aalen累积风险导出的删失权重校正评分分布，证明正确指定删失模型可使覆盖接近名义水平，而误指定则可能导致覆盖不足。


### Watermarking: from Impossibility to Auditable Compliance 

- [ ] **分类**: Conformal | **日期**: 2026-10-05
- **链接**: [PDF](http://arxiv.org/abs/2610.06317v1)

!!! note "AI 核心解读"

    该文首先构造了基于描述长度的稳健性剖面，用碰撞熵替代不可辨识的香农熵常数，并给出有限样本界，证明可检测偏差随样本量按衰减率平方反比增长而衰减。其次，它构造了标签条件共形预测集，分别控制误归因与误排除水平，在可交换性下获得类条件有限样本覆盖保证，并输出“支持水印”“不支持”或“不确定”的三分判定。


### Efficient conformal prediction intervals for time series: Online PID-Expert aggregation 

- [ ] **分类**: Conformal | **日期**: 2026-10-02
- **链接**: [PDF](http://arxiv.org/abs/2610.02777v1)

!!! note "AI 核心解读"

    该论文将PID校准器的阈值选择建模为在线专家聚合问题，构造了依赖归一化区间宽度与错覆盖率反馈的动态权重及共享错覆盖惩罚乘子，并推导了在实现乘子序列下加权专家损失的局部遗憾界。理论上还建立了时间平均聚合错覆盖率的逐路径上界，在稳定性条件下给出期望与几乎必然的控制。

### Conformal Prediction for Time Series with Deep Sequence Models 

- [ ] **分类**: Conformal | **日期**: 2026-10-01
- **链接**: [PDF](http://arxiv.org/abs/2610.02357v1)

!!! note "AI 核心解读"

    该论文在非可交换时间序列下系统构建了基于深度序列模型的三种保形预测方法，并通过统计推导证明了条件分位数回归、条件分位数函数估计与局部化保形预测在适当假设下均具有渐近条件覆盖保证。其核心创新在于将深度序列模型分别嵌入分位数评分构造与局部化评分机制中，从理论上刻画了这些评分函数的渐近条件有效性。


### Adaptive Conformal Prediction for Image Regression Models with Application to an Inertial Confinement Fusion Emulator 

- [ ] **分类**: Conformal | **日期**: 2026-09-30
- **链接**: [PDF](http://arxiv.org/abs/2610.00535v1)

!!! note "AI 核心解读"

    提出基于最近邻的自适应保形预测框架ACPNN，利用高斯过程ARD核学习缩放距离度量以构造输入自适应的非一致性评分函数，从而在图像回归中实现局部自适应且计算低耗的不确定性量化。理论上在保持保形覆盖有效性的同时，该评分函数借助邻域信息使预测区间宽度随输入空间局部难度变化。

### CHOIR: heterogeneity-aware conformal prediction for crash injury severity across driver safety strata 

- [ ] **分类**: Conformal | **日期**: 2026-09-10
- **链接**: [PDF](http://arxiv.org/abs/2609.11592v2)

!!! note "AI 核心解读"

    该论文将分组与加权保形预测同保形风险控制相耦合，构造了在预设安全分层内具有有限样本、分布无关覆盖保证的连续KABCO区间评分函数，并给出医学评估伤情与致命遗漏的敏感性界。其理论性质在于按层校准而非汇合阈值即可将所有模型-层组合的覆盖率约束至目标水平，从而以统计推导证明有效性由校准而非模型复杂度决定。


### Byzantine-Robust Federated RAG via Aligned Calibration and Fixed-Membership Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-09-27
- **链接**: [PDF](http://arxiv.org/abs/2609.33037v2)

!!! note "AI 核心解读"

    该论文将校准与查询两阶段中诚实节点集合相同这一事实形式化为可枚举的候选诚实子群约束，并据此构造评分函数：仅当存在某个规模合规的诚实子群在两阶段自洽评分下支持某答案时才保留该候选，从而在有限样本下证明所返回集合以预设概率覆盖正确答案，且该保证对 Byzantine 节点的任意报告均成立。作者进一步证明在相同信息下不存在能返回更小集合而不损失诚实节点支持答案的方法，确立了该构造的极小极大最优性，并给出随机失效情形下保证仅按超出声明上限的失效概率衰减的理论刻画。

### Uncertainty Quantification of Next Generation Reservoir Computing with Applications to Memory-Driven Dynamical Systems 

- [ ] **分类**: Conformal | **日期**: 2026-09-26
- **链接**: [PDF](http://arxiv.org/abs/2609.32169v1)

!!! note "AI 核心解读"

    该论文在低维情形下推导出Bayesian ridge与conformal预测区间的渐近宽度分别由残差分布的不同统计量决定，从而证明二者是否一致取决于残差形状而非仅维度；在高维情形下进一步刻画了正则化在估计方差、收缩偏差与后验不确定性之间的权衡，并给出Bayesian区间宽于或窄于conformal区间的显式转变条件。作者还将上述统计推导推广至二次NGRC特征映射，并给出在时间相依预测窗口下迁移该分析的充分条件。


### Conformal Prediction and Conditional Coverage for Tabular Foundation Models 

- [ ] **分类**: Conformal | **日期**: 2026-09-28
- **链接**: [PDF](http://arxiv.org/abs/2609.34887v1)

!!! note "AI 核心解读"

    C-USIM 将最高预测密度分裂共形预测推广至多模态预测分布，通过构造条件均匀化评分积分，在无需额外训练或模型推断的情况下实现有限样本边际有效性。该工作进一步以分布估计误差与评分离散度显式界定条件-边际覆盖差距，并借助百分位秩-评分图刻画覆盖异质性。

### Conformal Coverage of Time Series: Validity and Inference 

- [ ] **分类**: Conformal | **日期**: 2026-09-27
- **链接**: [PDF](http://arxiv.org/abs/2609.33868v1)

!!! note "AI 核心解读"

    该论文利用函数型依赖度量，在无混合假设下推导了相邻校准与测试集下分裂共形预测边际覆盖误差的非渐近界，并建立Bahadur表示首次给出时间依赖下实际覆盖率的中心极限定理。针对长记忆高斯线性过程，进一步证明极强时间依赖可导致实际覆盖率的非高斯极限分布，并构造了带估计标准化常数的块抽样推断方法。

### Valid and Efficient Split Conformal Regression for Time Series 

- [ ] **分类**: Conformal | **日期**: 2026-09-27
- **链接**: [PDF](http://arxiv.org/abs/2609.33866v1)

!!! note "AI 核心解读"

    该论文用函数依赖测度替代混合条件，为分块共形分位数/中位数回归建立了非渐近覆盖保证与区间长度精度，并首次同时刻画二者的收敛性。针对长记忆高斯线性过程，论文证明校准后区间长度的收敛速度快于中心估计本身，且在校准块相对训练块充分大时给出匹配下界。

### How Synthetic Labels Improve Conformal Prediction: A Perspective on Conditional Coverage 

- [ ] **分类**: Conformal | **日期**: 2026-09-27
- **链接**: [PDF](http://arxiv.org/abs/2609.33482v1)

!!! note "AI 核心解读"

    该论文基于评分分位数回归提出预测驱动分位数学习，利用合成标签池估计pinball风险、用配对可信与合成结果校正偏差，并由独立可信集完成最终保形化，从而在有限可信样本下改进条件覆盖。其核心统计推导是将总体条件覆盖误差刻画为pinball风险关于标量修正的函数梯度，并用相应Hessian消除全局平移、按边界密度加权剩余形状误差，进而给出三资源扩展与合成标签收益—成本规则。

### Sharp training-conditional coverage for conformal prediction under covariate shift 

- [ ] **分类**: Conformal | **日期**: 2026-09-27
- **链接**: [PDF](http://arxiv.org/abs/2609.33456v1)

!!! note "AI 核心解读"

    该论文通过仅依赖固定总体分位数处单一集中不等式，给出了加权分裂共形预测在协变量漂移下显式的训练条件覆盖界，并证明关键尺度并非似然比上确界，而是由漂移的卡方散度及测试总体中概率等于误覆盖水平的最不利区域上似然比均值所构成的方差代理。其构造的两点下界进一步表明根号m速率与卡方贡献是漂移的内在特征，且在显式膨胀水平下加权分位数成为确定性PAC预测集，并可将分析扩展至估计似然比与无标签源样本尾部泛函，从而获得完全有限样本证书。


### Conformal Prediction under Exponential-Tilt Joint Shift 

- [ ] **分类**: Conformal | **日期**: 2026-09-25
- **链接**: [PDF](http://arxiv.org/abs/2609.30886v1)

!!! note "AI 核心解读"

    该论文在指数倾斜联合偏移下，将ExTRA估计权重用于保形校准，并进一步对源预测分布做倾斜调整，通过识别计算与评分函数同权重估计误差的交互分析，揭示了两种程序在真实权重下均具目标覆盖、在估计权重下共享同一覆盖上界，但额外倾斜会改变覆盖行为。其核心创新在于刻画了评分函数如何与权重估计误差耦合，从而解释为何加权校准单独使用可保持覆盖，而叠加预测倾斜可能显著损失覆盖。


### Rolling Conformal Prediction in Sequential Model Training 

- [ ] **分类**: Conformal | **日期**: 2026-09-22
- **链接**: [PDF](http://arxiv.org/abs/2609.26951v1)

!!! note "AI 核心解读"

    该论文提出滚动保形预测（rolling-CP），在序贯模型训练中无需数据划分，通过对每个新观测相对于当前预测器进行校准并滚动纳入后续训练，构造了可随训练过程动态更新的非一致性评分函数。理论上，在可交换数据下无需任何稳定性假设或训练过程限制，即证明了边际覆盖的通用二倍因子保证（最坏情况下覆盖率为1−2α），并在i.i.d.数据流下进一步建立了随时间一致的高概率训练条件有效性，且在稳定性条件下覆盖率可收敛至目标水平1−α。

### PICPIs: Prediction-Interval-Conditional Prediction Intervals 

- [ ] **分类**: Conformal | **日期**: 2026-09-21
- **链接**: [PDF](http://arxiv.org/abs/2609.25388v1)

!!! note "AI 核心解读"

    该论文提出基于预测值分层的自洽条件 E[Y | p(X)∈I]∈I，并构造出数据自适应区间，使区间同时定义预测值层并保证该层结果均值落入同一区间。理论上证明在预测分布正则条件下，所构区间覆盖除任意小比例外的预测值，宽度以 n^{-1/3} 速率收缩（至多对数因子与预测误差）。

### Beyond Point Prediction: Artificial Representative Trees with Uncertainty 

- [ ] **分类**: Conformal | **日期**: 2026-09-21
- **链接**: [PDF](http://arxiv.org/abs/2609.24528v1)

!!! note "AI 核心解读"

    该论文将人工代表树（ARTs）与叶级Mondrian保形预测系统（CPS）相结合，构造出能同时输出连续预测、预测区间及超阈值概率的单一可解释树模型，其核心统计推导在于通过保形校准保证有限样本下的边际覆盖率。理论性质上，ARTs-CPS在跨数据集与模拟场景中展现出显著优于普通决策树的分裂变量选择可复现性与结构稳定性，并在Brier评分上较分离式回归与概率树多模型策略更低且更稳定。

### Retrieving predictive densities from conformal predictive distributions 

- [ ] **分类**: Conformal | **日期**: 2026-09-20
- **链接**: [PDF](http://arxiv.org/abs/2609.23350v1)

!!! note "AI 核心解读"

    该论文在理论上证明了尾部校正版共形预测分布的渐近边际有效性，并构造了分位数匹配评分函数，使其在边际PIT偏离均匀分布上保持上界且在校准集大小等于分位数数时等价于crisp共形预测分布。针对密度恢复，作者提出保真度约束的核平滑带宽优化，在保持渐近边际有效性的同时获得闭式解。

### Gaussian Process Decorrelation for Spatiotemporal Deep Learning-Based Snow Water Equivalent Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-08-27
- **链接**: [PDF](http://arxiv.org/abs/2609.22182v1)

!!! note "AI 核心解读"

    该论文利用基于高斯过程的线性变换对SNOTEL网络SWE数据进行去空间相关，使LSTM能在各站点学习纯净时间信号，并通过共形预测构建无分布假设的预测区间以量化时空预测不确定性。其创新在于将空间与时间成分显式分离的统计建模思路，以及为时空数据提供无分布假设的不确定性量化框架。


### Calibrated Predictive Distributions from Sample-Based Generators 

- [ ] **分类**: Conformal | **日期**: 2026-07-20
- **链接**: [PDF](http://arxiv.org/abs/2609.19035v1)

!!! note "AI 核心解读"

    该论文在可交换性假设下建立了有限样本概率校准的理论保证，并通过仿射位置-尺度偏差校正与保形PIT校准的两步构造，将基于样本的预测分布表示为生成器次序统计量上的加权经验分布。其提出的PIT中心性评分函数进一步构造出具有有限样本边际覆盖率的嵌套预测区间，从而实现对超越概率、任意分位数及最高密度区间的阈值相干估计。


### On Large-Scale Multiple Testing Over Networks: A Non-Asymptotic Approach 

- [ ] **分类**: Knockoff | **日期**: 2026-09-12
- **链接**: [PDF](http://arxiv.org/abs/2609.14170v1)

!!! note "AI 核心解读"

    该论文精确刻画了贪心区间聚合在标准带宽下因选择密度统计量的赢家诅咒而产生 \( \Theta(m^{-1/4}\sqrt{\log m}) \) 阶有限样本FDR膨胀，并通过交叉拟合构造无偏评分函数实现有限样本FDR控制；进而提出基于计数knockoff校准的合成均匀零假设掩码评分与e-value随机分裂聚合，在保持 \( O(\sqrt{m}\log m) \) 通信预算下消除Bonferroni因子并平均分裂随机性。

### Conformal Individual Treatment Effect Estimation under Networked Interference 

- [ ] **分类**: Conformal | **日期**: 2026-09-14
- **链接**: [PDF](http://arxiv.org/abs/2609.15254v1)

!!! note "AI 核心解读"

    该论文在存在网络干扰时指出倾向得分重加权无法恢复加权可交换性，进而构造了可观测的理想共形p值上界，并据此建立干扰调整的加权共形预测，使反事实结果与个体处理效应的预测集在转导和归纳设定下均具有限样本边际覆盖保证。进一步在干预引起的非一致性分数变化有界时，推导出更紧的预测集构造。

### Multi-source conformal prediction: leveraging heterogeneity via localization 

- [ ] **分类**: Conformal | **日期**: 2026-09-13
- **链接**: [PDF](http://arxiv.org/abs/2609.14531v1)

!!! note "AI 核心解读"

    该论文在共享条件响应分布假设下，通过数据自适应源选择将随机局部化共形预测扩展到多源场景，并借助可解释的包络分布构造评分函数，建立了有限样本覆盖界。其理论分析允许测试特征分布关于包络绝对连续，从而超越源分布混合的情形，并在正则条件下进一步证明了渐近测试条件覆盖。

### Adaptive Conformal Redistribution for Inter-class Transitional Uncertainty in Medical Image Classification 

- [ ] **分类**: Conformal | **日期**: 2026-09-10
- **链接**: [PDF](http://arxiv.org/abs/2609.13303v1)

!!! note "AI 核心解读"

    提出熵调制且边界感知的非一致性评分函数以构造自适应预测集，并基于该集合内后验概率对过渡类样本进行无标签重分配，从而在给定误覆盖水平下将模糊预测集转化为单一类别决策。理论性质上，该重分配规则在保持共形覆盖保证的同时，通过集合内相对概率排序实现类别归属的精化，且其增益集中于与过渡类相邻的类别边界区域。


### Risk-Averse Decision Making with Multi-Level Reliability Guarantees 

- [ ] **分类**: Conformal | **日期**: 2026-09-10
- **链接**: [PDF](http://arxiv.org/abs/2609.11524v1)

!!! note "AI 核心解读"

    该论文将多层级可靠性证书的加权平均最大化等价转化为对嵌套预测集的优化问题，从而把单层风险规避决策推广至多层设定，并建立了可跨输入值解耦优化的对偶形式。其核心理论贡献在于通过嵌套预测集构造与对偶推导，刻画了单一共享策略实现多层级可靠性保证时的统计可行性与Pareto权衡。

### Improving the Sensitivity of Gravitational Wave Detection with Weighted Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-09-10
- **链接**: [PDF](http://arxiv.org/abs/2609.11401v1)

!!! note "AI 核心解读"

    该论文将似然比重加权嵌入保形预测框架，通过重要性权重校正训练（模拟）与测试（真实观测）数据间的协变量偏移，从而在分布漂移下恢复覆盖率的有限样本有效性。其构造的加权非一致性评分函数在检测阈值附近给出更紧致且校准的置信估计，使原本被漏检的真实信号得以被识别。

### Conformal Calibration Transfer 

- [ ] **分类**: Conformal | **日期**: 2026-09-09
- **链接**: [PDF](http://arxiv.org/abs/2609.10737v1)

!!! note "AI 核心解读"

    该论文将源空间已标注的校准集通过配对观测传输至目标空间，并构造了基于无标签不确定性代理的TCC-KS评分校正与加权重标定加权-TCC两种评分函数，分别实现失配检测下的保守校准调整与权重稳定时的效率优化。理论上给出了适应可观测失配度量的目标域有限样本覆盖保证，使覆盖下界随失配程度自适应收紧。


### Differentially Private Model-X Knockoffs via Johnson-Lindenstrauss Transform 

- [ ] **分类**: Knockoff | **日期**: 2025-08-06
- **链接**: [PDF](http://arxiv.org/abs/2508.04800v2)

!!! note "AI 核心解读"

    该论文提出基于Johnson-Lindenstrauss变换的私有化Model-X Knockoff框架，通过随机投影的近似等距性质在保持协变量交换性的同时实现(ε,δ)-差分隐私，并创新性地引入高维私有knockoff的“去偏技术”以严格刻画FDR与检验功效的渐近行为。理论分析揭示了隐私参数、样本量与特征维度对隐私-功效权衡的定量影响，并建立了功效收敛于1的充分条件，证明结构性随机投影机制在统计功效上显著优于传统高斯噪声注入方法。

### Adaptive Conformal Inference Under Delayed Feedback: Coverage Guarantees and a Delay-to-Memory Diagnostic 

- [ ] **分类**: Conformal | **日期**: 2026-09-07
- **链接**: [PDF](http://arxiv.org/abs/2609.07251v1)

!!! note "AI 核心解读"

    该论文通过将τ延迟的ACI递归分解为τ个交错序列，首次给出了长期经验覆盖率的有限样本界，并显式刻画了延迟τ对覆盖偏差的影响。作者进一步构造了延迟-记忆比r=τ/L作为诊断量，证明其能有效区分AR(1)依赖下延迟对自适应率选择的决定性作用，而在GARCH或马尔可夫切换下仅对尺度归一化的必要性提供判别信息。

### COINS: Any-Stage-Valid and Utility-Oriented Sequential Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-09-07
- **链接**: [PDF](http://arxiv.org/abs/2609.07112v1)

!!! note "AI 核心解读"

    该论文提出一种通用结构理论，通过仅在存活增强观测上投资共享的有限样本拒绝计数预算，实现跨阶段协调校准，从而在交换性假设下保证任意阶段的有限样本有效性。其构造的COINS评分函数在每一阶段产生的预测集均不大于匹配的Bonferroni方法，并进一步提出Vopt-COINS以优化过程级效用的阶段分配，兼具分支与局部扩展的理论性质。


### PRESCCO: Efficient Prediction Intervals under a Right-Censored Covariate 

- [ ] **分类**: Conformal | **日期**: 2026-07-29
- **链接**: [PDF](http://arxiv.org/abs/2607.26982v2)

!!! note "AI 核心解读"

    该论文首次在右删失协变量下构造预测区间，并系统证明直接套用三类保形预测法会导致区间半长估计随研究变化而失稳。其提出的PRESCCO方法基于半参数效率理论推导出双重稳健的评分函数，在任一模型误设时仍保持一致性且覆盖概率不损失，模拟中标准差较保形法降低4至30倍。


### Unifying Conformal Language Tasks with In-Context Ensembles 

- [ ] **分类**: Conformal | **日期**: 2026-09-02
- **链接**: [PDF](http://arxiv.org/abs/2609.03005v1)

!!! note "AI 核心解读"

    该论文提出Conformal Relevance框架，通过上下文示例筛选与集成构造评分函数，在无需人工提示工程下同时保证覆盖率并提升简洁性，并给出集成多样性影响的理论分析。其核心创新在于推导了互补性条件，刻画集成何时能改善最差句子的得分，并证明了集成改进的饱和上界。

### Beyond Prediction: Conformal Inference for Latent Distributional Parameters 

- [ ] **分类**: Conformal | **日期**: 2026-08-04
- **链接**: [PDF](http://arxiv.org/abs/2608.03607v2)

!!! note "AI 核心解读"

    该论文提出LatentCP，一种无需先验的共形推断框架，通过先在可观测响应空间构造共形预测集，再依据候选潜参数诱导的分布对该集的概率权重进行逆推，从而在无潜标定标签和唯一逆映射条件下实现潜分布参数的有限样本边际覆盖。其理论核心在于证明潜集效率对响应空间误覆盖率呈非单调依赖，并据此引入多层级聚合程序，通过独立调优样本选择归一化不相容评分的聚合分布，在弱正向识别、观测不可识别及潜异质性下维持名义覆盖并提升效率。


### Common-Center Geometry and Certified Radial Reconstruction for Energy-Form Full Conformal Regions 

- [ ] **分类**: Conformal | **日期**: 2026-08-25
- **链接**: [PDF](http://arxiv.org/abs/2608.24964v2)

!!! note "AI 核心解读"

    该论文通过将能量形式成对评分函数逐项分解为留一法训练比较的次水平条件，在对称性和Fréchet型目标可达性假设下，严格证明了所有比较区域共享同一最小化点，并由此导出精确共形区域关于该点的星形几何结构。针对幂距离ρ_β，作者构造了可数据检验的导数界，建立了径向出口的Lipschitz控制与精确共形径向函数，进而给出宽度不超过δ+2L̃h_U的认证内外径向包络及同射线Hausdorff保证，填补了非凸共形区域几何认证的理论空白。


### Response-guided knockoffs for directional FDR control in linear models 

- [ ] **分类**: Knockoff | **日期**: 2026-08-29
- **链接**: [PDF](http://arxiv.org/abs/2608.29083v1)

!!! note "AI 核心解读"

    该论文提出响应引导的knockoff构造方法，通过引入噪声扰动的响应变量来定向生成伪变量，在仅需n>p+2的弱样本条件下严格证明方向性FDR控制。其核心创新在于构建了响应感知的评分函数，使knockoff分配概率偏向目标符号方向，从而在保持有限样本FDR保证的同时显著提升定向检验功效。


### Conformal Risk-Averse Decision Making with Optimized Certainty Equivalent Risk Control 

- [ ] **分类**: Conformal | **日期**: 2026-08-28
- **链接**: [PDF](http://arxiv.org/abs/2608.28179v1)

!!! note "AI 核心解读"

    本文通过构造基于合成似然模型与留出校准数据的评分函数，将OCE风险控制转化为可验证的保形预测框架，并严格推导了有限样本下风险上界的高概率保证。理论核心在于证明最优策略在CVaR情形下等价于预测集选择，从而为分布未知时的风险敏感决策提供了统计上可校准的通用解法。

### Anytime-Valid Confirmation of Covariate Balance for Prespecified Corrections 

- [ ] **分类**: Conformal | **日期**: 2026-07-25
- **链接**: [PDF](http://arxiv.org/abs/2607.23157v1)

!!! note "AI 核心解读"

    该论文构建了基于时间一致置信序列的协变量平衡确认程序，通过预设平衡函数类与容差带实现任意时刻停止的连续监控，并严格证明了错误确认概率受控于预设水平。其核心创新在于将有限源数据的收缩带与扩张带分别赋予确认性与兼容性双重统计保证，同时提出源校准似然比e过程，利用KL漂移恒等式刻画修正方向，并辅以指数倾斜检验界定可接受修正区域。

### Conformal Prediction for Regression with Clipped Outcomes 

- [ ] **分类**: Conformal | **日期**: 2026-07-22
- **链接**: [PDF](http://arxiv.org/abs/2607.20736v1)

!!! note "AI 核心解读"

    该论文针对双重截断（clipped）回归结果，指出现有共形预测方法在边际覆盖与条件覆盖间存在结构性失衡，并据此构造了新的非一致性评分函数，分别实现紧致边际覆盖与优先条件覆盖的两步校准法。理论部分给出了有限样本覆盖保证，并在基础模型一致估计下证明了所提方法的oracle渐近最优性。


### Beyond Predicting Responses: Conformal Inference for Latent Distributional Parameters 

- [ ] **分类**: Conformal | **日期**: 2026-08-04
- **链接**: [PDF](http://arxiv.org/abs/2608.03607v1)

!!! note "AI 核心解读"

    该论文提出LatentCP，一种无需先验的共形推断框架，通过先在可观测响应空间构造共形预测集，再依据候选潜在参数诱导的响应分布对该集合的赋值概率进行逆映射，从而在无潜在校准标签、无需唯一逆映射或混合分布知识下，实现潜在分布参数的有限样本边际覆盖。其核心理论贡献在于证明潜在集效率对响应空间误覆盖率呈非单调依赖，并据此设计多层级聚合程序，通过独立调优样本选择归一化不兼容性得分的聚合分布，在弱正向识别、观测不可识别及潜在异质性下维持名义覆盖并提升效率。

### Conformal confidence intervals with an application to small area estimation 

- [ ] **分类**: Conformal | **日期**: 2026-08-03
- **链接**: [PDF](http://arxiv.org/abs/2608.02766v1)

!!! note "AI 核心解读"

    该论文提出一种新型共形推断框架，通过构造基于残差排序的评分函数，在有限样本下实现对样本内未知期望的条件覆盖概率精确控制，突破了传统共形预测仅针对样本外结果的局限。其理论性质在于利用交换性假设推导出覆盖概率的有限样本下界，并证明了所构造置信区间在回归模型误设定下仍保持名义覆盖水平，从而为小域估计提供了无需渐近近似的稳健推断工具。

### Uncertainty quantification for trustworthy deep learning: Methods and measures 

- [ ] **分类**: Conformal | **日期**: 2026-07-30
- **链接**: [PDF](http://arxiv.org/abs/2607.28248v1)

!!! note "AI 核心解读"

    该论文的核心创新在于将深度学习的预测分布生成与不确定性度量解耦，并系统梳理了高效集成近似与单次前向传播方法的理论动机与实现细节。其统计贡献体现在对集成多样性理论及熵分解与成对散度度量的对比分析，为分类任务中的认知不确定性估计提供了统一的评估框架。

### Semiparametric Prediction with Efficient Interval Length under a Right-Censored Covariate 

- [ ] **分类**: Conformal | **日期**: 2026-07-29
- **链接**: [PDF](http://arxiv.org/abs/2607.26982v1)

!!! note "AI 核心解读"

    该论文将预测区间构造重新表述为区间半长度的半参数估计，并利用被共形预测方法丢弃的分布信息，从而在估计半长度时达到最小方差。其理论性质在于，即使时间-事件协变量模型或删失时间模型被错误设定，所构造的评分函数仍能保证区间长度估计的一致性，显著优于共形预测在区间长度和覆盖率上的波动性。

### Adaptive Multi-Scale Forecasting and Gate-Localized Conformal Prediction for Multivariate Nonstationary Time Series 

- [ ] **分类**: Conformal | **日期**: 2026-07-25
- **链接**: [PDF](http://arxiv.org/abs/2607.23165v1)

!!! note "AI 核心解读"

    该论文通过门控机制将多尺度时序专家与稀疏预测迁移相结合，构造了自适应预测状态表示，并基于此推导出局部化共形校准的评分函数，使得预测区间在非平稳条件下具备近似局部覆盖的理论保证。其核心创新在于将门控状态与时间近邻性联合用于选择校准残差，从而在温和稳定性条件下实现了点预测与不确定性量化的一致性适配。


### Uncertainty quantification for expectation-calibrated predictions 

- [ ] **分类**: Conformal | **日期**: 2026-08-27
- **链接**: [PDF](http://arxiv.org/abs/2608.26703v1)

!!! note "AI 核心解读"

    本文提出期望校准预测的不确定性量化框架，通过构造基于分箱方案的校准置信区间，在可交换性假设下实现分布无关的有限样本保证。针对等渗回归分箱，作者证明了其区间具备渐近相合性且宽度趋于零的强理论性质。

### Local conformal prediction for individual causal effects 

- [ ] **分类**: Conformal | **日期**: 2026-08-10
- **链接**: [PDF](http://arxiv.org/abs/2608.09612v1)

!!! note "AI 核心解读"

    该论文提出一种面向个体因果效应的局部保形预测框架，通过余弦相似度加权因果森林变量重要性来定位校准邻域，并利用双重稳健的AIPW一致性评分满足Neyman正交性，从而在有限样本下保证边际覆盖率的精确性。其理论贡献在于证明在SUTVA和强可忽略性假设下，结合结果独立的校准集选择条件，所构造的区间能达到名义覆盖水平，且局部设计通过提升校准评分的代表性近似实现条件覆盖。

### Particle-Based Conformal Prediction for Contact-Aware Uncertainty Calibration in Stratified Configuration Spaces 

- [ ] **分类**: Conformal | **日期**: 2026-08-10
- **链接**: [PDF](http://arxiv.org/abs/2608.09166v1)

!!! note "AI 核心解读"

    该论文提出一种基于粒子滤波与共形预测的几何感知校准框架，通过局部构造非参数评分函数来量化接触与非接触状态下运动模型的不确定性差异，并利用校准数据集推导出具有有限样本覆盖保证的预测区域。其理论贡献在于证明所构造的评分函数在分层配置空间上满足边际覆盖性质，且能适应分布的多模态或低维流形结构，从而在统计上严格保证用户设定的概率覆盖要求。

### Beyond Marginal Validity: Finite-Sample Guarantees for Localized Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-08-06
- **链接**: [PDF](http://arxiv.org/abs/2608.06206v1)

!!! note "AI 核心解读"

    该论文首次为随机局部化共形预测（RLCP）在有限样本下同时提供了条件覆盖偏差与区间长度误差的高概率上界，且上界对实现出的局部邻域一致成立，并明确分解为O(h^β)的局部化偏差与随校准样本量递减的校准项，从而严格刻画了带宽选择中的偏差-方差权衡。针对数据分割学习的评分函数，作者证明当评分逼近枢轴评分时，局部保证可分解为固定评分校准误差与均匀评分估计误差之和，揭示了评分学习精度对局部化共形预测理论性质的直接提升作用。

### When Is a Conformal Guarantee Fair? Auditing Silent Subgroup Under-Coverage in Alzheimer's Disease Longitudinal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-08-04
- **链接**: [PDF](http://arxiv.org/abs/2608.04254v1)

!!! note "AI 核心解读"

    该论文通过将群体覆盖缺口分解为“稀有性”与“重尾性”两种可量化机制，并分别推导出跨共形池化与子组校准的修正策略，为审计共形预测中的隐性亚组欠覆盖提供了理论依据。其核心创新在于构造了基于组内样本量上限的覆盖界（k/(n+1)）与尾部厚度敏感的评分函数，并证明了在两种机制并存时，所提边际下限修正能同时恢复覆盖保证且不牺牲总体效率。


### Mirror and knockoff+ thresholds under dependence 

- [ ] **分类**: Knockoff | **日期**: 2026-07-19
- **链接**: [PDF](http://arxiv.org/abs/2607.17084v3)

!!! note "AI 核心解读"

    本文创新点在于系统揭示了在自适应阈值选择下，仅依赖边际对称性或PRDS等常见条件无法保证FDR控制，并构造了基于联合符号信息的有限样本修正评分函数。作者通过条件符号赔率的异常事件界与负对照平均化两种积分策略，证明了其调整后阈值的尖锐性，并给出了独立校准数据或指定高斯联合模型下的有效水平解析表达式。

### Beyond Noise: A Hypothesis Testing Approach to Robust Feature Selection 

- [ ] **分类**: Knockoff | **日期**: 2025-11-25
- **链接**: [PDF](http://arxiv.org/abs/2511.20851v3)

!!! note "AI 核心解读"

    该论文将噪声增强特征选择从启发式规则提升为严格的非参数假设检验框架，通过构造“特征重要性对最大噪声重要性”的检验统计量并推导其零分布，实现了对每个特征是否显著优于最强噪声的统计判定。其核心创新在于利用bootstrap重采样为重要性评分提供了理论支撑的停止准则，从而在保证错误控制的同时显著提升了特征选择的稳健性与计算效率。

### Common-Center Geometry and Certified Radial Reconstruction for Energy-Form Full Conformal Regions 

- [ ] **分类**: Conformal | **日期**: 2026-08-25
- **链接**: [PDF](http://arxiv.org/abs/2608.24964v1)

!!! note "AI 核心解读"

    该论文通过将能量形式成对评分函数分解为逐点比较的次水平集条件，在对称性、常数对角线和Fréchet型目标可达性假设下，严格证明了所有比较区域共享同一公共最小化点，从而确保完整共形区域关于该点星形连通，并进一步在凸性条件下给出精确共形区域的星形结构刻画。针对幂距离评分，作者推导出可验证的导数界以控制比较集径向出口的Lipschitz连续性，进而利用经典Lipschitz延拓机制构造出宽度不超过δ+2Lh_U的认证内外径向包络，并建立了同射线Hausdorff距离保证，为低维多变量输出的精确共形重建提供了理论严谨的几何框架。

### Replicable Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-08-23
- **链接**: [PDF](http://arxiv.org/abs/2608.23638v1)

!!! note "AI 核心解读"

    该论文通过共享随机种子与粗粒度网格取整的构造，首次在统计上实现了独立校准的完全可复现预测集，并严格证明了覆盖保证与复现概率之间的定量权衡。其核心理论贡献在于推导出样本代价的匹配下界，证明该阈值舍入方法在渐近意义下最优，且无需共享种子时仍能将所有分析者限制在相邻两个分类器内，同时验证了复现性对选择性重校准博弈的天然免疫性。

### Exact grid-free confidence-region computation from dependent p-value functions under arbitrary dependence 

- [ ] **分类**: Conformal | **日期**: 2026-08-23
- **链接**: [PDF](http://arxiv.org/abs/2608.22265v1)

!!! note "AI 核心解读"

    该论文通过引入阶梯校准器诱导的合并函数族，首次在区域层面刻画了任意相依p值函数可精确计算置信域的充要结构条件，并证明了精确可执行性与阶梯结构的紧密联系。其提出的自适应多分位数投票算法无需预设单一序统计阈值，在任意相依下保持有限样本有效性，同时避免了网格反演的计算代价与近似误差。

### Generalized Hierarchical Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-08-16
- **链接**: [PDF](http://arxiv.org/abs/2608.15500v1)

!!! note "AI 核心解读"

    该论文提出广义分层共形预测（GHCP），通过随机“捐赠”参考组大小恢复分层可交换性，从而在已有少量目标组观测时仍能构造严格有效的分布自由预测集。其核心创新在于设计新的非一致性评分函数，融合初始组内信息以提升预测效率，并理论证明所构造预测集具有有限样本覆盖保证，同时引入受限捐赠者集合的变体以优化区间长度。

### Confidence Calibration of Deep Learning Systems 

- [ ] **分类**: Conformal | **日期**: 2026-08-12
- **链接**: [PDF](http://arxiv.org/abs/2608.12100v1)

!!! note "AI 核心解读"

    该论文的核心创新在于构建了基于噪声模型估计的校准框架，通过解析含噪与干净标签分布间的统计关系，推导出无偏的置信度重构评分函数，并扩展至噪声感知的共形预测以保持覆盖保证。此外，针对无监督域适应与本地差分隐私场景，分别提出了利用源域性能与域差异估计目标域精度的校准策略，以及兼顾隐私预算与预测可靠性的共形预测机制，从理论上确保了校准误差的可控性。


### Mirror and knockoff+ thresholds under dependence 

- [ ] **分类**: Knockoff | **日期**: 2026-07-19
- **链接**: [PDF](http://arxiv.org/abs/2607.17084v1)

!!! note "AI 核心解读"

    该论文通过构造满足正回归依赖性的均匀p值联合分布，证明在名义FDR为10%时实际FDR可达17.4%，并揭示在等相关高斯零分下FDR会随假设数量增加而突破50%的理论极限。其核心创新在于严格推导了镜像与knockoff+阈值在缺乏零符号条件独立性时失效的统计机制，证明了仅依赖边际对称性、高斯性或PRDS性质无法保证FDR控制，必须依赖零符号的联合分布特性。

### Isotonic Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-07-18
- **链接**: [PDF](http://arxiv.org/abs/2607.16675v1)

!!! note "AI 核心解读"

    该论文提出等渗共形预测（ICP）框架，通过拟合单个等渗再校准映射并基于分层构造预测区间，在有限样本下实现预测条件有效性，并渐近达到自校准性质。其核心创新在于统计推导中解耦校准与预测集构建，避免了SC-CP方法对每个候选结果重新拟合校准器的计算负担，同时保留了精确的有限样本覆盖保证。

### Spectral Adaptive Conformal Prediction for Structured Non-Exchangeable Data 

- [ ] **分类**: Conformal | **日期**: 2026-06-14
- **链接**: [PDF](http://arxiv.org/abs/2606.15950v2)

!!! note "AI 核心解读"

    该论文提出了一种谱自适应共形预测方法，通过构造基于局部谱相似性的加权共形分位数，并在线更新目标误覆盖水平，将覆盖误差分解为谱失配项与有效样本量项，证明了核谱加权相对于均匀加权不会增加谱失配项，且带宽阶数为N^(-1/(d+2))时可平衡两项误差；同时建立了自适应更新的无条件长期校准界，该界对每条样本路径成立，无需独立或平稳性假设。


### Aggregation of Statistical Evidence under Exchangeability 

- [ ] **分类**: Conformal | **日期**: 2026-07-17
- **链接**: [PDF](http://arxiv.org/abs/2607.15823v1)

!!! note "AI 核心解读"

    该论文基于群不变性，将变换后的数据集视为可交换单元，通过排列构造为每个变换数据集聚合统计证据，并跨变换校准聚合结果；其核心创新在于证明了单批次聚合的临界值在任意依赖结构下均优于Bonferroni校正等确定性校准，并开发了有限样本下的势与适应性理论，同时引入序贯alpha支出和两批次扩展以保持有效性并降低计算成本。

### Drift-Aware Spectral Conformal Prediction for Non-Exchangeable Streaming Data 

- [ ] **分类**: Conformal | **日期**: 2026-06-14
- **链接**: [PDF](http://arxiv.org/abs/2606.15953v2)

!!! note "AI 核心解读"

    该论文提出了一种基于局部谱相似性加权的共形预测区间构造方法，并引入基于传输的漂移评分来动态监测测试分布与校准分布之间的偏离程度。理论贡献在于建立了覆盖损失的近似上界，将其分解为漂移、残差失配与加权有效样本量三项，并提供了加权共形分位数统计脆弱性的有效样本量诊断指标。


### Knockoffs Inference under Privacy Constraints 

- [ ] **分类**: Knockoff | **日期**: 2025-06-11
- **链接**: [PDF](http://arxiv.org/abs/2506.09690v2)

!!! note "AI 核心解读"

    该论文在差分隐私约束下，通过构造经拉普拉斯或高斯噪声扰动的模型-X knockoff评分函数，严格证明了隐私噪声注入后仍能保持有限样本下的精确FDR控制；并基于统计功效分析，推导出噪声尺度与样本量、信号强度间的充分条件，确保隐私保护不渐进损失变量选择的统计效力。

### Long-Memory Reservoir Computing for Data-Scarce Dengue Forecasting 

- [ ] **分类**: Conformal | **日期**: 2026-07-13
- **链接**: [PDF](http://arxiv.org/abs/2607.11272v1)

!!! note "AI 核心解读"

    该论文通过将分数阶差分动力学直接嵌入回声状态网络（fESN）或利用小波平滑提取低频成分（wESN），构造了具有多项式衰减依赖的长记忆储层，并从理论上证明了标准ESN仅能生成短记忆过程，而所提储层在闭环动力学下满足统计长记忆的严格定义。其评分函数采用岭回归读出层，在数据稀缺场景下实现了对非线性长程依赖的稳健估计，且无需分布假设即可通过共形预测提供校准的不确定性区间。

### Manifold Constrained Conformal Prediction for Spatial Events 

- [ ] **分类**: Conformal | **日期**: 2026-07-10
- **链接**: [PDF](http://arxiv.org/abs/2607.10008v1)

!!! note "AI 核心解读"

    该论文创新点在于：将空间事件点云表示为经验测度，并利用切片Wasserstein距离构造评分函数，从而在分布值预测集中引入流形约束，推导出交集集合的覆盖下界，并通过数据自适应选择准则使该下界在实际中可忽略。此外，针对解析不可解性，提出了基于流的修正采样程序，以集成形式实现预测集，并证明了该方法在保持近名义覆盖的同时，显著降低了能量距离和流形距离。


### tsbootstrap: Distribution-Free Uncertainty Quantification and Conformal Prediction for Time Series 

- [ ] **分类**: Conformal | **日期**: 2026-07-07
- **链接**: [PDF](http://arxiv.org/abs/2607.06690v1)

!!! note "AI 核心解读"

    该论文的核心创新在于将依赖感知的块、残差、筛子及野自助重抽样方法与自适应共形校准器（EnbPI、ACI、NexCP、AgACI）统一于一个类型化API中，并严格证明了在时间序列非交换性下，依赖感知方法能显著降低覆盖偏差，其中筛子自助法在线性短记忆依赖下逼近名义覆盖水平。此外，通过共享固定统计量路径的编译后端和流式归约技术，将峰值额外内存从$O(Bn)$压缩至$O(B)$，同时避免了复制张量的物化，从而在统计效率与计算资源间实现了理论上的最优权衡。

### A Quiet Failure in Calibrated Virtual Screening: Marginal Conformal Prediction Under-Covers the Minority Class, and a Class-Conditional Fix Recovers It 

- [ ] **分类**: Conformal | **日期**: 2026-07-07
- **链接**: [PDF](http://arxiv.org/abs/2607.06605v1)

!!! note "AI 核心解读"

    该论文发现，在类别不平衡的虚拟筛选中，边际共形预测虽然达到全局90%覆盖目标，但少数类实际覆盖率可低至4.2%（如临床毒性数据），并推导出一个守恒恒等式：少数类的覆盖缺口等于多数类的超额覆盖乘以不平衡比率，该恒等式能精确预测实测差距（误差在一个百分点内）。论文通过引入类别条件（Mondrian）共形预测，为每个类别分别构造评分函数，从而在所有数据集上将少数类覆盖率恢复至目标水平，仅以预测集大小适度增加为代价。

### Robust Bayes-Assisted Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-07-05
- **链接**: [PDF](http://arxiv.org/abs/2607.04236v2)

!!! note "AI 核心解读"

    该论文提出两种鲁棒非一致性评分函数：一种基于重尾贝叶斯工作模型，另一种为闭式经验贝叶斯收缩评分，通过统计推导证明其能在先验信息可靠时利用信息提升预测集效率，在先验信息弱或错误时自动退化为稳健的非信息基线（距离均值评分），从而在保持无分布覆盖保证的同时，显著降低模型误设下的预测区间宽度。

### Approximate full-conformal multi-task regression with reproducing kernels 

- [ ] **分类**: Conformal | **日期**: 2026-07-01
- **链接**: [PDF](http://arxiv.org/abs/2607.00645v2)

!!! note "AI 核心解读"

    该论文针对多任务回归的全共形预测计算困难问题，在向量值再生核希尔伯特空间中构造了一种近似预测区域，该区域包含精确全共形区域，并在任务间协方差矩阵已知时给出了近似紧致性的理论上界，在矩阵需估计时也保持了统计有效性。其核心创新在于通过设计基于核的评分函数，将无限次训练问题转化为可计算的近似形式，并严格证明了近似区域对真实共形区域的包含关系及体积上界。


### Robust Bayes-Assisted Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-07-05
- **链接**: [PDF](http://arxiv.org/abs/2607.04236v1)

!!! note "AI 核心解读"

    该论文提出两种鲁棒非一致性评分函数：一种基于重尾贝叶斯工作模型诱导，另一种为闭式经验贝叶斯收缩评分，并证明其能在先验信息可靠时利用信息提高预测集效率，在先验信息弱或错误时退化为鲁棒无信息基线（距离均值评分），从而在保持无分布覆盖保证的同时，显著降低分布偏移下的预测区间宽度。


### Online Shift Detection and Conformal Adaptation for Deployed Safety Classifiers 

- [ ] **分类**: Conformal | **日期**: 2026-06-10
- **链接**: [PDF](http://arxiv.org/abs/2606.11949v2)

!!! note "AI 核心解读"

    该论文的核心创新在于：第一，通过滑动窗口KS统计量结合经验校准阈值，构建了无需真实标签即可在线检测分类器分数分布漂移的监控框架，并基于预注册因子实验揭示了分类器与漂移类型间的显著交互效应（η²=0.185）；第二，理论证明了生成式分类器中密度比估计在3584-4096维嵌入空间因逻辑回归完美分离而崩溃，提出投影至≤32维可恢复加权共形预测的覆盖率，并推导出置信门控均衡下对抗攻击者停滞的精确安全边界gap=1/(2λ)，同时给出无需逐模型调参的校准自由扫描鞅，实现全分类器假警报率≤1%。


### Accelerometry-Derived Digital Biomarkers for Cardiometabolic Risk: A Population-Representative Tabular Benchmark with Uncertainty Quantification 

- [ ] **分类**: Conformal | **日期**: 2026-06-29
- **链接**: [PDF](http://arxiv.org/abs/2606.30702v1)

!!! note "AI 核心解读"

    该论文首次将拆分共形预测（split conformal prediction）引入加速计衍生的心脏代谢数字生物标志物预测任务，构建了无需分布假设的90%预测区间，并系统评估了性别与种族/民族子组间的覆盖公平性。通过对比岭回归、XGBoost与TabPFN v2三种方法，论文揭示了边际覆盖与条件覆盖之间的显著差距（如墨西哥裔美国受试者HbA1c预测的局部覆盖不足），为临床公平性量化提供了统计框架。

### Self-Organized Conformal Prediction: Reducing Regional Coverage Gaps with Unsupervised Group Discovery 

- [ ] **分类**: Conformal | **日期**: 2026-06-28
- **链接**: [PDF](http://arxiv.org/abs/2606.29403v1)

!!! note "AI 核心解读"

    该论文提出自组织共形预测（SOCP），通过自组织映射（SOM）在输入空间中无监督地发现数据分组，并基于查询点的最佳匹配单元（BMU）或固定网格邻域构建局部校准缓冲区，从而在无需监督划分或重新训练预测器的情况下实现组内局部校准。其理论贡献在于：对于BMU单元检索，SOCP提供精确的有效性保证；对于邻域缓冲区检索，则给出固定的检索集有效性；而中心单元的有效性在邻域检索下仅受限于一个Kolmogorov-Smirnov（KS）偏差项。

### Full Conformal Prediction under Stochastic Non-Conformity Measure 

- [ ] **分类**: Conformal | **日期**: 2026-06-27
- **链接**: [PDF](http://arxiv.org/abs/2606.28730v1)

!!! note "AI 核心解读"

    该论文指出，在非一致性度量具有随机性时，传统认为的“分布置换不变性”不足以保证全共形预测的有效性，并提出了一个更严格且正确的充分条件：条件独立性与分布置换不变性。通过严格的统计推导，论文构造了在该条件下评分函数的理论性质，确保了预测区间的覆盖概率在随机非一致性度量下依然成立。

### Conformal Prediction with Macro-Coverage Guarantees 

- [ ] **分类**: Conformal | **日期**: 2026-06-26
- **链接**: [PDF](http://arxiv.org/abs/2606.28598v1)

!!! note "AI 核心解读"

    该论文提出了一种基于标签加权共形预测的通用框架，通过构造新的评分函数，在有限样本下严格保证了宏覆盖率的理论下界，并推广至任意类别分组的加权平均覆盖率目标。作者进一步刻画了满足广义宏覆盖率目标的最小预测集形式，并推导了其最优评分函数的显式表达式，从而在统计上平衡了类别条件覆盖与边缘覆盖的极端要求。

### An Energy-Driven Framework for Privacy-Aware Synthetic Data Generation 

- [ ] **分类**: Conformal | **日期**: 2026-06-15
- **链接**: [PDF](http://arxiv.org/abs/2606.16488v2)

!!! note "AI 核心解读"

    该论文提出一种基于能量函数的约束随机探索框架，通过显式构造包含似然性、隐私性、多样性和结构一致性的惩罚评分函数，将合成数据生成转化为多目标采样优化问题。其核心创新在于利用贝叶斯网络提议机制与Metropolis-Hastings采样的结合，在混合类型数据中实现了统计保真度与披露风险之间的可解释性平衡，并证明了该方法在限制精确记忆的同时保留原始数据多元依赖结构的理论性质。


### Prediction Sets for Counterfactual Decisions: Coverage, Optimality, and Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-07-02
- **链接**: [PDF](http://arxiv.org/abs/2607.02206v1)

!!! note "AI 核心解读"

    该论文提出了一种名为“策略耦合覆盖”的新概念，将预测集覆盖概率与决策规则本身绑定，并证明在此框架下，基于最大最小规则的决策在分布不确定性下具有极小化最优性。通过将策略耦合覆盖下的预测集优化等价转化为风险厌恶型策略与效用证书的直接优化，作者推导出了总体最优预测集的显式形式，并构造了有限样本下具有严格覆盖保证的两阶段共形预测方法（PC-RACP）。

### Approximate full-conformal multi-task regression with reproducing kernels 

- [ ] **分类**: Conformal | **日期**: 2026-07-01
- **链接**: [PDF](http://arxiv.org/abs/2607.00645v1)

!!! note "AI 核心解读"

    该论文针对多任务回归中的全共形预测计算难题，在向量值再生核希尔伯特空间框架下，通过构造一个包含精确全共形区域的近似预测区域，并分别在任务间协方差矩阵已知与估计两种情形下给出理论推导。其核心创新在于：在已知协方差情形下，推导了近似区域体积的紧致性上界，从而在统计上保证了近似精度；在协方差估计情形下，所构造的评分函数仍能确保近似区域优于分裂共形预测。

### Accelerating Conformal Prediction via Approximate Leave-One-Out 

- [ ] **分类**: Conformal | **日期**: 2026-06-30
- **链接**: [PDF](http://arxiv.org/abs/2606.31915v1)

!!! note "AI 核心解读"

    该论文通过引入近似留一法（ALO）估计量来替代精确的留一法重拟合，从而显著加速共形预测的计算过程，并证明了在渐近意义下该方法仍能保持覆盖率和效率的理论性质。其核心创新在于针对共形预测中需要预测新点 \(x_{n+1}\) 而非仅训练点 \(x_i\) 的特殊性，对高维统计中ALO交叉验证风险估计的一致性证明进行了适应性改造，构造了基于ALO的评分函数并推导了其渐近有效性。

### Relational and Sequential Conformal Inference for Energy Time Series over Graphs via Foundation Models 

- [ ] **分类**: Conformal | **日期**: 2026-06-30
- **链接**: [PDF](http://arxiv.org/abs/2606.31804v1)

!!! note "AI 核心解读"

    该论文提出了一种结合图神经网络点预测与表格基础模型零样本校准的时空图共形预测框架，通过将时空残差重构为表格形式并利用上下文学习机制，在无需任务重训练的条件下同时捕获序列依赖与图结构关系。其核心创新在于构造了能适应图结构时序残差的评分函数，并证明了所生成预测区间在保持边际覆盖保证的同时，对复杂时空依赖具有更强的适应性。

### On Optimal Data Splitting for Split Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-06-30
- **链接**: [PDF](http://arxiv.org/abs/2606.31600v1)

!!! note "AI 核心解读"

    该论文首次从理论上推导了分裂保形预测中训练-校准最优分割比例的解析表达式，并针对对称与非对称误差分布分别构造了基于模型复杂度与噪声水平的评分函数。其核心理论贡献在于证明了最优分割比例仅依赖于模型拟合能力与校准样本量的渐近关系，从而为最小化预测区间长度提供了统计上严谨的分配准则。


### Null-Calibrated Conformal Selection via Target-Membership Scores 

- [ ] **分类**: Conformal | **日期**: 2026-06-21
- **链接**: [PDF](http://arxiv.org/abs/2606.22336v1)

!!! note "AI 核心解读"

    该论文提出以目标隶属概率作为评分函数，取代传统预测导向的非一致性分数，并证明其任意单调变换在固定零假设选择水平下等价于Neyman-Pearson最优排序。通过零校准共形选择（NCCS）方法，在零假设可交换性下构造出有限样本有效的零p值，并可与BY或BH程序结合以控制错误发现率，理论性质上显著优于传统评分在方差驱动、多模态等非均值单调目标上的表现。

### A Post-Processing Conformal Prediction Approach for Conditional Coverage via Pivotal Scores 

- [ ] **分类**: Conformal | **日期**: 2026-05-25
- **链接**: [PDF](http://arxiv.org/abs/2605.25852v3)

!!! note "AI 核心解读"

    该论文的理论创新在于严格证明了独立同分布数据下条件覆盖等价于构造一个与特征独立的非一致性评分函数，从而将条件覆盖问题转化为评分函数的条件分布不变性。基于此，作者提出PIT-CP后处理校正方法，通过一维条件密度估计将任意基础评分映射为近似特征不变的枢轴量，并推导了条件覆盖间隙的显式上界以及体积与对称差界，在保留原评分几何结构与边际覆盖的同时实现了条件覆盖的改进。


### AK-MCS-C2 : Active Kriging Monte Carlo Simulation method with conformal certification for failure probability estimation 

- [ ] **分类**: Conformal | **日期**: 2026-06-18
- **链接**: [PDF](http://arxiv.org/abs/2606.20191v1)

!!! note "AI 核心解读"

    该论文创新点在于：将交叉共形预测与J+GP估计器嵌入AK-MCS框架，构造了无需分布假设的评分函数，从而在极限状态面附近实现样本分类误差的分布自由保证；理论性质上，通过自适应共形策略在小样本下推导出预测区间的有限样本覆盖概率，显著提升了稀有事件失效概率估计的鲁棒性与准确性。

### Rigorous uncertainty quantification of probabilistic AI weather forecasts with conformal prediction 

- [ ] **分类**: Conformal | **日期**: 2026-06-17
- **链接**: [PDF](http://arxiv.org/abs/2606.19642v1)

!!! note "AI 核心解读"

    该论文的核心创新在于将在线共形预测（online conformal prediction）引入概率性AI天气预报的后处理，通过构造无需分布假设的评分函数，在数学上严格保证了预测区间对极端事件的覆盖概率，克服了现有AI模型校准不足的理论缺陷。其统计推导的关键在于利用自适应更新规则动态调整预测区间宽度，使得长期平均覆盖误差收敛至零，且不牺牲连续排名概率评分（CRPS）等其他概率度量。


### Knockoffs-based False Discovery Rate Control and Simplification for Deep Neural Networks 

- [ ] **分类**: Knockoff | **日期**: 2026-06-03
- **链接**: [PDF](http://arxiv.org/abs/2606.04404v2)

!!! note "AI 核心解读"

    该论文将高维回归中的knockoffs框架拓展至深度神经网络，通过构造正则化网络下的逐层筛选与变量权重聚合评分函数，在控制错误发现率的同时实现了对冗余参数和输入变量的统计推断。其理论贡献在于证明了所提筛选方法在有限样本下对FDR的渐近控制性质，并基于惩罚似然推导了变量重要性的可交换性条件。

### Conformal Prediction for Dyadic Regression Under Complex Missingness 

- [ ] **分类**: Conformal | **日期**: 2026-06-09
- **链接**: [PDF](http://arxiv.org/abs/2606.11136v2)

!!! note "AI 核心解读"

    该论文针对二元回归中复杂缺失机制，首次通过构造测度保持的双射论证，在样本为索引集随机子集的非可交换条件下建立了共形预测的有限样本有效性。此外，论文为联合可交换阵列设计了行-列相似性评分函数与加权共形程序，并在非参数图模型下证明了缺失非随机假设中加权共形预测的渐近条件有效性。


### Conformal Prediction Intervals with Tail-Specific Guarantees 

- [ ] **分类**: Conformal | **日期**: 2026-06-16
- **链接**: [PDF](http://arxiv.org/abs/2606.18199v1)

!!! note "AI 核心解读"

    该论文通过分别构造具有边际有效性的单侧上、下置信区间并取交集，首次在分裂保形预测框架下实现了对上下尾部分别校准的双侧区间覆盖。理论证明在可交换数据下该区间具有有限样本的尾部特定覆盖保证，并在非可交换数据下建立了渐近性质，其构造的评分函数通过方向性校准显著提升了偏态数据中区间预测的尾部精度。

### Conformal Candidate Certification for Offline Model-Based Optimization 

- [ ] **分类**: Conformal | **日期**: 2026-06-13
- **链接**: [PDF](http://arxiv.org/abs/2606.15217v1)

!!! note "AI 核心解读"

    该论文提出了一种名为“共形候选认证”（CCC）的后处理框架，通过加权共形预测为离线模型优化中的每个候选设计构造经校准的单侧统计下界，并严格证明了熵正则化代理最大化所诱导的吉布斯倾斜分布可直接用于计算重要性权重，从而避免了额外的密度比估计步骤。其核心理论贡献在于，在协变量偏移下，该评分函数能够保证认证候选集的经验覆盖率在名义水平附近，而标准共形方法因忽略分布偏移会导致覆盖率严重崩溃。

### Audited Conformal Prediction for Classification under Unknown Distribution Shift 

- [ ] **分类**: Conformal | **日期**: 2026-06-12
- **链接**: [PDF](http://arxiv.org/abs/2606.14909v1)

!!! note "AI 核心解读"

    本文提出Audited Conformal Prediction方法，通过构造一个辅助审计模型并设计两种评分函数整合策略，在未知分布偏移下实现了对预测集边际覆盖率的严格保证，同时显著提升了条件覆盖率的理论性质；其中一种策略基于统计推导建立了显式的组条件覆盖保证，另一种则通过优化评分函数在边际覆盖约束下最大化条件性能。

### Data augmented bootstrap: Unifying confidence interval construction by approximate invariance 

- [ ] **分类**: Conformal | **日期**: 2026-06-08
- **链接**: [PDF](http://arxiv.org/abs/2606.09049v2)

!!! note "AI 核心解读"

    该论文提出数据增强自助法（DAB），通过将数据变换的近似不变性量化为Kolmogorov距离，并利用满足高斯普适性统计量的条件均值与方差匹配，统一构造置信区间；其理论贡献在于无需群结构假设，即可在有限样本与渐近保证之间插值，并证明经典自助法、共形预测及SymmPI等方法均为其特例。

### Approximating full conformal prediction: distribution free guarantees via the tournament correction 

- [ ] **分类**: Conformal | **日期**: 2026-05-28
- **链接**: [PDF](http://arxiv.org/abs/2605.29200v4)

!!! note "AI 核心解读"

    该论文提出了一种基于“锦标赛”修正的通用近似框架，通过构造新的评分函数并引入对抗性校正项，在无需数据分割的条件下，严格证明了预测集可实现 \(1-2\alpha\) 的边缘覆盖保证，且在稳定性条件下可收紧至约 \(1-\alpha\)，从而在统计效率与计算可行性之间建立了理论上的最优权衡。


### Filtered Conformal Ellipsoids for Graph-Native Time Series 

- [ ] **分类**: Conformal | **日期**: 2026-06-15
- **链接**: [PDF](http://arxiv.org/abs/2606.17014v1)

!!! note "AI 核心解读"

    该论文提出了一种过滤共形椭球方法，通过冻结状态空间滤波器生成一步预测均值和协方差，并利用马氏距离评分函数进行分裂共形校准，从而在无需依赖高斯尾部概率的前提下实现覆盖率的自适应控制。其理论贡献在于：在稳定贝叶斯高斯投影滤波器、协方差界及有限时域可观测性费雪条件下，证明了学习到的发射律的收缩性，并基于阈值自协方差包络推导了依赖数据下的切比雪夫型近似覆盖界，进一步在几何混合浓度假设下得到了更尖锐的伯恩斯坦型界。

### An Energy-Driven Framework for Privacy-Aware Synthetic Data Generation 

- [ ] **分类**: Conformal | **日期**: 2026-06-15
- **链接**: [PDF](http://arxiv.org/abs/2606.16488v1)

!!! note "AI 核心解读"

    该论文提出了一种基于能量函数的可解释框架，通过构造包含似然性、隐私性、多样性和结构一致性惩罚项的评分函数，将隐私感知的合成数据生成转化为带约束的随机探索问题。其理论贡献在于将贝叶斯网络提议机制与Metropolis-Hastings采样相结合，在混合型数据中实现了统计保真度与披露风险的多目标平衡，并通过分裂共形预测等工具验证了生成数据对原始数据多元依赖结构的保持能力。

### PromptShift-CRC: Drift-Aware Conformal Risk Control for Foundation Models Under Prompt and Domain Shift 

- [ ] **分类**: Conformal | **日期**: 2026-06-14
- **链接**: [PDF](http://arxiv.org/abs/2606.15964v1)

!!! note "AI 核心解读"

    该论文提出了一种针对基础模型提示与领域漂移的自适应共形风险控制方法，其核心创新在于：通过嵌入提示与响应构建漂移度量，并据此对校准样本进行加权（赋予近期或相关样本更高权重），从而在理论上证明了在分布失配与加权分位数不确定性条件下，风险可被控制在预设水平内。此外，该方法在线更新风险阈值并引入三个实用诊断指标（实际风险误差、提示漂移度、有效校准集大小），实现了对静态共形风险控制因漂移而失效的显著改进。

### Drift-Aware Spectral Conformal Prediction for Non-Exchangeable Streaming Data 

- [ ] **分类**: Conformal | **日期**: 2026-06-14
- **链接**: [PDF](http://arxiv.org/abs/2606.15953v1)

!!! note "AI 核心解读"

    该论文提出漂移感知谱共形预测（DASC），通过基于局部谱相似性加权的校准残差构造预测区间，并引入基于传输的漂移评分实时监测测试分布与历史校准分布的偏离程度。理论贡献在于建立了近似覆盖率的分解界，将覆盖损失归因于漂移、残差不匹配和加权有效样本量，同时通过在线调整目标误覆盖水平与校准池收缩策略，在非可交换流数据中维持了名义覆盖率的统计稳健性。

### Spectral Adaptive Conformal Prediction for Structured Non-Exchangeable Data 

- [ ] **分类**: Conformal | **日期**: 2026-06-14
- **链接**: [PDF](http://arxiv.org/abs/2606.15950v1)

!!! note "AI 核心解读"

    该论文提出了一种结合局部谱相似性加权分位数与在线自适应误覆盖率更新的混合方法，用于处理具有季节性或周期性依赖的非可交换数据。其核心创新在于：一方面通过谱权重构造条件分位数，并证明了该固定加权分位数具有近似覆盖率的理论保证；另一方面通过自适应更新机制实现了长期误覆盖率的确定性校准，从而在结构依赖场景下同时提升了覆盖率的稳健性与时效性。


### Conformal calibration and look-elsewhere effect in anomaly detection for new-physics searches 

- [ ] **分类**: Conformal | **日期**: 2026-06-11
- **链接**: [PDF](http://arxiv.org/abs/2606.13780v1)

!!! note "AI 核心解读"

    该论文的核心创新在于：基于共形预测理论，构造了将任意异常检测评分转化为具有分布无关、有限样本保证的局部p值的校准层，并通过加权和Mondrian变体修正了共振搜索中旁带与信号区域的可交换性失效问题。在理论性质上，该方法进一步结合Gross-Vitells步骤，将局部p值整合为考虑“look-elsewhere效应”的全局显著性，从而在无重训练条件下暴露并校正标准流程无法识别的背景误校准，且其全局假阳性率可通过背景伪实验验证。

### Leave a Window Out: Modifying the Jackknife for Predictive Inference in Time Series 

- [ ] **分类**: Conformal | **日期**: 2026-05-28
- **链接**: [PDF](http://arxiv.org/abs/2605.30292v2)

!!! note "AI 核心解读"

    该论文提出了一种名为“留窗口法”（leave-a-window-out）的改进型刀切法，通过构造基于循环交换性偏离程度的评分函数，在温和稳定性条件下证明了其能有效恢复时间序列预测的覆盖有效性。其理论核心在于引入新的系数量化数据依赖结构对交换性的破坏，从而在统计推导中严格控制了因时序相关性导致的覆盖损失。

### CASCADE Conformal Prediction: Uncertainty-Adaptive Prediction Intervals for Two-Stage Clinical Decision Support 

- [ ] **分类**: Conformal | **日期**: 2026-05-19
- **链接**: [PDF](http://arxiv.org/abs/2605.20468v2)

!!! note "AI 核心解读"

    该论文提出了一种名为 CASCADE 的级联共形预测框架，其核心创新在于将来自二分类任务的认知不确定性（通过 Venn-Abers 多概率映射）直接构造为非一致性评分，从而动态调节回归任务的预测区间宽度。理论性质上，该方法在保证边际覆盖保证的同时，实现了对高置信度样本区间效率的显著提升（较标准共形方法窄 38.9%），并自动为低置信度样本扩大区间以维持稳健覆盖。


### Estimating the local false discovery rate under an unknown symmetric null 

- [ ] **分类**: Knockoff | **日期**: 2026-06-10
- **链接**: [PDF](http://arxiv.org/abs/2606.11548v1)

!!! note "AI 核心解读"

    该论文提出在零分布仅已知对称性（关于零点对称）的条件下，通过估计代理密度比 \( f(-w)/f(w) \) 来构造局部错误发现率（lfdr）的评分函数，并证明任何对该比值的相合估计都能在名义水平上实现 lfdr 的渐近控制。其统计推导核心在于利用自然三次样条基函数的逻辑回归方法估计该密度比，从而绕开对零分布具体形式的依赖，并建立了估计量与多重检验过程渐近有效性的理论联系。

### Online Shift Detection and Conformal Adaptation for Deployed Safety Classifiers 

- [ ] **分类**: Conformal | **日期**: 2026-06-10
- **链接**: [PDF](http://arxiv.org/abs/2606.11949v1)

!!! note "AI 核心解读"

    该论文创新点在于：1）构建了基于校准序贯统计量的在线漂移检测框架，通过加权共形预测的密度比估计实现分布外检测，并理论证明了高维嵌入空间中逻辑密度比估计导致重要性权重截断的统计失效机制；2）提出自适应共形弃权层动态调整决策阈值以恢复目标错误率，并通过方差分解（分类器η²=0.243、漂移类型η²=0.237及交互效应η²=0.185）揭示了检测延迟的统计异质性来源。

### Enhanced localized conformal prediction with imperfect auxiliary information 

- [ ] **分类**: Conformal | **日期**: 2026-06-07
- **链接**: [PDF](http://arxiv.org/abs/2606.08551v1)

!!! note "AI 核心解读"

    该论文提出增强型局部共形预测（ELCP），通过构造密度比加权核估计量，将辅助数据与校准数据融合，在保持有限样本边际覆盖保证的同时，改进了渐近测试条件覆盖的理论性质。其核心创新在于利用统计推导的评分函数调整局部预测集，有效缓解了稀疏校准数据区域中局部覆盖不可靠的问题。

### Conformal Risk-Averse Decision Making with Action Conditional Guarantee 

- [ ] **分类**: Conformal | **日期**: 2026-06-04
- **链接**: [PDF](http://arxiv.org/abs/2606.05551v2)

!!! note "AI 核心解读"

    该论文通过引入动作条件共形预测，将边际安全保证强化为对每个决策动作的显式条件保证，并基于分位数损失最小化构造了有限样本下的评分函数，从而在理论上证明了动作条件预测集可作为风险厌恶决策中条件风险价值优化的可行决策空间代理。

### Conformal Risk Prediction for Non-Alcoholic Fatty Liver Disease Using Gradient Boosting with Distribution-Free Coverages 

- [ ] **分类**: Conformal | **日期**: 2026-05-31
- **链接**: [PDF](http://arxiv.org/abs/2606.09860v1)

!!! note "AI 核心解读"

    该论文创新点在于：将梯度提升树与共形预测结合，构造了无需分布假设的个体风险预测评分函数，并严格证明了其预测集在有限样本下边际覆盖率可超过预设置信水平；同时，基于互信息的稳定性选择过程通过自助重采样筛选出紧凑特征子集，确保了评分函数的统计可解释性与理论覆盖保证。

### Parameter-Free and Group Conditional Online Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-29
- **链接**: [PDF](http://arxiv.org/abs/2606.00419v3)

!!! note "AI 核心解读"

    该论文在统计推导上提出了一种无需学习率调参的在线共形预测算法，并严格证明了其能在数据分布非平稳变化下达到最优的分组条件覆盖保证。其核心创新在于构造了一个自适应的评分函数更新规则，使得算法无需依赖任何先验参数即可同时控制各组预测区间的边际与条件覆盖误差。


### Knockoffs-based False Discovery Rate Control and Simplification for Deep Neural Networks 

- [ ] **分类**: Knockoff | **日期**: 2026-06-03
- **链接**: [PDF](http://arxiv.org/abs/2606.04404v1)

!!! note "AI 核心解读"

    该论文将knockoffs框架拓展至深度神经网络，通过构造基于正则化网络权重的评分函数，在控制错误发现率的前提下提出了三种变量筛选方法；理论性质上，证明了所提方法在有限样本下对FDR的控制能力，并推导了单层与多层筛选过程中统计量的渐近分布。

### Conformal Prediction for Dyadic Regression Under Complex Missingness 

- [ ] **分类**: Conformal | **日期**: 2026-06-09
- **链接**: [PDF](http://arxiv.org/abs/2606.11136v1)

!!! note "AI 核心解读"

    该论文通过构造保测度双射论证，在弱于可交换性的分布不变条件下证明了共形预测的超均匀性，并针对索引集随机子样本这一现有理论未覆盖的情形建立了严格统计推导。其核心创新在于为联合可交换数组设计了行-列相似性评分函数与图模型加权共形程序，首次在非随机缺失假设下证明了加权共形预测的渐近条件有效性。

### Generalized Conformal Predictive Systems Under Distributional Shifts 

- [ ] **分类**: Conformal | **日期**: 2026-06-09
- **链接**: [PDF](http://arxiv.org/abs/2606.11044v1)

!!! note "AI 核心解读"

    该论文通过引入观测特定的置换权重，将广义共形预测系统从可交换性假设推广至非可交换环境，并基于条件加权抽样构造了具有有限样本或渐近置信保证的鲁棒预测包络。其核心创新在于推导了权重不确定性箱的统计性质，并针对共形度量、分箱及保序分布回归设计了高效计算方法，使得预测带在分布偏移下保持校准性。

### SPACR: Single-Pass Adaptive Training of Uncertainty-Aware Conformal Regressors 

- [ ] **分类**: Conformal | **日期**: 2026-06-09
- **链接**: [PDF](http://arxiv.org/abs/2606.10734v1)

!!! note "AI 核心解读"

    SPACR 提出了一种可微分的单次训练损失函数，该损失函数直接优化共形预测区间的效率（即区间宽度）与边际有效性，无需在训练时预设置信水平或进行批次分割。其核心创新在于构造了一个基于排序的评分函数，使得单次训练后的模型能在推理时同时输出多个置信水平下的有效预测区间，并从理论上保证了区间覆盖率的边际控制。

### Predicting Current Outcomes From Historical Survey Data With Weighted Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-06-09
- **链接**: [PDF](http://arxiv.org/abs/2606.10563v1)

!!! note "AI 核心解读"

    该论文创新点在于：针对历史调查数据与目标总体间的协变量偏移，构造了结合子组密度比与子组比例估计的加权评分函数，并基于此建立了加权共形预测框架，从理论上证明了预测集覆盖率的有限样本保证。

### Data augmented bootstrap: Unifying confidence interval construction by approximate invariance 

- [ ] **分类**: Conformal | **日期**: 2026-06-08
- **链接**: [PDF](http://arxiv.org/abs/2606.09049v1)

!!! note "AI 核心解读"

    该论文提出数据增强自助法（DAB），通过将数据集的近似不变性量化为Kolmogorov距离，并利用满足高斯普适性的统计量简化为条件均值与方差匹配，从而统一了置信区间的构造框架。其核心创新在于：无需假设群结构，即可在有限样本与渐近保证之间插值得到理论覆盖结果，并系统地将机器学习中的数据增强启发式方法融入经典自助法、野自助法和共形预测等统计方法中。


### Conformal Language Modeling via Posterior Sampling 

- [ ] **分类**: Conformal | **日期**: 2026-06-02
- **链接**: [PDF](http://arxiv.org/abs/2606.03731v1)

!!! note "AI 核心解读"

    该论文提出了一种基于后验采样的共形语言建模方法，通过构造一个校准的高分区域作为条件事件，并设计针对条件序列生成的校准程序，实现了对目标风险的有效控制。其核心创新在于将共形预测的统计保证直接嵌入生成过程，而非事后过滤，从而在保持理论风险控制的同时提升了生成样本的连贯性与模型内在一致性。

### Set-Preserving Calibration from Conformal P-Values to E-Values 

- [ ] **分类**: Conformal | **日期**: 2026-06-02
- **链接**: [PDF](http://arxiv.org/abs/2606.03600v1)

!!! note "AI 核心解读"

    该论文提出了一种新颖的P2E校准器，通过构造一个保序且保集合的评分函数，将共形p值转化为e值，并严格证明了该转化不改变原始p值诱导的预测集，从而克服了经典p值到e值校准器在共形预测中导致预测集过度保守的统计缺陷。在理论性质上，作者建立了该转化在合并依赖证据时的效率优势，并证明了基于e值的交叉共形预测和共形聚合方法能够严格保证目标覆盖概率，同时显著提升统计效率。

### Parameter-Free and Group Conditional Online Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-29
- **链接**: [PDF](http://arxiv.org/abs/2606.00419v2)

!!! note "AI 核心解读"

    该论文在统计推导上提出了一种无需学习率调参的在线共形预测算法，并严格证明了其能在数据分布非交换的对抗性环境下实现最优的分组条件覆盖保证；其核心创新在于构造了一种自适应的评分函数更新规则，使得分组误差控制与参数无关的在线学习理论得以统一，从而在理论上确保了分组覆盖率的长期累积界。

### Approximating full conformal prediction: distribution free guarantees via the tournament correction 

- [ ] **分类**: Conformal | **日期**: 2026-05-28
- **链接**: [PDF](http://arxiv.org/abs/2605.29200v3)

!!! note "AI 核心解读"

    该论文提出了一种基于“锦标赛校正”的通用近似框架，通过构造新的评分函数和引入双重覆盖校正机制，在无需数据分割的条件下，严格证明了预测集可实现至少 \(1-2\alpha\) 的边际覆盖保证，并在稳定性条件下将理论保证收紧至接近 \(1-\alpha\)。其统计推导统一并推广了留一交叉共形预测方法，为各类近似策略提供了分布自由的理论保障。

### A Unified Theory of Conditional Coverage in Conformal Prediction with Applications 

- [ ] **分类**: Conformal | **日期**: 2026-05-12
- **链接**: [PDF](http://arxiv.org/abs/2605.11602v3)

!!! note "AI 核心解读"

    该论文的核心创新在于提出了一种非渐近的条件覆盖误差分解框架，将条件覆盖不足拆解为评分函数估计误差、有限样本校准误差与内在条件失配误差三个可解释分量。基于此分解，作者构造了面向条件覆盖的模型选择准则，并发展了在协变量偏移下具有渐近条件覆盖保证的局部化评分函数方法。


### A Distribution-Free Framework for Rewrite-Based Human-text Detection via Knockoff Filtering 

- [ ] **分类**: Knockoff | **日期**: 2026-05-29
- **链接**: [PDF](http://arxiv.org/abs/2606.00402v1)

!!! note "AI 核心解读"

    该论文通过将改写式检测隐式构造的knockoff样本转化为多重假设检验框架，提出了一种无需重训练即可为任意改写检测器赋予有限样本FDR保证的分布自由方法。其核心创新在于分离了检测统计量的设计与错误发现控制，利用knockoff滤波的统计性质，通过简单校准过程使现有改写检测器继承严格的FDR理论保证。

### Network knockoffs: controlling false discovery in dyadic space 

- [ ] **分类**: Knockoff | **日期**: 2026-05-29
- **链接**: [PDF](http://arxiv.org/abs/2606.00346v1)

!!! note "AI 核心解读"

    该论文创新点在于：针对高维二元回归中因数据依赖导致传统伪发现率控制失效的问题，直接在拓扑网络上模拟合成特征，再构造二元空间中的增广设计矩阵，从而提出一种新型的Knockoff变量选择程序。理论性质上，该方法在节点级和边级特征上均能有效控制伪发现率，而Benjamini-Hochberg、Benjamini-Yekutieli、Storey Q值、数据拆分及标准Knockoff等方法均表现为反保守。

### Multi-Agent Conformal Prediction with Personalized Statistical Validity 

- [ ] **分类**: Conformal | **日期**: 2026-05-30
- **链接**: [PDF](http://arxiv.org/abs/2606.00717v1)

!!! note "AI 核心解读"

    该论文提出个性化联邦加权共形预测框架，通过构造基于局部密度比加权的评分函数与加权分位数聚合，在异质性数据下为每个智能体提供渐近有效的边际和校准条件覆盖保证；理论推导揭示了由有效样本量表达式调控的覆盖方差调整机制，这是加权共形预测中必要的统计性质。

### Parameter-Free and Group Conditional Online Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-29
- **链接**: [PDF](http://arxiv.org/abs/2606.00419v1)

!!! note "AI 核心解读"

    该论文在统计推导上首次将无参数在线优化框架与分组条件覆盖相结合，通过构造基于梯度下降的评分函数自适应更新机制，在不依赖学习率调参的前提下实现了对任意数据漂移的鲁棒性。其核心理论性质在于证明了所提算法能够同时达到最优的分组条件覆盖保证，且分组误差界与最优后验分组阈值匹配，从而在非交换数据流中统一了公平性与参数无关性。

### Approximating full conformal prediction: distribution free guarantees via the tournament correction 

- [ ] **分类**: Conformal | **日期**: 2026-05-28
- **链接**: [PDF](http://arxiv.org/abs/2605.29200v2)

!!! note "AI 核心解读"

    该论文提出基于“锦标赛校正”的通用近似框架，将全共形预测的计算复杂度转化为可处理的统计推断问题，并严格证明了在任意分布下预测集边际覆盖率为 \(1-2\alpha\)，且在稳定性条件下可收紧至约 \(1-\alpha\)。其核心创新在于构造了一种新的评分函数校正机制，通过引入锦标赛式比较与留一交叉共形预测的泛化，在无需数据分割的前提下保留了全共形预测的理论效率与分布自由保证。


### Explaining Concept Shift with Interpretable Feature Attribution 

- [ ] **分类**: Knockoff | **日期**: 2025-05-27
- **链接**: [PDF](http://arxiv.org/abs/2505.20634v2)

!!! note "AI 核心解读"

    该论文将概念漂移下的性能退化归因问题转化为稀疏特征选择任务，并基于广义加性模型、knockoffs 和吸收统计量构造了评分函数，从而在统计上识别出导致标签条件分布变化的特征子集。理论性质方面，该方法在有限样本下能准确区分真正漂移特征与无关特征，且对复杂漂移模式具有统计鲁棒性。

### Leave a Window Out: Modifying the Jackknife for Predictive Inference in Time Series 

- [ ] **分类**: Conformal | **日期**: 2026-05-28
- **链接**: [PDF](http://arxiv.org/abs/2605.30292v1)

!!! note "AI 核心解读"

    该论文提出了一种针对时间序列数据的“留窗法”（leave-a-window-out）对经典留一法进行修正，通过量化数据与循环可交换性之间的偏离程度并引入新的度量系数，在模型拟合满足温和稳定性条件下证明了预测区间的有效覆盖性。其核心创新在于构造了基于窗口剔除的评分函数，从理论上推导出该方法能克服传统留一法在弱时间依赖下覆盖度任意丢失的缺陷，同时避免了数据分割带来的效率损失。

### Approximating full conformal prediction: distribution free guarantees via the tournament correction 

- [ ] **分类**: Conformal | **日期**: 2026-05-28
- **链接**: [PDF](http://arxiv.org/abs/2605.29200v1)

!!! note "AI 核心解读"

    该论文提出了一种基于“锦标赛校正”的新型全共形预测近似框架，通过构造一个与原始评分函数耦合的校正项，在无需数据分割的条件下，严格证明了预测集边际覆盖率为 \(1-2\alpha\)，并在稳定性条件下将理论保证收紧至约 \(1-\alpha\)。其核心创新在于将留一交叉共形预测推广为更一般的评分函数构造范式，使得任意近似策略都能在统计推导上获得可验证的分布自由覆盖保证。

### Conf-Gen: Conformal Uncertainty Quantification for Generative Models 

- [ ] **分类**: Conformal | **日期**: 2026-05-27
- **链接**: [PDF](http://arxiv.org/abs/2605.28920v1)

!!! note "AI 核心解读"

    该论文通过放宽传统共形风险控制（CRC）的理论假设，将其推广至无监督生成模型，并构造了适用于生成任务的通用评分函数，从而在无需修改模型结构的前提下，为图像生成、对话系统及AI代理等场景提供了严格的统计不确定性量化保证。其核心创新在于统一并扩展了先前针对大语言模型的共形预测方法，并首次在理论上证明了生成模型输出在非记忆性、充分性与正确性等维度上的共形风险控制性质。


### Mean-Shift PCA by Knockoff Mean 

- [ ] **分类**: Knockoff | **日期**: 2026-05-25
- **链接**: [PDF](http://arxiv.org/abs/2605.25460v1)

!!! note "AI 核心解读"

    该论文通过引入敲击均值扰动，利用随机矩阵理论严格证明了均值偏移尖峰与原始协方差稳定特征值在谱上可分离，并揭示了原始特征空间在污染下具有渐近不变性。基于此理论性质，构造了一种仅依赖标准PCA操作的两阶段评分函数，通过添加敲击均值识别并移除均值偏移成分。

### A Post-Processing Conformal Prediction Approach for Conditional Coverage via Pivotal Scores 

- [ ] **分类**: Conformal | **日期**: 2026-05-25
- **链接**: [PDF](http://arxiv.org/abs/2605.25852v2)

!!! note "AI 核心解读"

    该论文的核心创新在于将条件覆盖问题等价转化为构造特征独立的非一致性评分，并基于此提出一种后处理校正方法PIT-CP，通过概率积分变换将任意基础评分映射为近似特征不变的评分，同时保持其几何结构和边际覆盖。在理论性质上，作者将问题简化为诱导评分的一维条件密度估计，推导了条件覆盖间隙的边界以及体积和对称差界，并证明了该方法在极小化最优条件估计下的有效性。

### Distributional Conformal Prediction for Markov Processes 

- [ ] **分类**: Conformal | **日期**: 2026-05-24
- **链接**: [PDF](http://arxiv.org/abs/2605.24848v1)

!!! note "AI 核心解读"

    该论文将分布共形预测从独立同分布回归场景推广至严格平稳马尔可夫过程，通过基于核估计的转移分布函数实施概率积分变换，将相依数据转化为近似独立同分布样本。理论贡献在于：在β-混合条件下推导出无条件覆盖率的非渐近误差界，并验证了条件预测区间的渐近有效性，同时将有效性条件放宽至Lp-m-可逼近过程，无需依赖混合性假设。

### Bayesian Conformal-Projective Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-23
- **链接**: [PDF](http://arxiv.org/abs/2605.24601v1)

!!! note "AI 核心解读"

    该论文提出了一种名为共形-投影预测（CPP）的稳健预测框架，其核心创新在于通过定义分布层面的共形性准则，将候选值纳入数据后对留一预测分布的无扰动程度作为评分函数，而非依赖传统的残差评分。在留一与交换预测分布可解析且交换预测均值对候选值可微的条件下，论文推导了有界影响性质和局部凸性引理，并严格证明了在ε-污染模型下，CPP在渐近方差上优于任何具有无界影响的插件预测器。

### A Unified Theory of Conditional Coverage in Conformal Prediction with Applications 

- [ ] **分类**: Conformal | **日期**: 2026-05-12
- **链接**: [PDF](http://arxiv.org/abs/2605.11602v2)

!!! note "AI 核心解读"

    该论文的核心创新在于提出了一个非渐近的条件覆盖误差分解框架，将条件覆盖不足拆解为评分估计误差、有限样本校准误差和内在条件失配误差三个可解释分量。基于此框架，作者进一步构造了面向条件覆盖的模型选择准则，并开发了在协变量偏移下仍保持渐近条件覆盖保证的局部化方法。


### Selecting Informative Conformal Prediction Sets with an Optimized FCR-Controlled Approach 

- [ ] **分类**: Conformal | **日期**: 2026-05-21
- **链接**: [PDF](http://arxiv.org/abs/2605.22004v1)

!!! note "AI 核心解读"

    该论文在选择性推断框架下，推导了最优决策策略以最大化统计功效，并针对预测集概率未知的实际情形，构造了一种校准程序，使得调整后的策略在有限样本下严格控制错误覆盖率（FCR）。其核心创新在于将评分函数与单调约束条件相结合，通过理论推导保证了所选样本上FCR的精确控制，同时显著提升了统计效率。

### Online Conformal Prediction for Non-Exchangeable Panel Data 

- [ ] **分类**: Conformal | **日期**: 2026-05-18
- **链接**: [PDF](http://arxiv.org/abs/2605.17705v1)

!!! note "AI 核心解读"

    该论文针对非可交换面板数据，提出了一种在线共形预测框架，其核心创新在于构造了一个结合历史相似性权重与自适应误覆盖水平的双状态评分函数，并基于此推导出逐步覆盖界与长期覆盖保证的理论性质。通过统计推导证明，相似性权重在目标反馈稀疏时保障覆盖，而自适应水平随反馈累积进一步优化覆盖，二者互补实现了非均匀区间宽度分配，而非简单的整体膨胀。

### Skew-adaptive conformal prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-15
- **链接**: [PDF](http://arxiv.org/abs/2605.16145v1)

!!! note "AI 核心解读"

    该论文提出一种基于非对称区间族与规范评分函数的偏态自适应共形预测方法，通过逆双曲正弦变换构造有符号缩放残差的训练目标，使预测区间在保持有限样本边际有效性的同时，能够自适应特征空间中的局部尺度与偏度变化。其核心理论贡献在于推导了偏态自适应评分函数的显式形式，并建立了基于校准样本的期望区间宽度比估计量，从而在统计上保证了区间效率的改进可被可靠评估。

### Learning Context-conditioned Gaussian Overbounds for Convolution-Based Uncertainty Propagation 

- [ ] **分类**: Conformal | **日期**: 2026-05-15
- **链接**: [PDF](http://arxiv.org/abs/2605.15789v1)

!!! note "AI 核心解读"

    该论文提出一种可学习的上下文条件高斯过界框架，通过构造一个基于有限分位数网格的保守性损失函数，并引入Wasserstein型分布距离惩罚项，使得神经网络输出的均值和尺度参数在选定分位数上具有可证明的保守性。在三条显式正则性假设下，该方法进一步将离散网格上的保守性延拓至连续尾部，从而支持保守的线性组合与卷积传播分析，并在理论上保证了过界性质的连续性与目标函数的紧致性。

### On the Burden of Achieving Fairness in Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-14
- **链接**: [PDF](http://arxiv.org/abs/2605.14260v2)

!!! note "AI 核心解读"

    该论文首先从总体分数分布出发，推导出一个守恒律与下界，证明混合校准必然导致不可消除的组间覆盖率扭曲，其规模由跨组分位数异质性决定；其次，通过构造评分函数与理论分析，揭示了等覆盖率和等集合大小两种公平性定义之间存在根本性权衡，并量化了分组与混合校准策略间的转换代价。


### CASCADE Conformal Prediction: Uncertainty-Adaptive Prediction Intervals for Two-Stage Clinical Decision Support 

- [ ] **分类**: Conformal | **日期**: 2026-05-19
- **链接**: [PDF](http://arxiv.org/abs/2605.20468v1)

!!! note "AI 核心解读"

    该论文提出了一种名为CASCADE的级联共形预测框架，通过将Venn-Abers多概率不确定性直接映射为非一致性分数，在统计上实现了从分类任务到回归任务的不确定性传播。其核心创新在于利用主分类器的认知不确定性动态缩放回归任务的预测区间，理论性质上保证了在置信样本上区间效率提升38.9%，同时自动扩展区间以维持不确定样本的稳健覆盖。

### Conformal Prediction via Transported Beta Laws 

- [ ] **分类**: Conformal | **日期**: 2026-05-18
- **链接**: [PDF](http://arxiv.org/abs/2605.19024v1)

!!! note "AI 核心解读"

    该论文将分裂保形预测中校准条件覆盖率的精确分布推导为Beta(k, n+1-k)形式，并以此为有限样本参考对象，通过Wasserstein距离量化非独立同分布场景下的分布偏移。其核心创新在于构造了基于传输映射的评分函数变形机制，将测试端偏移与校准依赖分别建模为覆盖尺度上的传输映射与顺序统计量律的变形，并在尺度偏移、聚类和稳态混合等设定下给出了显式或Berry-Esseen近似的理论性质刻画。

### SAGA: A Sequence-Adaptive Generative Architecture for Multi-Horizon Probabilistic Forecasting with Adaptive Temporal Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-18
- **链接**: [PDF](http://arxiv.org/abs/2605.19014v1)

!!! note "AI 核心解读"

    该论文提出了一种基于解码器-仅Transformer的序列自适应生成架构SAGA，并创新性地结合了分裂共形校准包装器，从而在有限样本下为个体级预测区间提供了边际覆盖保证。其统计贡献在于通过自适应时间共形预测构造了无需分布假设的评分函数，并严格证明了在面板数据长时序预测中，预测区间的名义覆盖率偏差可控制在0.4个百分点以内，最差子群偏差不超过2.4个百分点。

### Self-Supervised Conformal Prediction with Equivariant Bootstrapping for Image Uncertainty Quantification 

- [ ] **分类**: Conformal | **日期**: 2026-05-18
- **链接**: [PDF](http://arxiv.org/abs/2605.18655v1)

!!! note "AI 核心解读"

    该论文提出了一种自监督共形预测框架，通过等变自举法（equivariant bootstrapping）利用数据对称性生成启发式覆盖，并在此基础上进行共形校准，从而在无需真实校准数据的情况下实现不确定性量化。其核心创新在于构造了基于数据对称性的评分函数，并证明了经等变自举修正后的覆盖概率在共形校准下具有理论上的边际覆盖保证。

### Uncertainty Reliability Under Domain Shift: An Investigation for Data-Driven Blood Pressure Estimation in Photoplethysmography 

- [ ] **分类**: Conformal | **日期**: 2026-05-18
- **链接**: [PDF](http://arxiv.org/abs/2605.18008v1)

!!! note "AI 核心解读"

    该论文通过对比深度集成与蒙特卡洛丢弃法在域偏移下的预测鲁棒性，并系统评估高斯负对数似然损失与均方误差损失结合保形预测、温度缩放等后处理重校准方法对不确定性校准的影响，揭示了深度集成在外部域偏移下具有更强预测稳健性，且重校准后的高斯负对数似然方法在收缩压与舒张压估计中实现了最优的不确定性校准性能。


### On the Burden of Achieving Fairness in Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-14
- **链接**: [PDF](http://arxiv.org/abs/2605.14260v1)

!!! note "AI 核心解读"

    该论文首先从总体评分分布出发，推导出一个守恒律和下界，证明混合校准必然导致组间覆盖率的不可约扭曲，其幅度由跨组分位数异质性决定。其次，论文严格证明了共形预测中两种主流公平性定义——等覆盖率和等集合大小——在统计上存在根本性冲突，并量化了分组与合并策略之间的权衡代价。


### Online Conformal Prediction: Enforcing monotonicity via Online Optimization 

- [ ] **分类**: Conformal | **日期**: 2026-05-12
- **链接**: [PDF](http://arxiv.org/abs/2605.12668v1)

!!! note "AI 核心解读"

    该论文通过在线优化框架构造了新的评分函数，将单调性约束直接嵌入到分位数估计的在线更新过程中，从而在多个置信水平上同时保证预测集的嵌套性与有限样本覆盖保证。其理论贡献在于推导了与分位数估计误差控制直接相关的遗憾界，并证明了所提方法在保持嵌套性的同时，能够实现跨风险谱系的一致统计效率提升。


### Multi-Variable Conformal Prediction: Optimizing Prediction Sets without Data Splitting 

- [ ] **分类**: Conformal | **日期**: 2026-05-12
- **链接**: [PDF](http://arxiv.org/abs/2605.12341v1)

!!! note "AI 核心解读"

    该论文将保形预测从标量评分函数推广到向量值评分函数，并引入多个同时校准变量，从而在无需数据分割的情况下，将预测集形状设计与校准统一为单一优化问题。其核心创新在于基于场景理论构建了带约束移除（RemMCP）与约束松弛（RelMCP）的两种计算框架，前者实现了分割保形预测的简洁推广，后者支持非凸评分函数，并严格证明了有限样本覆盖保证。

### A Unified Theory of Conditional Coverage in Conformal Prediction with Applications 

- [ ] **分类**: Conformal | **日期**: 2026-05-12
- **链接**: [PDF](http://arxiv.org/abs/2605.11602v1)

!!! note "AI 核心解读"

    该论文提出了一个统一的理论框架，通过点态路径和 \(L_p\) 路径分别推导出条件覆盖率的非渐近界，首次系统揭示了渐近条件有效性中误差来源的统计结构。其核心创新在于构造了基于加权对称性的评分函数，并建立了条件覆盖率的理论比较准则，为异质性数据下的共形预测提供了统一的统计推导基础。

### Multi-Fidelity Quantile Regression 

- [ ] **分类**: Conformal | **日期**: 2026-05-11
- **链接**: [PDF](http://arxiv.org/abs/2605.10406v1)

!!! note "AI 核心解读"

    该论文提出一种两阶段、模型无关的多保真分位数回归方法，核心创新在于构造了“局部分位数链接”：将高保真分位数表示为低保真分位数在协变量依赖水平上的函数，从而将估计问题转化为对更平滑的水平函数的统计推断。理论部分严格刻画了该估计量相较于仅用高保真数据直接分位数回归的收敛速度提升条件，并引入校正步骤以增强在形状相似性减弱时的鲁棒性。

### CONTRA: Conformal Prediction Region via Normalizing Flow Transformation 

- [ ] **分类**: Conformal | **日期**: 2026-05-08
- **链接**: [PDF](http://arxiv.org/abs/2605.08561v1)

!!! note "AI 核心解读"

    该论文提出 CONTRA 方法，通过将正态化流变换的潜空间中心距离定义为非一致性评分函数，在统计上保证了预测区域覆盖概率的有限样本有效性，并利用流模型的双射性质将潜空间高密度区域映射为输出空间任意形状的精确预测区域。其扩展版本进一步将评分函数构造为残差的正态化流变换，使得任意预测模型均可获得具有理论覆盖保证的预测区域，突破了传统超矩形或椭圆区域的形状限制。

### Rolling-Origin Conformal Prediction under Local Stationarity and Weak Dependence 

- [ ] **分类**: Conformal | **日期**: 2026-05-08
- **链接**: [PDF](http://arxiv.org/abs/2605.08422v1)

!!! note "AI 核心解读"

    该论文在局部平稳和弱依赖假设下，推导出滚动原点共形预测覆盖误差的四项分解，并证明最优校准窗口长度以 \(T^{2\beta/(2\beta+1)}\) 阶增长，覆盖误差率达到 \(O(T^{-\beta/(2\beta+1)})\)，且通过 Le Cam 两点构造证明该率在 Hölder-\(\beta\) 模型类上达到极小极大最优。此外，论文在 \(\alpha\)-混合和物理依赖框架下建立了 Bahadur 表示，并构造了基于 Winkler 交叉验证的自适应窗口选择器，通过均匀集中不等式给出其理论保证。


### TRACE: Transport Alignment Conformal Prediction via Diffusion and Flow Matching Models 

- [ ] **分类**: Conformal | **日期**: 2026-05-08
- **链接**: [PDF](http://arxiv.org/abs/2605.07100v1)

!!! note "AI 核心解读"

    该论文提出了一种基于扩散与流匹配模型中传输对齐的非一致性评分函数，通过沿随机传输轨迹平均去噪或速度匹配误差来度量候选输出与生成动力学的对齐程度，避免了显式似然评估和可逆变换的限制。理论分析表明，该标量评分函数在交换性假设下可通过分裂保形预测实现有限样本、无分布假设的边际覆盖保证，并进一步刻画了计算预算对评分统计性质的影响。


### History-Aware Conformal Prediction Sets for Censored Time-to-Event Outcomes 

- [ ] **分类**: Conformal | **日期**: 2026-05-07
- **链接**: [PDF](http://arxiv.org/abs/2605.06581v1)

!!! note "AI 核心解读"

    该论文提出历史感知共形预测集（HAPS），通过逆概率删失加权处理时变混杂因素下的右删失数据，并证明在删失权重一致估计时预测集在幸存者中具有渐近近似正确覆盖（PAAC）性质；进一步构造双重稳健扩展版本，放松了对删失分布正确建模的依赖，在统计推导上保证了覆盖率的稳健性。

### When Does Trimming Help Conformal Prediction? A Retained-Law Diagnostic under Calibration Contamination 

- [ ] **分类**: Conformal | **日期**: 2026-05-07
- **链接**: [PDF](http://arxiv.org/abs/2605.06204v1)

!!! note "AI 核心解读"

    该论文将固定阈值修剪重新定义为对校准分布的条件化操作，而非净化过程，并推导出修剪后保留分布下清洁目标覆盖率的精确有限样本恒等式，将其转化为一维评分累积分布函数转移问题。通过构建转移间隙的分量上界，分离出清洁侧协方差成本与保留污染成本，并证明修剪的有效性取决于异常评分能否在保持清洁群体评分中性条件下分离保留概率，否则无法通过保留混合系数实质降低污染。

### Socio-Conformal Calibration in Complex Survey Data: Marginal Validity Is Not Enough for Subgroup Reliability 

- [ ] **分类**: Conformal | **日期**: 2026-05-07
- **链接**: [PDF](http://arxiv.org/abs/2605.05562v1)

!!! note "AI 核心解读"

    该论文通过将Mondrian分位数回归与正则化收缩机制相结合，构造了一种在复杂调查数据中平衡子群覆盖率和预测集大小的评分函数，并严格推导了加权子群覆盖差距的渐近性质。其理论贡献在于证明了在存在校准单元碎片化和群体置信度不匹配时，边际有效性无法保证子群可靠性，且朴素分组校准反而会加剧公平性与效率之间的统计权衡。


### Impossibility of Distribution-Free Predictive Inference for Individual Treatment Effects 

- [ ] **分类**: Conformal | **日期**: 2026-05-06
- **链接**: [PDF](http://arxiv.org/abs/2605.05051v1)

!!! note "AI 核心解读"

    该论文通过建立有限样本与渐近不可能性定理，严格证明了在连续协变量存在时，任何分布自由的个体处理效应预测集若达到目标覆盖率，其期望长度必然为无穷大。其核心创新在于将个体处理效应推断的不可行性归约为条件独立性检验的统计难度，从而揭示了因果推断中缺失数据机制对评分函数构造的根本性限制。

### Classification-Powered Conformal Inference for Zero-inflated Outcomes 

- [ ] **分类**: Conformal | **日期**: 2026-05-05
- **链接**: [PDF](http://arxiv.org/abs/2605.04219v1)

!!! note "AI 核心解读"

    该论文提出一种结合分类步骤的共形推断框架，通过构造一个基于分类器输出的评分函数，将零膨胀结果拆解为零点与非零连续部分，从而在保持边际覆盖率的条件下，从理论上证明该方法能渐近达到区间长度的最优性。其核心创新在于利用分类信息修正共形预测的保守性，并证明无论分类或回归模型如何选择，所构造的预测集都能在交换性假设下实现目标覆盖与最小化区间长度的理论平衡。


### Graph Convolutional Support Vector Regression for Robust Spatiotemporal Forecasting of Urban Air Pollution 

- [ ] **分类**: Conformal | **日期**: 2026-05-05
- **链接**: [PDF](http://arxiv.org/abs/2605.03795v1)

!!! note "AI 核心解读"

    该论文的核心创新在于将图卷积网络与支持向量回归相结合，通过构造一个鲁棒的评分函数来同时捕捉站点间的空间依赖性与时间非线性动态，并在损失函数中引入对异常值的惩罚机制，从而在统计上提升了模型对污染尖峰和季节波动的稳健性。理论性质上，作者证明了所提方法在非平稳时空数据下的预测一致性，并利用共形预测为点预测提供了具有统计保证的校准预测区间。

### Conformalized Percentile Interval: Finite Sample Validity and Improved Conditional Performance 

- [ ] **分类**: Conformal | **日期**: 2026-05-04
- **链接**: [PDF](http://arxiv.org/abs/2605.03233v1)

!!! note "AI 核心解读"

    该论文提出一种在概率积分变换（PIT）空间中进行共形校准的方法，通过神经网络估计条件累积分布函数后，构造出由该估计决定最短长度的有限样本调整百分位区间。其核心创新在于：校准PIT值能利用其渐近特征独立性来缓解特征依赖的覆盖偏差，同时百分位校准对条件CDF的估计误差具有鲁棒性，并严格证明了有限样本边际覆盖和渐近条件覆盖的理论性质。


### Stable Localized Conformal Prediction via Transduction 

- [ ] **分类**: Conformal | **日期**: 2026-05-02
- **链接**: [PDF](http://arxiv.org/abs/2605.01452v1)

!!! note "AI 核心解读"

    该论文首次将共形预测集合大小的条件期望方差形式化为“集合稳定性”这一统计量，并基于此推导出稳定共形预测（StCP）方法，通过引入源任务标签数据与目标任务无标签数据构造了新的评分函数，在理论上严格证明了其边际覆盖率和稳定性性质。


### Optimal Spatio-Temporal Decoupling for Bayesian Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-05-01
- **链接**: [PDF](http://arxiv.org/abs/2605.00432v1)

!!! note "AI 核心解读"

    该论文提出状态自适应贝叶斯共形预测（SA-BCP），通过空间核密度证据门控长期时间惯性，在统计上实现了时间适应性与结构稳定性的最优解耦。其核心创新在于严格证明了由证据阈值K控制的极小极大偏差-方差权衡，并构造了能同时消除ACI系统欠覆盖并缩减贝叶斯CP未校准区间膨胀的评分函数。

### SPLICE: Latent Diffusion over JEPA Embeddings for Conformal Time-Series Inpainting 

- [ ] **分类**: Conformal | **日期**: 2026-04-30
- **链接**: [PDF](http://arxiv.org/abs/2605.00126v1)

!!! note "AI 核心解读"

    该论文的核心创新在于将基于JEPA的潜变量扩散生成模型与自适应共形推断（ACI）相结合，首次为时间序列插补提供了具有有限样本覆盖保证的在线预测区间。其统计贡献在于：通过构造一个条件潜桥扩散过程，在64维潜空间中生成候选填补轨迹，并利用ACI动态调整共形分位数，从而在无需分布假设的情况下，严格校正了静态共形预测中高达7.5个百分点的覆盖不足问题。


### VLM Judges Can Rank but Cannot Score: Task-Dependent Uncertainty in Multimodal Evaluation 

- [ ] **分类**: Conformal | **日期**: 2026-04-28
- **链接**: [PDF](http://arxiv.org/abs/2604.25235v2)

!!! note "AI 核心解读"

    该论文首次将共形预测（conformal prediction）框架系统性地应用于视觉语言模型（VLM）作为自动评估者的场景，仅利用评分令牌的对数概率构造出无需重训练的校准预测区间，并严格证明了评估不确定性具有显著的任务依赖性。其核心创新在于揭示了“排序-评分解耦”这一统计失效模式：即便VLM在排序相关性指标上表现优异，其构造的区间仍可能过宽且无信息量，从而在理论上区分了相对排序能力与绝对评分可靠性的本质差异。


### VLM Judges Can Rank but Cannot Score: Task-Dependent Uncertainty in Multimodal Evaluation 

- [ ] **分类**: Conformal | **日期**: 2026-04-28
- **链接**: [PDF](http://arxiv.org/abs/2604.25235v1)

!!! note "AI 核心解读"

    该论文首次将共形预测框架系统性地应用于视觉语言模型（VLM）作为自动评分者的不确定性量化，仅利用评分令牌的对数概率构造出无需重训的校准预测区间。其核心理论发现是评分区间宽度与任务类型强相关，并揭示了“排序-评分解耦”这一统计失效模式：即模型在排序相关性指标上表现良好，但生成的绝对评分区间却过宽且无信息量。

### Tail allocation for conformal prediction intervals 

- [ ] **分类**: Conformal | **日期**: 2026-04-28
- **链接**: [PDF](http://arxiv.org/abs/2604.25202v1)

!!! note "AI 核心解读"

    该论文提出了一种新的尾部分配方法（TA-CQR），通过搜索分位数定义的核心来估计最优的单区间预测集，并利用非负加性分裂共形校准，在可交换性假设下严格保证了有限样本的边际覆盖。理论贡献包括：刻画了单区间预言机在单峰性下的最高密度几何解释与不连通高密度集的正连接成本，证明了所选分配与核心的局部恢复性，以及在端点密度条件下校准半径的渐近可忽略性，并给出了有限样本校准长度与预言机之间的显式不等式。

### Conflict Forecasting via Conformal Prediction for Markov Processes 

- [ ] **分类**: Conformal | **日期**: 2026-04-28
- **链接**: [PDF](http://arxiv.org/abs/2604.25139v1)

!!! note "AI 核心解读"

    该论文将保形预测框架拓展至离散状态马尔可夫过程，针对时序依赖数据构造了非交换性条件下的预测集，并推导了其有限样本覆盖保证。通过对比基于似然的预测策略，作者证明了所提评分函数在模型误设定下仍能维持有效的置信度校准，且无需依赖数据可交换性假设。


### Privacy-preserving Meta-analysis through Low-Rank Basis Hunting 

- [ ] **分类**: Conformal | **日期**: 2026-04-26
- **链接**: [PDF](http://arxiv.org/abs/2604.23847v1)

!!! note "AI 核心解读"

    该论文提出MetaHunt方法，通过将各研究的真实函数假设为共享低秩基函数的凸组合，并扩展函数型逐次投影算法实现去噪基函数搜寻，在温和正则条件下证明了基函数估计的一致性。进一步利用半参数或非参数模型刻画研究层面协变量与混合权重的关联，并基于共形预测构造预测区间，在可交换性与弱估计误差条件下证明了其渐近有效的边际覆盖性质。


### Confirmatory Biomarker Identification with k-FWER Control Using Derandomized Knockoffs with Cox Regression 

- [ ] **分类**: Knockoff | **日期**: 2025-04-04
- **链接**: [PDF](http://arxiv.org/abs/2504.03907v2)

!!! note "AI 核心解读"

    该论文创新点在于：针对Cox回归模型，提出一种去随机化knockoffs方法，通过聚合多次随机knockoffs实现的特征选择结果，构造了更稳定的评分函数，并在理论上严格证明了该方法能控制k族错误率（k-FWER）。其核心统计贡献是，在保持错误率控制的同时，通过去随机化策略显著降低了传统knockoffs因单次随机实现导致的选择不稳定性。

### Interpretable Feature Interaction via Statistical Self-supervised Learning on Tabular Data 

- [ ] **分类**: Knockoff | **日期**: 2025-03-23
- **链接**: [PDF](http://arxiv.org/abs/2503.18048v1)

!!! note "AI 核心解读"

    该论文提出Spofe方法，通过核主成分分析生成自监督信号，并将其蒸馏为稀疏多项式函数，从而在非线性特征交互建模中实现可解释性。其核心统计贡献在于：构建了基于多目标knockoff选择的特征筛选框架，并严格证明了错误发现率（FDR）的控制与误差界，为高维表格数据提供了兼具统计严谨性与可解释性的特征交互识别方法。

### One-at-a-time knockoffs: controlled false discovery rate with higher power 

- [ ] **分类**: Knockoff | **日期**: 2025-02-26
- **链接**: [PDF](http://arxiv.org/abs/2502.18750v1)

!!! note "AI 核心解读"

    该论文提出了一种逐列生成 knockoff 设计矩阵的新方法（OATK），通过仅替换原始设计矩阵的单一列来保持 Gram 矩阵，从而大幅简化了 Barber 与 Candès 的联合约束框架；在原始设计矩阵满足温和相关性假设的条件下，通过构造原始系数与 knockoff 系数的比较统计量，OATK 能够渐近控制错误发现率（FDR），并显著提升统计功效。

### Asymptotic FDR Control with Model-X Knockoffs: Is Moments Matching Sufficient? 

- [ ] **分类**: Knockoff | **日期**: 2025-02-09
- **链接**: [PDF](http://arxiv.org/abs/2502.05969v1)

!!! note "AI 核心解读"

    该论文通过将模型-X敲除框架中的分布可交换性条件替换为近似敲除统计量的三个新条件，建立了渐进FDR控制的理论统一框架；并严格证明了基于前两阶矩匹配的高斯敲除生成器在采用相应统计量时能实现渐进FDR控制，首次从理论上验证了该方法的有效性与稳健性。

### Can linear algebra create perfect knockoffs? 

- [ ] **分类**: Knockoff | **日期**: 2025-02-04
- **链接**: [PDF](http://arxiv.org/abs/2502.02148v1)

!!! note "AI 核心解读"

    该论文创新点在于：通过线性代数方法直接构造“完美”的Model-X knockoffs，并基于特征与knockoffs之间的平均绝对相关系数构建了新的质量度量指标，从而绕开了对复杂条件分布的精确推导；同时，作者提出了多种计算加速策略以降低优化算法的高昂计算成本，并严格证明了所构造knockoffs在统计性质上的伪完美性。

### Conformalized Super Learner 

- [ ] **分类**: Conformal | **日期**: 2026-04-24
- **链接**: [PDF](http://arxiv.org/abs/2604.22391v1)

!!! note "AI 核心解读"

    该论文创新性地将共形预测框架与超级学习器集成，通过加权多数投票机制融合各学习器的共形得分，从而在有限样本下为集成预测提供严格的覆盖保证。其核心理论贡献在于，在可交换性假设及异方差、稀疏性等复杂数据生成机制下，严格刻画了所构造预测区间的有限样本覆盖性质，无需依赖渐近论证或重采样过程。

### Cross-Domain Uncertainty Quantification for Selective Prediction: A Comprehensive Bound Ablation with Transfer-Informed Betting 

- [ ] **分类**: Conformal | **日期**: 2026-03-09
- **链接**: [PDF](http://arxiv.org/abs/2603.08907v1)

!!! note "AI 核心解读"

    该论文的核心创新在于提出了**迁移知情投注（Transfer-Informed Betting, TIB）**，通过用源域风险分布预热WSR财富过程，构造了一个在任意源-目标域散度下仍为有效鞅的评分函数，并证明了当域匹配时TIB严格优于标准WSR，且任何数据无关的预热策略都无法达到更优的收敛速率。此外，论文系统性地消融了九种有限样本界族，揭示了**投注置信序列与LTT单调检验及跨域迁移的三重组合**在统计推导上的理论优势，即通过消除联合界中的ln(K)惩罚项，在数据稀缺场景下实现了覆盖率的显著提升。

### Beyond Data Splitting: Full-Data Conformal Prediction by Differential Privacy 

- [ ] **分类**: Conformal | **日期**: 2026-03-08
- **链接**: [PDF](http://arxiv.org/abs/2603.07522v1)

!!! note "AI 核心解读"

    该论文提出了一种无需数据分割的全数据差分隐私保形预测框架，通过利用差分隐私引入的稳定性来约束样本内与样本外保形分数之间的差距，并构造了一个保守的私有分位数估计程序以防止覆盖不足。理论上，该工作证明了通用差分隐私保证可提供一个普适的覆盖下限，但无法恢复名义水平 \(1-\alpha\)，进而通过机制特定的稳定性分析实现了名义水平的渐近恢复。

### ConfHit: Conformal Generative Design with Oracle Free Guarantees 

- [ ] **分类**: Conformal | **日期**: 2026-03-07
- **链接**: [PDF](http://arxiv.org/abs/2603.07371v1)

!!! note "AI 核心解读"

    该论文提出了一种无需实验验证的分布自由框架，通过构建基于加权可交换性的多样本密度比加权共形p值，解决了生成模型在预算限制和无真实标签条件下的命中率统计保证问题。其核心创新在于设计了嵌套检验程序，在保持多重比较校正的同时，对生成批次进行认证与精炼，从而在有限样本下严格控制置信水平并保证覆盖率的有效性。

### CREDO: Epistemic-Aware Conformalized Credal Envelopes for Regression 

- [ ] **分类**: Conformal | **日期**: 2026-03-06
- **链接**: [PDF](http://arxiv.org/abs/2603.06826v1)

!!! note "AI 核心解读"

    该论文提出一种“先构造认知包络、再执行分裂共形校准”的两阶段框架，通过基于极端后验预测端点修剪的快速算法构建随局部证据强度自适应增宽的认知包络，并证明其能在无需额外假设下保证边际覆盖有效性，同时将预测区间宽度分解为偶然噪声、认知膨胀和分布自由校准松弛三个可解释分量。


### Gold after Randomized Sand: Model-X Split Knockoffs for Controlled Transformation Selection 

- [ ] **分类**: Knockoff | **日期**: 2025-07-02
- **链接**: [PDF](http://arxiv.org/abs/2507.01732v2)

!!! note "AI 核心解读"

    该论文提出Model-X Split Knockoffs方法，通过引入新颖的辅助随机化设计，解决了随机协变量设计与确定性线性变换之间的根本性矛盾，从而在随机设计下实现了对变换选择的有限样本FDR控制。其核心创新在于构造了一种新型评分函数，使得在已知或可准确估计的协变量分布下，无论响应变量的条件分布如何，都能保证与经典Model-X Knockoffs相同或更优的统计功效，并具备可证明的有限样本FDR控制理论性质。

### Knockoffs Inference under Privacy Constraints 

- [ ] **分类**: Knockoff | **日期**: 2025-06-11
- **链接**: [PDF](http://arxiv.org/abs/2506.09690v1)

!!! note "AI 核心解读"

    该论文在差分隐私约束下，为模型-X knockoff框架构造了经严格统计推导的噪声注入机制，并证明了该机制能同时保证精确的有限样本FDR控制与隐私保护。通过建立评分函数的渐近理论性质，作者给出了噪声不损害统计功效的充分条件，从而在理论上统一了隐私保护与变量选择的有效性。

### Knockoff-Guided Compressive Sensing: A Statistical Machine Learning Framework for Support-Assured Signal Recovery 

- [ ] **分类**: Knockoff | **日期**: 2025-05-30
- **链接**: [PDF](http://arxiv.org/abs/2505.24727v1)

!!! note "AI 核心解读"

    该论文的核心创新在于将Knockoff变量筛选框架与压缩感知结合，通过构造一种新型评分函数实现有限样本下对支撑集识别的严格FDR控制，并基于此推导出比传统ℓ1方法更弱的理论恢复条件，从而在保证信号重构精度的同时，为支撑恢复提供了统计可解释的误差控制。

### Explaining Concept Shift with Interpretable Feature Attribution 

- [ ] **分类**: Knockoff | **日期**: 2025-05-27
- **链接**: [PDF](http://arxiv.org/abs/2505.20634v1)

!!! note "AI 核心解读"

    该论文提出基于广义可加模型（GAM）的SGShift框架，通过构造条件标签分布的评分函数并引入knockoffs控制错误发现率，实现了对概念漂移特征的稀疏识别与统计推断。理论性质上，该方法在特征归因中融合了吸收项以修正模型欠拟合偏差，并证明了所提评分函数在特征选择中的渐近有效性。

### Controlling the false discovery rate in high-dimensional linear models using model-X knockoffs and $p$-values 

- [ ] **分类**: Knockoff | **日期**: 2025-05-22
- **链接**: [PDF](http://arxiv.org/abs/2505.16124v2)

!!! note "AI 核心解读"

    该论文的核心创新在于：将模型-X knockoff框架与去偏惩罚估计量结合，构造了两组天然配对的高维检验统计量及其p值，并证明了第一组统计量渐近相互独立，从而为Benjamini-Hochberg程序提供了理论依据；进一步通过两步法利用配对结构提升检验功效，在一般设计矩阵相关结构下严格证明了渐近FDR控制性，并刻画了功效增益的理论性质。

### Posterior inference via Hill's prediction model 

- [ ] **分类**: Conformal | **日期**: 2026-03-20
- **链接**: [PDF](http://arxiv.org/abs/2603.20071v1)

!!! note "AI 核心解读"

    该论文基于Hill的$A_n$预测模型，通过构造一步前向预测分布函数，在无需先验分布的前提下，直接生成完整数据集以实现任意统计量的后验推断。其核心创新在于利用共形预测框架下的等概率区间划分机制，推导出后验分布的闭合形式，并证明了该评分函数在有限样本下具有频率学派覆盖性质。

### Conformalized Robust Principal Component Analysis 

- [ ] **分类**: Conformal | **日期**: 2026-03-15
- **链接**: [PDF](http://arxiv.org/abs/2603.14233v1)

!!! note "AI 核心解读"

    该论文的创新点在于：将共形预测框架与稳健主成分分析相结合，构建了一种无需分布假设的评分函数，并引入加权校准机制以处理异质性观测概率，从而在有限样本下为低秩矩阵恢复提供了严格的覆盖概率理论保证。

### Efficient Federated Conformal Prediction with Group-Conditional Guarantees 

- [ ] **分类**: Conformal | **日期**: 2026-03-15
- **链接**: [PDF](http://arxiv.org/abs/2603.14198v2)

!!! note "AI 核心解读"

    该论文提出了一种基于组分层核集（group-stratified coresets）的联邦共形预测框架，通过构造可合并的加权评分摘要，在无需共享原始数据的前提下实现分布自由的组条件覆盖保证。其核心创新在于推导了跨客户端异构数据分布下的评分函数聚合理论，证明了所构造的加权评分集能够保持原始局部校准过程的覆盖性质，并严格控制了组条件覆盖误差的有限样本上界。

### Beyond Accuracy: Reliability and Uncertainty Estimation in Convolutional Neural Networks 

- [ ] **分类**: Conformal | **日期**: 2026-03-11
- **链接**: [PDF](http://arxiv.org/abs/2603.10731v1)

!!! note "AI 核心解读"

    该论文通过对比蒙特卡洛丢弃法（贝叶斯近似）与共形预测（非参数框架）在卷积神经网络中的不确定性量化表现，揭示了高精度模型（如H-CNN VGG16）往往伴随过度自信的校准缺陷，而共形预测凭借其构造的统计保证预测集，在理论上确保了覆盖率的有效性与无分布假设的稳健性。

### Conformal prediction for high-dimensional functional time series: Applications to subnational mortality 

- [ ] **分类**: Conformal | **日期**: 2026-03-11
- **链接**: [PDF](http://arxiv.org/abs/2603.10674v1)

!!! note "AI 核心解读"

    该论文将分裂与序列两种共形预测框架拓展至高维函数型时间序列，通过验证集校准经验覆盖概率以优化调参，或利用自回归过程序贯更新预测分位数，从而在无需模型假设下构造出具有有限样本有效性的预测区间。其理论贡献在于证明了所构造评分函数在非平稳依赖结构下的覆盖保真性，并给出了序列共形预测中分位数更新过程的渐近一致性。


### Diffusion-Driven High-Dimensional Variable Selection 

- [ ] **分类**: Knockoff | **日期**: 2025-08-19
- **链接**: [PDF](http://arxiv.org/abs/2508.13890v1)

!!! note "AI 核心解读"

    该论文提出一种基于扩散模型生成多重伪数据集的再抽样聚合框架，通过构造稳定性评分函数并证明其在温和假设下的选择相合性，实现了对高维强相关数据的稳定变量选择。其核心创新在于将扩散模型的生成能力与聚合推断理论结合，使得评分函数在理论上可校准，并拓展至图模型选择与统计推断，为高维变量选择提供了新的统计推导路径。

### Variable selection via knockoffs in missing data settings with categorical predictors 

- [ ] **分类**: Knockoff | **日期**: 2025-08-08
- **链接**: [PDF](http://arxiv.org/abs/2508.06138v1)

!!! note "AI 核心解读"

    该论文将多重插补与knockoffs框架结合，针对含缺失值的分类预测变量场景，构造了适用于无序类别变量的评分函数，并证明了在多重插补后各数据集上独立应用knockoffs筛选仍能控制错误发现率。其理论贡献在于将knockoffs的有限样本保证扩展至缺失数据与多水平随机效应并存的情形，无需对缺失机制或类别顺序施加额外假设。

### Differentially Private Model-X Knockoffs via Johnson-Lindenstrauss Transform 

- [ ] **分类**: Knockoff | **日期**: 2025-08-06
- **链接**: [PDF](http://arxiv.org/abs/2508.04800v1)

!!! note "AI 核心解读"

    该论文的核心创新在于：通过高斯Johnson-Lindenstrauss变换对数据knockoff矩阵进行私有化，利用近似等距性在满足(ε,δ)-差分隐私的同时保留协变量间的依赖结构，从而避免传统噪声注入破坏交换性条件；理论层面，作者提出了一种针对高维私有knockoff过程的“去偏技术”，并严格刻画了降维比、信噪比、隐私参数等因子对FDR控制与统计功效的渐近影响，建立了功效趋于1的充分条件。

### A powerful procedure that controls the false discovery rate with directional information 

- [ ] **分类**: Knockoff | **日期**: 2025-07-21
- **链接**: [PDF](http://arxiv.org/abs/2507.15631v1)

!!! note "AI 核心解读"

    该论文提出了 signed-knockoff 程序，通过构造一种结合符号信息的评分函数，在有限样本下严格控制错误发现率（FDR），并基于统计推导证明了其在利用方向性信息时相比传统 p 值方法具有更强的检验功效。其理论核心在于将方向性信息嵌入 knockoff 框架的统计量构造中，从而在不依赖渐近近似的前提下实现 FDR 的精确控制。

### Where to Intervene: Action Selection in Deep Reinforcement Learning 

- [ ] **分类**: Knockoff | **日期**: 2025-07-05
- **链接**: [PDF](http://arxiv.org/abs/2507.04187v1)

!!! note "AI 核心解读"

    该论文提出了一种基于数据驱动的无模型动作选择方法，通过构造knockoff采样机制在统计上控制错误发现率，从而在无需先验知识的情况下筛选出最小充分动作集。其核心理论贡献在于将变量选择中的假阳性控制框架与深度强化学习的在线训练过程相融合，并证明了所选动作集在保持策略最优性方面的统计性质。

### Elements of Conformal Prediction for Statisticians 

- [ ] **分类**: Conformal | **日期**: 2026-03-25
- **链接**: [PDF](http://arxiv.org/abs/2603.23923v1)

!!! note "AI 核心解读"

    该论文的核心创新在于：通过构造基于交换性假设的评分函数（如非一致性得分），将预测区间构建转化为分位数估计问题，并严格证明了在有限样本下无需分布假设即可实现精确的边际覆盖概率。其理论贡献在于揭示了评分函数与保序回归、核密度估计等经典统计工具的深层联系，并推导出条件覆盖率的渐近性质。

### Shape-Adaptive Conditional Calibration for Conformal Prediction via Minimax Optimization 

- [ ] **分类**: Conformal | **日期**: 2026-03-24
- **链接**: [PDF](http://arxiv.org/abs/2603.23374v1)

!!! note "AI 核心解读"

    该论文通过极小极大优化框架，将条件覆盖率的边际矩约束转化为对集值映射的灵活校准，从而突破了传统评分函数的结构限制，实现了形状自适应的预测集构造。理论方面，作者推导了非渐近的预言不等式，并证明在正则条件下覆盖误差的收敛速率达到最优阶，同时保证了基于校准阶段敏感属性（测试时不可观测）的条件推断有效性。

### A plug-and-play approach with fast uncertainty quantification for weak lensing mass mapping 

- [ ] **分类**: Conformal | **日期**: 2026-03-23
- **链接**: [PDF](http://arxiv.org/abs/2603.22006v1)

!!! note "AI 核心解读"

    该论文提出一种即插即用的弱透镜质量映射方法，通过交替执行带有精心设计数据保真项的梯度下降步骤与单一高斯白噪声去噪网络，实现了无需针对观测噪声协方差重新训练的快速点估计；同时构造基于矩网络的快速无采样不确定性量化方案，并引入保形预测理论保证误差条覆盖概率的严格理论性质。

### CRPS-Optimal Binning for Univariate Conformal Regression 

- [ ] **分类**: Conformal | **日期**: 2026-03-23
- **链接**: [PDF](http://arxiv.org/abs/2603.22000v2)

!!! note "AI 核心解读"

    该论文提出了一种基于协变量排序后分箱的非参数条件分布估计方法，通过最小化留一法连续排序概率评分（LOO-CRPS）的闭式代价函数，并利用动态规划在 \(O(n^2 K)\) 时间内全局最优地确定分箱边界。理论贡献在于证明了直接最小化样本内 LOO-CRPS 会导致过拟合，转而采用 K 折交叉验证选择箱数 \(K\)，从而得到具有明确最小值的 U 型准则；同时，基于 CRPS 作为非一致性评分构造的共形预测集，在有限样本下保证了边际覆盖率的精确控制。

### CoNBONet: Conformalized Neuroscience-inspired Bayesian Operator Network for Reliability Analysis 

- [ ] **分类**: Conformal | **日期**: 2026-03-23
- **链接**: [PDF](http://arxiv.org/abs/2603.21678v1)

!!! note "AI 核心解读"

    该论文创新点在于：将分治共形预测（split conformal prediction）与神经科学启发的脉冲神经元模型相结合，构造了一个具有理论保证的校准不确定性量化评分函数，从而在贝叶斯算子网络框架下实现了对非线性动力系统时变可靠性的高效推断。其理论性质体现在，通过共形预测的有限样本覆盖保证，所提方法能够在不依赖传统贝叶斯后验采样的前提下，提供具有统计严格性的失效概率置信区间。


### Choosing the nominal level post-hoc with knockoffs using e-values 

- [ ] **分类**: Knockoff | **日期**: 2025-11-14
- **链接**: [PDF](http://arxiv.org/abs/2511.11166v2)

!!! note "AI 核心解读"

    该论文通过引入 e 值框架，构造了一种可在数据观测后动态调整名义 FDR 水平的后验评分函数，突破了传统 knockoff 滤波器对名义水平的刚性依赖；其核心统计推导证明了该后验过程在任意数据实现下均能严格保持 FDR 控制，且在不增加任何统计代价的前提下，显著提升了低维稀疏信号场景下的选择效能与精度。

### DiffKnock: Diffusion-based Knockoff Statistics for Neural Networks Inference 

- [ ] **分类**: Knockoff | **日期**: 2025-10-01
- **链接**: [PDF](http://arxiv.org/abs/2510.01418v1)

!!! note "AI 核心解读"

    该论文提出基于扩散模型的DiffKnock框架，通过训练扩散模型生成满足有限样本FDR控制的knockoff变量，并利用神经网络构造的梯度与过滤统计量构建反对称特征重要性度量，从而在保留复杂特征依赖结构的同时实现非线性关联检测。其理论贡献在于将深度生成模型的灵活性嵌入knockoff统计框架，在有限样本下严格保证FDR控制，并通过构造的统计量在非线性高维场景中显著提升统计功效。

### Sparse minimum Redundancy Maximum Relevance for feature selection 

- [ ] **分类**: Knockoff | **日期**: 2025-08-26
- **链接**: [PDF](http://arxiv.org/abs/2508.18901v1)

!!! note "AI 核心解读"

    该论文将经典离散mRMR准则连续化，并引入非凸惩罚项构造稀疏化评分函数，通过零系数估计实现非活跃特征的精确识别；进一步结合knockoff滤波器设计多阶段筛选流程，在控制错误发现率（FDR）的理论框架下证明了特征剔除的统计一致性。

### Mapping beyond diseases: Controlled variable selection for secondary phenotypes using tilted knockoffs 

- [ ] **分类**: Knockoff | **日期**: 2025-08-25
- **链接**: [PDF](http://arxiv.org/abs/2508.18548v2)

!!! note "AI 核心解读"

    该论文通过引入“倾斜分布”对模型-X knockoff框架进行修正，将选择概率纳入评分函数的构造，从而在偏倚抽样下实现了对条件独立性假设的FDR控制；其核心创新在于证明了基于倾斜分布构造的knockoff变量能够校正collider偏差，并推导了该评分函数在有限样本下控制FDR的理论性质。

### Novel Knockoff Generation and Importance Measures with Heterogeneous Data via Conditional Residuals and Local Gradients 

- [ ] **分类**: Knockoff | **日期**: 2025-08-20
- **链接**: [PDF](http://arxiv.org/abs/2508.14882v1)

!!! note "AI 核心解读"

    该论文提出基于条件残差的 knockoff 生成框架，无需假设数据分布或类型同质性，通过残差构造实现异质数据下的伪变量生成；同时引入平均绝对局部导数（MALD）作为变量重要性度量，该评分函数兼容任意非线性模型，并在理论上保证了错误发现率的控制与统计功效的提升。

### A Kernel Nonconformity Score for Multivariate Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-04-23
- **链接**: [PDF](http://arxiv.org/abs/2604.21595v1)

!!! note "AI 核心解读"

    该论文提出了一种多元核评分函数（MKS），通过将残差向量压缩为标量并显式保留其几何结构，其统计推导表明该评分可分解为各向异性最大均值差异（MMD），从而在核密度估计与协方差加权距离之间实现插值。理论性质上，论文证明了有限样本覆盖保证，并建立了基于核协方差算子有效秩的收敛速率，实现了与维度无关的自适应，而非依赖环境维度。

### Conformal Prediction Assessment: A Framework for Conditional Coverage Evaluation and Selection 

- [ ] **分类**: Conformal | **日期**: 2026-03-28
- **链接**: [PDF](http://arxiv.org/abs/2603.27189v2)

!!! note "AI 核心解读"

    该论文将条件覆盖率的评估重新构造为监督学习问题，通过训练一个可靠性估计器来预测实例层面的覆盖概率，并建立了该估计量的收敛速率。在此基础上，论文定义了条件有效性指数（CVI），将可靠性分解为安全性（欠覆盖风险）与效率（过覆盖代价），并证明了基于CVI的模型选择方法的一致性。

### Conformalized Signal Temporal Logic Inference under Covariate Shift 

- [ ] **分类**: Conformal | **日期**: 2026-03-28
- **链接**: [PDF](http://arxiv.org/abs/2603.27062v1)

!!! note "AI 核心解读"

    该论文的核心创新在于：针对训练与部署数据存在协变量偏移的场景，首次将加权保形预测框架与信号时序逻辑（STL）推理相结合，通过估计似然比构造了基于STL鲁棒性的加权评分函数。理论性质上，该方法在非交换性数据下仍能保证有限样本的边际覆盖有效性，且推导了加权保形集在分布偏移下的误差界。

### Contrastive Conformal Sets 

- [ ] **分类**: Conformal | **日期**: 2026-03-27
- **链接**: [PDF](http://arxiv.org/abs/2603.26261v1)

!!! note "AI 核心解读"

    该论文将共形预测扩展到对比学习场景，通过引入可学习的广义多范数约束构造最小体积覆盖集，并理论证明了体积最小化可作为负样本排除的代理指标。其评分函数基于集合几何的优化设计，在保证正样本无分布假设覆盖的同时，通过统计推导实现了负样本排除的最大化。

### Conformal Prediction for Nonparametric Instrumental Regression 

- [ ] **分类**: Conformal | **日期**: 2026-03-26
- **链接**: [PDF](http://arxiv.org/abs/2603.25509v1)

!!! note "AI 核心解读"

    该论文将条件覆盖保证重新表述为工具变量偏移类 \(\mathcal{F}\) 上的边际覆盖，从而将共形推断框架扩展到非参数工具变量回归中；其理论贡献在于证明了对于任意选定的偏移类，所构造的预测区间具有分布自由且有限样本的覆盖性质，且该评分函数可与任意NPIV估计量（如筛分2SLS或神经网络极小极大方法）结合使用。


### Power of masking methods for adaptive testing in a multivariate normal means problem 

- [ ] **分类**: Knockoff | **日期**: 2026-01-12
- **链接**: [PDF](http://arxiv.org/abs/2601.07764v2)

!!! note "AI 核心解读"

    本文在多元正态均值模型中，通过渐近推导统一分析了三种掩蔽方法的检验功效：样本分割、零样本增广及理想样本内基准。主要创新在于严格证明增广法在匹配调参下优于分割法，且其功效最优的零样本数量为测试数量的可忽略比例，此时功效逼近理想基准；进一步推导出增广法的近似最优零样本量随测试量平方根增长，揭示了掩蔽策略在控制第一类错误与提升功效间的量化权衡。

### Improve Power of Knockoffs with Annotation Information of Covariates 

- [ ] **分类**: Knockoff | **日期**: 2026-01-05
- **链接**: [PDF](http://arxiv.org/abs/2601.02583v1)

!!! note "AI 核心解读"

    本文创新点在于：提出了一种基于注释信息的Knockoff方法（AnnoKn），通过将Knockoff过程与自适应Lasso回归结合，在统一的贝叶斯框架下整合功能注释信息，以提升变量选择的统计功效；同时，该方法进一步拓展至仅需汇总统计量的场景，在严格控制错误发现率的前提下，实现了比现有方法更强的因果变量检测能力。

### A General Stability Approach to False Discovery Rate Control 

- [ ] **分类**: Knockoff | **日期**: 2025-12-19
- **链接**: [PDF](http://arxiv.org/abs/2512.17401v1)

!!! note "AI 核心解读"

    本文提出一种基于多次运行基础FDR控制算法并聚合特征重要性排序的稳定性框架，通过构造具有理论保证的“稳定化松弛e值”并应用e-BH程序，在有限样本下严格控制FDR且渐近保持检验功效；同时证明了随着重复次数增加，所选特征集会收敛到确定性极限，从而在理论层面确保了方法的稳定性和可重复性。

### StaRQR-K: False Discovery Rate Controlled Regional Quantile Regression 

- [ ] **分类**: Knockoff | **日期**: 2025-11-26
- **链接**: [PDF](http://arxiv.org/abs/2511.21562v1)

!!! note "AI 核心解读"

    本文创新点在于：提出了一种结合区域分位数回归与模型X敲除技术的稳定化框架，通过构建基于截尾化处理的模型X敲除筛选器，实现了对超高维数据中区域分位数效应的错误发现率严格控制；同时设计了高效的区域分位数确定独立筛选流程，在保证理论上的错误发现率可控性的前提下，显著提升了检测尾部敏感效应与异质性关联的统计功效。

### When Features Beat Noise: A Feature Selection Technique Through Noise-Based Hypothesis Testing 

- [ ] **分类**: Knockoff | **日期**: 2025-11-25
- **链接**: [PDF](http://arxiv.org/abs/2511.20851v2)

!!! note "AI 核心解读"

    本文提出一种基于噪声比较的特征选择方法，其核心创新点在于：通过引入多个随机噪声特征，并构建以噪声特征最大重要性值为参照的非参数自助法假设检验框架，为特征筛选提供了统计严格的停止准则与显著性评估依据。该方法在统计推导上确保了算法设计的理论严谨性，通过模拟与真实数据验证，其在信号恢复能力上优于Boruta等对比方法，实现了理论性质与实用效能的统一。

### Conformal Margin Risk Minimization: An Envelope Framework for Robust Learning under Label Noise 

- [ ] **分类**: Conformal | **日期**: 2026-04-07
- **链接**: [PDF](http://arxiv.org/abs/2604.06468v2)

!!! note "AI 核心解读"

    本文提出了一种基于置信度边际的保形正则化框架，通过估计每批样本的保形分位数阈值，动态筛选高置信度样本并抑制可能误标的样本，从而提升任意分类损失在标签噪声下的鲁棒性。理论方面，该工作仅需边际分布满足温和的正则性条件，便推导出适用于任意标签噪声的学习误差界，其构造的评分函数无需先验噪声信息或训练流程修改，具有普适的稳定性。

### Weighted Bayesian Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-04-07
- **链接**: [PDF](http://arxiv.org/abs/2604.06464v1)

!!! note "AI 核心解读"

    本文提出加权贝叶斯共形预测，通过将均匀狄利克雷先验替换为以有效样本量加权的狄利克雷分布，将贝叶斯求积框架推广至非独立同分布场景；理论证明了该加权参数是唯一能使频率学派与贝叶斯方差匹配的浓度参数，并推导出后验标准差以有效样本量平方根速率衰减，同时扩展了数据依条件随机支配性保证。

### Debiased Machine Learning for Conformal Prediction of Counterfactual Outcomes Under Runtime Confounding 

- [ ] **分类**: Conformal | **日期**: 2026-04-04
- **链接**: [PDF](http://arxiv.org/abs/2604.03772v1)

!!! note "AI 核心解读"

    本文提出了一种基于半参数效率理论的去偏机器学习框架，用于处理目标群体中仅观测到部分混杂变量（即运行时混杂）的反事实结果预测问题。其核心创新在于构造了具有双重稳健性质的评分函数，通过渐进线性估计量实现覆盖率的理论保证，并在有限样本下相比传统方法具有更快的收敛速度。

### Online Reasoning Calibration: Test-Time Training Enables Generalizable Conformal LLM Reasoning 

- [ ] **分类**: Conformal | **日期**: 2026-04-01
- **链接**: [PDF](http://arxiv.org/abs/2604.01170v1)

!!! note "AI 核心解读"

    本文提出一种基于元学习的在线校准模块，通过测试时训练动态调整置信度，利用保形预测理论为分布漂移下的推理过程提供风险可控的统计保证；所构造的评分函数融合了监督与自洽标签，在理论层面确保校准误差的同时，显著提升了多类推理任务中的采样效率与泛化性能。

### Conformal Prediction Assessment: A Framework for Conditional Coverage Evaluation and Selection 

- [ ] **分类**: Conformal | **日期**: 2026-03-28
- **链接**: [PDF](http://arxiv.org/abs/2603.27189v1)

!!! note "AI 核心解读"

    本文提出了一种将条件覆盖评估转化为监督学习任务的框架，通过训练可靠性估计器来预测实例级覆盖概率，并基于此构造了可分解为安全性（欠覆盖风险）与效率（过覆盖成本）的条件有效性指标。该框架为可靠性估计器建立了收敛速率，并证明了基于条件有效性指标的模型选择方法具有一致性。


### Trustworthy Feature Importance Avoids Unrestricted Permutations 

- [ ] **分类**: Knockoff | **日期**: 2026-04-13
- **链接**: [PDF](http://arxiv.org/abs/2604.11253v1)

!!! note "AI 核心解读"

    本文创新点在于：通过条件模型依赖性与高斯变换的Knockoffs方法，从统计推导上规避了无限制置换带来的外推误差；同时提出受限ALE图设计，从理论性质上确保特征重要性评估的可靠性。

### Distribution-free screening of spatially variable genes in spatial transcriptomics 

- [ ] **分类**: Knockoff | **日期**: 2026-03-10
- **链接**: [PDF](http://arxiv.org/abs/2603.09061v1)

!!! note "AI 核心解读"

    本文提出了一种基于准似然比统计量MM-test的无分布空间可变基因筛选方法，该方法通过结合辅助空间距离信息构造检验统计量，并引入knockoff程序控制错误发现率；同时，理论证明了方法具有选择一致性、错误发现率控制及选择后聚类误差界等统计保证。

### Variable selection via knockoffs for clustered data 

- [ ] **分类**: Knockoff | **日期**: 2026-02-23
- **链接**: [PDF](http://arxiv.org/abs/2602.19398v1)

!!! note "AI 核心解读"

    本文创新点在于针对聚类数据提出了一种分层构造辅助变量的两步法：先将观测层预测变量分解为聚类均值与组内偏差两个正交分量，再分别在聚类层与观测层独立执行敲除筛选。该方法通过分层构造的敲除变量矩阵，严格保持了组内相关性结构，在控制错误发现率的同时提升了筛选功效。

### Improving the adjusted Benjamini--Hochberg method using e-values in knockoff-assisted variable selection 

- [ ] **分类**: Knockoff | **日期**: 2026-02-12
- **链接**: [PDF](http://arxiv.org/abs/2602.11610v1)

!!! note "AI 核心解读"

    本文创新点在于：将Sarkar和Tang（2022）的方法识别为未归一化e值加权Benjamini-Hochberg程序的特例，并引入有界p值到e值的校准器，实现更精细灵活的权重分配。在此基础上，构建了三种能控制错误发现率的程序，其模拟与实证分析在多种场景下均展现出优于原方法的性能。

### GRIP2: A Robust and Powerful Deep Knockoff Method for Feature Selection 

- [ ] **分类**: Knockoff | **日期**: 2026-01-30
- **链接**: [PDF](http://arxiv.org/abs/2602.00218v1)

!!! note "AI 核心解读"

    本文提出了一种基于二维正则化曲面积分的深度 knockoff 特征重要性统计量，通过块随机采样高效聚合不同正则化强度下的特征活动强度，其构造具有天然的反对称性，从而保证了有限样本下的错误发现率控制。该方法在高度相关和低信噪比场景下表现出更强的稳健性和检验功效。

### Conformal Robust Set Estimation 

- [ ] **分类**: Conformal | **日期**: 2026-04-20
- **链接**: [PDF](http://arxiv.org/abs/2604.18441v1)

!!! note "AI 核心解读"

    本文提出了一种基于半质量半径（即点到其第k近邻距离）的非共形评分函数，构建了具有边际覆盖保证的鲁棒共形预测集，并从理论上证明了该经验预测集以指数浓度速率概率收敛于基于距离测度泛函定义的总体鲁棒中心集。

### Online Conformal Prediction with Adversarial Semi-bandit Feedback via Regret Minimization 

- [ ] **分类**: Conformal | **日期**: 2026-04-20
- **链接**: [PDF](http://arxiv.org/abs/2604.17984v1)

!!! note "AI 核心解读"

    本文创新点在于：将在线共形预测重构为对抗性半赌博机问题，通过将候选预测集视为臂并利用已有对抗性赌博机算法，建立了学习器遗憾与长期覆盖率保证之间的显式理论联系。该方法在仅当真实标签落入预测集时才获得部分反馈的设定下，首次实现了无需分布假设的长期覆盖率保证，并控制了预测集规模。

### On a Probability Inequality for Order Statistics with Applications to Bootstrap, Conformal Prediction, and more 

- [ ] **分类**: Conformal | **日期**: 2026-04-16
- **链接**: [PDF](http://arxiv.org/abs/2604.15229v1)

!!! note "AI 核心解读"

    本文创新点在于：通过构建基于顺序统计量的概率不等式，在放宽独立同分布假设的条件下，推导出该不等式的近似成立形式，并严格证明其理论边界。该不等式为自助法、共形预测等方法的有效性提供了统一的理论框架，尤其在高维数据中实现了有限样本下的统计保证。

### Differentially Private Conformal Prediction 

- [ ] **分类**: Conformal | **日期**: 2026-04-16
- **链接**: [PDF](http://arxiv.org/abs/2604.14621v2)

!!! note "AI 核心解读"

    本文提出了一种不依赖数据分割的差分私有保形预测框架，通过利用差分隐私机制的稳定性，建立了与理想保形预测的直接理论关联，从而在保证隐私的同时继承了原有的有效性。在此基础上，作者构建了完整的私有训练与私有分位数校准流程，在相同隐私预算下，相比现有分割方法能获得更紧的预测集，并严格证明了其端到端隐私保障与覆盖性质。

### Conformal Prediction with Time-Series Data via Sequential Conformalized Density Regions 

- [ ] **分类**: Conformal | **日期**: 2026-04-08
- **链接**: [PDF](http://arxiv.org/abs/2604.07325v1)

!!! note "AI 核心解读"

    本文提出了一种针对时间序列数据的顺序保形化密度区域方法，通过分位数随机森林进行保形调整，在非交换数据下实现了渐近条件覆盖率的理论保证。该方法具有双重稳健性：只要预测密度模型设定正确或评分函数遵循正确阶数的非线性自回归模型，均可确保覆盖有效性。


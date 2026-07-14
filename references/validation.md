# 泳道分析验收数据与测试规范

## 目录

1. 验收目标
2. 数据分层
3. 数据目录与登记表
4. 真值类型
5. 基础测试矩阵
6. 指标
7. 初始验收门槛
8. 回归与金标准策略
9. 人工修改测试
10. 验收报告最小内容
11. 下一批所需真实材料
12. 当前已实现的 Tier A 基线

## 1. 验收目标

验收必须分别证明：

1. AI 能识别泳道和条带，并正确表达不确定性。
2. 确定性算法在已知几何与背景下给出正确数值。
3. AI mask 的误差不会被隐藏在最终定量中。
4. 标定、对齐和归一化遵守实验类型规则。
5. 失败、饱和、缺失 marker 等情况不会生成虚假结果。
6. 人工修改后的依赖失效与增量重算正确。

本规范用于研发验收，不代表临床性能声明。所有阈值在获得真实数据分布后再版本化调整。

## 2. 数据分层

### Tier A：合成确定性夹具

目的：验证数学和边界行为，提供像素级精确真值。

生成内容：

- 8 位和 16 位图像。
- 明带暗底与暗带亮底成对图。
- 直泳道、倾斜泳道、样条弯泳道。
- 矩形、Gaussian、Lorentzian 和扩散 smear 条带。
- 常数、线性、二维曲面和局部不均匀背景。
- 精确已知的 mask、峰位、背景与积分值。
- 可配置噪声、模糊、压缩和饱和。

Tier A 不用于证明模型泛化，只用于确定性算法与契约回归。

### Tier B：公开真实数据

候选来源：

- GelGenie 标注数据集：https://doi.org/10.5281/zenodo.14641949
- GelGenie 手工分析对照数据：https://doi.org/10.5281/zenodo.14827469
- GelInsight 论文与示例：https://github.com/kjbautista/gelinsight

用途：

- AI 条带分割外部验证。
- 不同染色、成像器和实验室条件的鲁棒性测试。
- 与已公开工具进行结果对照。

使用前必须记录数据许可、引用要求、图像位深、标签定义和训练集泄漏风险。

### Tier C：内部真实数据

由用户后续提供，至少覆盖：

- 当前设备的原始 16 位图。
- 典型蛋白胶、Western blot 和目标核酸胶。
- 好、中、差三档图像质量。
- 自动检测成功与必须人工修正的样例。
- 已知 ladder/marker 和人工复核结果。

内部数据应由至少两名有经验人员独立标注争议样例，保留分歧而不是强行生成单一真值。

### Tier D：失败与对抗样例

目的：验证系统是否安全拒绝或降级。

- 空白图、全黑、全白、单像素和零尺寸声明。
- 损坏文件、错误位深、声明尺寸不匹配。
- 极端饱和、低动态范围、强 JPEG 压缩。
- 泳道越界、交叉、重复控制点和非单调中心线。
- 条带贴边、跨泳道、重叠、双峰、拖尾和断裂。
- marker 不足、顺序错误、重复大小和错误单位。
- 内参缺失或饱和。

## 3. 数据目录与登记表

建议的验收数据目录：

```text
validation-data/
  registry.jsonl
  tier-a-synthetic/
    images/
    ground-truth/
  tier-b-public/
    manifests/
  tier-c-internal/
    images/
    annotations/
  tier-d-failure/
    images/
    expected-errors/
```

真实患者或样本信息不得写入仓库。内部图像进入数据集前必须完成去标识化和使用授权确认。

`registry.jsonl` 每行结构：

```json
{
  "case_id": "A-STRAIGHT-16-DARK-001",
  "tier": "A",
  "image_ref": "tier-a-synthetic/images/A-STRAIGHT-16-DARK-001.tif",
  "image_sha256": "...",
  "assay_kind": "protein-gel",
  "bit_depth": 16,
  "signal_polarity": "dark-bands-on-light-background",
  "features": ["straight-lanes", "known-background", "known-volume"],
  "ground_truth_ref": "tier-a-synthetic/ground-truth/A-STRAIGHT-16-DARK-001.json",
  "expected_status": "completed",
  "license": "project-generated",
  "split": "test"
}
```

训练、验证和测试集合按原始实验或 gel 分组拆分，不得把同一张胶的裁剪块分散到不同集合。

## 4. 真值类型

每个 case 可包含部分真值，但必须声明覆盖范围：

| 真值 | 内容 |
|---|---|
| 图像 | dtype、尺寸、动态范围、饱和像素 |
| AOI | gel/分析区域 polygon |
| 泳道 | lane 数、中心线、宽度或 mask、迁移范围 |
| 条带 | 实例 mask、lane 归属、峰位、边界、类别 |
| 背景 | 每像素背景图或一维背景曲线 |
| 定量 | raw/background/corrected volume、max intensity |
| 对齐 | alignment group 成员与缺失 lane |
| 标定 | marker 对应、拟合参数、目标大小 |
| 归一化 | 样本配对、参考信号、预期比例 |
| QC | 预期警告/错误码和对象引用 |

人工真值必须记录：

- 标注工具和版本。
- 标注者匿名 ID。
- 标注日期。
- 是否经过第二人复核。
- 争议标签和置信度。

## 5. 基础测试矩阵

### 5.1 Tier A 必备夹具

| Case ID | 场景 | 主要验收点 |
|---|---|---|
| `A-EMPTY-001` | 空白 16 位图 | 无泳道，返回 `NO_LANES_FOUND` |
| `A-POLARITY-PAIR-001B` | `A-STRAIGHT-001` 的反极性配对图 | 校正后定量与配对图一致 |
| `A-BITDEPTH-PAIR-001A/B` | 等价 8/16 位线性图 | 归一化结果一致，原始体积按比例变化 |
| `A-STRAIGHT-001` | 4 条直泳道、离散条带 | lane/band 数与积分精确 |
| `A-CURVED-001` | 4 条样条弯泳道 | 法线采样优于水平采样 |
| `A-TILTED-001` | 斜泳道 | 坐标变换与中心线正确 |
| `A-SMILE-001` | 同大小条带呈 smile | 原始 y 对齐失败，校正后同组 |
| `A-CONSTANT-BG-001` | 常数背景 | global/local 背景积分正确 |
| `A-LINEAR-BG-001` | 纵向线性背景 | profile/rolling 方法误差受控 |
| `A-SURFACE-BG-001` | 二维曲面背景 | 2D 方法优于常数背景 |
| `A-DOUBLETS-001` | 相邻双峰 | 不错误合并，或产生明确 QC |
| `A-OVERLAP-001` | 实例重叠 | split/merge QC 正确 |
| `A-SMEAR-001` | 连续片段分布 | 输出分布与区间占比，不强制离散化 |
| `A-EDGE-BAND-001` | 条带贴近迁移边界 | 无越界，边界采用半开区间 |
| `A-EDGE-LANE-001` | 泳道贴图像左右边界 | 不越界采样，必要时拒绝 |
| `A-ODD-WIDTH-001` | 泳道宽度为 5 px | 精确采 5 列并按 5 定量 |
| `A-SATURATION-001` | 条带局部饱和 | 返回 `SATURATED_BAND` |
| `A-LOW-RANGE-001` | 动态范围过低 | 返回 `LOW_DYNAMIC_RANGE` |
| `A-MW-FIT-001` | 6 点 protein ladder | 拟合参数与 MW 真值一致 |
| `A-BP-INTERP-001` | 10 点 DNA ladder | bp 插值与区间占比一致 |
| `A-MARKER-ONE-001` | 只有一个标准点 | 不拟合，返回标准点不足 |
| `A-EXTRAPOLATE-001` | 目标超出 marker 范围 | null 或显式 extrapolated 警告 |
| `A-NORMALIZE-001` | 目标/内参配对 | 归一化公式和 sample map 正确 |
| `A-MISSING-REF-001` | 内参缺失 | 不生成归一化值 |
| `A-WB-PAIR-001` | 目标/内参位于不同图且 lane 顺序不同 | 仅按显式 sample/replicate mapping 配对 |
| `A-WB-PAIR-MISSING-001` | 跨图 target 缺少 pair | workflow 暂停，ratio 为 null |
| `A-EDIT-LANE-001` | 移动单泳道控制点 | 只重算依赖对象 |
| `A-EDIT-MARKER-001` | 修改 marker 大小 | 只使标定及下游失效 |

### 5.2 真实数据覆盖标签

Tier B/C 的测试集至少覆盖：

- stain: `coomassie | silver | fluorescence | chemiluminescence | nucleic-acid-dye`
- background: `uniform | gradient | blotchy | high-noise`
- geometry: `straight | tilted | curved | smile`
- band: `sharp | faint | diffuse | doublet | saturated | smear`
- source: `scanner | camera | gel-doc | publication-figure`
- quality: `good | acceptable | poor`

每个标签至少需要足够独立 gel，不能用同一图的增强副本充数。

## 6. 指标

### 6.1 泳道识别

- Lane count exact-match rate。
- Lane precision、recall、F1。
- 泳道区域 IoU/Dice。
- 中心线平均绝对距离，单位 px，并除以泳道宽度给出相对误差。
- 宽度绝对误差和相对误差。
- 边界越界率、泳道交叉率。

匹配泳道时使用一对一最优匹配，禁止多个预测匹配同一真值。

### 6.2 条带识别

- 实例级 precision、recall、F1。
- mask IoU、Dice。
- centroid 距离和 profile peak 距离。
- split error：一个真值被多个预测覆盖。
- merge error：一个预测覆盖多个真值。
- 按 sharp/faint/diffuse/doublet 分层报告。
- 对目标/内参轨迹另报 lane support、位置拟合残差、低信号轨迹接受/拒绝混淆矩阵。
- 检查被拒绝候选是否仍保留几何、阈值、相对信号和拒绝原因。

像素指标不能替代实例指标；大条带可能掩盖小条带漏检。

### 6.3 确定性定量

- `raw_volume` 绝对误差和相对误差。
- `corrected_volume` 绝对误差和相对误差。
- 背景图/曲线 RMSE。
- lane relative percent 绝对百分点误差。
- AI mask 定量与真值 mask 定量的误差分解。

误差必须拆成两类：

```text
algorithm_error = quantify(gt_mask, config) - ground_truth_volume
recognition_error = quantify(pred_mask, config) - quantify(gt_mask, config)
```

这样可以判断问题来自定量算法还是识别 mask。

### 6.4 Rf、大小与对齐

- Rf 绝对误差。
- alignment group precision/recall。
- 每组重复 lane 违规数，必须为 0。
- `log10(MW)` RMSE、R2、marker 残差。
- bp/nt 相对误差和指定区间面积误差。
- 外推识别率：所有超范围结果都必须被标记。

### 6.5 QC 与拒绝能力

- 每个 QC code 的 precision、recall。
- fatal case 正确拒绝率。
- 需要用户输入时的正确暂停率。
- 虚假数值率：应为 `null` 的字段被填入数值的比例，目标必须为 0。

### 6.6 可复现性

- 相同环境、模型、seed 和配置重复运行，确定性字段完全一致。
- 不同 CPU/GPU 后端允许预定义浮点容差，但实例数量和 ID 匹配必须一致。
- 模型、配置或人工修订版本变化必须改变 provenance。

## 7. 初始验收门槛

以下为工程初始门槛，不是已验证的生物学标准：

### P0：契约和安全，必须全部通过

- 越界、空数组、除零和非法样条不导致崩溃。
- 缺少 marker 时 MW/bp 为 `null`。
- 缺少或无效内参时 normalized value 为 `null`。
- 缺失条带使用 `null`/缺失成员，不创建 `-1` 占位条带。
- 饱和与低动态范围产生预期 QC。
- AI 预处理不改变定量图像。
- 合成图 corrected volume 数学误差在浮点容差内。
- 低信号拒绝不物理删除候选对象，且不让 rejected band 进入默认汇总或归一化。

### P1：确定性算法

- Tier A 常数背景积分相对误差 `<= 0.1%`。
- 已知 mask 的 corrected volume 相对误差 `<= 0.1%`。
- Rf 绝对误差 `<= 0.001`。
- 无噪声合成 ladder 的拟合参数相对误差 `<= 0.1%`。
- 同一泳道在 alignment group 中重复次数为 0。

### P2：AI 识别

- 真实测试集 lane recall `>= 0.98`，lane precision `>= 0.98`。
- 真实测试集 band instance F1 初始目标 `>= 0.90`。
- faint、doublet 和 diffuse 分层指标单独报告，不用总体指标掩盖。
- 低置信度样例能够进入人工复核队列。
- 目标/内参轨迹的 support、残差和相对信号阈值按设备与实验类型验证；禁止把单张调参图的阈值直接升级为全局门槛。
- 在差异表达或未知条带发现测试中，低表达或 lane-specific 真值不得被跨道共识规则误删。

### P3：端到端定量

- 在真实测试集中，使用人工真值 mask 与 AI mask 得到的 corrected volume 中位相对差异初始目标 `<= 5%`。
- protein ladder 范围内 MW 中位相对误差初始目标 `<= 10%`。
- DNA ladder 范围内 bp 中位相对误差初始目标 `<= 10%`。
- 所有结果按设备、染色、图像质量和条带类型分层报告。

真实数据门槛必须在标注协议和样本量确定后重新评审。

## 8. 回归与金标准策略

### 8.1 数值金标准

Tier A ground truth 由生成参数直接计算，不从待测实现反向生成。

每个数值测试保存：

- 输入图像 hash。
- 请求配置 hash。
- 精确或高精度参考输出。
- 容差及其理由。

### 8.2 行为金标准

PBAnaly、ImageJ、GelGenie 和 GelInsight 可作为对照，但不是无条件真值。

发现差异时按以下顺序判断：

1. 数学定义和原始像素积分。
2. 公开算法说明和源码。
3. 人工复核结果。
4. 旧系统兼容性。

若为了兼容旧结果保留非标准行为，必须放入显式 compatibility mode。

人工确认的真实图反馈必须绑定图像 hash、算法配置、确认对象、拒绝对象和理由。单人确认可作为 provisional regression case，但在第二位独立标注者复核前不得标记为正式金标准或用于宣称 P2/P3 达标。

### 8.3 模型冻结

验收报告必须绑定：

- 模型架构和权重 hash。
- 数据集版本与 split hash。
- 推理预处理配置。
- 后处理版本。
- 运行环境。

不得用测试集持续调阈值后仍报告为独立测试结果。

## 9. 人工修改测试

必须验证以下序列：

1. 自动分析并保存 revision 0。
2. 移动一个泳道控制点，生成 revision 1。
3. 确认其他泳道原始定量字段未变化。
4. 确认该泳道 profile、band、quantification 已变化或重算。
5. 确认全局 alignment/calibration 依赖按规则失效并重算。
6. 撤销修改后恢复与 revision 0 一致的确定性结果。

条带、背景点、marker 和 sample map 修改分别执行同类测试。

## 10. 验收报告最小内容

每次发布至少报告：

1. 软件、模型、配置和数据集版本。
2. 各 Tier 的 case 数量与失败数。
3. 总体和分层识别指标。
4. 定量、Rf、MW/bp 和归一化误差。
5. QC/拒绝能力指标。
6. 与上一个版本的回归差异。
7. 已知限制和不支持场景。
8. 所有人工排除样例及理由。

只给“准确率”或几张成功截图不能作为验收。

## 11. 下一批所需真实材料

为了把本规范从工程假设收敛为项目标准，后续需要：

- 每类目标实验至少 20 张未压缩原始图作为第一批探索集。
- 图像对应的实验类型、染色、设备、曝光和 bit depth。
- 泳道数、marker 道和 marker 数值。
- 人工确认的泳道与条带，或现有软件导出结果。
- 至少一组浓度梯度或稀释系列，用于验证线性和积分定量。
- 允许公开、只限内部或禁止训练的使用权限标记。

在这些材料到位前，可以完成 Tier A、契约测试和公开数据基线，但不能宣称已达到项目真实数据性能目标。

## 12. 当前已实现的 Tier A 基线

`scripts/generate_tier_a.py` 可生成以下首批 case：

- `A-EMPTY-001`
- `A-STRAIGHT-001`
- `A-POLARITY-PAIR-001B`
- `A-CURVED-001`
- `A-LINEAR-BG-001`
- `A-ODD-WIDTH-001`
- `A-SATURATION-001`
- `A-MW-FIT-001`

当前共 8 个 case、45 个条带真值。输出位于 `validation-data/`，包括原始 16 位 TIFF、lane/band 实例 mask、背景 signal、JSON 真值和 `registry.jsonl`。

重新生成并自检：

```powershell
python tools/generate_tier_a.py --output validation-data
```

生成器会检查 case ID 唯一性、图像 SHA-256、TIFF 位深、体积恒等式和极性配对定量一致性。其余 Tier A case 按第 5 节逐步补齐。

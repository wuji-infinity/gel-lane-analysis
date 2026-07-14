# 泳道分析输入输出契约

## 目录

1. 契约目的
2. 通用约定
3. 单图 AnalysisRequest
4. 单图 AnalysisResult
5. 多图 WorkflowEnvelope
6. QC 与错误对象
7. 人工修改与增量重算
8. 输出工件
9. 最小可用输出

## 1. 契约目的

本契约定义识别模型、确定性算法、界面层和最终 Skill 之间的数据边界。实现语言可以不同，但不得改变字段语义。

设计目标：

- 同一输入和配置可复现同一结果。
- AI 结果可以替换，定量结果仍可比较。
- 缺失、失败、低置信度与人工修改均显式表达。
- 蛋白 MW 与核酸 bp 共用基础结构，但不共用错误的实验规则。

所有交换对象使用版本号。首版草案为 `gel-lane-analysis/0.1`。

## 2. 通用约定

### 2.1 坐标系

- 原点在图像左上角。
- x 向右，y 向下。
- 像素索引为整数，范围 `0 <= x < width`、`0 <= y < height`。
- 矩形使用半开区间：`x <= px < x + width`，`y <= py < y + height`。
- 一维区间使用半开区间 `[start, end)`。
- 点坐标对应像素中心；浮点坐标允许亚像素结果。
- 所有模型输出必须映射回原始图像坐标。

### 2.2 数值和缺失值

- 定量结果使用双精度浮点语义。
- JSON 中不得出现 `NaN`、`Infinity` 或用 `-1` 代表缺失。
- 不可用值使用 `null`，并在 `qc` 中给出原因。
- 百分比统一使用 `0-100`，比例统一使用 `0-1`，字段名必须区分。
- 面积单位为 `pixel2`，积分强度单位为 `intensity_sum`，大小单位为 `kDa`、`Da`、`bp` 或 `nt`。

### 2.3 ID 与排序

- `lane_id`、`band_id`、`alignment_group_id` 在一次分析内唯一且稳定。
- 泳道默认按分析坐标下的左到右顺序排序。
- 条带默认按迁移方向从起点到终点排序。
- UI 序号可以从 1 开始，但交换 ID 不得依赖数组下标。

## 3. 单图 AnalysisRequest

顶层输入：

```json
{
  "schema_version": "gel-lane-analysis/0.1",
  "request_id": "req-001",
  "image": {},
  "assay": {},
  "analysis_region": {},
  "recognition": {},
  "quantification": {},
  "calibration": {},
  "normalization": {},
  "provided_geometry": {},
  "reporting": {}
}
```

### 3.1 image

```json
{
  "source_ref": "images/gel-001.tif",
  "source_sha256": "optional-hex-digest",
  "width": 2048,
  "height": 1536,
  "channels": 1,
  "dtype": "uint16",
  "bit_depth": 16,
  "color_space": "gray",
  "pixel_size_um": null
}
```

要求：

- `source_ref` 指向不可变原图或等价像素源。
- 读取后实际元数据与声明不一致时停止定量并返回错误。
- RGB 转灰度的权重和通道选择写入 provenance。
- JPEG 等有损输入允许分析，但必须产生 `LOSSY_INPUT` 警告。

### 3.2 assay

```json
{
  "kind": "protein-gel",
  "signal_polarity": "dark-bands-on-light-background",
  "migration_axis": "top-to-bottom",
  "expected_lane_count": 8,
  "sample_map": [
    {"lane_hint": 0, "sample_id": "marker", "role": "ladder"},
    {"lane_hint": 1, "sample_id": "sample-a", "role": "sample"}
  ]
}
```

枚举：

- `kind`: `protein-gel | western-blot | dna-gel | rna-gel`
- `signal_polarity`: `bright-bands-on-dark-background | dark-bands-on-light-background | auto`
- `migration_axis`: `top-to-bottom | bottom-to-top | left-to-right | right-to-left`
- `role`: `sample | ladder | loading-control | total-protein | blank | unknown`

`auto` 极性只是请求自动建议，不代表允许静默选择。结果中必须返回选择、置信度和依据。

### 3.3 analysis_region

```json
{
  "roi": {"x": 40, "y": 80, "width": 1900, "height": 1350},
  "migration_start": 100,
  "migration_end": 1400,
  "exclude_regions": []
}
```

- `migration_start/end` 使用原图迁移轴坐标和半开区间。
- 未提供时允许自动建议，但结果必须返回最终使用值。
- 排除区域用于文字、边框、气泡或其他已知干扰。

### 3.4 recognition

```json
{
  "lane_method": "hybrid",
  "band_method": "hybrid",
  "model": {
    "name": "gel-band-segmentation",
    "version": "2026-07-14",
    "weights_ref": "models/model.pt"
  },
  "confidence_threshold": 0.5,
  "allow_classical_fallback": true,
  "model_preprocessing": {
    "resize": null,
    "normalization": "percentile-0.1-to-99.9",
    "tile_size": null
  }
}
```

方法枚举：

- `lane_method`: `provided | classical | ai | hybrid`
- `band_method`: `provided | profile | ai-mask | hybrid`

模型预处理仅作用于 `recognition_image`。不得把处理后的像素用于定量。

### 3.5 quantification

```json
{
  "signal_transform": "invert-from-dtype-max",
  "lane_profile_sampling": "normal-to-centerline",
  "background": {
    "method": "rolling-ball-2d",
    "radius_px": 50,
    "clip_negative": true
  },
  "band_region_source": "ai-mask",
  "include_boundary_pixels": true
}
```

`signal_transform`：

- `identity`
- `invert-from-dtype-max`
- `explicit-linear-transform`，需附加 `scale` 和 `offset`

`lane_profile_sampling`：

- `horizontal-row`
- `normal-to-centerline`
- `rectified-lane-image`

`background.method`：

- `none`
- `global-region`
- `local-ring`
- `rolling-ball-2d`
- `rolling-disc-1d`
- `profile-polyline`

每种方法必须携带完整参数。`clip_negative` 的定量默认值为 `true`。

### 3.6 calibration

蛋白示例：

```json
{
  "kind": "protein-mw",
  "unit": "kDa",
  "model": "linear-log10",
  "ladder_lane_ids": ["lane-001"],
  "markers": [
    {"lane_id": "lane-001", "band_id": "band-001", "size": 250.0},
    {"lane_id": "lane-001", "band_id": "band-002", "size": 150.0}
  ],
  "allow_extrapolation": false,
  "smile_correction": "none"
}
```

核酸示例只更改 `kind` 和单位：

- `kind`: `none | protein-mw | nucleic-acid-size`
- `unit`: `kDa | Da | bp | nt`
- `model`: `linear-log10 | linear | piecewise-linear | spline`
- `smile_correction`: `none | rf-grid | iso-size | per-lane-calibration`

标记必须引用真实存在的条带；不得只靠数组序号关联。

### 3.7 normalization

```json
{
  "method": "loading-control",
  "groups": [
    {
      "sample_id": "sample-a",
      "target_band_ids": ["band-target-a"],
      "reference_band_ids": ["band-gapdh-a"]
    }
  ],
  "reference_condition": "control",
  "aggregate_replicates": false
}
```

方法：

- `none`
- `within-lane-total`
- `loading-control`
- `total-protein`
- `selected-reference-band`
- `reference-condition-fold-change`

归一化关系必须由 `sample_id` 或显式 group 定义，不得默认按相同数组下标配对。

### 3.8 provided_geometry

```json
{
  "lanes": [],
  "bands": [],
  "background_regions": [],
  "manual_edits": []
}
```

适用于人工或上游系统提供的泳道和条带。提供对象仍需经过边界、重叠和信号 QC。

## 4. 单图 AnalysisResult

```json
{
  "schema_version": "gel-lane-analysis/0.1",
  "request_id": "req-001",
  "result_id": "result-001",
  "status": "completed-with-warnings",
  "provenance": {},
  "image_qc": [],
  "analysis_region": {},
  "lanes": [],
  "alignment_groups": [],
  "calibration_result": null,
  "normalization_result": null,
  "artifacts": {},
  "errors": []
}
```

状态：

- `completed`
- `completed-with-warnings`
- `needs-user-input`
- `failed`

### 4.1 provenance

```json
{
  "software_version": "0.1.0",
  "algorithm_config_sha256": "...",
  "model_name": "gel-band-segmentation",
  "model_version": "...",
  "model_weights_sha256": "...",
  "runtime": "cpu",
  "random_seed": 0,
  "started_at": "2026-07-14T10:00:00+08:00",
  "duration_ms": 1200,
  "manual_edit_revision": 0
}
```

### 4.2 LaneResult

```json
{
  "lane_id": "lane-001",
  "order": 0,
  "sample_id": "marker",
  "role": "ladder",
  "geometry": {
    "centerline": [[120.0, 100.0], [122.0, 1400.0]],
    "width_px": 42.0,
    "polygon_ref": "masks/lane-001.png",
    "migration_start": 100.0,
    "migration_end": 1400.0
  },
  "recognition": {
    "source": "ai",
    "confidence": 0.97
  },
  "profile_ref": "profiles/lane-001.csv",
  "background_profile_ref": null,
  "total_corrected_signal": 123456.7,
  "bands": [],
  "qc": []
}
```

中心线点按迁移方向排序。若保存逐行中心线，允许引用外部结构化文件，避免 JSON 过大。

### 4.3 BandResult

```json
{
  "band_id": "band-001",
  "lane_id": "lane-001",
  "order": 0,
  "geometry": {
    "mask_ref": "masks/band-001.png",
    "bbox": {"x": 100, "y": 200, "width": 40, "height": 12},
    "centroid": [120.2, 205.4],
    "profile_start": 96,
    "profile_peak": 104,
    "profile_end": 113
  },
  "recognition": {
    "source": "ai-mask",
    "confidence": 0.94,
    "profile_support": 0.91,
    "status": "accepted",
    "rejection_codes": []
  },
  "measurement": {
    "pixel_count": 380,
    "raw_volume": 513240.0,
    "background_volume": 102600.0,
    "corrected_volume": 410640.0,
    "max_corrected_intensity": 3021.0,
    "mean_corrected_intensity": 1080.63,
    "lane_relative_percent": 18.4,
    "lane_total_percent": 16.8
  },
  "migration": {
    "distance_px": 104.0,
    "rf": 0.0800
  },
  "size": {
    "value": 250.0,
    "unit": "kDa",
    "method": "linear-log10",
    "extrapolated": false,
    "confidence_interval": null
  },
  "normalized_values": {},
  "alignment_group_id": "group-001",
  "qc": []
}
```

字段语义：

- `raw_volume`: signal 在条带区域的像素和。
- `background_volume`: 同一区域估计背景的像素和。
- `corrected_volume`: 对每像素或每剖面点截零后积分的结果。
- `lane_relative_percent`: 该条带占本泳道所有已识别条带 corrected volume 之和的百分比。
- `lane_total_percent`: 该条带占泳道整个有效范围 corrected signal 的百分比。
- `rf`: 相对迁移率；无有效迁移起止点时为 `null`。
- `recognition.status`: `candidate | accepted | rejected`；拒绝对象仍保留几何、测量诊断值和原因，但不进入默认汇总。
- `recognition.rejection_codes`: 机器可读拒绝原因；不得只从缺失结果反推。

不得把 `rf` 存入名为 `molecular_weight` 的字段。

### 4.4 AlignmentGroup

```json
{
  "alignment_group_id": "group-001",
  "member_band_ids": ["band-001", "band-010"],
  "reference_rf": 0.0805,
  "method": "lane-index-track",
  "confidence": 0.92,
  "status": "accepted",
  "support_lane_count": 2,
  "support_lane_fraction": 0.67,
  "fit": {"slope_px_per_lane": -1.8, "max_abs_residual_px": 1.2},
  "relative_signal_to_primary": 0.18,
  "missing_lane_ids": ["lane-003"],
  "qc": []
}
```

一个泳道在同一 group 中最多出现一次。缺失成员只记录 lane ID，不创建虚假 band。

用于目标/内参轨迹选择时，`status` 允许 `candidate | accepted | rejected`；被拒绝 group 仍保留成员、拟合、相对信号和 QC。`relative_signal_to_primary` 仅在明确选择 primary track 后有效，否则为 `null`。常规 Rf 对齐不强制填写 lane-index 拟合字段。

### 4.5 CalibrationResult

```json
{
  "kind": "protein-mw",
  "unit": "kDa",
  "model": "linear-log10",
  "parameters": {"slope": -1.667, "intercept": 5.333},
  "marker_count": 6,
  "rf_range": [0.12, 0.88],
  "rmse_log10": 0.021,
  "r_squared": 0.997,
  "residuals": [],
  "qc": []
}
```

标定失败时该对象为 `null`，错误原因进入顶层 `errors`，未标定条带的 `size` 也为 `null`。

## 5. 多图 WorkflowEnvelope

Western blot 的目标信号、loading control 或总蛋白可能位于不同图像或通道。每个图像先执行独立的单图 `AnalysisRequest`，再由 workflow 层显式关联信号。

### 5.1 WorkflowRequest

```json
{
  "schema_version": "gel-lane-analysis/0.1",
  "workflow_id": "workflow-001",
  "analyses": [
    {
      "analysis_id": "target-image",
      "role": "target",
      "request": {
        "schema_version": "gel-lane-analysis/0.1",
        "request_id": "target-request",
        "image": {"source_ref": "target.tif", "dtype": "uint16", "bit_depth": 16},
        "assay": {"kind": "western-blot", "signal_polarity": "dark-bands-on-light-background"}
      }
    },
    {
      "analysis_id": "control-image",
      "role": "loading-control",
      "request": {
        "schema_version": "gel-lane-analysis/0.1",
        "request_id": "control-request",
        "image": {"source_ref": "gapdh.tif", "dtype": "uint16", "bit_depth": 16},
        "assay": {"kind": "western-blot", "signal_polarity": "dark-bands-on-light-background"}
      }
    }
  ],
  "signals": [
    {
      "signal_id": "target-sample-a",
      "analysis_id": "target-image",
      "role": "target",
      "sample_id": "sample-a",
      "replicate_id": "replicate-1",
      "lane_selector": {"sample_id": "sample-a"},
      "band_selector": {"type": "migration-window", "start": 410, "end": 470}
    },
    {
      "signal_id": "control-sample-a",
      "analysis_id": "control-image",
      "role": "loading-control",
      "sample_id": "sample-a",
      "replicate_id": "replicate-1",
      "lane_selector": {"sample_id": "sample-a"},
      "band_selector": {"type": "migration-window", "start": 690, "end": 750}
    }
  ],
  "normalization_pairs": [
    {
      "pair_id": "pair-sample-a",
      "sample_id": "sample-a",
      "replicate_id": "replicate-1",
      "target_signal_id": "target-sample-a",
      "reference_signal_id": "control-sample-a"
    }
  ],
  "workflow_normalization": {
    "method": "loading-control",
    "formula": "target_corrected_volume/reference_corrected_volume"
  }
}
```

规则：

- `analyses[].request` 服从第 3 节；示例省略的单图字段按该节补齐。
- `role` 使用 `target | loading-control | total-protein | auxiliary`。
- `band_selector.type` 使用 `explicit-band-id | migration-window | size-window | label`。
- 每个待归一化 target 必须恰好进入一个 pair，除非实验协议明确允许多个参考。
- pair 引用的 signal 必须存在，且 `sample_id`、`replicate_id` 与角色一致。
- 不得根据 lane 数组下标、视觉位置或两个图像中的相同顺序自动配对。
- `lane_order_hint` 即使存在，也只用于各自图像内定位，不参与跨图关联。

### 5.2 WorkflowResult

```json
{
  "schema_version": "gel-lane-analysis/0.1",
  "workflow_id": "workflow-001",
  "status": "completed-with-warnings",
  "analysis_results": [
    {"analysis_id": "target-image", "result_ref": "results/target-result.json"},
    {"analysis_id": "control-image", "result_ref": "results/control-result.json"}
  ],
  "normalization_pairs": [
    {
      "pair_id": "pair-sample-a",
      "sample_id": "sample-a",
      "replicate_id": "replicate-1",
      "status": "invalid",
      "target_band_id": "target-band-a",
      "reference_band_id": "control-band-a",
      "target_corrected_volume": 410640.0,
      "reference_corrected_volume": 230000.0,
      "normalized_ratio": null,
      "qc": [
        {"code": "SATURATED_BAND", "object_ref": "target-band-a"}
      ]
    }
  ],
  "errors": []
}
```

多图失败行为：

| 情况 | 行为 |
|---|---|
| 任一必需 target 缺少 pair、signal 引用不存在或样本标识不一致 | workflow 为 `needs-user-input`；保留其他有效 pair；缺失项 ratio 为 `null` |
| target 饱和 | 该 pair `invalid`；ratio 为 `null`；保留几何和 QC |
| reference 饱和、缺失或 corrected volume `<= 0` | 该 pair `invalid`；返回 `NORMALIZATION_REFERENCE_INVALID` |
| mapping 完整，但部分 pair 因图像/信号 QC 无效 | workflow 为 `completed-with-warnings`；只输出有效 ratio |
| 没有任何 pair 可计算 | workflow 为 `needs-user-input` |
| 任一必需图像无法读取或元数据不符 | workflow 为 `failed`，不得继续归一化 |

### 5.3 多图 provenance

除各单图 provenance 外，workflow 记录：

- 所有 `analysis_id -> source_sha256/result_id` 映射。
- signal selector 和 pair 配置 hash。
- 归一化公式和版本。
- pair 层人工修改记录。

## 6. QC 与错误对象

统一格式：

```json
{
  "code": "SATURATED_BAND",
  "severity": "warning",
  "message": "Band contains 8.2% saturated pixels.",
  "object_ref": "band-014",
  "requires_user": true,
  "details": {"saturated_fraction": 0.082}
}
```

严重度：

- `info`: 不影响结果，仅记录。
- `warning`: 结果可输出但解释受限。
- `error`: 局部对象不可定量。
- `fatal`: 整次分析失败。

基础错误码：

| 代码 | 典型严重度 | 含义 |
|---|---|---|
| `IMAGE_NOT_FOUND` | fatal | 像素源不可读取 |
| `IMAGE_METADATA_MISMATCH` | fatal | 声明与实际图像不一致 |
| `UNSUPPORTED_IMAGE_TYPE` | fatal | 无法安全转换的类型 |
| `LOSSY_INPUT` | warning | 有损压缩输入 |
| `POLARITY_UNCERTAIN` | warning/error | 极性无法可靠判断 |
| `LOW_DYNAMIC_RANGE` | warning | 信号动态范围过低 |
| `SATURATED_IMAGE` | warning/error | 图像级饱和 |
| `NO_LANES_FOUND` | error | 未检测到泳道 |
| `LANE_COUNT_MISMATCH` | warning | 与期望泳道数不符 |
| `LANE_OUT_OF_BOUNDS` | error | 泳道采样带越界 |
| `LANE_GEOMETRY_INVALID` | error | 中心线不单调、交叉或宽度非法 |
| `NO_BANDS_FOUND` | warning | 泳道无有效条带 |
| `LOW_CONFIDENCE_BAND` | warning | AI 置信度不足 |
| `LOW_SIGNAL_TRACK` | info/warning | 目标/内参轨迹低于已验证的相对信号下限，保留候选但不进入默认汇总 |
| `POSSIBLE_MISSED_BAND` | warning | Profile 峰无对应 mask |
| `POSSIBLE_SPLIT_MERGE` | warning | 条带实例疑似拆分或合并 |
| `SATURATED_BAND` | error | 条带超出可靠定量范围 |
| `BACKGROUND_MODEL_INVALID` | error | 背景参数或控制点无效 |
| `CALIBRATION_POINTS_INSUFFICIENT` | error | 标准点少于两个 |
| `CALIBRATION_POOR_FIT` | warning/error | 标定残差超过阈值 |
| `CALIBRATION_EXTRAPOLATION` | warning | 结果超出标准范围 |
| `NORMALIZATION_MAPPING_MISSING` | error | 缺少目标与参考信号配对 |
| `NORMALIZATION_MAPPING_INVALID` | error | pair 引用、样本或重复标识不一致 |
| `NORMALIZATION_REFERENCE_MISSING` | error | 缺少内参或总蛋白 |
| `NORMALIZATION_REFERENCE_INVALID` | error | 参考信号饱和或不在线性范围 |

## 7. 人工修改与增量重算

编辑记录：

```json
{
  "edit_id": "edit-001",
  "revision": 1,
  "operation": "move-lane-control-point",
  "object_ref": "lane-002",
  "before": {"point": [300.0, 500.0]},
  "after": {"point": [306.0, 500.0]},
  "author": "user",
  "timestamp": "2026-07-14T10:15:00+08:00"
}
```

操作枚举至少包括：

- `add-lane | delete-lane | move-lane-control-point | change-lane-width`
- `add-band | delete-band | edit-band-mask | edit-band-boundary`
- `add-background-point | move-background-point | delete-background-point`
- `assign-ladder-marker | change-sample-map | confirm-polarity`

依赖失效规则：

- 泳道几何改变：重算该泳道 profile、条带、背景、定量、对齐和标定依赖。
- 条带几何改变：重算该条带定量、泳道比例、对齐和标定依赖。
- 背景改变：重算受影响条带定量和所有下游归一化。
- marker 改变：只重算标定与所有大小结果。
- sample map/内参改变：只重算归一化与报告。

## 8. 输出工件

`artifacts` 可引用：

- 原图叠加泳道和条带的 QC 图。
- 模型原始概率图或实例 mask。
- 每条泳道的 profile、background、corrected profile CSV。
- 条带结果 CSV/JSON。
- 标定曲线与残差图。
- 参数快照和人工编辑日志。

所有引用路径应相对结果目录，路径本身不承载业务语义。

## 9. 最小可用输出

即使完整分析失败，也应尽可能返回：

1. 已读取的图像元数据。
2. 最终状态和结构化错误。
3. 已完成阶段的中间结果。
4. 需要用户补充的最小信息。

不得在失败时返回看似完整但来源不明的零值结果。

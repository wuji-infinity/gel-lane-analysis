# 泳道分析确定性算法参考

## 目录

1. 输入与符号
2. 图像检查和极性
3. 泳道识别
4. 弯泳道几何和重采样
5. Lane Profile
6. 背景估计
7. 条带识别与边界
8. 条带定量
9. Rf 与跨泳道对齐
10. MW 与核酸大小标定
11. Western blot 归一化
12. QC 与降级
13. 增量重算
14. 端到端伪代码
15. 实现禁区

## 1. 输入与符号

### 1.1 基础符号

| 符号 | 含义 |
|---|---|
| `I(x,y)` | 原始定量图像像素 |
| `M` | 当前位深最大值，8 位为 255，16 位为 65535 |
| `S(x,y)` | 统一极性后的 signal，条带为高值 |
| `B(x,y)` | 二维背景估计 |
| `C(x,y)` | `max(0, S(x,y)-B(x,y))` |
| `W` | 泳道采样宽度，单位 px |
| `L` | 泳道迁移方向采样点数 |
| `P[i]` | 泳道均值剖面 |
| `Q[i]` | 泳道求和剖面 |
| `BG[i]` | 一维背景剖面 |
| `start, peak, end` | 条带半开区间 `[start,end)` 及峰位 |

### 1.2 输入分支

从同一原图建立两个分支：

```text
source image
  recognition image: resize / normalize / enhance / tile
  quantification image: preserve original bit depth and linear intensity
```

所有 AI mask 映射回原图坐标后才能用于定量。模型输入的 percentile normalization、CLAHE 或缩放不得污染定量图。

## 2. 图像检查和极性

### 2.1 元数据检查

按顺序检查：

1. 文件可读，尺寸大于零。
2. dtype 与声明一致。
3. 灰度或明确的通道转换规则。
4. 动态范围、直方图和饱和比例。
5. 是否为有损压缩或截图。
6. AOI、迁移起点和终点是否在边界内。

定量优先使用原始 16 位 TIFF。彩色图转灰度时记录通道或权重；不要先归一化到 8 位再积分。

### 2.2 极性统一

```text
bright bands on dark background: S = I
dark bands on light background:  S = M - I
```

自动极性只返回建议和置信度。以下情况要求用户确认：

- AOI 中条带占比很高，整图均值失去代表性。
- 图像已做伪彩或未知反相。
- 两种极性都能产生数量接近的候选条带。

### 2.3 饱和

亮带模式检查接近 `M` 的像素，暗带模式检查接近 0 的像素。阈值和允许比例必须配置化。

饱和条带可以保留几何位置，但默认不输出可靠的浓度比较值。

## 3. 泳道识别

### 3.1 AI 路线

AI 可直接输出 lane mask、中心线或边界。后处理必须：

1. 删除面积过小的伪泳道。
2. 按迁移轴检查连通性。
3. 将中心线排序为迁移方向单调。
4. 检查泳道交叉和越界。
5. 估计宽度并保留置信度。

仅有 band instance mask 时，可按 band centroid 的横向位置聚类成泳道；弯泳道使用随迁移位置变化的轨迹聚类，不能只做全局 x 聚类。

### 3.2 列投影回退

适用于近似垂直且条带覆盖足够的图：

```text
col_signal[x] = sum_y S(x,y) within AOI
smooth col_signal without changing quantification image
find prominent column groups or peaks
use adjacent minima/midpoints as lane boundaries
```

若用户给出预期泳道数 `N`，在候选峰中做受间距约束的选择；不要为了凑够 `N` 静默插入没有信号支持的泳道。

直泳道可用相邻中心中点形成无缝分区。中心按 `c_0 < ... < c_(N-1)` 排序：

```text
b_i = round((c_(i-1) + c_i) / 2), i=1...N-1
b_0 = round(c_0 - (c_1-c_0)/2)
b_N = round(c_(N-1) + (c_(N-1)-c_(N-2))/2)
lane_i = [b_i, b_(i+1))
```

边界必须裁入图像并保持严格递增。该方法允许实际泳道宽度变化，但不重叠、不留空。只有设备协议或用户明确要求固定 `W` 时才使用固定宽度，并另做宽度扰动测试，避免裁掉条带尾部。

### 3.3 边缘回退

对于边界明显的直泳道，可在识别图上使用：

1. 轻度中值滤波或保边降噪。
2. Canny 找候选边。
3. Sobel/方向筛选保留沿迁移轴的边。
4. 成对边界形成泳道候选。
5. 用内部信号、宽度和间距验证。

固定 Canny 阈值只适用于固定 8 位预处理；阈值应由 recognition image 的分布或配置决定。

### 3.4 人工提供

用户可提供中心线控制点、宽度和迁移范围。仍需检查：

- 至少两个点。
- 控制点沿迁移方向严格单调。
- 宽度大于零。
- 整条采样带不越界。
- 多泳道不发生不合理交叉。

## 4. 弯泳道几何和重采样

### 4.1 中心线

垂直迁移时用 `x(y)` 表示中心线。控制点为 `(x_k,y_k)`，要求 `y_{k+1} > y_k`。

可使用自然三次样条，但必须：

- 拒绝重复 y，避免除零。
- 限制或检测样条过冲。
- 在所有采样 y 上检查 `x(y) +/- W/2`。
- 修改控制点或端点后重新计算样条。

### 4.2 水平逐行采样

轻微弯曲时：

```text
x0 = round(x_center(y_i)) - floor(W/2)
x1 = x0 + W
P[i] = mean S(x, y_i), x in [x0,x1)
Q[i] = sum  S(x, y_i), same interval
```

始终令 `x1-x0=W`。不要用两次整数除法构造对称端点，否则奇数 W 会少采一个像素。这种方法不是严格法线采样。必须把 `horizontal-row` 写入 provenance。

### 4.3 法线采样

对中心线 `r(y)=(x(y),y)`，切向和单位法向为：

```text
t(y) = (x'(y), 1) / sqrt(1 + x'(y)^2)
n(y) = (1, -x'(y)) / sqrt(1 + x'(y)^2)
```

在截面位置 `u` 上精确采 W 个点：

```text
u_j = j - (W-1)/2,  j = 0...W-1
p(y,u_j) = r(y) + u_j * n(y)
```

使用双线性插值读取非整数坐标。记录有效覆盖率；任何截面明显越界时拒绝该泳道或缩小有效范围，不用未定义像素补零。

### 4.4 标准化泳道图

把每条泳道重采样为 `L x W` 的 rectified lane image：

```text
R[i,j] = S(p(s_i, u_j))
```

强弯曲时迁移坐标使用中心线累计弧长：

```text
s_0 = 0
s_i = s_{i-1} + distance(r_i, r_{i-1})
```

直胶或轻微弯曲可使用 y 距离，但必须保持整次分析一致。

## 5. Lane Profile

从 rectified lane image 得到：

```text
P[i] = mean_j R[i,j]
Q[i] = sum_j  R[i,j]
```

- `P` 适合显示和峰检测。
- `Q` 适合直接积分。
- 若用 `P` 定量，规则宽度下需乘实际有效宽度。
- 若截面有效像素数变化，使用 `Q` 或逐像素 mask 积分，不能固定乘名义宽度。

平滑只作用于峰检测副本：

```text
P_detect = median_filter(P, odd_window)
P_detect = moving_average(P_detect, odd_window)
```

原始 `P/Q` 保留用于报告和定量。

## 6. 背景估计

### 6.1 无背景

仅用于已知已校正图像或诊断对照。输出必须记录 `background.method=none`。

### 6.2 全局背景区域

用户提供无条带背景区 `R_bg`：

```text
b = median or robust_mean S(x,y), (x,y) in R_bg
B(x,y) = b
```

优先使用稳健统计，并报告区域、像素数和离散程度。

### 6.3 局部外环

对 band mask 膨胀形成外环，排除其他条带与泳道外区域：

```text
ring = dilate(mask, r_outer) - dilate(mask, r_inner)
b_local = robust_statistic(S[ring])
B(x,y) = b_local within band mask
```

外环有效像素不足或被邻带污染时返回 QC，不静默改用任意背景。

实例 mask 来自阈值或模型时可使用两阶段背景：先用保守矩形/局部区域产生候选 mask，再以候选 mask 构造最终外环。最终外环必须限制在所属泳道，并排除其他候选 mask 及其安全膨胀区：

```text
ring = (dilate(mask,r_outer) - dilate(mask,r_inner))
ring = ring AND lane_region AND NOT dilate(other_band_masks, exclusion_radius)
```

记录 `r_inner`、`r_outer`、排除半径、有效像素数和回退路径。改变最终背景后只重算测量值，不用新测量反向偷偷改变已冻结的识别 mask。

### 6.4 二维 rolling ball

使用经过验证的 rolling-ball/paraboloid 实现估计缓慢变化背景。半径应大于希望保留的最大前景对象尺度。

Gaussian blur 不是 rolling ball。若实现使用 Gaussian 低通，只能命名为 `gaussian-background`，不得伪装成 rolling ball。

### 6.5 一维 rolling-disc 近似

在 profile 上用平坦结构元素形态学开运算：

```text
eroded[i] = min(P[j]), j in [i-r, i+r]
opened[i] = max(eroded[j]), j in [i-r, i+r]
BG[i] = opened[i]
```

这是 rolling-disc 的工程近似，不等价于非平坦球面 rolling ball。`r` 太小会削掉宽峰，太大则跟不上快速背景变化。

### 6.6 Profile 控制点折线

控制点按 x/Rf 排序，重复 x 必须拒绝或显式合并。区间内线性插值：

```text
t = (x - x_k) / (x_{k+1} - x_k)
BG(x) = (1-t)*y_k + t*y_{k+1}
```

区间外默认延用端点值，或按配置拒绝；不得无说明外推。

## 7. 条带识别与边界

### 7.1 AI mask

语义分割输出经过连通域或实例分离得到独立 mask。后处理：

1. 映射到原图坐标。
2. 删除低面积、低信号候选。
3. 按 lane 归属约束。
4. 检查跨泳道、重叠、split/merge。
5. 计算 mask 在 Lane Profile 上的投影范围。

mask 可人工编辑，编辑后的 mask 是新的几何真值，必须提高 revision 并重算下游。

### 7.2 Profile 峰检测

先得到背景校正检测曲线：

```text
P_corrected[i] = max(0, P_detect[i] - BG[i])
```

用 height、prominence、distance 和 width 检测峰。默认参数应相对动态范围或预期条带尺度定义，不绑定 16 位常数：

```text
min_prominence = alpha * robust_dynamic_range
min_distance = expected_min_band_spacing_px
```

平坦峰使用中心索引作为 peak，并记录 plateau 范围。

### 7.3 边界

可选方法：

- 相邻谷点，适合分离良好的峰。
- 相对峰高阈值，适合收紧宽谷。
- AI mask 投影范围。
- 用户提供边界。

统一使用 `[start,end)`；验证 `0 <= start <= peak < end <= L`。

AI 与 Profile 不一致时：

- AI 有 mask、无 profile 支持：标记低信号或伪检。
- Profile 有显著峰、无 mask：标记可能漏带。
- 不自动选择对自己更有利的一路隐藏差异。

### 7.4 跨泳道轨迹共识与低信息拒绝

当实验预期同一目标或内参在多条泳道的相近迁移位置出现时，先提高单泳道候选召回，再用跨泳道结构过滤。每条轨迹必须满足：

- 同一轨迹每道至多一个条带；
- 报告支持泳道数和支持比例；
- 对直胶拟合 `peak_y = intercept + slope * lane_index`，报告最大残差或稳健残差；
- 对 smile/弯曲胶改用 Rf、iso-size 或校正后的迁移坐标，不能强行拟合原始 y 直线。

目标/内参轨迹工作流可在背景校正后计算：

```text
relative_track_signal = median(corrected_volume of track members)
                        / median(corrected_volume of selected primary track members)
```

低于配置下限的轨迹可从默认定量结果中拒绝，但必须保留候选几何、相对值、阈值、对象引用和拒绝原因。信号下限按设备、曝光和实验类型验证；不得把单张图得到的比例设为全局常数。

该拒绝规则只适用于已声明的目标/内参轨迹选择。差异表达、未知条带发现或可能真实缺失/低表达的场景应保留低信号实例并进入人工复核，不能借跨道支持或相对信号删除生物学差异。

## 8. 条带定量

### 8.1 二维 mask 积分

推荐定义：

```text
raw_volume = sum S(x,y) over mask
background_volume = sum B(x,y) over mask
corrected_volume = sum max(0, S(x,y)-B(x,y)) over mask
```

注意：存在负差值截零时，`corrected_volume` 不一定等于 `raw_volume-background_volume`。

其他指标：

```text
max_corrected_intensity = max C(x,y) over mask
mean_corrected_intensity = corrected_volume / pixel_count
```

### 8.2 一维积分

均值 profile 且宽度恒定：

```text
volume = W * sum max(0, P[i]-BG[i]), i in [start,end)
```

求和 profile：

```text
volume = sum max(0, Q[i]-BG_sum[i]), i in [start,end)
```

法线采样、边界裁剪或 lane mask 宽度变化时，优先逐像素或 rectified image 积分。

### 8.3 相对量

```text
lane_relative_percent = 100 * V_band / sum(V_recognized_bands_in_lane)
lane_total_percent = 100 * V_band / V_entire_valid_lane
```

两个分母含义不同，必须分别命名。分母为零时返回 `null` 和 QC。

## 9. Rf 与跨泳道对齐

### 9.1 Rf

直线/逐行索引：

```text
L = migration_end - migration_start
Rf = (peak_index) / (L - 1)
```

原图坐标等价形式：

```text
Rf = (y_peak - y_start) / (y_end - y_start - 1)
```

弯泳道弧长：

```text
Rf = s_peak / s_total
```

若有样品前沿和染料前沿，使用实验定义的两点而不是图像裁剪边缘。结果限制在 `[0,1]`；超出表示几何或前沿定义错误，不静默钳制后继续标定。

### 9.2 简单对齐

直胶可按 Rf 聚类。约束：

- 一个 group 每个 lane 最多一个 band。
- group 参考位置使用中位数或稳健中心。
- 候选冲突使用最近距离或全局一对一匹配。
- 缺失成员保持缺失，不创建 peak=-1 的假 band。

### 9.3 Smile 校正

出现 smile 时禁止只按原始 y 聚类。

可选：

- `rf-grid`：在图像上定义等 Rf 曲线，对 band 位置插值。
- `iso-size`：用多个 ladder 上相同大小 marker 建立等大小曲线。
- `per-lane-calibration`：每道或局部区域独立标定。

报告校正方法、锚点和插值范围。

## 10. MW 与核酸大小标定

### 10.1 Protein MW

标准模型：

```text
x_j = Rf_j or migration distance
y_j = log10(MW_j)
y = m*x + b
MW = 10^(m*x+b)
```

最小二乘：

```text
m = (n*sum(xy)-sum(x)*sum(y)) / (n*sum(x^2)-sum(x)^2)
b = (sum(y)-m*sum(x)) / n
```

要求：

- `MW_j > 0` 且有限。
- 至少 2 点，可靠使用建议 4 点以上。
- marker 覆盖目标范围。
- 报告斜率、截距、`RMSE(log10)`、R2 和残差。
- 默认拒绝外推；允许时标记 `extrapolated=true`。

### 10.2 DNA/RNA 大小

根据 ladder 和实验范围选择：

- `log10(size)` 对迁移距离线性拟合。
- 相邻 marker 间 piecewise linear 插值。
- 有充分标准点时使用单调样条。

宽范围胶不应无验证地直接对 bp 做全局线性拟合。模型名称和单位必须随结果输出。

对于 smear，建立迁移位置到 bp/nt 的逐点映射，然后积分指定大小区间内的 corrected signal。

### 10.3 标准点验证

按迁移方向检查大小应总体单调。重复大小、反序、零值或离群残差必须产生 QC，并允许用户修正 marker 关联。

## 11. Western blot 归一化

### 11.1 前置条件

- 目标和参考信号均未饱和。
- 位于检测线性范围。
- loading control 不受实验处理影响，或使用总蛋白归一化。
- 不同图像/通道的样本通过 `sample_id` 显式配对。

### 11.2 基本公式

Loading control：

```text
normalized_target(sample) = V_target(sample) / V_loading_control(sample)
```

总蛋白：

```text
normalized_target(sample) = V_target(sample) / V_total_protein(sample)
```

参考条件 fold change：

```text
fold_change = normalized_target(condition) / normalized_target(reference)
```

先在每个生物重复内部完成归一化和 fold change，再跨重复汇总。不要按数组下标猜测目标和内参配对。

## 12. QC 与降级

### 12.1 建议的检查顺序

1. 图像类型、位深、动态范围、饱和。
2. 极性和 AOI。
3. lane 数量、边界和中心线。
4. band mask/profile 一致性。
5. 背景有效性和 corrected signal。
6. alignment group 一对一约束。
7. calibration 点数、单调性和残差。
8. normalization 参考有效性。

### 12.2 降级策略

```text
AI lane fails -> classical lane proposal -> user-provided lanes
AI band fails -> profile peaks -> user-edited masks/bounds
automatic polarity uncertain -> user confirmation
automatic background invalid -> user region/polyline
calibration invalid -> output Rf only
normalization invalid -> output corrected volumes only
```

每次降级都写入 provenance 和 QC，不把人工修正冒充自动结果。

## 13. 增量重算

依赖关系：

```text
lane geometry
  -> rectified image/profile
  -> band recognition/background/volume
  -> alignment
  -> calibration
  -> normalization/report

band geometry/background
  -> band volume/lane ratios
  -> alignment/calibration/normalization

marker assignment
  -> calibration/size/report

sample mapping
  -> normalization/report
```

修改上游对象后使所有下游缓存失效；未依赖对象保持 bit-for-bit 不变。

## 14. 端到端伪代码

```python
def analyze(request):
    image = read_source(request.image)
    validate_metadata(image, request.image)
    image_qc = inspect_dynamic_range_and_saturation(image)

    polarity = resolve_polarity(image, request.assay)
    if polarity.needs_user:
        return needs_user_input(polarity)

    signal = apply_polarity(image, polarity)
    recognition_image = preprocess_for_recognition(signal, request.recognition)

    lanes = recognize_lanes(recognition_image, request)
    lanes = validate_or_fallback_lanes(lanes, signal, request)

    all_bands = []
    for lane in lanes:
        rectified = rectify_lane(signal, lane, request.quantification)
        profile = build_profile(rectified)
        band_candidates = recognize_bands(recognition_image, lane, profile, request)
        background = estimate_background(signal, rectified, band_candidates, request)
        bands = quantify_on_original_signal(signal, lane, band_candidates, background)
        all_bands.extend(cross_check_masks_and_profile(bands, profile, background))

    groups = align_bands(all_bands, lanes, request.calibration)
    calibration = fit_calibration(groups, all_bands, request.calibration)
    apply_sizes(all_bands, calibration)
    normalization = normalize_by_sample_mapping(all_bands, request.normalization)

    return build_result_with_qc_and_provenance(
        image_qc, lanes, all_bands, groups, calibration, normalization
    )
```

## 15. 实现禁区

不得采用以下行为：

- 用模型归一化后的 8 位图做最终积分。
- 用 `center-W/2` 到 `center+W/2` 的整数循环采样奇数宽度，导致实际像素数为 `W-1`。
- 仅凭整图均值静默判断极性。
- 把 Gaussian blur 命名为 rolling ball。
- 在背景扣除前检测峰，却声称是在 corrected profile 上检测。
- 用 `i/L` 表示期望覆盖到 1 的 Rf；应使用 `i/(L-1)`。
- 用 32 位整数逐项累加浮点背景校正值。
- 对负背景差值不截零，却用截零的 lane 总量做分母。
- 用 `-1` 条带占位并让它参与排序、对齐或拟合。
- 一个 alignment group 中放入同一 lane 的两个 band。
- 调整弯泳道端点或控制点后继续使用旧样条系数。
- 只检查控制点不越界，却不检查样条中间过冲。
- 标准值为 0、负数或缺失时继续取对数。
- 缺少 ladder、内参或有效线性范围时生成看似完整的结果。

# 低溫 PL mapping 分析

分析一張 21 × 31 點的低溫光致發光（PL）mapping：每個點一條 1340 通道的光譜。流程包含：

- 去除 cosmic ray；
- 不靠模型的峰統計（包含被包在主峰裡的肩峰）；
- NMF 與區域分群；
- 去除 broad band（arPLS、SNIP）後的波段強度圖，可用在任何一張 mapping；
- 其他小工具：某個能量有沒有峰、峰統計轉 Excel、閘極電壓 DR 的總覽圖。

原始資料不在這個 repository 裡，放法見 [`data/README.md`](data/README.md)。

## 安裝

以下所有指令都在 `pl_mapping_analysis/` 資料夾裡執行（從 repository 根目錄先 `cd pl_mapping_analysis`）。

```bash
pip install -r requirements.txt
```

測試環境是 Python 3.13、numpy 2.5、scipy 1.18、scikit-learn 1.9、matplotlib 3.11。

## 執行

把資料放進 `pl_mapping_analysis/data/` 後，在 `pl_mapping_analysis/` 資料夾裡執行：

```bash
./run_all.sh
```

全部約 5 分鐘（Apple Silicon Mac）。也可以一步一步跑，例如 `python scripts/03_peak_census.py`。每一步會讀取前面步驟存在 `outputs/cache/` 的結果。Windows 沒有 bash 的話，就依序執行 `scripts/` 裡的 `00`、`03`、`04`、`05`。

| 環境變數 | 用途 | 預設 |
|---|---|---|
| `PLMAP_MAP` | mapping 檔 | `data/mapping.txt` |
| `PLMAP_WL` | 波長檔 | `data/50g_650nm.txt` |
| `PLMAP_OUT` | 輸出資料夾 | `outputs/` |
| `PLMAP_NX`、`PLMAP_NY` | 地圖大小（每列點數、列數） | 21、31 |

地圖尺寸、飽和門檻、雜訊模型等常數都在 [`plmap/config.py`](plmap/config.py)。

## 流程

| 步驟 | 做什麼 | 輸出 |
|---|---|---|
| `00_clean.py` | 去除 cosmic ray | `cache/clean.npy` |
| `03_peak_census.py` | 每條光譜找峰與肩峰，分組，統計出現次數 | fig17、`peak_detections.csv` |
| `04_gauss_fit.py` | 簡單的多高斯擬合（只給 fig12 的一格用） | `cache/gauss_fit.npz` |
| `05_nmf_regions.py` | NMF、依光譜形狀分區、634.9 nm 與主峰的位置與能量差 | fig10–fig12 |

圖在 `outputs/figures/`，表在 `outputs/tables/`。

另外幾個獨立的 script（需要先跑過 `00_clean.py`，`10` 還需要 `03`）：

| script | 做什麼 | 輸出 |
|---|---|---|
| `09_peaks_near_energy.py` | 某個能量附近有幾個峰，跟沒有窄峰的對照區比較（例如 `--energy 2.08`） | 印出表格 |
| `10_peaks_to_excel.py` | `peak_detections.csv` 轉成有說明、各組統計、每點出現表的 Excel | `tables/peak_detections.xlsx` |
| `11_census_after_baseline.py` | 先扣 broad band 再數峰，跟原本比較 | 印出表格 |

## 去除 broad band 的波段強度圖（任何一張 mapping）

`scripts/band_analysis.py` 不依賴上面的流程，地圖大小、波段、波長範圍都用參數指定：

```bash
# 1. 找出自動步驟沒清乾淨的寬 cosmic ray 軌跡，逐一確認
python scripts/find_cosmic_tracks.py --map data/map_21x31_16h45m.txt --wl data/50g_600nm.txt --nx 21 --ny 31 --show 343

# 2. 畫圖、輸出 Excel（--patch 填確認過的 index）
python scripts/band_analysis.py --map data/map_21x31_16h45m.txt --wl data/50g_600nm.txt --nx 21 --ny 31 \
    --bands "mX:570-589,LocX2:610-613,LocX1:615-618,GS:627-631" --patch 9,76,97,343,423 \
    --example 12,7 --tag 21x31_16h45m
```

| 參數 | 意思 | 預設 |
|---|---|---|
| `--bands` | 波段，`名稱:下限-上限`，逗號分隔（nm） | 必填 |
| `--range` | 算基線的波長範圍 | 520–954.3 nm |
| `--dark` | 沒有光的範圍，用來扣暗計數 | 400–490 nm |
| `--patch` | 確認過的寬 cosmic ray 光譜 index | 無 |
| `--example` | 範例圖用哪一點（`row,col`） | 不畫 |

輸出在 `outputs/bands_<tag>/`：原始、arPLS、SNIP 三版的波段強度圖，單一光譜範例圖，Excel（說明、原始光譜、arPLS 扣除後、SNIP 扣除後、波段強度），以及波段強度 CSV。

目前分析過的三張圖：

| 圖 | 光柵中心 | `--range` / `--dark` | `--bands` | `--patch` | `--example` |
|---|---|---|---|---|---|
| 21×31（17h09m） | 650 nm | 570-1000 / 545-560 | mX:608-637, LocX2:651-655, LocX1:664-669, GS:683-688 | — | 2,3 |
| 17×17（17h57m） | 600 nm | 預設 | mX:571-589, LocX2:606-610, LocX1:614-617, GS:633-638 | 51,58,247,284 | 12,1 |
| 21×31（16h45m） | 600 nm | 預設 | mX:570-589, LocX2:610-613, LocX1:615-618, GS:627-631 | 9,76,97,343,423 | 12,7 |

相關分析：`scripts/band_correlations.py` 讀一張或多張圖的 `band_intensity_<tag>.csv`，算兩種 Pearson r：

- **相鄰相關**：左右、上下相鄰的兩點配成一對（每對一次），看地圖是不是連續的（雜訊 ≈ 0，連續的分佈接近 1）；
- **波段間相關**：兩個波段在所有點上的 r，看是不是在同樣的地方亮（飽和光譜不算）。

```bash
python scripts/band_correlations.py \
    --input 21x31_17h09m=outputs/bands_21x31_17h09m/band_intensity_21x31_17h09m.csv \
    --input 17x17=outputs/bands_17x17/band_intensity_17x17.csv \
    --input 21x31_16h45m=outputs/bands_21x31_16h45m/band_intensity_21x31_16h45m.csv
```

輸出 `outputs/correlations/`：Excel（總表用 CORREL 公式直接算自資料工作表，另附每張圖的強度和相鄰配對）、長格式 CSV、波段間相關矩陣圖。不附 p 值，因為相鄰的點彼此不獨立。

`scripts/dr_gate_overview.py` 讀閘極電壓 DR 的表（第一欄能量，其他欄是各電壓的 DR），畫出 DR 對能量與電壓的圖、二次微分圖和切線圖，並列出每個電壓的吸收位置。圖的編號沿用分析時的編號，fig1–fig9、fig13–fig16 已不再使用；步驟編號同樣沿用，所以沒有 01、02、06–08。

## 方法

### 雜訊模型
每個通道的雜訊變異數是 σ² = 70 + 1.25 × 計數。70 是讀出雜訊，從 550 nm 以下沒有訊號的區域估出；1.25 × 計數是光子的 shot noise。在沒有峰的區域，用它標準化後的殘差標準差約 1.0–1.1。所有的 χ² 和偵測門檻都以它為準：純雜訊時 reduced χ² ≈ 1。

### 去除 cosmic ray（`plmap/cleaning.py`）
只修補同時符合三個條件的點：
- 1–2 個通道寬，比兩側高出 10σ 以上；
- 往兩側陡降，降幅超過自身高度的一半；
- 上下左右相鄰的量測點在同一波長沒有同樣的結構。

修補方式是把尖峰和左右各一個通道用線性內插補上。常見的「和 7 點中值比較」做法會削掉這組資料裡 3–7 nm 寬的真實峰頂，不能用。

### 飽和
有 18 條光譜的峰頂卡在約 64 930 counts。峰統計、高斯擬合和分群都跳過它們。NMF 不用它們擬合成分，只計算它們的權重。

### 峰統計（`plmap/census.py`）
1. 用 Savitzky–Golay 濾波（9 通道、三次）算曲率（負的二次微分）。獨立的峰和被包住的肩峰都會變成曲率的局部最大值。
2. 曲率除以傳遞過濾波器的雜訊，超過 5σ 才算一個峰。以沒有窄峰的 700–950 nm 當對照，全圖在 620–650 nm 預期只會有約 0.2 個假峰。
3. 把所有光譜的峰位置合在一起，依分佈的低谷分組，組的邊界寫在 `FAMILIES`。

### NMF 與分群（`05_nmf_regions.py`）
- NMF：3 個成分，590–1000 nm，KL 散度，從 8 個起始值裡取最好的。4 個以上的成分在不同起始值之間結果不一致，所以用 3 個。
- 分群：面積歸一化的光譜（600–1000 nm），直接用 k-means 分成 4 群。

### 去除 broad band（`plmap/baseline.py`）
兩種基線都在每條光譜上、以通道為單位計算：
- **arPLS**（λ = 1000）：只扣掉很平緩的連續背景，幾十 nm 寬的鼓包保留。
- **SNIP**：先用 Savitzky–Golay（9 通道、三次）平滑，再做 SNIP（半窗寬 10 通道 ≈ 5 nm），最後用未平滑的光譜去減。比約 10 nm 寬的都當成背景，只留窄峰。

SNIP 的基線不會高過它計算用的那條光譜：直接用原始光譜時，基線會貼著雜訊的低點走，扣完平坦處偏高約 2σ；用 pybaselines 內建的移動平均平滑，會把窄峰間的低谷填平，扣完出現到 −20σ 的負值。先用 Savitzky–Golay 平滑可以保住低谷：最負約 −4σ，平坦處偏高約 0.9σ。

扣完的小負值是雜訊，不要截成 0。數峰不需要先扣背景：二次微分本身就幾乎不受寬帶影響，SNIP 反而會削掉主峰斜坡上的肩峰（`11_census_after_baseline.py`）。

### 寬的 cosmic ray 軌跡（`plmap/cleaning.py`）
`remove_spikes` 只處理 1–2 個通道寬的尖峰。斜穿 CCD 的 cosmic ray 會打到 3–13 個相鄰通道，形狀鋸齒狀，自動步驟只會清掉一部分，常留下一段直線。`find_wide_tracks` 把每條光譜跟上下左右 4 點的中位數光譜（依整體亮度縮放）比較：高出 10σ 以上、而且有一個 4 點都沒有的單通道跳動（> 8σ），就列為候選。只在一點特別亮的真實窄峰也會被列出來，所以要逐一確認：鋸齒狀、直線段、或在發光範圍外的才是 cosmic ray；真實的峰形狀平滑。確認後用 `--patch` 換成那 4 點的中位數光譜。

## 參考數值（用來確認重現是否正確）

用同一組資料執行，應該得到：

| 項目 | 數值 |
|---|---|
| cosmic ray | 40 處（142 個通道） |
| 飽和光譜 | 18 條 |
| 峰統計 634.9 / 641.1 nm 出現點數 | 374 / 442（共 633 條） |
| ~625 nm 衛星峰與主線的能量差 | 約 51–53 meV |

## 已知限制

- 峰統計的點數是「偵測得到」的次數，是下限：弱峰在很亮的主峰旁邊比較難看見，相距不到約 2 nm 的峰會被當成一個。
- `04_gauss_fit.py` 的簡單擬合沒有藍側寬成分，634.9 nm 的振幅雜訊很大，所以 fig12 的面積比只能當參考。
- 第一張圖（21×31，17h09m）在 958–962 nm（index 311）、880–883 nm（419）、565–568 nm（497）有寬的 cosmic ray 軌跡，原本的流程沒有處理。它們都不在波段的範圍內。
- 波段強度是通道加總，裡面也包含底下其他發光的貢獻；arPLS 和 SNIP 量到的是不同的東西（含鼓包 / 只有窄峰），兩版一致的分佈比較可信。

## 專案結構

```
plmap/            共用模組
  config.py       路徑、地圖尺寸、偵測器與雜訊常數
  io.py           讀取原始檔與快取
  cleaning.py     cosmic ray（含寬的軌跡）
  census.py       峰統計
  gauss_fit.py    簡單高斯擬合（fig12 用）
  baseline.py     arPLS、SNIP 基線與波段加總
  spatial.py      和地圖相鄰關係有關的計算
  plotting.py     圖的樣式
scripts/          00、03、04、05 依序執行的步驟；09–11 與其他獨立工具
data/             放原始資料（不進 repository）
outputs/          執行後產生（不進 repository）
```

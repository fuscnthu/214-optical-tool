# 214 光譜分析程式庫

214ㄉ光譜分析python們，希望這裡少點不一樣的分支。程式碼流變需要安好！

## 資料夾結構

| 資料夾 | 內容 |
|--------|------|
| `code_use_database/` | 放置所需的資料，包含但不限於找厚度的反射率資料 |
| `background_remove/` | Master 郭的 SABARSI 與多張光譜處理並畫圖之 notebook 檔 |
| `pl_mapping_analysis/` | 低溫 PL mapping 分析：去 cosmic ray、峰統計、NMF 分區、去除 broad band 後的波段強度圖（用法見資料夾內 README） |

## 根目錄主要檔案

- **扣 spark.py**：去除爆點並平均，原理為超出該點標準差 3 倍即視為爆點移除。credited 林俞成。
- **finding_hBN_thickness.py**：DR 厚度擬合，其輸入為已經處理好的 DR 數據。
- **dr_second_derivative.py**：只是畫兩種二次微分的 DR。

## 使用方式

### PL mapping 分析

```bash
cd pl_mapping_analysis
pip install -r requirements.txt
# 把 mapping 檔與波長檔放進 data/（檔名與格式見 data/README.md）
./run_all.sh
```

圖和表會輸出到 `pl_mapping_analysis/outputs/`。只想畫去除 broad band 後的波段強度圖，可以單獨用 `scripts/band_analysis.py`。參數與方法見 [`pl_mapping_analysis/README.md`](pl_mapping_analysis/README.md)。原始數據不放在這個 repository 裡。

## 模組說明

- SABARSI 為 [A Statistical Approach of Background Removal and Spectrum Identification for SERS Data](https://doi.org/10.1038/s41598-020-58061-z) 之數據處理方法，旨在去除大的背景，使得
- `pl_mapping_analysis/plmap/` 為 PL mapping 分析的共用模組：去 cosmic ray（`cleaning.py`）、峰統計（`census.py`）、arPLS 與 SNIP 基線（`baseline.py`）。

# 資料放這裡

原始資料不放進 repository（`.gitignore` 已排除這個資料夾裡的其他檔案）。

| 檔案 | 內容 |
|---|---|
| `mapping.txt` | 主流程（`00`–`11`）用的 mapping：每行一條光譜，計數以逗號分隔。順序為逐行，預設每行 21 點、共 31 行。 |
| `50g_650nm.txt` | 每行一個波長（nm），也就是每個 CCD 通道對應的波長（50 g/mm 光柵、中心 650 nm，1340 個通道）。 |
| `50g_600nm.txt` | 同上，中心 600 nm。 |

mapping 檔是儀器輸出的 `low_temp_mapping.txt<日期>_<時間>__<NX>x<NY>.txtANC.txt`，可以直接用，不必改名：

```bash
export PLMAP_MAP=/path/to/low_temp_mapping.txt20251014_17h09m11s__21x31.txtANC.txt
export PLMAP_WL=/path/to/50g_650nm.txt
```

地圖不是 21 × 31 時，主流程用 `PLMAP_NX`、`PLMAP_NY` 指定大小；`scripts/band_analysis.py` 和 `scripts/find_cosmic_tracks.py` 則用 `--nx`、`--ny`。

儀器雖然是蛇形掃描，檔案裡的順序已經是逐行同方向，不需要翻轉（三張圖都檢查過：照原順序上下行的相關約 0.96–0.97，翻轉奇數行後變成負的）。

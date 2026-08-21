# 扣 spark 小程式
# 本體創造by俞成，層數修改by品好

import os
from pathlib import Path
import pandas as pd
import numpy as np


# 主要過程（不用在意他，把他疊起來）
def process_folder_recursive(src_folder, dst_folder):
    """
    自動找資料夾層數後，將檔案扣spark合併後輸出。
    最後一層資料夾名稱即為合併後的檔名。
    """

    items = list(Path(src_folder).iterdir())
    subfolders = [item for item in items if item.is_dir()]
    files = [item for item in items if item.is_file() and item.suffix.lower() == ".csv"]
    if subfolders:
        # 只有有子資料夾時才建立資料夾
        os.makedirs(dst_folder, exist_ok=True)
        for sub in subfolders:
            process_folder_recursive(sub, dst_folder / sub.name)
    elif files:
        # 只在上一層產生檔案，不建立最下層資料夾
        print(f"處理資料夾: {src_folder}")
        num_items = len(files)
        df0 = pd.read_csv(files[0], header=None)
        exdata = np.zeros((df0.shape[0], num_items + 1))
        for i, f in enumerate(files):
            df = pd.read_csv(f, header=None)
            exdata[:, i + 1] = df.to_numpy()[:, 1]
        finaldata_m = np.zeros(df0.shape[0])
        for col in range(df0.shape[0]):
            row_data = exdata[col][1 : num_items + 1]
            row_sorted = np.sort(row_data)
            median = np.median(row_sorted)
            mad = np.median(np.abs(row_sorted - median))
            if mad == 0:
                mad = 1e-6
            modified_z = 0.6745 * (row_sorted - median) / mad
            clean_data = row_sorted[modified_z <= 3]
            if len(clean_data) == 0:
                clean_data = row_sorted
            finaldata_m[col] = np.mean(clean_data)
        final = np.transpose((df0.to_numpy()[:, 0], finaldata_m))
        dataframe = pd.DataFrame(final)
        out_file = dst_folder.parent / (dst_folder.name + ".csv")
        dataframe.to_csv(out_file, index=False, header=False)
        print(f"已輸出: {out_file}")


# 修改你的資料夾路徑！
large_folder_name = Path(
    r"C:\Users\wmssc\Documents\labthing\ExperimentData\七層小怪獸\20260821\raw"
)
target_folder_name = Path(
    r"C:\Users\wmssc\Documents\labthing\ExperimentData\七層小怪獸\20260821\result"
)
process_folder_recursive(large_folder_name, target_folder_name)
print("所有檔案處理完成d(`･∀･)b")

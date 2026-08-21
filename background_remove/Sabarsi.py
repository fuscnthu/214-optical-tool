"""
本程式使用 Sabarsi

"""

import openpyxl
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as plc
import pandas as pd
from pandas import DataFrame
import math
import cmath
import os
from scipy import optimize as op
from scipy import stats


# 基礎函數定義
def integrate(X, Y):
    Sum = 0
    for i in range(len(X) - 1):
        Sum = Sum + (Y[i] + Y[i + 1]) / 2 * (X[i + 1] - X[i])
    return Sum


def change_unit(X, unit):
    if unit == "eV":
        Y = 1240 / X
        return Y
    else:
        return X


def noise(Y):
    Min = max(Y)
    for j in range(len(Y)):
        if Y[j] < Min:
            Min = Y[j]
            min_n = j
    return abs(Y[min_n] - Y[min_n - 1])


# background functions
def f_1(x, A, B, C, D):  # Lorentz
    return 2 * A / math.pi * (C / ((4 * (x - B) ** 2) + C**2)) + D


def f_2(x, B, C, D, E, F):  # Ploynomial
    return B * x**4 + C * x**3 + D * x**2 + E * x + F


def f_3(x, A, B, C, D):  # Gaussian
    return (
        A
        / (C * (math.pi / (4 * math.log(2))) ** 0.5)
        * np.exp(-4 * math.log(2) * (x - B) ** 2 / C**2)
        + D
    )


def f_4(x, B):  # test
    return 17500 * 5 * (3.5 / (((x - 770) ** 2) + 3.5**2))


def f_5(x, A, B, C, D, E):  # Voigt
    return (
        (1 - E) * 2 * A / math.pi * (C / ((4 * (x - B) ** 2) + C**2))
        + E
        * A
        / (C * (math.pi / (4 * math.log(2))) ** 0.5)
        * np.exp(-4 * math.log(2) * (x - B) ** 2 / C**2)
        + D
    )


def CL_Function(X, Y, S_X, S_Y, data_for_N, N_Mn):
    Noise = noise(data_for_N)
    A = integrate(X, Y) + integrate(S_X, S_Y)
    B = min(X)
    C = 0.01
    D = min(Y)
    gauss = [1 * A * A, B - 10, C, D]
    pars_fit, _ = op.curve_fit(f_1, X, Y, gauss)
    Z = []
    Z = S_Y - f_1(S_X, pars_fit[0], pars_fit[1], pars_fit[2], pars_fit[3])
    Min = max(Z)
    for j in range(len(Z)):
        if Z[j] < Min:
            Min = Z[j]
            min_n = j
    Y2 = np.append(Y, S_Y[min_n] - abs(Min) / 2)
    X2 = np.append(X, S_X[min_n])
    if abs(Min) < N_Mn * Noise:
        return pars_fit
    else:
        return CL_Function(X2, Y2, S_X, S_Y, data_for_N, N_Mn)


def process_file(
    file_path, output_folder, Mode, Save, S_L, S_H, L, H, N_Mn, w_w, P_n, unit
):
    # 讀取 CSV 檔案
    dataframe = pd.read_csv(file_path)
    data = dataframe.to_numpy()

    # 基本參數設定
    N = len(data[0])
    data_n = N - 1
    total_sp = data[-1][0] - data[0][0]
    each_sp = total_sp / len(data)

    # 創建新的圖表
    plt.figure(figsize=(10, 6))

    # 執行模式處理
    if Mode == "F":
        g_i = 3
        if L < min(data[:, 0]):
            L = min(data[:, 0]) + each_sp
        if H > max(data[:, 0]):
            H = max(data[:, 0]) - each_sp
        if S_L < L:
            S_L = L + g_i * each_sp
        if S_H > H:
            S_H = H - g_i * each_sp
        L_n = int(np.round((L - data[0][0]) / each_sp))
        H_n = int(np.round((H - data[0][0]) / each_sp))
        SL_n = int(np.round((S_L - data[0][0]) / each_sp))
        SH_n = int(np.round((S_H - data[0][0]) / each_sp))
        fitted_data = np.zeros((data_n, (H_n - L_n) - (SH_n - SL_n)))
        fitted_wavelength = np.zeros((H_n - L_n) - (SH_n - SL_n))
        hold_data = np.zeros((data_n, (SH_n - SL_n) + 1))
        hold_wavelength = np.zeros((SH_n - SL_n) + 1)
        for i in range(0, data_n):
            l = 0
            m = 0
            for j in range(0, len(data)):
                if (j >= SL_n) and (j <= SH_n):
                    hold_data[i][l] = data[j][i + 1]
                    hold_wavelength[l] = data[j][0]
                    l = l + 1
                elif (j >= L_n) and (j <= H_n):
                    fitted_data[i][m] = data[j][i + 1]
                    fitted_wavelength[m] = data[j][0]
                    m = m + 1

        data_ans = np.zeros((N, len(data)))
        data_ans[0] = data[:, 0]
        for i in range(0, data_n):
            result = CL_Function(
                fitted_wavelength,
                fitted_data[i],
                hold_wavelength,
                hold_data[i],
                data[:, i + 1],
                N_Mn,
            )
            data_ans[i + 1] = data[:, i + 1] - f_1(
                data[:, 0], result[0], result[1], result[2], result[3]
            )
            data_plt = data_ans[i + 1]
            plt.plot(change_unit(data[:, 0], unit), data_plt, label="CL_Lorentz")

    elif Mode == "S":
        if S_L - round(w_w / 2) * each_sp < min(data[:, 0]):
            S_L = min(data[:, 0]) + (round(w_w / 2)) * each_sp
        if S_H + round(w_w / 2) * each_sp > max(data[:, 0]):
            S_H = max(data[:, 0]) - (round(w_w / 2)) * each_sp

        SL_n = int(np.round((S_L - data[0][0]) / each_sp))
        SH_n = int(np.round((S_H - data[0][0]) / each_sp))
        L_n = SL_n - round(w_w / 2)
        H_n = SH_n + round(w_w / 2)
        fitted_data = np.zeros((data_n, (H_n - L_n) + 1))
        fitted_wavelength = np.zeros((H_n - L_n) + 1)

        for i in range(0, data_n):
            m = 0
            for j in range(0, len(data)):
                if (j >= L_n) and (j <= H_n):
                    fitted_data[i][m] = data[j][i + 1]
                    fitted_wavelength[m] = data[j][0]
                    m = m + 1

        wavelength_ans = fitted_wavelength[round(w_w / 2) - 1 : -round(w_w / 2)]
        L = wavelength_ans[0]
        H = wavelength_ans[-1]
        data_ans = np.zeros((N, len(wavelength_ans)))
        data_ans[0] = wavelength_ans

        for i in range(0, data_n):
            for j in range(0, len(wavelength_ans)):
                S_window = fitted_data[i, j : j + w_w]
                data_ans[i + 1][j] = fitted_data[
                    i, j + round(w_w / 2)
                ] - stats.scoreatpercentile(S_window, P_n)
            data_plt = data_ans[i + 1]
            plt.plot(change_unit(data_ans[0], unit), data_plt)
        plt.xlim(L, H)

    # 取得檔案名稱（不含副檔名）
    file_key = os.path.splitext(os.path.basename(file_path))[0]

    # 設定圖表標題和軸標籤
    plt.title(f"Voltage: {file_key}")
    if unit == "eV":
        plt.xlabel("Energy(eV)")
        plt.xlim(1240 / S_H, 1240 / S_L)
    elif unit == "cm-1":
        plt.xlim(L, H)
        plt.xlabel("Raman Shift (cm$^{-1}$)")
    else:
        plt.xlim(L, H)
        plt.xlabel("Wavelength(nm)")
    plt.ylabel("Intensity (a.u.)")

    # 儲存圖片
    plt.savefig(os.path.join(output_folder, f"{file_key}.png"))
    plt.close()

    # 如果需要儲存數據
    if Save == "Y":
        if unit == "eV":
            data_ans[0] = 1240 / data_ans[0]
        data_ans = data_ans.transpose()

        # 創建 DataFrame 並加入適當的列名
        columns = ["Wavelength/Energy"]
        columns.extend([f"Intensity_{i+1}" for i in range(data_n)])
        df = DataFrame(data_ans, columns=columns)

        # 儲存到 CSV
        filename = os.path.join(output_folder, f"{file_key}_processed.csv")
        df.to_csv(filename, index=False)

    return file_key


def main():
    ####################################################################################################
    #          設定區　　　　　#
    ####################################################################################################

    # 選擇模式 S or F or F+S or others = 查看光譜
    Mode = "S"
    Save = "Y"

    # 設定訊號波長
    S_L = 200
    S_H = 800

    # Function fitting 範圍 & 選擇function
    L = 665
    H = 860
    N_Mn = 1

    # SABARSI 設定 windowsize&百分位數
    w_w = 60
    P_n = 10

    # X座標單位設定 eV or nm or cm-1
    unit = "cm-1"

    # 指定資料夾路徑
    folder_path = r"C:\Users\wmssc\Documents\labthing\ExperimentData\七層小怪獸\20260821\result\P1\Raman"

    ####################################################################################################
    #          設定區結束　　　　　#
    ####################################################################################################

    # 建立結果資料夾
    output_folder = os.path.join(folder_path, "results")
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    # 獲取資料夾中所有的 CSV 檔案
    csv_files = [f for f in os.listdir(folder_path) if f.endswith(".csv")]

    # 處理每個檔案
    for csv_file in csv_files:
        file_path = os.path.join(folder_path, csv_file)
        file_key = process_file(
            file_path, output_folder, Mode, Save, S_L, S_H, L, H, N_Mn, w_w, P_n, unit
        )
        print(f"已完成處理 {file_key}")


if __name__ == "__main__":
    main()

# Import 需要的
import os
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as plc
import pandas as pd
import math
import cmath

# 讀需要fitting的data
All_refractive_index_dataframe = pd.read_excel(
    r"code use\All_refractive_index.xlsx", sheet_name="工作表2"
)
All_refractive_index = All_refractive_index_dataframe.to_numpy()  # 讀折射率
fitting_dataframe = pd.read_excel(
    r"C:\Users\wmssc\Documents\labthing\ExperimentData\七層小怪獸\250911\BhBN_result\DR.xlsx",
    sheet_name="DR",
)
fitting_panel = fitting_dataframe.to_numpy()  # 讀要fitting的data

# 設定能量/波長座標
nanometer = All_refractive_index[:, 0] * 1000  # nm
Energy = 1240 / nanometer  # nm
hBN_width = np.linspace(15, 13.4, 1)  # 改變hBN厚度fitting  這裡可調變因
hBN_width_bg = 0

Answer_contrast = np.zeros((len(hBN_width), len(nanometer)), dtype=complex)
Answer_ratio = np.zeros((len(hBN_width), len(nanometer)), dtype=complex)


# 計算反射係數和折射係數的function
def find_R_and_T(hBN_width, n, wavelength, D):
    r = np.zeros((len(n), len(n)), dtype=complex)
    t = np.zeros((len(n), len(n)), dtype=complex)
    for a in range(0, len(n)):
        for b in range(0, len(n)):
            r[a][b] = (n[a] - n[b]) / (n[a] + n[b])
            t[a][b] = (2 * n[a]) / (n[a] + n[b])
    effective_r = np.zeros((len(n) - 1), dtype=complex)
    effective_t = np.zeros((len(n) - 1), dtype=complex)
    effective_r[-1] = r[-2][-1]
    effective_t[-1] = t[-2][-1]

    k = 2 * math.pi / wavelength * n * 1

    for c in range(1, len(effective_r)):
        # print(cmath.exp(2j*k[len(n)-c-1]*D[len(n)-c-1]))#*effective_r[len(n)-c-1])
        # if c==(len(effective_r)-1):
        #    print(np.real(cmath.exp(2j*k[len(n)-c-1]*D[len(n)-c-1])*np.conj(cmath.exp(2j*k[len(n)-c-1]*D[len(n)-c-1]))))
        effective_r[len(n) - c - 2] = (
            r[len(n) - c - 2][len(n) - c - 1]
            + effective_r[len(n) - c - 1]
            * cmath.exp(2j * k[len(n) - c - 1] * D[len(n) - c - 1])
        ) / (
            1
            + r[len(n) - c - 2][len(n) - c - 1]
            * effective_r[len(n) - c - 1]
            * cmath.exp(2j * k[len(n) - c - 1] * D[len(n) - c - 1])
        )  ## from certain layer to last layer(Si)
        effective_t[len(n) - c - 2] = (
            t[len(n) - c - 2][len(n) - c - 1]
            * effective_t[len(n) - c - 1]
            * cmath.exp(1j * k[len(n) - c - 1] * D[len(n) - c - 1])
        ) / (
            1
            + r[len(n) - c - 2][len(n) - c - 1]
            * effective_r[len(n) - c - 1]
            * cmath.exp(2j * k[len(n) - c - 1] * D[len(n) - c - 1])
        )  ## from certain layer to last layer(Si)
    for d in range(0, len(effective_r) * 0 + 1):
        R = (effective_r[d]) * np.conj(effective_r[d])
        # T=effective_t[d]*np.conj(effective_t[d])*(n[-1]/n[d])#intensity conserved
    # print(np.real(R))
    return R


# 畫圖
def plot_contour_X_hBN_layer_Y_wavelength(
    Answer_contrast_real_transpose, hBN_width, nanometer
):
    grad = np.arange(
        Answer_contrast_real_transpose.min() - 0.05,
        Answer_contrast_real_transpose.max() + 0.05,
        0.05,
    )
    norm = plc.Normalize(
        vmin=np.min(Answer_contrast_real_transpose),
        vmax=np.max(Answer_contrast_real_transpose),
    )
    plt.contourf(
        hBN_width,
        nanometer,
        Answer_contrast_real_transpose,
        grad,
        cmap="turbo",
        norm=norm,
    )
    plt.colorbar(plt.cm.ScalarMappable(norm=norm, cmap="turbo"), label="Contrast")
    plt.ylim(475, 750)
    plt.xlabel("hBN thickness(nm)")
    plt.ylabel("wavelengh(nm)")


# 畫圖
def plot_contour_X_energy_Y_hBN_width(Energy, hBN_width, Answer_ratio_real):
    grad = np.arange(
        Answer_ratio_real.min() - 0.05, Answer_ratio_real.max() + 0.05, 0.1
    )
    norm = plc.Normalize(vmin=np.min(Answer_ratio_real), vmax=np.max(Answer_ratio_real))
    plt.contourf(Energy, hBN_width, Answer_ratio_real, grad, cmap="turbo", norm=norm)
    plt.colorbar(
        plt.cm.ScalarMappable(norm=norm, cmap="turbo"),
        label="Reflectivity Ratio (R$_{hBN}$/R$_{SiO2}$)",
    )
    plt.xlim(1.4, 2.6)
    plt.xlabel("Energy(eV)")
    plt.ylabel("hBN thickness(nm)")


# 還是畫圖
def plot_X_Energy_Y_Contrast(hBN_width, Energy, Answer_contrast_real_transpose):
    for X in range(0, len(hBN_width)):
        plt.plot(
            Energy,
            Answer_contrast_real_transpose[:, X],
            label=str(hBN_width[X]) + " nm",
        )
    plt.xlim(1.3, 3)
    plt.xlabel("Energy(eV)")
    plt.legend()
    # plt.ylim(-0.2,1)
    plt.ylabel("$\Delta$R/R")


# 把畫出來的東西 (實驗DR + fitting出的DR) 匯出成xlsx
def export_plot_data_to_excel(
    fitting_panel, hBN_width, Energy, Answer_contrast_real_transpose, output_path
):
    export_df = pd.DataFrame(
        {
            "Experiment_Energy(eV)": 1240 / fitting_panel[:, 0] - 0.03,
            "Experiment_DR": fitting_panel[:, 1] + 0.005,
        }
    )
    for X in range(len(hBN_width)):
        fit_df = pd.DataFrame(
            {
                f"Fit_{hBN_width[X]:.2f}nm_Energy(eV)": Energy,
                f"Fit_{hBN_width[X]:.2f}nm_DR": Answer_contrast_real_transpose[:, X],
            }
        )
        export_df = pd.concat([export_df, fit_df], axis=1)
    export_df.to_excel(output_path, index=False)


# 程式最一開始的地方
def main(nanometer, All_refractive_index):
    for Y in range(0, len(nanometer)):
        n_air = 1
        wavelength = All_refractive_index[Y][0] * 1000  # nm
        n_Si = All_refractive_index[Y][1] + All_refractive_index[Y][2] * 1j
        n_SiO2 = All_refractive_index[Y][3] + All_refractive_index[Y][4] * 1j
        n_hBN = All_refractive_index[Y][5] + All_refractive_index[Y][6] * 1j
        n_WSe2 = All_refractive_index[Y][7] + All_refractive_index[Y][8] * 1j
        n_WS2 = All_refractive_index[Y][9] + All_refractive_index[Y][10] * 1j
        n_SiN = All_refractive_index[Y][13] + All_refractive_index[Y][14] * 1j
        n_Au = All_refractive_index[Y][15] + All_refractive_index[Y][16] * 1j
        ##================================================================================
        # 設定DR 有無樣品的 排列構造 (由上至下)  這裡可調變因
        n = np.array((n_air, n_hBN, n_SiO2, n_Si), dtype=complex)
        n_bg = np.array((n_air, n_SiO2, n_Si), dtype=complex)
        ##================================================================================
        for X in range(0, len(hBN_width)):
            ##================================================================================
            # 設定DR 有無樣品的 排列構造的"厚度" (由上至下)  這裡可調變因
            D = np.array((air_width, hBN_width[X], SiO2_width, Si_width), dtype=complex)
            D_bg = np.array((air_width, SiO2_width, Si_width), dtype=complex)
            ##================================================================================
            reflection = find_R_and_T(hBN_width[X], n, wavelength, D)
            reflection_bg = find_R_and_T(hBN_width_bg, n_bg, wavelength, D_bg)
            # 算DR
            C = -(reflection_bg - reflection) * (1) / (reflection_bg)
            Reflect_Ratio = reflection / (reflection_bg)
            Answer_ratio[X][Y] = Reflect_Ratio
            Answer_ratio_real = np.real(Answer_ratio)
            Answer_contrast[X][Y] = C
            Answer_contrast_real = np.real(Answer_contrast)
            Answer_contrast_real_transpose = Answer_contrast_real.transpose()

    plt.clf()
    plt.plot(
        1240 / fitting_panel[:, 0] - 0.03, fitting_panel[:, 1] + 0.005
    )  # 畫實驗量測到的DR光譜

    # plot_contour_X_hBN_layer_Y_wavelength(Answer_contrast_real_transpose,hBN_width,nanometer)
    # plot_contour_X_energy_Y_hBN_width(Energy,hBN_width,Answer_ratio_real)
    plot_X_Energy_Y_Contrast(hBN_width, Energy, Answer_contrast_real_transpose)
    # plt.plot(Energy,Answer_ratio[0,:])
    # plt.plot(Energy,Answer_ratio[1,:])
    return Answer_contrast_real_transpose


# 厚度設定區    這裡可調變因
air_width = 1  # nm
Au_width = 100  # nm
SiN_width = 200  # nm
WSe2_width = 0.6  # nm
WS2_width = 0.6  # nm
Diamond_width = 40
SiO2_width = 320  # nm #290 good?
Si_width = 1  # nm

# 最後DATA OUTPUT (擬合出來的能量值和DR值)
Answer_contrast_real_transpose = main(nanometer, All_refractive_index)

# 把最後畫出的圖 (實驗DR + fitting出的DR) 匯出成xlsx
output_xlsx_path = os.path.join(
    os.path.dirname(
        r"C:\Users\wmssc\Documents\labthing\ExperimentData\七層小怪獸\250911\BhBN_result\DR.xlsx"
    ),
    "DR_fitting_plot_output.xlsx",
)
export_plot_data_to_excel(
    fitting_panel, hBN_width, Energy, Answer_contrast_real_transpose, output_xlsx_path
)

plt.show()

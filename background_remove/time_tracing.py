# %% [markdown]
# Import method

# %%
#import tkinter as tk
#from tkinter import filedialog
import useful_function as lab
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit as fit
from useful_function import Lorentzian
from useful_function import Gaussian
import os
import re

# %% [markdown]
# Parameter

# %%
## method 1 : write your address directly
data_address = r"#3 1hr_乙醇/926"
data_save_address = r"result"
save_data_name = "P2"  #檔名
##
lda_to_egy = True
data_name  = "405nm_100uW_1s-"
time_step = 1


##For SABARSI
window = 50
q = 30
## For spikes
y_upper = 6000

## For spectrum plot
ylim =6000   #座標軸
## for orginal data contour plot 

ymax =1500
## 設定要讀取的檔案編號，可以是單一數字或是陣列
#time = [5]    # 要讀取的檔案編號，例如: [1,2,3] 會讀取 405nm_100uW_1s-1, -2, -3
time = 'total'       #畫time tracing，讀取全部檔案
Type = 'csv'
Sa_paras = f'window: {window}\nq: {q}'






# %% [markdown]
# Read data

# %%
ini_data, file_list = lab.get_similar_file(data_address, data_name,time,Type)
num_of_data = len(ini_data)

# %%
## take the first data to get the length of data
first_key = list(ini_data.keys())[0]
first_data = ini_data.get(first_key)
data_length = len(first_data.iloc[:, 1])
## create data
x_data = np.array(first_data.iloc[:, 0])
y_data = np.zeros([data_length,num_of_data])
t_data = np.zeros(num_of_data)


for i,(keys, values) in enumerate(ini_data.items()):
    x = values.iloc[:,0]
    if not x.reset_index(drop=True).equals(first_data.iloc[:, 0]):
        raise ValueError(f"lambda data of frame-{keys} doesn't match the first spectrum")
    t_data[i] = keys*time_step
    y_data[:,i] = values.iloc[:,1].values


# %% [markdown]
# Change to energy

# %%
if lda_to_egy is True:
    x_data = lab.lda_to_egy(x_data)
else: 
    pass

# %% [markdown]
# before SABARSI

# %%contour plot
#plt.contourf(x_data,t_data,y_data.T,vmin=0, vmax=ymax,levels=100)
#plt.colorbar()
#plt.title(Sa_paras)

# %% [markdown]
# SABARSI and  
# Remove spikes with interpolation

# %%
## parameter

## end of parameter
window = window-(window%2)  ## don't change this 

y_data_Sa = np.zeros([data_length-window,num_of_data])
for i in range(num_of_data):
    x = x_data
    y = y_data[:,i]
    # SABARSI
    x_out,y_out = lab.sabarsi(x,y,window,q)
    #remove spikes with interpolation
    
    #扣爆點(1.6-3不扣)
    x_out2, y_out2  = lab.remove_spikes_with_interpolation(x=x_out,y = y_out ,ylim= y_upper,x_L = (2),x_H = (2.5))
    
    y_data_Sa[:,i] = y_out2
x_data_Sa = x_out2


# %% [markdown]
# Plot after SABARSI  
# 在ini_data中均勻地取出9張圖，畫出來

# %%
## parameter

raw = 3
last_key = list(ini_data.keys())[-1]
key_arr = np.linspace(first_key, last_key, 9, dtype=int)

for i in range(len(key_arr)//raw):
    I = i*raw
    fig, ax = plt.subplots(1,raw,figsize = (21,5))
    fig.suptitle(Sa_paras)
    for j in range(raw):
        ax[j].plot(x_data_Sa,y_data_Sa[:,key_arr[I + j]-1],label = f'{key_arr[I + j]}_Sa')
        ax[j].plot(x_data,y_data[:,key_arr[I + j]-1],label = f'{key_arr[I + j]}_orginal')
        ax[j].legend()
        ax[j].set_ylim(0,ylim)
        
        if I+j >= len(key_arr)-1:
            break


# %% [markdown]
# Contourf plot after SABARSI

# %%

#plt.figure()
#y_data_Sa = np.clip(y_data_Sa, None,1000)
#plt.contourf(x_data_Sa,t_data,y_data_Sa.T,levels=100)
#plt.title(Sa_paras)

## plt.xlim(2.5,3)

#plt.colorbar()
#print(np.max(y_data_Sa))



# %%  Fitting
'''Fitting'''

SN = 1e-9
'''parameter'''
## 有bug: N_Lorentzian設超過P0設的樹木

x_data_fit_num = 1340


N_Lorentzian = 0#設:peak
N_Gaussian = 1#設:peak
tot = N_Gaussian + N_Lorentzian
P0 =( 
      2.2,0.064,0,       
    #  1.8,0.064,0,
    #  2.4,0.0002,0,
    #  2.84761606,0.0003,0,
    #  2.8483,0.0002,0,
    #  2.8486,0.0002,0,
    #  2.8495,0.00025,0,
             0)
boundary_L = [  
                2.1,0.005,0,
            #    1.7,0.005,0,
            #    2.2,0.005,0,
            #    2.84761606,0.0003,0,
            #    2.84825,0.0002,0,
            #    2.8485,0.0002,0,
            #    2.849,0.00025,0,
             0]
boundary_U = [  
                2.3,0.1,np.inf,
            #    2.05,0.1,np.inf,
            #    2.5,0.1+SN,np.inf,
            #    2.8477,0.0003+SN,np.inf,
            #    2.84835,0.0002+SN,np.inf,
            #    2.849,0.0002+SN,np.inf,
            #    2.85,0.00025+SN,np.inf,
              np.inf] #設:上限,要錯開 ,## 先填L，再填G，center,FWHM(sigma),area，最後是y offset，np.inf是無限大
fitting_upper_bounds = 1000#爆掉的丟掉

'''end of parameter'''

# fit(lambda xdata,*PP: lab.N_peak(xdata,*PP,N_L=N_Lorentzian,N_G=N_Gaussian),x,y,p0=P0)
##
'''input'''
# x_data_cut = x_data_cut_bl
# y_data_cut = y_data_cut_or
x_data_cut = x_data_Sa
y_data_cut = y_data_Sa
num_of_data = len(t_data)
''' end of input'''
##
x_data_fit = np.linspace(min(x_data_cut),max(x_data_cut),x_data_fit_num)
y_data_fit = np.zeros([x_data_fit_num,num_of_data])
y_data_peak = np.zeros([x_data_fit_num,num_of_data*(N_Lorentzian + N_Gaussian)])
popt_data = np.zeros([3*(N_Gaussian+N_Lorentzian)+1,num_of_data])       # 4:number of parameter for Lorentzian
r_squared_data = np.zeros([1,num_of_data])
if x_data_fit_num == len(x_data_cut):
    x_data_fit = x_data_cut


for i in range(num_of_data):
    ## origin
    indices = np.where(y_data_cut[:,i] < fitting_upper_bounds)[0]  # 獲取小於 0.6 的索引
    popt,pcov = fit(lambda xdata,*PP: lab.N_peak(xdata,*PP,N_L=N_Lorentzian,N_G=N_Gaussian)
                    ,x_data_cut[indices],y_data_cut[indices,i],maxfev = 10000000 
                    ,p0=P0,bounds= (boundary_L,boundary_U))
    # y_fit = Lorentzian(x_data_cut,*popt)
    
    y_fit_or = lab.N_peak(x_data_cut,*popt,N_L= N_Lorentzian,N_G = N_Gaussian)
    y_fit = lab.N_peak(x_data_fit,*popt,N_L= N_Lorentzian,N_G = N_Gaussian)
    for j in range(N_Lorentzian):
        index = j*3
        y_data_peak[:,i*tot+j] = Lorentzian(x_data_fit,popt[index],popt[index+1],popt[index+2],popt[-1])
    for k in range(N_Lorentzian,tot):
        index = k*3
        y_data_peak[:,i*tot+k] = Gaussian(x_data_fit,popt[index],popt[index+1],popt[index+2],popt[-1])

    R_squared = lab.get_R_squared(y_data = y_data_cut[:,i], y_fit = y_fit_or)
    y_data_fit[:,i] = y_fit
    popt_data[:,i] = popt
    r_squared_data[0][i] = R_squared
    

# popt_data_index_name = ['Center_L','FWHM_L','Area_L','Center_G1','sigma_G1','area_G1','Center_G2','sigma_G2','area_G2','y_offset']
popt_data_index_name = [
    f"{param}_L{i+1}" for i in range(N_Lorentzian) for param in ["Center", "FWHM", "Area"]
    ]+[
    f"{param}_G{i+1}" for i in range(N_Gaussian) for param in ["Center", "FWHM", "Area"]
] + ["y_offset"]
# popt_data_index_name = ['Center','FWHM','Area','y_offset']
popt_data_pd = pd.DataFrame(popt_data.T, index=t_data, columns=popt_data_index_name)







'''find certain fitting parameter'''
print(popt_data_pd)
value = popt_data_pd.loc[1, 'FWHM_G1']
print(value)



# %%
plt.figure()
plt.plot(t_data,popt_data[2]) # 2 / 5/ 8.....
# plt.xlim(200,250)

## %%
plt.figure()
raw = 3
last_key = list(ini_data.keys())[-1]
key_arr = np.linspace(first_key, last_key, 30, dtype=int)

for i in range(len(key_arr)//raw):
    I = i*raw
    fig, ax = plt.subplots(1,raw,figsize = (21,5))

    fig.suptitle(Sa_paras)
    for j in range(raw):
        ax[j].plot(x_data_Sa,y_data_Sa[:,key_arr[I + j]-1],label = f'{key_arr[I + j]}_Sa')
        ax[j].plot(x_data_fit,y_data_fit[:,key_arr[I + j]-1],label = f'{key_arr[I + j]}_fit')
        ax[j].legend()
        ax[j].set_ylim(0,ylim) 
 #       ax[j].set_xlim(2,2.2)
        if I+j >= len(key_arr)-1:
            break
  


# %% [markdown]
# Create the orgin data

# %%
if lda_to_egy is True:
    columns = ['Energy']+list(t_data)
else:
    columns = ['Wavewavelength']+list(t_data)




data_orgin = lab.combine_x_and_y(x_data,y_data)
data_Sa_orgin = lab.combine_x_and_y(x_data_Sa,y_data_Sa)
data_orgin_pd = pd.DataFrame(data_orgin,columns = columns)
data_Sa_orgin_pd = pd.DataFrame(data_Sa_orgin,columns = columns)

# %% [markdown]
# Save data

# %%
# data_orgin_pd.to_csv(f'{data_save_address}\\Orginal_data_{save_data_name}.csv',sep = ',',index = False,header = True)
# data_Sa_orgin_pd.to_csv(f'{data_save_address}\\SABARSI_data_{save_data_name}.csv',sep = ',',index = False,header = True)
# popt_data_pd.to_csv(f'{data_save_address}\\popt_data_{save_data_name}.txt', sep=',', index=True)

# Save data
# 為每個序號分別儲存資料
for i, file_info in enumerate(file_list):
    # 取得單一時間點的資料
    single_data_original = pd.DataFrame({
        'Energy' if lda_to_egy else 'Wavelength': x_data,
        f'Intensity': y_data[:, i]
    })
    single_data_Sa = pd.DataFrame({
        'Energy' if lda_to_egy else 'Wavelength': x_data_Sa,
        f'Intensity': y_data_Sa[:, i]
    })
    
    # 使用檔案資訊中的主編號和子編號
    main_number = file_info['main_num']
    sub_number = file_info['sub_num']
    
    # 組合新的檔名
    file_suffix = f"{save_data_name}-{main_number}.{sub_number}"
    
    # 設定完整的儲存路徑
    original_save_path = os.path.join(data_save_address, f'Original_data_{file_suffix}.csv')
    sabarsi_save_path = os.path.join(data_save_address, f'SABARSI_data_{file_suffix}.csv')
    popt_save_path = os.path.join(data_save_address, f'popt_data_{file_suffix}.txt')
    
    # 儲存原始數據和 SABARSI 處理後的數據
    single_data_original.to_csv(original_save_path, index=False)
    single_data_Sa.to_csv(sabarsi_save_path, index=False)
    
    # 儲存擬合參數
    with open(popt_save_path, 'w', encoding='utf-8') as f:
        # 寫入時間戳記作為註解
        if isinstance(file_info, dict) and 'timestamp' in file_info:
            f.write(f"# Timestamp: {file_info['timestamp']}\n")
            
        # 寫入參數標題
        header = ["Energy(eV)" if lda_to_egy else "Wavelength(nm)"]
        header.extend([f"{col}" for col in popt_data_pd.columns])
        f.write("\t".join(header) + "\n")
        
        # 寫入參數值
        param_values = popt_data[:, i]
        f.write("\t".join(map(str, param_values)) + "\n")

# 另外保存一個完整的 fitting 參數檔案
all_popt_save_path = os.path.join(data_save_address, f'popt_data_{save_data_name}_all.txt')
popt_data_pd.to_csv(all_popt_save_path, sep='\t', index=True)




import numpy as np
import scipy as sp
import pandas as pd
from scipy.signal import savgol_filter
import csv
from scipy import stats
import glob
import os 
import re

def Lorentzian(x,center,FWHM,area,y_offset = 0):
    return area/np.pi*((FWHM/2)/((x-center)**2+(FWHM/2)**2))+y_offset
def Gaussian(x,center,FWHM,area,y_offset = 0):
    sigma = FWHM/(2*np.sqrt(2*np.log(2)))
    return area/(np.sqrt(2*np.pi*sigma**2))*np.exp(-1*(x-center)**2/(2*sigma**2))+y_offset
def Lorentzian2(x,center,FWHM,area):
    return area/np.pi*((FWHM/2)/((x-center)**2+(FWHM/2)**2))
def Gaussian2(x,center,FWHM,area):
    sigma = FWHM/(2*np.sqrt(2*np.log(2)))
    return area/(np.sqrt(2*np.pi*sigma**2))*np.exp(-1*(x-center)**2/(2*sigma**2))
def LplusG(x,center1,FWHM1,area1,center2,sigma2,area2,y_offset):
    return Lorentzian2(x,center1,FWHM1,area1)+Gaussian2(x,center2,sigma2,area2)+y_offset
def N_peak(x,*params,N_L,N_G):
    index = 0
    result = np.zeros_like(x)
    # 計算指定數目的 Lorentzian2 函數並累加
    for _ in range(N_L):
        center = params[index]
        FWHM = params[index + 1]
        area = params[index + 2]
        result += Lorentzian2(x, center, FWHM, area)
        index += 3  # 每組 Lorentzian2 參數佔用三個位置

    # 計算指定數目的 Gaussian2 函數並累加
    for _ in range(N_G):
        center = params[index]
        sigma = params[index + 1]
        area = params[index + 2]
        result += Gaussian2(x, center, sigma, area)
        index += 3  # 每組 Gaussian2 參數佔用三個位置
    result += params[-1]   # y offset
    return result

def Malus(x,I,phi,offset):
    return I*(np.cos(x-phi))**2+offset
def get_R_squared(y_data,y_fit):
    ymean = np.mean(y_data)
    sst = np.sum((y_data - ymean) ** 2)
    ssr = np.sum((y_data - y_fit) ** 2)
    r_squared = 1 - (ssr / sst)
    return r_squared
def save_csv_data(data,address,filename):
    with open(f'{address}\\{filename}.csv','w',newline='') as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(data)
        
"""function for dealing with spikes"""
def remove_spikes_with_ylim(x,y,ylim):
    """remove the(x,y) for spikes, used to fitting"""
    indices = np.where(y < ylim)[0]
    return x[indices],y[indices]
def find_spikes_with_ylim(y,y_lim):
    """change y value to np.nan if the value is larger than the ylim"""
    y_out =np.where(y>y_lim,np.nan,y)
    return y_out
def interpolate_nans(x, y):
    """ remove NaN by interpolation """
    nan_mask = np.isnan(y)  # find the position of np.nan
    if np.any(nan_mask):  # interpolate if there is np.nan
        y[nan_mask] = np.interp(x[nan_mask], x[~nan_mask], y[~nan_mask])
    return y
def remove_spikes_with_interpolation(x,y,ylim,x_L=False,x_H =False):
    '''
    ## parameter example
    x, y = numpy array
    x_L = (410) or (410,) or(410,500,600) or  False
    x_H = (420) or (420,) or(420,550,670) or  False
    
    '''
    # interger can not be for i in(interger):
    if isinstance(x_L ,(int,float)) or isinstance(x_L ,(int,float)):
        x_L = (x_L,)
        x_H = (x_H,)
    # check the x data is raising or not
    if x[0]<x[1]:
        raising =True
    else:
        raising = False
    condition = np.array([False] * len(x))
    if x_L == False or x_H == False:
        x_1 = x[condition]
        y_1 = y[condition]
    else:
        for low,high in zip(x_L,x_H):
            condition |= (x>low) & (x<high)  ## similar to +=, | means or 
        x_1 = x[condition]
        y_1 = y[condition]
    condition = ~condition               ## ~ means inverter
    x_2 = x[condition]
    y_2 = y[condition]
    y_2 = find_spikes_with_ylim(y_2,ylim)
    y_2 = interpolate_nans(x_2,y_2)
    x_out = np.concatenate((x_1,x_2))
    y_out = np.concatenate((y_1,y_2))
    sorted_indices = np.argsort(x_out) if raising else np.argsort(x_out)[::-1]
    x_out = x_out[sorted_indices]
    y_out = y_out[sorted_indices]
    
    
    return x_out,y_out

def get_similar_file(data_address, first_name, angle, Type):
    '''
    讀取特定格式的檔案，支持以下格式：
    - 405nm_100uW_1s-1.1
    - 405nm_100uW_1s-1.2
    - 405nm_100uW_1s-2 (單個時間戳記)
    - 405nm_100uW_1s-7 (多個時間戳記，會變成7.1, 7.2, 7.3)
    
    Returns:
    - file_dict: 檔案內容的字典，key為序號
    - processed_files: 包含檔案路徑和子編號的字典列表
    '''
    
    def get_timestamp(filename):
        # 匹配格式：HH_MM_SS
        time_match = re.search(r'(\d{2})_(\d{2})_(\d{2})', filename)
        if time_match:
            hh = int(time_match.group(1))
            mm = int(time_match.group(2))
            ss = int(time_match.group(3))
            # 轉換為秒數，方便排序
            return hh * 3600 + mm * 60 + ss
        return 0

    # 收集所有符合條件的檔案
    files_by_main = {}
    search_pattern = os.path.join(data_address, f"*.{Type}")
    for file in glob.glob(search_pattern):
        basename = os.path.basename(file)
        if not basename.startswith(first_name):
            continue

        # 提取主編號和子編號
        match = re.search(rf'{first_name}(\d+)(?:[.-](\d+))?', basename)
        if not match:
            continue

        main_num = int(match.group(1))
        sub_num = int(match.group(2)) if match.group(2) else None
        timestamp = get_timestamp(basename)

        if main_num not in files_by_main:
            files_by_main[main_num] = []

        files_by_main[main_num].append({
            'path': file,
            'basename': basename,
            'main_num': main_num,
            'sub_num': sub_num,
            'timestamp': timestamp
        })

    if not files_by_main:
        print(f"No such file as {first_name}*.{Type}\nReturn None")
        return None, []

    # 處理每個主編號的檔案
    file_dict = {}
    processed_files = []
    current_index = 1

    for main_num in sorted(files_by_main.keys()):
        files = files_by_main[main_num]
        
        # 首先檢查這個主編號下是否已有檔案具有子編號
        has_sub_numbers = any(f['sub_num'] is not None for f in files)
        
        if has_sub_numbers:
            # 如果有子編號，保持原有的子編號
            files.sort(key=lambda x: (x['sub_num'] or float('inf'), x['timestamp']))
        else:
            # 如果沒有子編號，根據時間戳記排序並分配新的子編號
            files.sort(key=lambda x: x['timestamp'])
            # 更新子編號
            for i, file in enumerate(files, 1):
                file['sub_num'] = i
        
        # 處理並保存檔案
        for file in files:
            content = pd.read_csv(file['path'], header=None)
            file_dict[current_index] = content
            processed_files.append(file['path'])
            print(f"處理檔案: {file['basename']} -> 主編號 {main_num} 子編號 {file['sub_num']}")
            current_index += 1

    # 將檔案資訊轉換為所需格式
    file_info_list = []
    for file_path in processed_files:
        basename = os.path.basename(file_path)
        # 尋找對應的主編號和子編號
        for main_num, files in files_by_main.items():
            for file in files:
                if file['path'] == file_path:
                    file_info_list.append({
                        'path': file_path,
                        'main_num': main_num,
                        'sub_num': file['sub_num']
                    })
                    break
    
    return file_dict, file_info_list

def lda_to_egy(lda_data):
    h = sp.constants.Planck
    c = sp.constants.c
    e = sp.constants.e
    egy_data = (h*c)/(lda_data*1e-9*e)
    return egy_data
    
        
def cut_ldadata(lda_data,lda1_input,lda2_input):
    ldai_input = min(lda1_input,lda2_input)
    ldaf_input = max(lda1_input,lda2_input)
    argldai = np.argmin(abs(lda_data-ldai_input))
    argldaf = np.argmin(abs(lda_data-ldaf_input))
    if argldaf == argldai:
        raise ValueError('The range is too narrow to contain more two data point')
    try:
        arg_cut_lda_data = range(argldai,argldaf+1)
        cut_lda_data = lda_data[arg_cut_lda_data]
    except:
        arg_cut_lda_data = range(argldai,argldaf)
        cut_lda_data = lda_data[arg_cut_lda_data]
    return arg_cut_lda_data,cut_lda_data       
def cut_egydata(egy_data,egy1_input,egy2_input):
    egyi_input = max(egy1_input,egy2_input)
    egyf_input = min(egy1_input,egy2_input)
    argegyi = np.argmin(abs(egy_data-egyi_input))
    argegyf = np.argmin(abs(egy_data-egyf_input))
    if argegyf == argegyi:
        raise ValueError('The range is too narrow to contain more two data point')
    try:
        arg_cut_egy_data = range(argegyi,argegyf+1)
        cut_egy_data = egy_data[arg_cut_egy_data]
    except:
        arg_cut_egy_data = range(argegyi,argegyf)
        cut_egy_data = egy_data[arg_cut_egy_data]
    return arg_cut_egy_data,cut_egy_data

def cut_spectrum_x_data(spec_data,input1,input2):
    if input1 > 35 :
        arg_cut_spectrum_x_data, cut_spectrum_x_data = cut_ldadata(lda_data = spec_data, lda1_input=input1,lda2_input=input2)
    else:
        arg_cut_spectrum_x_data, cut_spectrum_x_data = cut_egydata(egy_data = spec_data, egy1_input=input1,egy2_input=input2)
    return arg_cut_spectrum_x_data, cut_spectrum_x_data


def sabarsi(x,y,window:int,q:int):
    window = window-(window%2)
    window_h, res = divmod(window,2)
    x_data_len = len(x)-window
    output = np.zeros(x_data_len)   
    x_out = np.zeros(x_data_len)
    j = 0 
    for i in range(window_h,len(x)-window_h):
        
        start = i-window_h
        end = i+window_h
        win_data = y[start:end+1]
        output[j] = y[i]-stats.scoreatpercentile(win_data,q) 
        x_out[j] = x[i]
        j +=1 
    return x_out,output
def combine_x_and_y(x,y):
    x_2D = x[np.newaxis,:].T
    output = np.concatenate((x_2D,y), axis = 1) 
    return output

class get_baseline:
    def __init__(self,x_data,y_data):
        self.x_data = x_data
        self.y_data = y_data    
        self.baseline_x = None
        self.baseline_y = None
        self.blx_data = x_data
        self.bly_data = None
        self.y_smooth = None
## get means find baseline points
    def get_sec_deri(self,window_size,polyorder,threshold):
        ## smooth the data
        y_smooth = savgol_filter(self.y_data,window_size, polyorder)
        ## take the 2nd derivative
        y_sec_deri = savgol_filter(y_smooth, window_size, polyorder, deriv=2)
        ## find the baseline function
        baseline_mask = np.abs( y_sec_deri) < threshold
        baseline_x = self.x_data[baseline_mask]  ## baseline ref point
        baseline_y = self.y_data[baseline_mask]  ## baseline ref point
        baseline_x = baseline_x.flatten()
        baseline_y = baseline_y.flatten()
        self.baseline_x = baseline_x
        self.baseline_y = baseline_y
        self.y_smooth = y_smooth
        
        
        
    def fit_bl_with_power(self,bl_order):
        bl_poly = np.polyfit(self.baseline_x, self.baseline_y, bl_order)
        bl_y = np.polyval(bl_poly, self.x_data)  ## make the baseline match x size
        self.bly_data = bl_y
    
        


        
def read_spectrum_data(filename):
   read_data_P = pd.read_csv(f'{filename}',header = None)
   read_data = np.array(read_data_P)
   x_data = read_data[:,0]
   y_data = read_data[:,1]
   x_data = x_data.flatten()
   y_data = y_data.flatten()    
   return    x_data,y_data
        
class LdaFile:
## initial condition, total 1 variable
    def __init__(self,ldafile):
        self.ldafile = ldafile
        
## read  mean just read, it's row data
    def read_ldadata(self):
        lda_data_P = pd.read_csv(f'{self.ldafile}',header = None)
        lda_data = np.array(lda_data_P)
        lda_data = lda_data.T
        lda_data = lda_data.flatten()
        return(lda_data)
    
    def read_egydata(self):
        lda_data_P = pd.read_csv(f'{self.ldafile}',header = None)
        lda_data = np.array(lda_data_P) 
        lda_data = lda_data.T
        lda_data = lda_data.flatten()
        egy_data = lda_to_egy(lda_data)
        return egy_data           
## get mean we do some data processing  
    def get_cut_ldadata(self,lda1_input,lda2_input):
        lda_data = self.read_ldadata()
        # ldai_input = min(lda1_input,lda2_input)
        # ldaf_input = max(lda1_input,lda2_input)
        # argldai = np.argmin(abs(lda_data-ldai_input))
        # argldaf = np.argmin(abs(lda_data-ldaf_input))
        # if argldaf == argldai:
        #     raise ValueError('The range is too narrow to contain more two data point')
        # try:
        #     arg_cut_lda_data = range(argldai,argldaf+1)
        #     cut_lda_data = lda_data[arg_cut_lda_data]
        # except:
        #     arg_cut_lda_data = range(argldai,argldaf)
        #     cut_lda_data = lda_data[arg_cut_lda_data]
        arg_cut_lda_data,cut_lda_data = cut_ldadata(lda_data,lda1_input,lda2_input)
        return arg_cut_lda_data,cut_lda_data
    
    def get_cut_egydata(self,egy1_input,egy2_input):
        egy_data = self.read_egydata()
        # egyi_input = max(egy1_input,egy2_input)
        # egyf_input = min(egy1_input,egy2_input)
        # argegyi = np.argmin(abs(egy_data-egyi_input))
        # argegyf = np.argmin(abs(egy_data-egyf_input))
        # if argegyf == argegyi:
        #     raise ValueError('The range is too narrow to contain more two data point')
        # try:
        #     arg_cut_egy_data = range(argegyi,argegyf+1)
        #     cut_egy_data = egy_data[arg_cut_egy_data]
        # except:
        #     arg_cut_egy_data = range(argegyi,argegyf)
        #     cut_egy_data = egy_data[arg_cut_egy_data]
        arg_cut_egy_data,cut_egy_data = cut_egydata(egy_data,egy1_input,egy2_input)
        return arg_cut_egy_data,cut_egy_data
    def get_cut_spectrum_x_data(self,input1,input2):
        if input1 > 35 :
            arg_cut_spectrum_x_data, cut_spectrum_x_data = self.get_cut_ldadata(lda1_input=input1,lda2_input=input2)
        else:
            arg_cut_spectrum_x_data, cut_spectrum_x_data =self.get_cut_egydata(egy1_input=input1,egy2_input=input2)
        return arg_cut_spectrum_x_data, cut_spectrum_x_data   
    
class PolarizationData:
## initial condition for PolarizationData, total 1 variable
    def __init__(self, filename):
        self.filename = filename
        self.pln_num = None
        self.x_size = None
        self.pln_data = None
        self.theta_data = None
    """ 'get' means  return data, don't change the data in this class,
            if you want to change the data in this class, please use 'update_data'
        'change' means it change the data in this class, you dont need to use 'update_data'
        'read' means it not only return data, but also change the data in this class
    """
    
    def read_polarization_data(self):
        ini_data_P = pd.read_csv(f'{self.filename}',header = None,sep=',')
        ini_data = np.array(ini_data_P)
        ini_data = ini_data.T
        theta_data  = ini_data[0,:]
        theta_data = theta_data.T
        theta_data = theta_data.flatten()
        pln_data = ini_data[1:,:]
        x_size , pln_num = np.shape(pln_data)
        self.pln_num = pln_num
        self.x_size = x_size
        self.pln_data = pln_data
        self.theta_data = theta_data

        return self.theta_data.copy(),self.pln_data.copy() 
    
    def change_similar_file(self,switch_data_address, first_name,angle,Type):
        angle_file = get_similar_file(switch_data_address, first_name,angle,Type)
        if angle_file != None:
            for angle_i,dict_data in angle_file.items():
                angle_index = np.where(self.theta_data == angle_i/2)[0]
                angle_index = angle_index[0]
                self.pln_data[:,angle_index] = dict_data.iloc[:,1].values

        else:
            print('No change for angle file')
    
    def get_sub_bl_data(self,x_data,window_size,polyorder,threshold,bl_order):
        pln_data_smooth = np.zeros([self.x_size , self.pln_num])
        pln_data_bl = np.zeros([self.x_size , self.pln_num])
        pln_data_subbl = np.zeros([self.x_size , self.pln_num])
        pln_data_bl_with_shift = np.zeros([self.x_size , self.pln_num])
        # theta_data,pln_data = self.read_polarization_data()
        for i in range(self.pln_num):
            x = x_data
            y = self.pln_data[:,i]
            bl_data = get_baseline(x,y)
            bl_data.get_sec_deri(window_size = window_size,polyorder = polyorder,threshold = threshold)

            bl_data.fit_bl_with_power(bl_order = bl_order)
     

            y_subbl = y - bl_data.bly_data
            if min(y_subbl) < 0:
                bl_y_with_shift  = bl_data.bly_data+ min(y_subbl) 
                y_subbl = y - bl_y_with_shift
            
            
            pln_data_bl_with_shift[:,i] = bl_y_with_shift     
            pln_data_bl[:,i] = bl_data.bly_data
            pln_data_smooth[:,i] = bl_data.y_smooth
            pln_data_subbl[:,i] = y_subbl
        return pln_data_smooth, pln_data_bl, pln_data_bl_with_shift, pln_data_subbl 
    def get_polar_plot_data(self,argx_data):
        theta_data , pln_data = self.read_polarization_data()
        pln_data_cut= pln_data[argx_data,:]
        summ = np.sum(pln_data_cut,axis = 0)
        return summ
    def update_data(self,new_theta_data,new_pln_data):
        ## 還沒測試過
        new_theta_data_copy = new_theta_data.copy()
        new_pln_data_copy = new_pln_data.copy()
        x_size , pln_num = np.shape(new_pln_data_copy)
        if pln_num != len(new_theta_data_copy):
            print('Please check the size for pln_data and theta_data')
            return
        else:
            self.pln_data = new_pln_data_copy
            self.theta_data = new_theta_data_copy
            self.pln_num = pln_num
            self.x_size = x_size

        

        
        
    
            

class SpectrumData:
    def __init__(self, filename):
        self.filename = filename
    def read_spectrum_data_1(self):
        ini_data_P = pd.read_csv(f'{self.filename}',header = None,sep=',')
        ini_data = np.array(ini_data_P)
        lda_data = ini_data[:,0]
        spec_data = ini_data[:,1]
        return lda_data,spec_data
    
class PolarizationData2(LdaFile):
    def __init__(self, ldafile,filename):
        super().__init__(ldafile)
        self.filename = filename
class MappingData(LdaFile):
    '''
    the data would become [total point, 1340]
    the order of the data is the same as the order when mapping
    ie
    [3 ,2 ,1 ,0
     7 ,6 ,5 ,4
     11,10,9 ,8  ]
    '''
    def __init__(self, filename,ldafile,
                 x_size,y_size,
                 x_step,y_step):
        self.filename = filename
        super().__init__(ldafile)
        self.x_size = x_size
        self.y_size = y_size
        self.x_step = x_step
        self.y_step = y_step
        
        
## read  mean just read, it's row data
    
    
    ## read spectrum data
    
    
    ## read position data
    def read_x_data(self):
        return np.arange(self.x_size*self.x_step,0,self.x_step*-1)
    
    def read_y_data(self):
        return np.arange(self.y_size*self.y_step,0,self.y_step*-1)
    
    ## read mapping data
    def read_mapping_data_1(self):
        
        map_data_P = pd.read_csv(f'{self.filename}', delimiter=',',header = None)# 可指定讀取欄跟列
        map_data = np.array(map_data_P)
        map_data = map_data.T
        y_size, x_size = np.shape(map_data)
        if y_size==1340 or x_size == 1340:
            raise TypeError('You input the origin data, not contour data,please check your input file')

        return map_data
    
    
    def read_mapping_data_2(self):
        map_data_P = pd.read_csv(f'{self.filename}', delimiter = ',',header = None)  # 可指定讀取欄跟列
        map_data_t = np.array(map_data_P)
        y_size, x_size = np.shape(map_data_t)
        map_data_t = map_data_t.T
        self.num = y_size
        if x_size != 1340:
            raise TypeError('You may input the contour data, not origin data, please check your input file')
        return map_data_t
## get mean we do some data processing   
        
    def get_mapping_data_2(self,x_input1,x_input2):
        map_data = self.read_mapping_data_2()
        x,map_data = self.get_cut_spectrum_data(map_data,x_input1,x_input2)
        map_data = np.sum(map_data, axis = 0)
        # map_data = map_data.reshape((self.y_size,self.x_size))
        map_data = self.get_contour_data(map_data)
        return map_data
    def get_contour_data(self,data):
        '''
        convert 1D array into 2D contour
        like area after fitting
        or sum of certain energy range
        '''
        data = data.T
        return data.reshape((self.y_size,self.x_size))
    def get_cut_spectrum_data(self,map_data,x1,x2):
        argx,x = self.get_cut_spectrum_x_data(x1,x2)
        data_cut = map_data[argx,:]
        return x,data_cut


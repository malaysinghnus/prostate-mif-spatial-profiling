from inspect import currentframe, getframeinfo
import os

import pandas as pd


import numpy as np
import time
import datetime
import sys

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe
import seaborn as sns

import time
from datetime import datetime

from plot_utils_functions import filter_rows_by_values, print_column_names

def get_new_column_name (name):
    new_name = name.replace("Tissue_Pixel_Count_","")
    return new_name

def get_plot_details(path):

    ylabel_string='Y Label'
    title_string='Title String'

    if 'PD1' in path:
        kit_name = 'PD-1'

    if 'PDL1' in path:
        kit_name = 'PDL-1'

    if 'Tact' in path:
        kit_name = 'T-act'

    basename = os.path.basename(path)
    slide_ID=basename.rpartition('_S')[0]
    slide_ID = slide_ID.replace('_',' ')

    if 'plot.csv' in path:
        plot_type = 'Threshold Curve'

    if 'diff.csv' in path:
        plot_type = 'Threshold Curve: First Derivative'

    if 'diff2.csv' in path:
        plot_type = 'Threshold Curve: Second Derivative'




    title_string = slide_ID+' Original: '+ kit_name+ ' Kit, '+ plot_type

    if 'qupath' in path:
        title_string = slide_ID+' TopHat and Blur: '+ kit_name+ ' Kit, '+ plot_type


    ylabel_string = 'Tissue Area (#pixels): '+ plot_type

 
    return ylabel_string,title_string

def plot_image_curve(path,path_save):

    start = datetime.now()

    # load data into a dataframe
    df = pd.read_csv(path)

    df.rename({'Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)


    if 'plot.csv' in path:

        if 'PD1' in path:
            df.rename({'Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"Tissue_Pixel_Count_CD45RO": "CD45RO","Tissue_Pixel_Count_PD-1": "PD-1","Tissue_Pixel_Count_CD3": "CD3","Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)

        if 'PDL1' in path:
            df.rename({'Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"Tissue_Pixel_Count_CD8": "CD8","Tissue_Pixel_Count_CD68": "CD68","Tissue_Pixel_Count_PD-L1": "PD-L1","Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)

        if 'Tact' in path:
            df.rename({'Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"Tissue_Pixel_Count_Ki67": "Ki67","Tissue_Pixel_Count_Granzyme_B": "Granzyme B","Tissue_Pixel_Count_CD3": "CD3","Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)



    if 'diff.csv' in path:
        if 'PD1' in path:
            df.rename({'d_Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"d_Tissue_Pixel_Count_CD45RO": "CD45RO","d_Tissue_Pixel_Count_PD-1": "PD-1","d_Tissue_Pixel_Count_CD3": "CD3","d_Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)

        if 'PDL1' in path:
            df.rename({'d_Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"d_Tissue_Pixel_Count_CD8": "CD8","d_Tissue_Pixel_Count_CD68": "CD68","d_Tissue_Pixel_Count_PD-L1": "PD-L1","d_Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)

        if 'Tact' in path:
            df.rename({'d_Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"d_Tissue_Pixel_Count_Ki67": "Ki67","d_Tissue_Pixel_Count_Granzyme_B": "Granzyme B","d_Tissue_Pixel_Count_CD3": "CD3","d_Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)

        

    if 'diff2.csv' in path:
        if 'PD1' in path:
            df.rename({'d2_Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"d2_Tissue_Pixel_Count_CD45RO": "CD45RO","d2_Tissue_Pixel_Count_PD-1": "PD-1","d2_Tissue_Pixel_Count_CD3": "CD3","d2_Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)

        if 'PDL1' in path:
            df.rename({'d2_Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"d2_Tissue_Pixel_Count_CD8": "CD8","d2_Tissue_Pixel_Count_CD68": "CD68","d2_Tissue_Pixel_Count_PD-L1": "PD-L1","d2_Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)

        if 'Tact' in path:
            df.rename({'d2_Tissue_Pixel_Count_DAPI':'DAPI'}, axis=1, inplace=True)
            df.rename({"d2_Tissue_Pixel_Count_Ki67": "Ki67","d2_Tissue_Pixel_Count_Granzyme_B": "Granzyme B","d2_Tissue_Pixel_Count_CD3": "CD3","d2_Tissue_Pixel_Count_panCK-SOX10": "panCK/SoX10"}, axis=1, inplace=True)


    ylabel_string,title_string= get_plot_details(path)


    # print("df top 5 rows\n",df.head())
    # print("df bottom 5 rows\n",df.tail())
    # print("df shape\n",df.shape)

    # print_column_names(df,path)
    # print('-----')

    print('Saving to:',path_save)


     # convert to long (tidy) form
    result_melted = df.melt('Threshold', var_name='Channel', value_name='vals')

    # print_column_names(result_melted,'Melted data')
    # print('-----')

    # print("result_melted top 5 rows\n",result_melted.head())
    # print("result_melted bottom 5 rows\n",result_melted.tail())
    # print("result_melted shape\n",result_melted.shape)


    colors = ["blue", "green","yellow","red","cyan"]

    fig, axes = plt.subplots()
    # sns.set_palette(sns.color_palette(colors))
    sns.set_palette(sns.color_palette("colorblind"))

    if 'plot.csv' in path:
        axes.set(yscale="log")

    # plot_sns= sns.pointplot(x="Threshold", y="vals", hue='Channel', hue_order=['PD1','Tact'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)
    plot_sns= sns.pointplot(x="Threshold", y="vals", hue='Channel',  markers=['o','^','*','s','p'],scale=0.7,data=result_melted)
    # plot_sns= sns.lineplot(x="Threshold", y="vals", hue='Channel',  markers=['o','^','*','s','p'],data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())

    axes.set_title(title_string,wrap=True, fontsize=18)
    axes.yaxis.grid(True)
    axes.xaxis.grid(True)
    axes.set_xlabel('Pixel Intensity', fontsize=14,wrap=True)
    axes.set_ylabel(ylabel_string, fontsize=14,wrap=True)

    y_max = max(result_melted['vals'])
    y_min = min(result_melted['vals'])

    
    plt.xlim([0, 260])
    plt.savefig(path_save,dpi=300)

    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plt.xlim([0, 50])

    # if 'diff2.csv' in path or 'diff.csv' in path:
    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))

    if 'plot.csv' in path:
        plt.ylim([0.001*y_max, y_max*2])

    plt.xlim([0, 16])

    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    # start = time.time()
    end = datetime.now()
    time_taken = end-start
    print('Time: ',time_taken)
    # exit()


    return


def plot_thresold_curves(path_csv_root):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    # # traverse root directory, and list directories as dirs and files as files
    # for root, dirs, files in os.walk(path_csv_root):
    #     print('root',root)
    #     print('dirs',dirs)
    #     print('files',files)
    #     path = root.split(os.sep)

    #     # frameinfo = getframeinfo(currentframe())
    #     # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    #     # print((len(path) - 1) * '---', os.path.basename(root))
    #     for file in files:
    #         # print(len(path) * '---', file)
    #         print(file)
    t_curves_csvfiles = []
    diff_curves_csvfiles = []
    diff2_curves_csvfiles = []
    for dirpath, subdirs, files in os.walk(path_csv_root):
        for x in files:
            if x.endswith("plot.csv"):
                t_curves_csvfiles.append(os.path.join(dirpath, x))
            if x.endswith("diff.csv"):
                diff_curves_csvfiles.append(os.path.join(dirpath, x))
            if x.endswith("diff2.csv"):
                diff2_curves_csvfiles.append(os.path.join(dirpath, x))


    print('Threshold curve files:')

    for file in t_curves_csvfiles:
        print(file)
        output_file  = file.replace("../", "../plots/")
        output_file  = output_file.replace(".csv", ".png")
        output_file  = output_file.replace("threshold_curve_data", "threshold_curves")

        plot_image_curve(file,output_file)



    print('Threshold diff curve files:')
    for file in diff_curves_csvfiles:
        print(file)
        output_file  = file.replace("../", "../plots/")
        output_file  = output_file.replace(".csv", ".png")
        output_file  = output_file.replace("threshold_curve_data", "threshold_curves")
        plot_image_curve(file,output_file)




    print('Threshold diff2 curve files:')
    for file in diff2_curves_csvfiles:
        print(file)
        output_file  = file.replace("../", "../plots/")
        output_file  = output_file.replace(".csv", ".png")
        output_file  = output_file.replace("threshold_curve_data", "threshold_curves")
        plot_image_curve(file,output_file)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    return 

if __name__ == '__main__':

    # sns.set_theme()
    start_all = datetime.now()

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    path_csv_root  = '../20220821_threshold_curve_data/'
    plot_thresold_curves(path_csv_root)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    end_all = datetime.now()
    time_taken_all = end_all-start_all
    print('Total Time Taken: ',time_taken_all)
    print('\n\nExiting plots')      
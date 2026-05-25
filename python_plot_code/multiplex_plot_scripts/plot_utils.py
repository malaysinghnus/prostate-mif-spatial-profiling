import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe
import seaborn as sns
from inspect import currentframe, getframeinfo
import os
from heatmap_utils import heatmap, annotate_heatmap

from biokit.viz import corrplot



# A few helper functions:
from stat_annotation_utils import *
from scipy.stats import mannwhitneyu, normaltest
from statannotations.Annotator import Annotator
    # p-value annotation legend:
    #   ns: p <= 1.00e+00
    #    *: 1.00e-02 < p <= 5.00e-02
    #   **: 1.00e-03 < p <= 1.00e-02
    #  ***: 1.00e-04 < p <= 1.00e-03
    # ****: p <= 1.00e-04


# def group_Metastasis(GS_value):
#      return {
#         'No Metastasis': 'No_Metastasis',
#     }.get(GS_value, GS_value)

# def group_Recurrence(GS_value):
#      return {
#         'No Local Recurrence': 'No_Local_Recurrence',
#         'Local Recurrence': 'Local_Recurrence',
#     }.get(GS_value, GS_value)


def plot_figS5B():

    path_count = '../data/All_significant_pairwise_detection_method.csv'


    path_save = '../plots/fig_S1_5/S5B_All_significant_pairwise_detection_method.png'

    # load data into a dataframe
    df_count = pd.read_csv(path_count)

    print(df_count.head())

    # df_count2 = df_count.iloc[:,[range(1, 18, 1) ]]
    df_count2 = df_count.iloc[:,1:19]
    print(df_count2)

    methods =["Rosin Non Zero: WSI",
        "Manual: WSI",
        "Moments Tri Level First Non Zero: WSI",
        "Moments: WSI",
        "$\mu + 3\sigma$ Faint: WSI",
        "$\mu + 3\sigma$ Moderate: WSI",
        "$\mu + 3\sigma$ Strong: WSI"]


    pairs=["HE G3 vs HE G4",
        "HE G3 vs HE G5","HE G3 vs HE Normal","HE G3 vs HE Stroma",  "HE G4 vs HE G5",  "HE G4 vs HE Normal",
        "HE G4 vs HE Stroma", "HE G5 vs HE Normal",  "HE G5 vs HE Stroma","HE Normal vs HE Stroma"]


    matrix = df_count2.to_numpy()

    matrix = matrix[0:7,:][:, np.r_[6:16]]
    print(matrix)


    fontsize = 10


    # fig, axes = plt.subplots(figsize=(10 , 10))
    fig, axes = plt.subplots()


    im, _ = heatmap(matrix, methods, pairs, ax=axes,
                    cmap="brg", cbarlabel="Pair-wise Significant Count",f_size=7,aspect=0.5)
    annotate_heatmap(im, valfmt="{x:.0f}", size=7, textcolors=("white", "black"))

    axes.set_title('Detection Methods')
    fig.tight_layout()    

    plt.savefig(path_save,dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return


def plot_figS5A():

    path_count = '../data/All_significant_pairwise_detection_method.csv'


    path_save = '../plots/fig_S1_5/S5A_All_significant_pairwise_detection_method.png'

    # load data into a dataframe
    df_count = pd.read_csv(path_count)

    print(df_count.head())

    # df_count2 = df_count.iloc[:,[range(1, 18, 1) ]]
    df_count2 = df_count.iloc[:,1:19]
    print(df_count2)


    methods =["Rosin Non Zero: WSI",
        "Manual: WSI",
        "Moments Tri Level First Non Zero: WSI",
        "Moments: WSI",
        "$\mu + 3\sigma$ Faint: WSI",
        "$\mu + 3\sigma$ Moderate: WSI",
        "$\mu + 3\sigma$ Strong: WSI",
        "Manual : HE Normal",
        "Moments Tri Level First Non Zero: HE Normal",
        "Manual : HE G3",
        "Rosin Non Zero: HE Normal",
        "Manual : HE Stroma",
        "Manual : HE G4",
        "Rosin Non Zero: HE G4",
        "Moments: HE Normal",
        "$\mu + 3\sigma$ Faint: HE G4",
        "$\mu + 3\sigma$ Faint: HE Normal",
        "Moments Tri Level First Non Zero: HE G4",
        "Moments: HE G4",
        "$\mu + 3\sigma$ Moderate: HE Normal",
        "Rosin Non Zero: HE Stroma",
        "Moments Tri Level First Non Zero: HE Stroma",
        "Moments Tri Level First Non Zero: HE G3",
        "$\mu + 3\sigma$ Moderate: HE G4",
        "Rosin Non Zero: HE G3",
        "Moments: HE Stroma",
        "$\mu + 3\sigma$ Moderate: HE Stroma",
        "$\mu + 3\sigma$ Faint: HE G3",
        "$\mu + 3\sigma$ Faint: HE Stroma",
        "Moments: HE G3",
        "$\mu + 3\sigma$ Strong: HE Normal",
        "$\mu + 3\sigma$ Strong: HE G4",
        "$\mu + 3\sigma$ Moderate: HE G3",
        "$\mu + 3\sigma$ Strong: HE Stroma",
        "$\mu + 3\sigma$ Faint: HE G5",
        "Manual : HE G5",
        "$\mu + 3\sigma$ Strong: HE G3",
        "$\mu + 3\sigma$ Moderate: HE G5",
        "Moments Tri Level First Non Zero: HE G5",
        "Moments: HE G5",
        "Rosin Non Zero: HE G5",
        "$\mu + 3\sigma$ Strong: HE G5"]


    pairs=["6(3+3) vs 7(3+4)","6(3+3) vs 7(4+3)","6(3+3) vs 9(4+5)","7(3+4) vs 7(4+3)","7(3+4) vs 9(4+5)",
    "7(4+3) vs 9(4+5)","Local Recurrence vs No Local Recurrence","Metastasis vs No Metastasis"]

    # pairs=["6(3+3) vs 7(3+4)","6(3+3) vs 7(4+3)","6(3+3) vs 9(4+5)","7(3+4) vs 7(4+3)","7(3+4) vs 9(4+5)","7(4+3) vs 9(4+5)","HE G3 vs HE G4",
    #     "HE G3 vs HE G5","HE G3 vs HE Normal","HE G3 vs HE Stroma",  "HE G4 vs HE G5",  "HE G4 vs HE Normal",
    #     "HE G4 vs HE Stroma", "HE G5 vs HE Normal",  "HE G5 vs HE Stroma","HE Normal vs HE Stroma",
    #     "Local Recurrence vs No Local Recurrence","Metastasis vs No Metastasis"]


    matrix = df_count2.to_numpy()

    matrix = matrix[:, np.r_[0:6,16,17]]
    print(matrix)

    fontsize = 10
    fig, axes = plt.subplots(figsize=(7 , 10))

    im, _ = heatmap(matrix, methods, pairs, ax=axes,
                    cmap="brg", cbarlabel="Pair-wise Significant Count",f_size=7,aspect=0.5)
    annotate_heatmap(im, valfmt="{x:.0f}", size=7, textcolors=("white", "black"))
    # annotate_heatmap(im, valfmt=ticker.ScalarFormatter(), size=7)

    axes.set_title('Detection Methods')
    fig.tight_layout()    

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return

def plot_patient_profile():

    path = '../data/patient_profile.csv'
    path_save = '../plots/1C_patient_profile.png'



    # load data into a dataframe
    df = pd.read_csv(path)
    fontsize = 10

    # df= df.sort_values(by=['Count'])
    df_count2 = df.iloc[0:8,1:8]
    print(df_count2)


    fig, axes = plt.subplots()

    x = np.arange(8)
    bar_width = 0.75

    unknown = df_count2.iloc[:,6].to_numpy()
    metastasis = df_count2.iloc[:,3].to_numpy()
    recurrence = df_count2.iloc[:,4].to_numpy()
    metastasis_recurrence = df_count2.iloc[:,5].to_numpy()
    
    print(unknown)
    print(metastasis)
    print(recurrence)
    print(metastasis_recurrence)
    

    plt.bar(x, unknown, color='blue',width=bar_width,lw=0.5, ec='k',label='Unknown or No (Metastasis or Local Recurrence)')
    plt.bar(x, metastasis, color='red', width=bar_width,bottom=unknown, lw=0.5, ec='k',label='Metastasis Only')
    plt.bar(x, recurrence, color='yellow', width=bar_width,bottom=metastasis+unknown, lw=0.5, ec='k',label='Local Recurrence Only')
    plt.bar(x, metastasis_recurrence, color='orange', width=bar_width,bottom=recurrence+metastasis+unknown, lw=0.5, ec='k',label='Both Metastasis and Local Recurrence')

    axes.set_xlabel('Grading (Gleason Score)')
    axes.set_ylabel('Patient Count')
    # legend = axes.get_legend()
    # legend.set_visible(False)
    # plt.legend(fontsize=11,loc='upper left')
    plt.legend('',frameon=False)

    # axes.set_xticks(x, labels=['6(3+3)', '7(3+4)', '7(4+3)','8(3+5)', '8(4+4)','8(5+3)','9(4+5)','9(5+4)'])
    labels=df.iloc[0:8,0]
    print(labels)
    # axes.set_xticks(x, labels=labels,fontsize=10,rotation=45, ha='right', rotation_mode='anchor')
    axes.set_xticks(x, labels=labels,fontsize=10)
    
    # xmin, xmax= plt.xlim()
    # # ymin, ymax= plt.ylim()

    # # print(' xlim',plt.xlim())
    # # print(' ylim',plt.ylim())

    plt.ylim([0, 75])

    #plt.grid(axis = 'y')
    # ##plt.xlim([-0.5, xmax*1.05])

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)



    return

def plot_method_ranking():

    path = '../data/phenotype_detection_method_ranking.csv'
    path_save = '../plots/3B_phenotype_detection_method_ranking.png'



    # load data into a dataframe
    df = pd.read_csv(path)
    fontsize = 10

    
    df_count2 = df.iloc[0:8,1:8]
    print(df_count2)


    fig, axes = plt.subplots()

    x = np.arange(7)
    bar_width = 0.75

    tile_vec = df_count2.iloc[:,4].to_numpy()
    r_vec = df_count2.iloc[:,0].to_numpy()
    ultivue_gs_he = df_count2.iloc[:,1].to_numpy()
    all_gs_he = df_count2.iloc[:,2].to_numpy()
    ultivue_gs= df_count2.iloc[:,3].to_numpy()
    all_all= df_count2.iloc[:,5].to_numpy()
    
    print(tile_vec)
    print(r_vec)
    print(ultivue_gs_he)
    print(all_gs_he)
    print(ultivue_gs)
    print(all_all)
    
    plt.bar(x, tile_vec, color='blue',width=bar_width,lw=0.5, ec='k',label='Tile Artefacts in Whole Slide Images')
    plt.bar(x, r_vec, color='red', width=bar_width,bottom=tile_vec, lw=0.5, ec='k',label='Pearson Correlation Coefficient R')
    plt.bar(x, ultivue_gs_he, color='orange', width=bar_width,bottom=r_vec+tile_vec, lw=0.5, ec='k',label='Significant Phenotype Count via H&E Prediction and Grading pairs using Ultivue Phenotypes')
    plt.bar(x, all_gs_he, color='yellow', width=bar_width,bottom=ultivue_gs_he+r_vec+tile_vec, lw=0.5, ec='k',label='Significant Phenotype Count via H&E Prediction and Grading pairs using All Phenotypes')
    plt.bar(x, ultivue_gs, color='purple', width=bar_width,bottom=all_gs_he+ultivue_gs_he+r_vec+tile_vec, lw=0.5, ec='k',label='Significant Phenotype Count via Grading pairs using Ultivue Phenotypes')
    plt.bar(x, all_all, color='green', width=bar_width,bottom=ultivue_gs+all_gs_he+ultivue_gs_he+r_vec+tile_vec, lw=0.5, ec='k',label='Significant Phenotype Count via All pairs using All Phenotypes')

    axes.set_xlabel('Phenotype Detection Method')
    axes.set_ylabel('Rank')
    plt.legend(fontsize=7,loc='upper left',frameon=False)
    # plt.legend('',frameon=False)

    # axes.set_xticks(x, labels=['6(3+3)', '7(3+4)', '7(4+3)','8(3+5)', '8(4+4)','8(5+3)','9(4+5)','9(5+4)'])
    labels=df.iloc[0:8,0]
    print(labels)
    axes.set_xticks(x, labels=labels,fontsize=10,rotation=45, ha='right', rotation_mode='anchor')

    
    # xmin, xmax= plt.xlim()
    # # ymin, ymax= plt.ylim()

    # # print(' xlim',plt.xlim())
    # # print(' ylim',plt.ylim())
    
    plt.ylim([0, 80])
    #plt.grid(axis = 'y')
    # ##plt.xlim([-0.5, xmax*1.05])
    fig.tight_layout()    
    plt.savefig(path_save,dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    return

def plot_figS5():

    path_count = '../data/All_significant_pairwise_detection_method.csv'


    path_save = '../plots/fig_S1_5/S5_All_significant_pairwise_detection_method.png'

    # load data into a dataframe
    df_count = pd.read_csv(path_count)

    print(df_count.head())

    # df_count2 = df_count.iloc[:,[range(1, 18, 1) ]]
    df_count2 = df_count.iloc[:,1:19]
    print(df_count2)


    methods =["Rosin Non Zero: WSI",
        "Manual: WSI",
        "Moments Tri Level First Non Zero: WSI",
        "Moments: WSI",
        "$\mu + 3\sigma$ Faint: WSI",
        "$\mu + 3\sigma$ Moderate: WSI",
        "$\mu + 3\sigma$ Strong: WSI",
        "Manual : HE Normal",
        "Moments Tri Level First Non Zero: HE Normal",
        "Manual : HE G3",
        "Rosin Non Zero: HE Normal",
        "Manual : HE Stroma",
        "Manual : HE G4",
        "Rosin Non Zero: HE G4",
        "Moments: HE Normal",
        "$\mu + 3\sigma$ Faint: HE G4",
        "$\mu + 3\sigma$ Faint: HE Normal",
        "Moments Tri Level First Non Zero: HE G4",
        "Moments: HE G4",
        "$\mu + 3\sigma$ Moderate: HE Normal",
        "Rosin Non Zero: HE Stroma",
        "Moments Tri Level First Non Zero: HE Stroma",
        "Moments Tri Level First Non Zero: HE G3",
        "$\mu + 3\sigma$ Moderate: HE G4",
        "Rosin Non Zero: HE G3",
        "Moments: HE Stroma",
        "$\mu + 3\sigma$ Moderate: HE Stroma",
        "$\mu + 3\sigma$ Faint: HE G3",
        "$\mu + 3\sigma$ Faint: HE Stroma",
        "Moments: HE G3",
        "$\mu + 3\sigma$ Strong: HE Normal",
        "$\mu + 3\sigma$ Strong: HE G4",
        "$\mu + 3\sigma$ Moderate: HE G3",
        "$\mu + 3\sigma$ Strong: HE Stroma",
        "$\mu + 3\sigma$ Faint: HE G5",
        "Manual : HE G5",
        "$\mu + 3\sigma$ Strong: HE G3",
        "$\mu + 3\sigma$ Moderate: HE G5",
        "Moments Tri Level First Non Zero: HE G5",
        "Moments: HE G5",
        "Rosin Non Zero: HE G5",
        "$\mu + 3\sigma$ Strong: HE G5"]


    pairs=["6(3+3) vs 7(3+4)","6(3+3) vs 7(4+3)","6(3+3) vs 9(4+5)","7(3+4) vs 7(4+3)","7(3+4) vs 9(4+5)","7(4+3) vs 9(4+5)","HE G3 vs HE G4",
        "HE G3 vs HE G5","HE G3 vs HE Normal","HE G3 vs HE Stroma",  "HE G4 vs HE G5",  "HE G4 vs HE Normal",
        "HE G4 vs HE Stroma", "HE G5 vs HE Normal",  "HE G5 vs HE Stroma","HE Normal vs HE Stroma",
        "Local Recurrence vs No Local Recurrence","Metastasis vs No Metastasis"]

    matrix = df_count2.to_numpy()


    # methods = ["cucumber", "tomato", "lettuce", "asparagus","potato", "wheat", "barley"]
    # pairs = ["Farmer Joe", "Upland Bros.", "Smith Gardening","Agrifun", "Organiculture", "BioGoods Ltd.", "Cornylee Corp."]

    # matrix = np.array([[0.8, 2.4, 2.5, 3.9, 0.0, 4.0, 0.0],
    #         [2.4, 0.0, 4.0, 1.0, 2.7, 0.0, 0.0],
    #         [1.1, 2.4, 0.8, 4.3, 1.9, 4.4, 0.0],
    #         [0.6, 0.0, 0.3, 0.0, 3.1, 0.0, 0.0],
    #         [0.7, 1.7, 0.6, 2.6, 2.2, 6.2, 0.0],
    #         [1.3, 1.2, 0.0, 0.0, 0.0, 3.2, 5.1],
    #         [0.1, 2.0, 0.0, 1.4, 0.0, 1.9, 6.3]])


    fontsize = 10


    fig, axes = plt.subplots(figsize=(10 , 10))


    im, _ = heatmap(matrix, methods, pairs, ax=axes,
                    cmap="brg", cbarlabel="Pair-wise Significant Count",f_size=7,aspect=0.5)
    annotate_heatmap(im, valfmt="{x:.0f}", size=7, textcolors=("white", "black"))
    # annotate_heatmap(im, valfmt=ticker.ScalarFormatter(), size=7)
    # ticker.ScalarFormatter())

    axes.set_title('Detection Methods')
    fig.tight_layout()    

    plt.savefig(path_save,dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return


def plot_figS4B():

    path_GranzymeB = '../manual_method_plots/n_10000/Tact/Granzyme_B_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S4B_Tact_GranzymeB.png'

    # load data into a dataframe
    df_GranzymeB = pd.read_csv(path_GranzymeB)
    df_GranzymeB.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_GranzymeB.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_GranzymeB.melt('x', var_name='GranzymeB', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='GranzymeB', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF GranzymeB channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 40])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='GranzymeB', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF GranzymeB channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_GranzymeB['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return

def plot_figS4A():

    path_Ki67 = '../manual_method_plots/n_10000/Tact/Ki67_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S4A_Tact_Ki67.png'

    # load data into a dataframe
    df_Ki67 = pd.read_csv(path_Ki67)
    df_Ki67.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_Ki67.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_Ki67.melt('x', var_name='Ki67', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='Ki67', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF Ki67 channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 40])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='Ki67', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF Ki67 channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_Ki67['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return




def plot_figS4C():

    path_CD3 = '../manual_method_plots/n_10000/Tact/CD3_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S4C_Tact_CD3.png'

    # load data into a dataframe
    df_CD3 = pd.read_csv(path_CD3)
    df_CD3.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_CD3.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_CD3.melt('x', var_name='CD3', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD3', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD3 channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 15])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD3', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD3 channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_CD3['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return


def plot_figS3C():

    path_CD3 = '../manual_method_plots/n_10000/PD1/CD3_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S3C_PD1_CD3.png'

    # load data into a dataframe
    df_CD3 = pd.read_csv(path_CD3)
    df_CD3.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_CD3.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_CD3.melt('x', var_name='CD3', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD3', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD3 channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 15])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD3', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD3 channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_CD3['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return




def plot_figS3B():

    path_PD1 = '../manual_method_plots/n_10000/PD1/PD-1_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S3B_PD1_PD1.png'

    # load data into a dataframe
    df_PD1 = pd.read_csv(path_PD1)
    df_PD1.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_PD1.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_PD1.melt('x', var_name='PD1', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='PD1', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF PD-1 channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 15])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='PD1', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF PD-1 channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_PD1['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return

def plot_figS3A():

    path_CD45RO = '../manual_method_plots/n_10000/PD1/CD45RO_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S3A_PD1_CD45RO.png'

    # load data into a dataframe
    df_CD45RO = pd.read_csv(path_CD45RO)
    df_CD45RO.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_CD45RO.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_CD45RO.melt('x', var_name='CD45RO', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD45RO', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD45RO channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 35])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD45RO', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD45RO channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_CD45RO['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return


def plot_figS4D():

    path_panCKSoX10 = '../manual_method_plots/n_10000/Tact/panCK-SOX10_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S4D_Tact_panCK-SOX10.png'

    # load data into a dataframe
    df_panCKSoX10 = pd.read_csv(path_panCKSoX10)
    df_panCKSoX10.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_panCKSoX10.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_panCKSoX10.melt('x', var_name='panCKSoX10', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='panCKSoX10', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF panCK/SoX10 channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 30])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='panCKSoX10', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF panCK/SoX10 channel in mIF image Batch 1-2, T-act Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_panCKSoX10['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return

def plot_figS3D():

    path_panCKSoX10 = '../manual_method_plots/n_10000/PD1/panCK-SOX10_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S3D_PD1_panCK-SOX10.png'

    # load data into a dataframe
    df_panCKSoX10 = pd.read_csv(path_panCKSoX10)
    df_panCKSoX10.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_panCKSoX10.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_panCKSoX10.melt('x', var_name='panCKSoX10', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='panCKSoX10', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF panCK/SoX10 channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 30])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='panCKSoX10', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())



    axes.set_title('PDF panCK/SoX10 channel in mIF image Batch 1-2, PD-1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_panCKSoX10['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return

def plot_figS2D():

    path_panCKSoX10 = '../manual_method_plots/n_10000/PDL1/panCK-SOX10_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S2D_PDL1_panCK-SOX10.png'

    # load data into a dataframe
    df_panCKSoX10 = pd.read_csv(path_panCKSoX10)
    df_panCKSoX10.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_panCKSoX10.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_panCKSoX10.melt('x', var_name='panCKSoX10', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='panCKSoX10', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF panCK/SoX10 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 30])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='panCKSoX10', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF panCK/SoX10 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_panCKSoX10['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return




def plot_figS2C():

    path_PDL1 = '../manual_method_plots/n_10000/PDL1/PD-L1_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S2C_PDL1_PDL1.png'

    # load data into a dataframe
    df_PDL1 = pd.read_csv(path_PDL1)
    df_PDL1.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_PDL1.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_PDL1.melt('x', var_name='PDL1', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='PDL1', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF PD-L1 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 15])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='PDL1', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF PD-L1 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_PDL1['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return



def plot_figS2B():

    path_CD68 = '../manual_method_plots/n_10000/PDL1/CD68_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S2B_PDL1_CD68.png'

    # load data into a dataframe
    df_CD68 = pd.read_csv(path_CD68)
    df_CD68.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_CD68.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_CD68.melt('x', var_name='CD68', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD68', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD68 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 40])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD68', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD68 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_CD68['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return



def plot_figS2A():

    path_CD8 = '../manual_method_plots/n_10000/PDL1/CD8_all_merged_mean_cell_intensity_pdf_with_manual_crop_50_image_data.csv'


    path_save = '../plots/fig_S1_5/S2A_PDL1_CD8.png'

    # load data into a dataframe
    df_CD8 = pd.read_csv(path_CD8)
    df_CD8.rename({'pdf_manual':'Positive'}, axis=1, inplace=True)
    df_CD8.rename({'pdf_all':'All'}, axis=1, inplace=True)

    # print(result.head())

    # convert to long (tidy) form
    result_melted = df_CD8.melt('x', var_name='CD8', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = [ "black","blue"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD8', hue_order=['All','Positive'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(5))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD8 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 30])
    plt.savefig(path_save,dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    #Only Manual

    colors = ["blue"]


    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD8', hue_order=['Positive'], linestyles = ['-.'], markers=['^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD8 channel in mIF image Batch 1-2, PD-L1 Kit',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(df_CD8['Positive'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return


def plot_figS1B():

    path_panCK_PDL1 = '../manual_method_plots/S1_overlap/PDL1_CY7_panCK-SoX10_mean_cell_intensity_pdf_data.csv'
    path_panCK_PD1 = '../manual_method_plots/S1_overlap/PD1_CY7_panCK-SoX10_mean_cell_intensity_pdf_data.csv'
    path_panCK_Tact = '../manual_method_plots/S1_overlap/Tact_CY7_panCK-SoX10_mean_cell_intensity_pdf_data.csv'    

    path_save = '../plots/fig_S1_5/S1B_panCK_PDL1_PD1_Tact.png'

    # load data into a dataframe
    df_PDL1 = pd.read_csv(path_panCK_PDL1)
    df_PDL1.rename({'pdf_manual':'PDL1'}, axis=1, inplace=True)

    df_PD1 = pd.read_csv(path_panCK_PD1)
    df_PD1.rename({'pdf_manual':'PD1'}, axis=1, inplace=True)


    df_Tact = pd.read_csv(path_panCK_Tact)
    df_Tact.rename({'pdf_manual':'Tact'}, axis=1, inplace=True)

    # print(df_PDL1.head())
    # print(df_PD1.head())
    # print(df_Tact.head())

    result = pd.merge(df_PDL1,df_PD1,on="x")
    result = pd.merge(result,df_Tact,on="x")


    # print(result.head())

    # convert to long (tidy) form
    result_melted = result.melt('x', var_name='panCK', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = ["red","blue", "black"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='panCK', hue_order=['PDL1','PD1','Tact'], linestyles = [':','-','-.'], markers=['.','o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF panCK/SoX10 channel in mIF image Batch 1-2, PD-L1, PD-1 and T-act Kits',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')
    
    y_max = max(result_melted['vals'])

    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    plt.savefig(path_save,dpi=300)

    plt.xlim([0, 50])
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    return

def plot_figS1A():

    path_CD3_PD1 = '../manual_method_plots/S1_overlap/PD1_CY5_CD3_mean_cell_intensity_pdf_data.csv'
    path_CD3_Tact = '../manual_method_plots/S1_overlap/Tact_CY5_CD3_mean_cell_intensity_pdf_data.csv'

    path_save = '../plots/fig_S1_5/S1A_CD3_PD1_Tact.png'

    # load data into a dataframe
    df_PD1 = pd.read_csv(path_CD3_PD1)
    df_PD1.rename({'pdf_manual':'PD1'}, axis=1, inplace=True)

    df_Tact = pd.read_csv(path_CD3_Tact)
    df_Tact.rename({'pdf_manual':'Tact'}, axis=1, inplace=True)

    # print(df_PD1.head())
    # print(df_Tact.head())

    result = pd.merge(df_PD1,df_Tact,on="x")


    # print(result.head())

    # convert to long (tidy) form
    result_melted = result.melt('x', var_name='CD3', value_name='vals')
    # print(result_melted.head())


    fontsize = 10
    colors = ["blue", "black"]

    fig, axes = plt.subplots()
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="x", y="vals", hue='CD3', hue_order=['PD1','Tact'], linestyles = ['-','-.'], markers=['o','^'], data=result_melted)


    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(50))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title('PDF CD3 channel in mIF image Batch 1-2, PD-1 and T-act Kits',wrap=True)
    axes.yaxis.grid(True)
    axes.set_xlabel('Mean signal intensity within the full cell area')
    axes.set_ylabel('PDF')

    y_max = max(result_melted['vals'])



    plt.ylim([0, y_max*1.05])
    plt.xlim([0, 255])

    plt.savefig(path_save,dpi=300)

    plt.xlim([0, 50])
    plt.savefig(path_save.replace('.png','_zoom.png'),dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    return



def plot_fig4A():

    path = '../plots/fig4/4A_PDL1_panCK_grading_data.csv'
    path_save = '../plots/fig4/4A_PDL1_panCK_grading.png'







    # load data into a dataframe
    df = pd.read_csv(path)
    df  = df.dropna()
    fontsize = 10

    fig, axes = plt.subplots()

    
    sns.swarmplot(x='Grouping',y='PDL1_panCK_Exclusive_density', data=df, ax = axes, color="white",edgecolor="gray",alpha=0.6, size=5)
    sns.lineplot(x="Grouping", y="PDL1_panCK_Exclusive_density", err_style="band",ci=None,estimator=np.median,data=df, color="black")
    ax=sns.violinplot(x='Grouping',y='PDL1_panCK_Exclusive_density', data=df, ax = axes ,palette="muted")

    # Calculate number of obs per group & median to position labels
    medians = df.groupby(['Grouping'])['PDL1_panCK_Exclusive_density'].median().values
    nobs = df.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     

    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, ax.get_xticklabels()):
       ax.text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])



    violin_plot_params = {
        'data': df,
        'x': 'Grouping',
        'y': 'PDL1_panCK_Exclusive_density',
    }

    # pairs = [
    #     [('6(3+3)'),('7(3+4)')],
    #     [('6(3+3)'),('7(4+3)')],
    #     [('6(3+3)'),('8 to 9')],
    #     [('7(3+4)'),('7(4+3)')],
    #     [('7(3+4)'),('8 to 9')],
    #     [('7(4+3)'),('8 to 9')],
    # ]
    
    pairs = [
        [('6(3+3)'),('8 to 9')],
    ]

    annotator = Annotator(axes, pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation
        


    axes.set_title('PD-L1 Kit: panCK/Sox10$^+$ Exclusive Cell Density',wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel('Grading (Gleason Score)')
    axes.set_ylabel('Cell Density (#cells/mm$^2$)')
    y_max = max(df['PDL1_panCK_Exclusive_density'])


    xmin, xmax= plt.xlim()
    ymin, ymax= plt.ylim()
    # print(plt.ylim())

    # print(' xlim',plt.xlim())
    # print(' ylim',plt.ylim())

    plt.ylim([0, ymax]) 
    ##plt.xlim([-0.5, xmax*1.05])

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return



def plot_fig4B1():

    path = '../plots/fig4/4B1_PDL1_CD68_tissue_data.csv'
    path_save = '../plots/fig4/4B1_PDL1_CD68_tissue.png'



    # load data into a dataframe
    df = pd.read_csv(path)

    df['Grouping'] = pd.Categorical(df['Grouping'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"],
                                       ordered=True)

    df  = df.dropna()
    # print(df)
    fontsize = 10

    fig, axes = plt.subplots()
    
    sns.swarmplot(x='Grouping',y='PDL1_CD68_Exclusive_density', data=df, ax = axes, color="white",edgecolor="gray",alpha=0.6, size=2.5) #order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"])
    sns.lineplot(x="Grouping", y="PDL1_CD68_Exclusive_density", err_style="band",ci=None,estimator=np.median,data=df, color="black") #hue_order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"])
    ax=sns.violinplot(x="Grouping", y="PDL1_CD68_Exclusive_density", data=df, ax = axes ,palette="muted"),#order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"])
    
    
    # Calculate number of obs per group & median to position labels
    medians = df.groupby(['Grouping'])['PDL1_CD68_Exclusive_density'].median().values
    nobs = df.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, axes.get_xticklabels()):
    # for tick, label in zip(pos,medians):
       axes.text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])

    




    violin_plot_params = {
        'data': df,
        'x': 'Grouping',
        'y': 'PDL1_CD68_Exclusive_density',
    }

    # pairs = [
    #     [('HE_Stroma'),('HE_Normal')],
    #     [('HE_Stroma'),('HE_G3')],
    #     [('HE_Stroma'),('HE_G4')],
    #     [('HE_Stroma'),('HE_G5')],
    #     [('HE_Normal'),('HE_G3')],
    #     [('HE_Normal'),('HE_G4')],
    #     [('HE_Normal'),('HE_G5')],
    #     [('HE_G3'),('HE_G4')],
    #     [('HE_G3'),('HE_G5')],
    #     [('HE_G4'),('HE_G5')]
    # ]
    pairs = [
            [('HE_Stroma'),('HE_Normal')],
            [('HE_Stroma'),('HE_G3')],
            [('HE_Stroma'),('HE_G4')],
            [('HE_Stroma'),('HE_G5')],
            [('HE_Normal'),('HE_G4')],
            [('HE_Normal'),('HE_G5')],
    
    
    ]

    annotator = Annotator(axes, pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation
        



    axes.set_title('PD-L1 Kit: CD68$^+$ Exclusive Cell Density',wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel('Tissue Type')
    axes.set_ylabel('Cell Density (#cells/mm$^2$)')
    axes.set_xticks(np.arange(5),labels=["Stroma", "Normal","Gleason 3","Gleason 4","Gleason 5"])
    y_max = max(df['PDL1_CD68_Exclusive_density'])


    xmin, xmax= plt.xlim()
    ymin, ymax= plt.ylim()

    # print(' xlim',plt.xlim())
    # print(' ylim',plt.ylim())

    plt.ylim([0, ymax])
    ##plt.xlim([-0.5, xmax*1.05])

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return




def plot_fig4B2():

    path = '../plots/fig4/4B2_PDL1_CD68_panCK_tissue_data.csv'
    path_save = '../plots/fig4/4B2_PDL1_CD68_panCK_tissue.png'



    # load data into a dataframe
    df = pd.read_csv(path)


    # set categorical order

    df['Grouping'] = pd.Categorical(df['Grouping'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"],
                                       ordered=True)
    df  = df.dropna()
    # print(df)

    fontsize = 10

    fig, axes = plt.subplots()

    sns.swarmplot(x='Grouping',y='PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm', data=df, ax = axes, color="white",edgecolor="gray",alpha=0.6, size=2.5)
    sns.lineplot(x="Grouping", y="PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm", err_style="band",ci=None,estimator=np.median,data=df, color="black")
    ax=sns.violinplot(x='Grouping',y='PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm', data=df, ax = axes ,palette="muted")
    
    # Calculate number of obs per group & median to position labels

    medians = df.groupby(['Grouping'])['PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm'].median().values
    # print(medians)
    nobs = df.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, ax.get_xticklabels()):
       ax.text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])

    violin_plot_params = {
        'data': df,
        'x': 'Grouping',
        'y': 'PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm',
    }

    # pairs = [
    #     [('HE_Stroma'),('HE_Normal')],
    #     [('HE_Stroma'),('HE_G3')],
    #     [('HE_Stroma'),('HE_G4')],
    #     [('HE_Stroma'),('HE_G5')],
    #     [('HE_Normal'),('HE_G3')],
    #     [('HE_Normal'),('HE_G4')],
    #     [('HE_Normal'),('HE_G5')],
    #     [('HE_G3'),('HE_G4')],
    #     [('HE_G3'),('HE_G5')],
    #     [('HE_G4'),('HE_G5')]
    # ]


    pairs = [
        [('HE_Stroma'),('HE_Normal')],
        [('HE_Stroma'),('HE_G3')],
        [('HE_Stroma'),('HE_G4')],
        [('HE_Stroma'),('HE_G5')],        
        [('HE_Normal'),('HE_G4')],
        [('HE_G3'),('HE_G4')],
    ]



    annotator = Annotator(axes, pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation
        




    axes.set_title('PD-L1 Kit: CD68$^+$ Exclusive Cell Density in panCK/SoX10$^+$ Cell Neighbourhood',wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel('Tissue Type')
    axes.set_ylabel('Mean of Neighbour Cell Density (#cells/mm$^2$)')
    axes.set_xticks(np.arange(5),labels=["Stroma", "Normal","Gleason 3","Gleason 4","Gleason 5"])
    y_max = max(df['PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm'])


    xmin, xmax= plt.xlim()
    ymin, ymax= plt.ylim()

    # print(' xlim',plt.xlim())
    # print(' ylim',plt.ylim())

    plt.ylim([0, ymax])
    ##plt.xlim([-0.5, xmax*1.05])

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return




def plot_fig4C1():

    path = '../plots/fig4/4C1_PDL1_CD68_metastasis_data.csv'
    path_save = '../plots/fig4/4C1_PDL1_CD68_metastasis.png'



    # load data into a dataframe
    df = pd.read_csv(path)
    df  = df.dropna()
    print(df.head())
    print(df.tail())


    # df['Grouping'] = df['Grouping'].apply(group_Metastasis) 

    fontsize = 10

    fig, axes = plt.subplots()
    sns.swarmplot(x='Grouping',y='PDL1_CD68_Exclusive_density', data=df, ax = axes, color="white",edgecolor="gray",alpha=0.6, size=5)
    sns.lineplot(x="Grouping", y="PDL1_CD68_Exclusive_density", err_style="band",ci=None,estimator=np.median,data=df, color="black")
    ax=sns.violinplot(x='Grouping',y='PDL1_CD68_Exclusive_density', data=df, ax = axes ,palette="muted")

    
    # Calculate number of obs per group & median to position labels
    medians = df.groupby(['Grouping'])['PDL1_CD68_Exclusive_density'].median().values
    nobs = df.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
         
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, ax.get_xticklabels()):
       ax.text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])

    violin_plot_params = {
        'data': df,
        'x': 'Grouping',
        'y': 'PDL1_CD68_Exclusive_density',
    }

    pairs = [
        [('Metastasis'),('No Metastasis')],
    ]

    annotator = Annotator(axes, pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation



    axes.set_title('PD-L1 Kit: CD68$^+$ Exclusive Cell Density',wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel('Metastasis Status')
    axes.set_ylabel('Cell Density (#cells/mm$^2$)')
    y_max = max(df['PDL1_CD68_Exclusive_density'])


    xmin, xmax= plt.xlim()
    ymin, ymax= plt.ylim()

    # print(' xlim',plt.xlim())
    # print(' ylim',plt.ylim())

    plt.ylim([0, ymax])
    plt.xlim([-0.5, xmax*1.2])

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    return

def plot_fig4C2():

    path = '../plots/fig4/4C2_PDL1_CD68_panCK_metastasis_data.csv'
    path_save = '../plots/fig4/4C2_PDL1_CD68_panCK_metastasis.png'

    
    # load data into a dataframe
    df = pd.read_csv(path)
    df  = df.dropna()
    fontsize = 10
    fig, axes = plt.subplots()

    sns.swarmplot(x='Grouping',y='PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm', data=df, ax = axes, color="white",edgecolor="gray",alpha=0.6, size=5)
    sns.lineplot(x="Grouping", y="PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm", err_style="band",ci=None,estimator=np.median,data=df, color="black")
    ax=sns.violinplot(x='Grouping',y='PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm', data=df, ax = axes ,palette="muted")

    
    #Calculate number of obs per group & median to position labels
    medians = df.groupby(['Grouping'])['PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm'].median().values
    nobs = df.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, ax.get_xticklabels()):
       ax.text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])

       
    violin_plot_params = {
        'data': df,
        'x': 'Grouping',
        'y': 'PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm',
    }

    pairs = [
        [('Metastasis'),('No Metastasis')],
    ]

    annotator = Annotator(axes, pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation


    axes.set_title('PD-L1 Kit: CD68$^+$ Exclusive Cell Density in panCK/SoX10$^+$ Cell Neighbourhood',wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel('Metastasis Status')
    axes.set_ylabel('Mean of Neighbour Cell Density (#cells/mm$^2$)')
    y_max = max(df['PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm'])

    xmin, xmax= plt.xlim()
    ymin, ymax= plt.ylim()

    # print(' xlim',plt.xlim())
    # print(' ylim',plt.ylim())

    plt.ylim([0, ymax])
    plt.xlim([-0.5, xmax*1.2])

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return


def plot_fig4D1():

    path = '../plots/fig4/4D1_PDL1_CD68_recurrence_data.csv'
    path_save = '../plots/fig4/4D1_PDL1_CD68_recurrence.png'



    # load data into a dataframe
    df = pd.read_csv(path)
    df  = df.dropna()
    fontsize = 10

    fig, axes = plt.subplots()
    sns.swarmplot(x='Grouping',y='PDL1_CD68_Exclusive_density', data=df, ax = axes, color="white",edgecolor="gray",alpha=0.6, size=5)
    sns.lineplot(x="Grouping", y="PDL1_CD68_Exclusive_density", err_style="band",ci=None,estimator=np.median,data=df, color="black")
    ax=sns.violinplot(x='Grouping',y='PDL1_CD68_Exclusive_density', data=df, ax = axes ,palette="muted")
    

     # Calculate number of obs per group & median to position labels
    medians = df.groupby(['Grouping'])['PDL1_CD68_Exclusive_density'].median().values
    nobs = df.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, ax.get_xticklabels()):
       ax.text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])
 
    violin_plot_params = {
        'data': df,
        'x': 'Grouping',
        'y': 'PDL1_CD68_Exclusive_density',
    }

    # pairs = [
    #     [('Local Recurrence'),('No Local Recurrence')],
    # ]

    # annotator = Annotator(axes, pairs, **violin_plot_params)
    # annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation


    axes.set_title('PD-L1 Kit: CD68$^+$ Exclusive Cell Density',wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel('Local Recurrence Status')
    axes.set_ylabel('Cell Density (#cells/mm$^2$)')
    y_max = max(df['PDL1_CD68_Exclusive_density'])

    xmin, xmax= plt.xlim()
    ymin, ymax= plt.ylim()
    # print(' xlim',plt.xlim())
    # print(' ylim',plt.ylim())
    plt.ylim([0, ymax])
    ##plt.xlim([-0.5, xmax*1.05])
    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return


def plot_fig4D2():

    path = '../plots/fig4/4D2_PDL1_CD68_panCK_recurrence_data.csv'
    path_save = '../plots/fig4/4D2_PDL1_CD68_panCK_recurrence.png'

    # load data into a dataframe
    df = pd.read_csv(path)
    df  = df.dropna()
    fontsize = 10

    fig, axes = plt.subplots()
    sns.swarmplot(x='Grouping',y='PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm', data=df, ax = axes, color="white",edgecolor="gray",alpha=0.6, size=5)
    sns.lineplot(x="Grouping", y="PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm", err_style="band",ci=None,estimator=np.median,data=df, color="black")
    ax=sns.violinplot(x='Grouping',y='PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm', data=df, ax = axes ,palette="muted")
    

    # Calculate number of obs per group & median to position labels
    medians = df.groupby(['Grouping'])['PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm'].median().values
    nobs = df.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, ax.get_xticklabels()):
       ax.text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])

    violin_plot_params = {
        'data': df,
        'x': 'Grouping',
        'y': 'PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm',
    }

    # pairs = [
    #     [('Local Recurrence'),('No Local Recurrence')],
    # ]

    # annotator = Annotator(axes, pairs, **violin_plot_params)
    # annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation

    axes.set_title('PD-L1 Kit: CD68$^+$ Exclusive Cell Density in panCK/SoX10$^+$ Cell Neighbourhood',wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel('Local Recurrence Status')
    axes.set_ylabel('Mean of Neighbour Cell Density (#cells/mm$^2$)')
    y_max = max(df['PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm'])

    xmin, xmax= plt.xlim()
    ymin, ymax= plt.ylim()
    plt.ylim([0, ymax*1.05])
    # #plt.xlim([-0.5, xmax*1.05])

    plt.savefig(path_save,dpi=300)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return

def plot_figS2():


    path = '../data/Manual_Threshold_Lists_20220501_refined.csv'




    # load data into a dataframe
    df = pd.read_csv(path)
    print(df)
    df  = df.dropna()

    path_save = '../plots/fig_S2/PDL1_Manual_mean_bar.png'
    df_PDL1 =  df.loc[df['Kit'] ==  "PD-L1"]
    df_PDL1['Channel'] = pd.Categorical(df_PDL1['Channel'],
                                       categories=["CD8", "CD68","PD-L1","panCK/SoX10"],
                                       ordered=True)
    vals = df_PDL1.pivot(index='Channel', columns='Batch', values='Values')
    print(vals)
    yerr = df_PDL1.pivot(index='Channel', columns='Batch', values='Error')
    print(yerr)

    fig, axes = plt.subplots()

    x = vals.plot(kind='bar', yerr=yerr, rot=0, capsize =4, zorder=10,figsize=(6, 5))
    axes.set_title('PD-L1 Kit: Manual Threshold',wrap=True)
    axes.set_xlabel('Channel')
    axes.set_ylabel('Manual Threshold')
    plt.savefig(path_save,dpi=300)

    path_save = '../plots/fig_S2/PD1_Manual_mean_bar.png'
    df_PD1 =  df.loc[df['Kit'] ==  "PD-1"]
    df_PD1['Channel'] = pd.Categorical(df_PD1['Channel'],
                                       categories=["CD45RO", "PD-1","CD3","panCK/SoX10"],
                                       ordered=True)
    vals = df_PD1.pivot(index='Channel', columns='Batch', values='Values')
    print(vals)
    yerr = df_PD1.pivot(index='Channel', columns='Batch', values='Error')
    print(yerr)

    fig, axes = plt.subplots()

    x = vals.plot(kind='bar', yerr=yerr, rot=0, capsize =4, zorder=10,figsize=(6, 5))
    axes.set_title('PD-1 Kit: Manual Threshold',wrap=True)
    axes.set_xlabel('Channel')
    axes.set_ylabel('Manual Threshold')
    plt.savefig(path_save,dpi=300)

    



    path_save = '../plots/fig_S2/Tact_Manual_mean_bar.png'
    df_Tact =  df.loc[df['Kit'] ==  "T-act"]
    df_Tact['Channel'] = pd.Categorical(df_Tact['Channel'],
                                       categories=["Ki67", "GranzymeB","CD3","panCK/SoX10"],
                                       ordered=True)
    vals = df_Tact.pivot(index='Channel', columns='Batch', values='Values')
    print(vals)
    yerr = df_Tact.pivot(index='Channel', columns='Batch', values='Error')
    print(yerr)

    fig, axes = plt.subplots()

    x = vals.plot(kind='bar', yerr=yerr, rot=0, capsize =4, zorder=10,figsize=(6, 5))
    axes.set_title('T-act Kit: Manual Threshold',wrap=True)
    axes.set_xlabel('Channel')
    axes.set_ylabel('Manual Threshold')
    plt.savefig(path_save,dpi=300)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return


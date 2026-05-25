import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe
import seaborn as sns
from inspect import currentframe, getframeinfo
import os



from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from scipy.spatial.distance import squareform

from biokit.viz import corrplot
from heatmap_utils import heatmap, annotate_heatmap

from plot_utils_functions import get_phenotype_list, filter_rows_by_values,group_GS,tissue_full_name, get_spatial_phenotype_list


import time
import datetime

def get_cell_density_correlation_matrix(path_csv):

    df = pd.read_csv(path_csv)
    # print(df.head())
    parsed_df = df.iloc[1:24,1:24]
    # print(parsed_df)    
    parsed_df = parsed_df.astype(float)
    matrix = parsed_df.to_numpy()

    return matrix,parsed_df



def generate_and_plot_R_matrix(path_csv):
    df = pd.read_csv(path_csv)
    # print(df.head())


    # iterating the columns
    # i=0
    # for col in df.columns:
    #     print(i,col)
    #     i = i + 1 
    # l=list ([0,1,2,range(97,101,1),104,106,range(1218,1223,1),1228,range(2807,2814,1),2817])
    # l=list ([0,1,2,range(97,101,1),104,106,range(1218,1223,1),1228,range(2807,2814,1),2817])
    # print(l)
    l =np.r_[0,1,2,97:101,104,106,1218:1224,1225,1228,2807:2815,2817]
    df_new = df.iloc[:,l]

    i=0
    for col in df_new.columns:
        print(i,col)
        i = i + 1 
    print(df_new.head())

    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape)
    

    df_new = filter_rows_by_values(df_new,"Grouping",["6(3+3)"])
    df_new = filter_rows_by_values(df_new,"Grading",["HE_G5"])
    parsed_df = df_new.reset_index()
    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())

    out_csv='../plots/fig6/All_kits_phenotype_table_parsed.csv'
    parsed_df.to_csv(out_csv,index=False)

    # 7 (3+4) and G3
    temp = parsed_df.loc[parsed_df['Grouping'] == "7(3+4)"]
    temp2 =  temp.loc[temp['Grading'] == "HE_G3"]
    # print(temp2.head())
    # print(temp2.shape)
    # print(temp2['Grouping'].unique())
    # print(temp2['Grading'].unique())
    # print(temp2['Gleason_Score'].unique())

    # i=0
    # for col in temp2.columns:
    #     print(i,col)
    #     i = i + 1 

    temp2 = temp2.iloc[:,4:27]
    # temp2 = temp2.dropna()
    # print(temp2)    
    # temp2 = temp2.astype(float)
    # matrix = temp2.to_numpy()
    # print(matrix)

    corrMatrix = temp2.corr()
    # print (corrMatrix)

    out_csv='../plots/fig6/All_kits_phenotype_table_parsed_7_3_plus_4_HE_G3_R.csv'
    corrMatrix.to_csv(out_csv,index=False)
    print(out_csv,temp2.shape)

    # 7 (3+4) and Stroma

    temp = parsed_df.loc[parsed_df['Grouping'] == "7(3+4)"]
    temp2 =  temp.loc[temp['Grading'] == "HE_Stroma"]
    temp2 = temp2.iloc[:,4:27]
    # temp2 = temp2.dropna()
    corrMatrix = temp2.corr()
    out_csv='../plots/fig6/All_kits_phenotype_table_parsed_7_3_plus_4_Stroma_R.csv'
    corrMatrix.to_csv(out_csv,index=False)
    print(out_csv,temp2.shape)

    plot_sns_correlation_matrix_diag(corrMatrix,'../plots/fig6/sns/7_3_plus_4_Stroma_python.png')


    # 8 to 9 and G3
    temp = parsed_df.loc[parsed_df['Grouping'] == "8 to 9"]
    temp2 =  temp.loc[temp['Grading'] == "HE_G3"]
    temp2 = temp2.iloc[:,4:27]
    # temp2 = temp2.dropna()
    corrMatrix = temp2.corr()
    out_csv='../plots/fig6/All_kits_phenotype_table_parsed_8_to_9_HE_G3_R.csv'
    corrMatrix.to_csv(out_csv,index=False)
    print(out_csv,temp2.shape)

    plot_sns_correlation_matrix_diag(corrMatrix,'../plots/fig6/sns/8_to_9_G3.png')


    # 8 to 9 and G4
    temp = parsed_df.loc[parsed_df['Grouping'] == "8 to 9"]
    temp2 =  temp.loc[temp['Grading'] == "HE_G4"]
    temp2 = temp2.iloc[:,4:27]
    # temp2 = temp2.dropna()
    corrMatrix = temp2.corr()
    out_csv='../plots/fig6/All_kits_phenotype_table_parsed_8_to_9_HE_G4_R.csv'
    corrMatrix.to_csv(out_csv,index=False)
    print(out_csv,temp2.shape)
    plot_sns_correlation_matrix_diag(corrMatrix,'../plots/fig6/sns/8_to_9_G4.png')

    # 8 to 9 and Normal
    temp = parsed_df.loc[parsed_df['Grouping'] == "8 to 9"]
    temp2 =  temp.loc[temp['Grading'] == "HE_Normal"]
    temp2 = temp2.iloc[:,4:27]
    # temp2 = temp2.dropna()
    corrMatrix = temp2.corr()
    out_csv='../plots/fig6/All_kits_phenotype_table_parsed_8_to_9_HE_Normal_R.csv'
    corrMatrix.to_csv(out_csv,index=False)
    print(out_csv,temp2.shape)
    plot_sns_correlation_matrix_diag(corrMatrix,'../plots/fig6/sns/8_to_9_Normal.png')

    # 8 to 9 and Stroma
    temp = parsed_df.loc[parsed_df['Grouping'] == "8 to 9"]
    temp2 =  temp.loc[temp['Grading'] == "HE_Stroma"]
    temp2 = temp2.iloc[:,4:27]
    # temp2 = temp2.dropna()
    corrMatrix = temp2.corr()
    out_csv='../plots/fig6/All_kits_phenotype_table_parsed_8_to_9_HE_Stroma_R.csv'
    corrMatrix.to_csv(out_csv,index=False)
    print(out_csv,temp2.shape)
    plot_sns_correlation_matrix_diag(corrMatrix,'../plots/fig6/sns/8_to_9_Stroma.png')

    return

def plot_matplotlib_correlation_matrix(matrix,path_save):

    phenotypes = get_phenotype_list()

    # fig, axes = plt.subplots(figsize=(10 , 10))
    fig, axes = plt.subplots()
    im, _ = heatmap(matrix, phenotypes, phenotypes, ax=axes,
                    cmap="jet", cbarlabel="Pearson Correlation Coefficient R",f_size=7,R_matrix=True)
    # annotate_heatmap(im, valfmt="{x:.2f}", size=7)

    axes.set_title('Pearson Correlation Coefficient R')
    fig.tight_layout()
    plt.savefig(path_save,dpi=500)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return 


def plot_sns_correlation_matrix(parsed_df,path_save):

    phenotypes = get_phenotype_list()
    mask = np.triu(np.ones_like(parsed_df, dtype=np.bool))

    # fig, axes = plt.subplots(figsize=(10 , 10))
    fig, axes = plt.subplots()

    sns.heatmap(parsed_df, xticklabels=phenotypes, yticklabels=phenotypes, mask=mask, 
        vmin=-1, vmax=1,cmap='jet',linewidths=2)
    plt.setp(axes.get_xticklabels(), rotation=45, ha="right",
                 rotation_mode="anchor")

    axes.set_title('Pearson Correlation Coefficient R')
    fig.tight_layout()    
    plt.savefig(path_save,dpi=500)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return 


def plot_sns_correlation_matrix_diag(parsed_df,path_save):

    phenotypes = get_phenotype_list()
    mask = np.triu(np.ones_like(parsed_df, dtype=np.bool))

    # fig, axes = plt.subplots(figsize=(10 , 10))
    fig, axes = plt.subplots()

    ax=sns.heatmap(parsed_df, xticklabels=False, yticklabels=phenotypes, mask=mask, 
        vmin=-1, vmax=1,cmap='jet',linewidths=2,cbar=False)

    for i, label in enumerate(phenotypes):
        ax.text(i + 0.2, i + 0.5, label,ha="left",rotation_mode="anchor",  rotation=45)



    #axes.set_title('Pearson Correlation Coefficient R')
    fig.tight_layout()    
    plt.savefig(path_save,dpi=500)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return 




def plot_clustered_correlation_matrix(parsed_df,path_save):

    phenotypes = get_phenotype_list()
    parsed_df.columns = phenotypes
    parsed_df.index = phenotypes
    # print(parsed_df)


    dissimilarity = 1 - abs(parsed_df)
    dissimilarity=np.clip(dissimilarity,0,1)
    Z = linkage(squareform(dissimilarity), 'complete')



    # Clusterize the data
    threshold = 0.8
    labels = fcluster(Z, threshold, criterion='distance')

    # Show the cluster
    print(labels)




    # Keep the indices to sort labels
    labels_order = np.argsort(labels)

    # Build a new dataframe with the sorted columns
    for idx, i in enumerate(parsed_df.columns[labels_order]):
        if idx == 0:
            clustered = pd.DataFrame(parsed_df[i])
        else:
            df_to_append = pd.DataFrame(parsed_df[i])
            clustered = pd.concat([clustered, df_to_append], axis=1)




    plt.figure(figsize=(15,10))
    correlations = clustered.corr()
    sns.heatmap(round(correlations,2), cmap='RdBu', annot=True, 
                annot_kws={"size": 7}, vmin=-1, vmax=1);




 
    # c = corrplot.Corrplot(parsed_df)

    fig, axes = plt.subplots(figsize=(15,10))

    #v1 Square heatmap
    #sns.heatmap(round(parsed_df,2), cmap='RdBu', annot=True,annot_kws={"size": 7}, vmin=-1, vmax=1);

    #v2 dendogram


    dendrogram(Z, labels=parsed_df.columns, orientation='top', 
               leaf_rotation=90);





    # c.plot(colorbar=False, method='color',lower='color',cmap='jet',fontsize='7',grid='white')
#    axes.set_title('Pearson Correlation Coefficient R')
    plt.savefig(path_save,dpi=500)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return 



def plot_biokit_clustered_correlation_matrix(parsed_df,path_save):

    phenotypes = get_phenotype_list()
    parsed_df.columns = phenotypes
    parsed_df.index = phenotypes
    # print(parsed_df)
 
    c = corrplot.Corrplot(parsed_df)

    fig, axes = plt.subplots()
    c.plot(colorbar=False, method='color',lower='color',cmap='jet',fontsize='7',grid='white')
    axes.set_title('Pearson Correlation Coefficient R')
    plt.savefig(path_save,dpi=500)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return 


def plot_fig6_6_3_plus_3_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/6_3_plus_3_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)


    return


def plot_sns_fig6_6_3_plus_3_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/6_3_plus_3_WSI.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)
    
    return


def plot_biokit_fig6_6_3_plus_3_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/6_3_plus_3_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return


def plot_fig6_7_3_plus_4_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_3_plus_4_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_fig6_7_4_plus_3_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_4_plus_3_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return 

def plot_fig6_9_4_plus_5_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/9_4_plus_5_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return



def plot_sns_fig6_7_3_plus_4_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_3_plus_4_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return

def plot_sns_fig6_7_4_plus_3_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_4_plus_3_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return 

def plot_sns_fig6_9_4_plus_5_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/9_4_plus_5_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)


    return

def plot_biokit_fig6_7_3_plus_4_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_3_plus_4_WSI.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return

def plot_biokit_fig6_7_4_plus_3_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_4_plus_3_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return 

def plot_biokit_fig6_9_4_plus_5_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/9_4_plus_5_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)


    return


def plot_fig6_All_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/All_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_All_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/All_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_All_WSI():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/WSI/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/All_WSI.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return




def plot_fig6_6_3_plus_3_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/6_3_plus_3_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_6_3_plus_3_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/6_3_plus_3_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_6_3_plus_3_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/6_3_plus_3_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return




def plot_fig6_7_3_plus_4_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_3_plus_4_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_fig6_7_4_plus_3_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_4_plus_3_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return 

def plot_fig6_9_4_plus_5_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/9_4_plus_5_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return



def plot_sns_fig6_7_3_plus_4_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_3_plus_4_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return

def plot_sns_fig6_7_4_plus_3_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_4_plus_3_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return 

def plot_sns_fig6_9_4_plus_5_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/9_4_plus_5_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)


    return

def plot_biokit_fig6_7_3_plus_4_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_3_plus_4_Stroma.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return

def plot_biokit_fig6_7_4_plus_3_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_4_plus_3_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return 

def plot_biokit_fig6_9_4_plus_5_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/9_4_plus_5_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)


    return


def plot_fig6_All_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/All_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_All_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/All_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_All_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/All_Stroma.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return








def plot_fig6_6_3_plus_3_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/6_3_plus_3_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_6_3_plus_3_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/6_3_plus_3_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_6_3_plus_3_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/6_3_plus_3_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return




def plot_fig6_7_3_plus_4_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_3_plus_4_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_fig6_7_4_plus_3_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_4_plus_3_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return 

def plot_fig6_9_4_plus_5_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/9_4_plus_5_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return



def plot_sns_fig6_7_3_plus_4_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_3_plus_4_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return

def plot_sns_fig6_7_4_plus_3_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_4_plus_3_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return 

def plot_sns_fig6_9_4_plus_5_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/9_4_plus_5_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)


    return

def plot_biokit_fig6_7_3_plus_4_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_3_plus_4_G3.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return

def plot_biokit_fig6_7_4_plus_3_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_4_plus_3_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return 

def plot_biokit_fig6_9_4_plus_5_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/9_4_plus_5_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)


    return


def plot_fig6_All_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/All_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_All_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/All_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_All_G3():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G3/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/All_G3.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return








def plot_fig6_6_3_plus_3_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/6_3_plus_3_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_6_3_plus_3_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/6_3_plus_3_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_6_3_plus_3_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/6_3_plus_3_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return




def plot_fig6_7_3_plus_4_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_3_plus_4_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_fig6_7_4_plus_3_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_4_plus_3_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return 

def plot_fig6_9_4_plus_5_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/9_4_plus_5_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return



def plot_sns_fig6_7_3_plus_4_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_3_plus_4_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return

def plot_sns_fig6_7_4_plus_3_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_4_plus_3_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return 

def plot_sns_fig6_9_4_plus_5_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/9_4_plus_5_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)


    return

def plot_biokit_fig6_7_3_plus_4_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_3_plus_4_G4.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return

def plot_biokit_fig6_7_4_plus_3_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_4_plus_3_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return 

def plot_biokit_fig6_9_4_plus_5_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/9_4_plus_5_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)


    return


def plot_fig6_All_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/All_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_All_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/All_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_All_G4():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G4/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/All_G4.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return






def plot_fig6_6_3_plus_3_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/6_3_plus_3_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_6_3_plus_3_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/6_3_plus_3_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_6_3_plus_3_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/6_3_plus_3_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return




def plot_fig6_7_3_plus_4_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_3_plus_4_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_fig6_7_4_plus_3_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_4_plus_3_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return 

def plot_fig6_9_4_plus_5_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/9_4_plus_5_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return



def plot_sns_fig6_7_3_plus_4_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_3_plus_4_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return

def plot_sns_fig6_7_4_plus_3_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_4_plus_3_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return 

def plot_sns_fig6_9_4_plus_5_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/9_4_plus_5_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)


    return

def plot_biokit_fig6_7_3_plus_4_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_3_plus_4_G5.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return

def plot_biokit_fig6_7_4_plus_3_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_4_plus_3_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return 

def plot_biokit_fig6_9_4_plus_5_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/9_4_plus_5_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)


    return


def plot_fig6_All_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/All_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_All_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/All_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_All_G5():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_G5/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/All_G5.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return






def plot_fig6_6_3_plus_3_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/6_3_plus_3_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_6_3_plus_3_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/6_3_plus_3_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_6_3_plus_3_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_6_3_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/6_3_plus_3_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return




def plot_fig6_7_3_plus_4_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_3_plus_4_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_fig6_7_4_plus_3_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/7_4_plus_3_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return 

def plot_fig6_9_4_plus_5_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/9_4_plus_5_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return



def plot_sns_fig6_7_3_plus_4_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_3_plus_4_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return

def plot_sns_fig6_7_4_plus_3_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_4_plus_3_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return 

def plot_sns_fig6_9_4_plus_5_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/9_4_plus_5_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)


    return

def plot_biokit_fig6_7_3_plus_4_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_3_plus_4_Normal.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return

def plot_biokit_fig6_7_4_plus_3_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_7_4_plus_3_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/7_4_plus_3_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return 

def plot_biokit_fig6_9_4_plus_5_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_9_4_plus_5_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/9_4_plus_5_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)


    return


def plot_fig6_All_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/matplotlib/All_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_matplotlib_correlation_matrix(matrix,path_save)

    return

def plot_sns_fig6_All_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/All_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return


def plot_biokit_fig6_All_Normal():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
    path_save = '../plots/fig6/biokit/All_Normal.png'

    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_biokit_clustered_correlation_matrix(parsed_df,path_save)

    return



def plot_sns_diag_fig6_7_3_plus_4_Stroma():

    path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Stroma/Correlation_phenotype_All_kits_density_grading_wise_7_3_plus_4_Ultivue_Only.csv'
    path_save = '../plots/fig6/sns/7_3_plus_4_Stroma.png'
    
    matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
    plot_sns_correlation_matrix_diag(parsed_df,path_save)

    return




# def plot_cluster_fig6_All_Normal():

#     path_csv = '../data/TopHat_rosin_non_zero/corelation_heatmaps/All_kits_density/HE_Normal/Correlation_phenotype_All_kits_density_grading_wise_All_Ultivue_Only.csv'
#     path_save = '../plots/fig6/sns_clustered/All_Normal.png'

#     matrix,parsed_df=get_cell_density_correlation_matrix(path_csv)
#     plot_clustered_correlation_matrix(parsed_df,path_save)

#     return




def cluster_and_plot(temp_3_4,temp_4_3,temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold):

    print(temp_4_3.head())
    print(temp_3_4.head())
    print(temp_8_9.head())


    temp_8_9 = temp_8_9.iloc[:,3:26]
    temp_3_4 = temp_3_4.iloc[:,3:26]
    temp_4_3 = temp_4_3.iloc[:,3:26]

    phenotypes = get_phenotype_list()

    temp_8_9.columns = phenotypes
    
    temp_3_4.columns = phenotypes
    
    temp_4_3.columns = phenotypes
    

    print(temp_4_3.head())
    print(temp_3_4.head())
    print(temp_8_9.head())
    
    if ref==1:
        print("Reference is 3+4")
        data=temp_3_4      
        reference_string = '7(3+4)'
        

    elif ref==2:
        print("Reference is 4+3")
        data=temp_4_3
        reference_string = '7(4+3)'


    else:
        print("Reference is 8 to 9")
        data =temp_8_9
        reference_string = '8 to 9'





    correlations = data.corr()

    dissimilarity = 1 - abs(correlations)
    dissimilarity=np.clip(dissimilarity,0,1)
    Z = linkage(squareform(dissimilarity), 'complete')


    # Clusterize the data
    # threshold = 0.8
    labels = fcluster(Z, threshold, criterion='distance')

    # Show the cluster
    cluster_count=np.unique(np.array(labels))
    print('Threshold:'+str(threshold)+',#Clusters:'+str(cluster_count.size))

    #Dendograms
    fig, axes = plt.subplots(figsize=(15,8))
    dendrogram(Z, labels=data.columns, orientation='top', leaf_rotation=90);
    axes.set_title('Threshold:'+str(threshold)+', #Clusters='+str(cluster_count.size)+', Reference:'+reference_string+', , N='+str(data.shape[0]), size=15)
    fig.tight_layout()    
    plt.savefig(out_path_4,dpi=500)

    # Keep the indices to sort labels
    labels_order = np.argsort(labels)



    # Build a new dataframe with the sorted columns
    # for idx, i in enumerate(temp_3_4.columns[labels_order]):
    #     if idx == 0:
    #         clustered_3_4 = pd.DataFrame(temp_3_4[i])
    #     else:
    #         df_to_append = pd.DataFrame(temp_3_4[i])
    #         clustered_3_4 = pd.concat([clustered_3_4, df_to_append], axis=1)

    clustered_3_4 = temp_3_4.iloc[:, labels_order]

    # Build a new dataframe with the sorted columns
    # for idx, i in enumerate(temp_4_3.columns[labels_order]):
    #     if idx == 0:
    #         clustered_4_3 = pd.DataFrame(temp_4_3[i])
    #     else:
    #         df_to_append = pd.DataFrame(temp_4_3[i])
    #         clustered_4_3 = pd.concat([clustered_4_3, df_to_append], axis=1)

    clustered_4_3 = temp_4_3.iloc[:, labels_order]

    # Build a new dataframe with the sorted columns
    # for idx, i in enumerate(temp_8_9.columns[labels_order]):
    #     if idx == 0:
    #         clustered_8_9 = pd.DataFrame(temp_8_9[i])
    #     else:
    #         df_to_append = pd.DataFrame(temp_8_9[i])
    #         clustered_8_9 = pd.concat([clustered_8_9, df_to_append], axis=1)

    clustered_8_9 = temp_8_9.iloc[:, labels_order]

    #Making plots for all three cases    

    correlations_3_4 = clustered_3_4.corr()
    correlations_4_3 = clustered_4_3.corr()
    correlations_8_9 = clustered_8_9.corr()


    mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
    np.fill_diagonal(mask, False)

    # fig, axes = plt.subplots(figsize=(15,12))    
    # ax=sns.heatmap(correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=-1, vmax=1,linewidths=2,cbar=False);
    # for i, label in enumerate(correlations_3_4.columns):
    #     axes.text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes.set_yticklabels(axes.get_yticklabels(),size=15)
    # axes.set_xlabel('Pearson Correlation Coefficient R 7(3+4)'+' Reference:'+reference_string)
    # # axes.set_title('Pearson Correlation Coefficient R 7(3+4)'+' Reference:'+reference_string)
    # fig.tight_layout()    
    # plt.savefig(out_path_1,dpi=500)


    # fig, axes = plt.subplots(figsize=(15,12))
    # ax=sns.heatmap(correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False);
    # for i, label in enumerate(correlations_4_3.columns):
    #     axes.text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes.set_yticklabels(axes.get_yticklabels(),size=15)
    # axes.set_xlabel('Pearson Correlation Coefficient R 7(4+3)' +' Reference:'+reference_string)
    # # axes.set_title('Pearson Correlation Coefficient R 7(4+3)' +' Reference:'+reference_string)
    # fig.tight_layout()    
    # plt.savefig(out_path_2,dpi=500)


    # fig, axes = plt.subplots(figsize=(15,12))
    # ax=sns.heatmap(correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False);
    # for i, label in enumerate(correlations_8_9.columns):
    #     axes.text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes.set_yticklabels(axes.get_yticklabels(),size=15)
    # axes.set_xlabel('Pearson Correlation Coefficient R 8 to 9' +' Reference:'+reference_string)
    # # axes.set_title('Pearson Correlation Coefficient R 8 to 9' +' Reference:'+reference_string)
    # fig.tight_layout()    
    # plt.savefig(out_path_3,dpi=500)



    # fig, axes = plt.subplots(4,1,figsize=(12,45))
    fig, axes = plt.subplots(3,1,figsize=(12,30))

    #plt1
    sns.heatmap(correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[0]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('Pearson Correlation Coefficient R for 7(3+4)'+', Reference:'+reference_string+', N='+str(clustered_3_4.shape[0]), size=15)

    # plt2
    sns.heatmap(correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[1]);
    for i, label in enumerate(correlations_4_3.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('Pearson Correlation Coefficient R for 7(4+3)' +', Reference:'+reference_string+', N='+str(clustered_4_3.shape[0]), size=15)


    #plt3    
    sns.heatmap(correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[2]);
    for i, label in enumerate(correlations_8_9.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('Pearson Correlation Coefficient R for 8 to 9' +', Reference:'+reference_string+', N='+str(clustered_8_9.shape[0]), size=15)

    # #plt 4
    # dendrogram(Z, labels=data.columns, orientation='top', leaf_rotation=90,ax=axes[3]);
    # axes[3].set_title('Threshold:'+str(threshold)+', #Clusters='+str(cluster_count.size)+', Reference:'+reference_string)

    fig.tight_layout()    
    plt.savefig(out_path_5,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return cluster_count.size






def cluster_and_plot_across_threshold(input_df,threshold_list,out_path):

    input_df = input_df.iloc[:,3:26]
    phenotypes = get_phenotype_list()
    input_df.columns = phenotypes

    data=input_df      
    
    correlations = data.corr()



    dissimilarity = 1 - abs(correlations)
    dissimilarity=np.clip(dissimilarity,0,1)
    Z = linkage(squareform(dissimilarity), 'complete')

    for idx, t in enumerate(threshold_list):
        
        # Subplot idx + 1
        plt.subplot(5, 4, idx+1)
        
        # Calculate the cluster
        labels = fcluster(Z, t, criterion='distance')
        cluster_count=np.unique(np.array(labels))
        print('Threshold:'+str(t)+',#Clusters:'+str(cluster_count.size))


        # Keep the indices to sort labels
        labels_order = np.argsort(labels)

        # Build a new dataframe with the sorted columns
        for idx2, i in enumerate(data.columns[labels_order]):
            if idx2 == 0:
                clustered = pd.DataFrame(data[i])
            else:
                df_to_append = pd.DataFrame(data[i])
                clustered = pd.concat([clustered, df_to_append], axis=1)

#        clustered = pd.DataFrame(data.iloc[:, labels_order])
                
        # Plot the correlation heatmap
        correlations = clustered.corr()
        ax=sns.heatmap(correlations, cmap='RdBu', annot=False,  xticklabels=False,yticklabels=False, vmin=-1, vmax=1);
        plt.title("t: {}".format(round(t,2)) + ',#: '+str(cluster_count.size))


    plt.savefig(out_path,dpi=500)


    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return



def plot_clustered_heatmaps(parsed_df,tissue_type,out_folder):

    print('Tissue Type: ' + tissue_full_name(tissue_type))    

    start_time = time.time()

    out_csv_all=out_folder+'Cluster_counts_'+ tissue_type+'.csv'
    out_plot_all=out_folder+'Cluster_counts_'+ tissue_type+'.png'

    temp =  parsed_df.loc[parsed_df['Grading'] == tissue_type]
    # temp = temp.dropna()

    temp_3_4 =  temp.loc[temp['Grouping'] ==  "7(3+4)"]
    # temp_3_4 = temp_3_4.iloc[:,4:27]    
    #print(temp_3_4)    


    temp_4_3 =  temp.loc[temp['Grouping'] ==  "7(4+3)"]
    # temp_4_3 = temp_4_3.iloc[:,4:27]    
    #print(temp_4_3)    

    temp_8_9 =  temp.loc[temp['Grouping'] ==  "8 to 9"]
    # temp_8_9 = temp_8_9.iloc[:,4:27]    
    #print(temp_4_3)    

    threshold_list = np.round(np.arange(0.05,1.05, 0.05),2)
    # threshold_list =[0.1,0.2] #0.3,0.4,0.5,0.6,0.7,0.8,0.9,1]
    

    root_dir=out_folder+'sns_clustered/'

    if not os.path.exists(root_dir):
        os.makedirs(root_dir)
    

    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_3_plus_4_'+ tissue_type+'.csv'
    out_path=root_dir+'Clustered_7_3_plus_4_'+ tissue_type+'.png'
    temp_3_4.to_csv(out_csv,index=False)
    cluster_and_plot_across_threshold(temp_3_4,threshold_list,out_path)

    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_4_plus_3_'+ tissue_type+'.csv'
    out_path=root_dir+'Clustered_7_4_plus_3_'+ tissue_type+'.png'
    temp_4_3.to_csv(out_csv,index=False)
    cluster_and_plot_across_threshold(temp_4_3,threshold_list,out_path)

    out_csv=out_folder+'All_kits_phenotype_table_parsed_8_to_9_'+ tissue_type+'.csv'
    out_path=root_dir+'Clustered_8_to_9_'+ tissue_type+'.png'
    temp_8_9.to_csv(out_csv,index=False)
    cluster_and_plot_across_threshold(temp_8_9,threshold_list,out_path)

    threshold_list =[0.8]

    if os.path.exists(out_csv_all):
        df = pd.read_csv(out_csv_all)
        print('Reading saved CSV for lineplot')
    else:

        print('Computing CSV for lineplot')


        count_columns = ['threshold','#Clusters 7(3+4)','#Clusters 7(4+3)', '#Clusters 8 to 9']
        lst = []

        for threshold in threshold_list:
            start_time_iter = time.time()
            directory=root_dir+str(threshold)+'/'+tissue_type+'/'

            if not os.path.exists(directory):
                os.makedirs(directory)
    
            #cluster on 3+4 and plot all three. 
            ref =1
            out_path_1 = directory+tissue_type+'_7_3_plus_4_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_7_3_plus_4_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_7_3_plus_4_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_7_3_plus_4_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_7_3_plus_4_based_all.png'
            
            count_3_4 = cluster_and_plot(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold)


            #cluster on 4+3 and plot all three. 
            ref =2
            out_path_1 = directory+tissue_type+'_7_4_plus_3_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_7_4_plus_3_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_7_4_plus_3_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_7_4_plus_3_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_7_4_plus_3_based_all.png'
            
            count_4_3 = cluster_and_plot(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold)

            #cluster on 8 to 9 and plot all three. 
            ref =3
            out_path_1 = directory+tissue_type+'_8_to_9_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_8_to_9_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_8_to_9_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_8_to_9_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_8_to_9_based_all.png'
            
            count_8_9 =  cluster_and_plot(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold)
            lst.append([threshold,count_3_4,count_4_3,count_8_9])

            print('Threshold:'+str(threshold)+ ' Time taken: ' + str(datetime.timedelta(seconds=(time.time() - start_time_iter))))

        df = pd.DataFrame(lst,columns=count_columns)
        df.to_csv(out_csv_all,index=False)


    dfm = df.melt('threshold',var_name='Reference Groups',value_name='vals')        
    fig, axes = plt.subplots()
    colors = [ "black","blue","red"]
    sns.set_palette(sns.color_palette(colors))

    ax=sns.pointplot(x="threshold", y="vals", hue='Reference Groups', data=dfm)
    # ax=df.plot(x='threshold',y=['#Clusters 7(3+4)','#Clusters 7(4+3)', '#Clusters 8 to 9'],kind="bar")
    ax.set_title('Threshold vs Number of clusters for Tissue Type: ' + tissue_full_name(tissue_type))
    ax.set_xlabel('Threshold')
    ax.set_ylabel('#Clusters')

    fig.tight_layout()    
    plt.savefig(out_plot_all,dpi=500)
    print("Time taken: " + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\n\n')    
    return






def cluster_and_plot_across_threshold_spatial(input_df,threshold_list,out_path,phenotype_type):

    print(input_df.head())

    input_df = input_df.iloc[:,3:23]
    print(input_df.head())

    phenotypes = get_spatial_phenotype_list()
    print(phenotypes)
    input_df.columns = phenotypes

    data=input_df      
    
    correlations = data.corr()

    dissimilarity = 1 - abs(correlations)
    dissimilarity=np.clip(dissimilarity,0,1)
    Z = linkage(squareform(dissimilarity), 'complete')

    for idx, t in enumerate(threshold_list):
        
        # Subplot idx + 1
        plt.subplot(5, 4, idx+1)
        
        # Calculate the cluster
        labels = fcluster(Z, t, criterion='distance')
        cluster_count=np.unique(np.array(labels))
        print('Threshold:'+str(t)+',#Clusters:'+str(cluster_count.size))


        # Keep the indices to sort labels
        labels_order = np.argsort(labels)

        # Build a new dataframe with the sorted columns
        for idx2, i in enumerate(data.columns[labels_order]):
            if idx2 == 0:
                clustered = pd.DataFrame(data[i])
            else:
                df_to_append = pd.DataFrame(data[i])
                clustered = pd.concat([clustered, df_to_append], axis=1)

#        clustered = pd.DataFrame(data.iloc[:, labels_order])
                    
        # Plot the correlation heatmap
        correlations = clustered.corr()
        ax=sns.heatmap(correlations, cmap='RdBu', annot=False,  xticklabels=False,yticklabels=False, vmin=-1, vmax=1);
        plt.title("t: {}".format(round(t,2)) + ',#: '+str(cluster_count.size)+ phenotype_type)


    plt.savefig(out_path,dpi=500)


    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return





def cluster_and_plot_spatial(temp_3_4,temp_4_3,temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type):

    print(temp_4_3.head())
    print(temp_3_4.head())
    print(temp_8_9.head())


    temp_8_9 = temp_8_9.iloc[:,3:23]
    temp_3_4 = temp_3_4.iloc[:,3:23]
    temp_4_3 = temp_4_3.iloc[:,3:23]

    phenotypes = get_spatial_phenotype_list()

    temp_8_9.columns = phenotypes
    
    temp_3_4.columns = phenotypes
    
    temp_4_3.columns = phenotypes
    

    print(temp_4_3.head())
    print(temp_3_4.head())
    print(temp_8_9.head())
    
    if ref==1:
        print("Reference is 3+4")
        data=temp_3_4      
        reference_string = '7(3+4)'
    
    elif ref==2:
        print("Reference is 4+3")
        data=temp_4_3
        reference_string = '7(4+3)'

    else:
        print("Reference is 8 to 9")
        data =temp_8_9
        reference_string = '8 to 9'



    correlations = data.corr()

    dissimilarity = 1 - abs(correlations)
    dissimilarity=np.clip(dissimilarity,0,1)
    Z = linkage(squareform(dissimilarity), 'complete')


    # Clusterize the data
    # threshold = 0.8
    labels = fcluster(Z, threshold, criterion='distance')

    # Show the cluster
    cluster_count=np.unique(np.array(labels))
    print('Threshold:'+str(threshold)+',#Clusters:'+str(cluster_count.size))

    #Dendograms
    fig, axes = plt.subplots(figsize=(15,8))
    dendrogram(Z, labels=data.columns, orientation='top', leaf_rotation=90);
    axes.set_title('Threshold:'+str(threshold)+', #Clusters='+str(cluster_count.size)+', Reference:'+reference_string+' Spatial:'+ phenotype_type)
    fig.tight_layout()    
    plt.savefig(out_path_4,dpi=500)

    # Keep the indices to sort labels
    labels_order = np.argsort(labels)




    clustered_3_4 = temp_3_4.iloc[:, labels_order]

    clustered_4_3 = temp_4_3.iloc[:, labels_order]

    clustered_8_9 = temp_8_9.iloc[:, labels_order]

    #Making plots for all three cases    

    correlations_3_4 = clustered_3_4.corr()
    correlations_4_3 = clustered_4_3.corr()
    correlations_8_9 = clustered_8_9.corr()


    mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
    np.fill_diagonal(mask, False)





    # fig, axes = plt.subplots(4,1,figsize=(12,45))
    fig, axes = plt.subplots(3,1,figsize=(12,30))

    #plt1
    sns.heatmap(correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[0]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('Pearson Correlation Coefficient R for 7(3+4)'+', Reference:'+reference_string+ ', N='+str(temp_3_4.shape[0]), size=15)

    # plt2
    sns.heatmap(correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[1]);
    for i, label in enumerate(correlations_4_3.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('Pearson Correlation Coefficient R for 7(4+3)' +', Reference:'+reference_string+ ', N='+str(temp_4_3.shape[0]), size=15)


    #plt3    
    sns.heatmap(correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[2]);
    for i, label in enumerate(correlations_8_9.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('Pearson Correlation Coefficient R for 8 to 9' +', Reference:'+reference_string+ ', N='+str(temp_8_9.shape[0]), size=15)

    # #plt 4
    # dendrogram(Z, labels=data.columns, orientation='top', leaf_rotation=90,ax=axes[3]);
    # axes[3].set_title('Threshold:'+str(threshold)+', #Clusters='+str(cluster_count.size)+', Reference:'+reference_string)

    fig.tight_layout()    
    plt.savefig(out_path_5,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return cluster_count.size

def plot_clustered_heatmaps_spatial(parsed_df,tissue_type,phenotype_type,out_folder):

    print('Tissue Type: ' + tissue_full_name(tissue_type)+ ' Spatial Phenotype Type: '+ phenotype_type)    

    start_time = time.time()

    out_csv_all=out_folder+'Cluster_counts_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_plot_all=out_folder+'Cluster_counts_'+ tissue_type+'_'+phenotype_type+'.png'

    temp =  parsed_df.loc[parsed_df['Grading'] == tissue_type]
    # temp = temp.dropna()

    temp_3_4 =  temp.loc[temp['Grouping'] ==  "7(3+4)"]


    temp_4_3 =  temp.loc[temp['Grouping'] ==  "7(4+3)"]

    temp_8_9 =  temp.loc[temp['Grouping'] ==  "8 to 9"]

    threshold_list = np.round(np.arange(0.05,1.05, 0.05),2)
    # threshold_list =[0.1,0.2] #0.3,0.4,0.5,0.6,0.7,0.8,0.9,1]
    


    root_dir = out_folder+'sns_clustered_spatial_'+phenotype_type
    if not os.path.exists(root_dir):
        os.makedirs(root_dir)
    


    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir+'/Clustered_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.png'
    temp_3_4.to_csv(out_csv,index=False)
    cluster_and_plot_across_threshold_spatial(temp_3_4,threshold_list,out_path,phenotype_type)

    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir+'/Clustered_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.png'
    temp_4_3.to_csv(out_csv,index=False)
    cluster_and_plot_across_threshold_spatial(temp_4_3,threshold_list,out_path,phenotype_type)

    out_csv=out_folder+'All_kits_phenotype_table_parsed_8_to_9_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir+'/Clustered_8_to_9_'+ tissue_type+'_'+phenotype_type+'.png'
    temp_8_9.to_csv(out_csv,index=False)
    cluster_and_plot_across_threshold_spatial(temp_8_9,threshold_list,out_path,phenotype_type)

    threshold_list =[0.8]

    if os.path.exists(out_csv_all):
        df = pd.read_csv(out_csv_all)
        print('Reading saved CSV for lineplot')
    else:

        print('Computing CSV for lineplot')


        count_columns = ['threshold','#Clusters 7(3+4)','#Clusters 7(4+3)', '#Clusters 8 to 9']
        lst = []

        for threshold in threshold_list:
            start_time_iter = time.time()
            directory=root_dir+'/'+str(threshold)+'/'+tissue_type+'/'

            if not os.path.exists(directory):
                os.makedirs(directory)
    
            #cluster on 3+4 and plot all three. 
            ref =1
            out_path_1 = directory+tissue_type+'_7_3_plus_4_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_7_3_plus_4_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_7_3_plus_4_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_7_3_plus_4_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_7_3_plus_4_based_all.png'
            
            count_3_4 = cluster_and_plot_spatial(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type)


            #cluster on 4+3 and plot all three. 
            ref =2
            out_path_1 = directory+tissue_type+'_7_4_plus_3_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_7_4_plus_3_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_7_4_plus_3_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_7_4_plus_3_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_7_4_plus_3_based_all.png'
            
            count_4_3 = cluster_and_plot_spatial(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type)

            #cluster on 8 to 9 and plot all three. 
            ref =3
            out_path_1 = directory+tissue_type+'_8_to_9_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_8_to_9_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_8_to_9_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_8_to_9_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_8_to_9_based_all.png'
            
            count_8_9 =  cluster_and_plot_spatial(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type)
            lst.append([threshold,count_3_4,count_4_3,count_8_9])

            print('Threshold:'+str(threshold)+ ' Time taken: ' + str(datetime.timedelta(seconds=(time.time() - start_time_iter))))

        df = pd.DataFrame(lst,columns=count_columns)
        df.to_csv(out_csv_all,index=False)


    dfm = df.melt('threshold',var_name='Reference Groups',value_name='vals')        
    fig, axes = plt.subplots()
    colors = [ "black","blue","red"]
    sns.set_palette(sns.color_palette(colors))

    ax=sns.pointplot(x="threshold", y="vals", hue='Reference Groups', data=dfm)
    # ax=df.plot(x='threshold',y=['#Clusters 7(3+4)','#Clusters 7(4+3)', '#Clusters 8 to 9'],kind="bar")
    ax.set_title('Threshold vs Number of clusters for Tissue Type: ' + tissue_full_name(tissue_type))
    ax.set_xlabel('Threshold')
    ax.set_ylabel('#Clusters')

    fig.tight_layout()    
    plt.savefig(out_plot_all,dpi=500)
    print("Time taken: " + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\n\n')    
    return


def generate_tables_features_WSI(path_csv,out_csv_density,out_csv_mean_of_min,out_csv_mean_of_mean,out_csv_mean_of_neighbour_density_mm):

    df = pd.read_csv(path_csv)
    print(df.head())

    df.rename({'Grading':'Gleason_Score'}, axis=1, inplace=True)
    df.insert(len(df.columns),'Grading','WSI')
    print(df.head())


    data_mean_of_min = pd.read_csv('./filelists/list_columns_mean_of_min_WSI.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_min.head())
    # print('cols')

    l_mean_of_min = data_mean_of_min.iloc[:,0]
    l_mean_of_min = l_mean_of_min.to_numpy()
    print(l_mean_of_min)

    df_new = df.iloc[:,l_mean_of_min]


    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape)    

    df_new.insert(len(df_new.columns),'Grading','WSI')
    print(df_new.head())
    parsed_df = df_new
    parsed_df.insert(1,'Grading',parsed_df.pop('Grading'))
    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())


    parsed_df.to_csv(out_csv_mean_of_min,index=False)

    data_mean_of_mean = pd.read_csv('./filelists/list_columns_mean_of_mean_WSI.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_mean.head())
    # print('cols')

    l_mean_of_mean = data_mean_of_mean.iloc[:,0]
    l_mean_of_mean = l_mean_of_mean.to_numpy()
    print(l_mean_of_mean)


    df_new = df.iloc[:,l_mean_of_mean]
    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape) 
    df_new.insert(len(df_new.columns),'Grading','WSI')
    print(df_new.head())
    parsed_df = df_new
    parsed_df.insert(1,'Grading',parsed_df.pop('Grading'))
    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())


    parsed_df.to_csv(out_csv_mean_of_mean,index=False)

    data_mean_of_neighbour_density_mm = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm_WSI.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_neighbour_density_mm.head())
    # print('cols')

    l_mean_of_neighbour_density_mm = data_mean_of_neighbour_density_mm.iloc[:,0]
    l_mean_of_neighbour_density_mm = l_mean_of_neighbour_density_mm.to_numpy()
    print(l_mean_of_neighbour_density_mm)


    df_new = df.iloc[:,l_mean_of_neighbour_density_mm]


    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape)    
    df_new.insert(len(df_new.columns),'Grading','WSI')
    print(df_new.head())
    parsed_df = df_new
    parsed_df.insert(1,'Grading',parsed_df.pop('Grading'))
    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())

    parsed_df.to_csv(out_csv_mean_of_neighbour_density_mm,index=False)



    data_density = pd.read_csv('./filelists/list_columns_density_WSI.txt',header=None,delim_whitespace=True)
    # print(data_density.head())
    # print('cols')

    l_density = data_density.iloc[:,0]
    l_density = l_density.to_numpy()
    print(l_density)

    df_new = df.iloc[:,l_density]



    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail()) 
    print(df_new.shape)
    df_new.insert(len(df_new.columns),'Grading','WSI')
    print(df_new.head())
    parsed_df = df_new
    parsed_df.insert(1,'Grading',parsed_df.pop('Grading'))
    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())

    parsed_df.to_csv(out_csv_density,index=False)


    return


def generate_tables_features_prediction(path_csv,out_csv_density,out_csv_mean_of_min,out_csv_mean_of_mean,out_csv_mean_of_neighbour_density_mm):


    df = pd.read_csv(path_csv)
    # print(df.head())

    data_mean_of_min = pd.read_csv('./filelists/list_columns_mean_of_min.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_min.head())
    # print('cols')

    l_mean_of_min = data_mean_of_min.iloc[:,0]
    l_mean_of_min = l_mean_of_min.to_numpy()
    print(l_mean_of_min)


    df_new = df.iloc[:,l_mean_of_min]

    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape)


    #df_new = filter_rows_by_values(df_new,"Grouping",["6(3+3)"])
    df_new = filter_rows_by_values(df_new,"Grading",["HE_G5"])
    parsed_df = df_new.reset_index()

    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())


    parsed_df.to_csv(out_csv_mean_of_min,index=False)


    data_mean_of_mean = pd.read_csv('./filelists/list_columns_mean_of_mean.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_mean.head())
    # print('cols')

    l_mean_of_mean = data_mean_of_mean.iloc[:,0]
    l_mean_of_mean = l_mean_of_mean.to_numpy()
    print(l_mean_of_mean)


    df_new = df.iloc[:,l_mean_of_mean]

    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape)


    #df_new = filter_rows_by_values(df_new,"Grouping",["6(3+3)"])
    df_new = filter_rows_by_values(df_new,"Grading",["HE_G5"])
    parsed_df = df_new.reset_index()

    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())


    parsed_df.to_csv(out_csv_mean_of_mean,index=False)




    data_mean_of_neighbour_density_mm = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_neighbour_density_mm.head())
    # print('cols')

    l_mean_of_neighbour_density_mm = data_mean_of_neighbour_density_mm.iloc[:,0]
    l_mean_of_neighbour_density_mm = l_mean_of_neighbour_density_mm.to_numpy()
    print(l_mean_of_neighbour_density_mm)


    df_new = df.iloc[:,l_mean_of_neighbour_density_mm]



    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape)


    #df_new = filter_rows_by_values(df_new,"Grouping",["6(3+3)"])
    df_new = filter_rows_by_values(df_new,"Grading",["HE_G5"])
    parsed_df = df_new.reset_index()

    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())


    parsed_df.to_csv(out_csv_mean_of_neighbour_density_mm,index=False)



    data_density = pd.read_csv('./filelists/list_columns_density.txt',header=None,delim_whitespace=True)
    # print(data_density.head())
    # print('cols')

    l_density = data_density.iloc[:,0]
    l_density = l_density.to_numpy()
    print(l_density)

    df_new = df.iloc[:,l_density]

    # i=0
    # for col in df_new.columns:
    #     print(i,col)
    #     i = i + 1 
    # print(df_new.head())

    df_new['Grouping'] = df_new['Gleason_Score'].apply(group_GS)
    print(df_new.head())
    print(df_new.tail())
    print(df_new.shape)
    

    #df_new = filter_rows_by_values(df_new,"Grouping",["6(3+3)"])
    df_new = filter_rows_by_values(df_new,"Grading",["HE_G5"])
    parsed_df = df_new.reset_index()
    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())


    parsed_df.to_csv(out_csv_density,index=False)



    return

def run_default_plots():

    #r=800 pixels
    path_csv_prediction = '../data/TopHat_rosin_non_zero/across_prediction_WSI/All_kits_phenotype_table.csv'
    path_csv_WSI = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'


    out_folder = '../plots/fig_clusters_heatmap_800/'
    out_csv_density=out_folder+'All_kits_phenotype_table_parsed_800.csv'
    out_csv_density_WSI=out_folder+'All_kits_phenotype_table_parsed_WSI_800.csv'


    out_csv_mean_of_min=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_800.csv'
    out_csv_mean_of_mean=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_800.csv'
    out_csv_mean_of_neighbour_density_mm=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_800.csv'

    out_csv_mean_of_min_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI_800.csv'
    out_csv_mean_of_mean_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI_800.csv'
    out_csv_mean_of_neighbour_density_mm_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI_800.csv'


    generate_tables_features_prediction(path_csv_prediction,out_csv_density,out_csv_mean_of_min,out_csv_mean_of_mean,out_csv_mean_of_neighbour_density_mm)
    generate_tables_features_WSI(path_csv_WSI,out_csv_density_WSI,out_csv_mean_of_min_WSI,out_csv_mean_of_mean_WSI,out_csv_mean_of_neighbour_density_mm_WSI)

    #Cell Density feature
    #Prediction data heatmap

    # #Density phenotype clustering
    # #this file has been generated by generate_tables_features_prediction() above.
    
    in_csv=out_csv_density #out_folder+'All_kits_phenotype_table_parsed.csv' 
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    # print(df.head())

    plot_clustered_heatmaps(df,"HE_G3",out_folder)    
    plot_clustered_heatmaps(df,"HE_G4",out_folder)    
    plot_clustered_heatmaps(df,"HE_Normal",out_folder)    
    plot_clustered_heatmaps(df,"HE_Stroma",out_folder)    

    #Whole Slide Image data heatmap
    #Density phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.
    
    in_csv=out_csv_density_WSI #out_folder+'All_kits_phenotype_table_parsed_WSI.csv' 
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps(df,"WSI",out_folder)    


    #Spatial features

    #Prediction data heatmap
    # Spatial Nearest neighbour  phenotype clustering
    # # this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_min #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_min_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_min_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_min_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_min_800",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_mean     #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_mean_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_mean_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_mean_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_mean_800",out_folder)    

    # #Spatial Mean neighbour density  phenotype clustering
    # # #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_neighbour_density_mm #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_neighbour_density_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_neighbour_density_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_neighbour_density_800",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_neighbour_density_800",out_folder)    

    #Whole Slide Image data heatmap

    #Spatial Nearest neighbour  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv=out_csv_mean_of_min_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_min_800",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_mean_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_mean_800",out_folder)    

    #Spatial Mean neighbour density  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_neighbour_density_mm_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_neighbour_density_800",out_folder)   

    return 

def run_radius_200_plots():

    #r=200 pixels
    path_csv_prediction = '../data/20220524_TopHat_rosin_non_zero_200_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI = '../data/20220524_TopHat_rosin_non_zero_200/All_kits_phenotype_table_rosin_non_zero_20201201_200_parsed.csv'


    out_folder = '../plots/fig_clusters_heatmap_200/'
    out_csv_density=out_folder+'All_kits_phenotype_table_parsed_200.csv'
    out_csv_density_WSI=out_folder+'All_kits_phenotype_table_parsed_WSI_200.csv'


    out_csv_mean_of_min=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_200.csv'
    out_csv_mean_of_mean=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_200.csv'
    out_csv_mean_of_neighbour_density_mm=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_200.csv'

    out_csv_mean_of_min_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI_200.csv'
    out_csv_mean_of_mean_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI_200.csv'
    out_csv_mean_of_neighbour_density_mm_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI_200.csv'


    generate_tables_features_prediction(path_csv_prediction,out_csv_density,out_csv_mean_of_min,out_csv_mean_of_mean,out_csv_mean_of_neighbour_density_mm)
    generate_tables_features_WSI(path_csv_WSI,out_csv_density_WSI,out_csv_mean_of_min_WSI,out_csv_mean_of_mean_WSI,out_csv_mean_of_neighbour_density_mm_WSI)

    #Spatial features

    #Prediction data heatmap
    # Spatial Nearest neighbour  phenotype clustering
    # # this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_min #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_min_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_min_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_min_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_min_200",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_mean     #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_mean_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_mean_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_mean_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_mean_200",out_folder)    

    # #Spatial Mean neighbour density  phenotype clustering
    # # #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_neighbour_density_mm #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_neighbour_density_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_neighbour_density_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_neighbour_density_200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_neighbour_density_200",out_folder)    

    #Whole Slide Image data heatmap

    #Spatial Nearest neighbour  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv=out_csv_mean_of_min_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_min_200",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_mean_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_mean_200",out_folder)    

    #Spatial Mean neighbour density  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_neighbour_density_mm_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_neighbour_density_200",out_folder)   

    return 

def run_radius_400_plots():

    #r=400 pixels
    path_csv_prediction = '../data/20220524_TopHat_rosin_non_zero_400_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI = '../data/20220524_TopHat_rosin_non_zero_400/All_kits_phenotype_table_rosin_non_zero_20201201_400_parsed.csv'


    out_folder = '../plots/fig_clusters_heatmap_400/'
    out_csv_density=out_folder+'All_kits_phenotype_table_parsed_400.csv'
    out_csv_density_WSI=out_folder+'All_kits_phenotype_table_parsed_WSI_400.csv'


    out_csv_mean_of_min=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_400.csv'
    out_csv_mean_of_mean=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_400.csv'
    out_csv_mean_of_neighbour_density_mm=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_400.csv'

    out_csv_mean_of_min_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI_400.csv'
    out_csv_mean_of_mean_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI_400.csv'
    out_csv_mean_of_neighbour_density_mm_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI_400.csv'


    generate_tables_features_prediction(path_csv_prediction,out_csv_density,out_csv_mean_of_min,out_csv_mean_of_mean,out_csv_mean_of_neighbour_density_mm)
    generate_tables_features_WSI(path_csv_WSI,out_csv_density_WSI,out_csv_mean_of_min_WSI,out_csv_mean_of_mean_WSI,out_csv_mean_of_neighbour_density_mm_WSI)

   


    #Spatial features

    #Prediction data heatmap
    # Spatial Nearest neighbour  phenotype clustering
    # # this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_min #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_min_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_min_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_min_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_min_400",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_mean     #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_mean_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_mean_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_mean_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_mean_400",out_folder)    

    # #Spatial Mean neighbour density  phenotype clustering
    # # #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_neighbour_density_mm #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_neighbour_density_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_neighbour_density_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_neighbour_density_400",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_neighbour_density_400",out_folder)    

    #Whole Slide Image data heatmap

    #Spatial Nearest neighbour  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv=out_csv_mean_of_min_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_min_400",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_mean_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_mean_400",out_folder)    

    #Spatial Mean neighbour density  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_neighbour_density_mm_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_neighbour_density_400",out_folder)   

    return 


def run_radius_1200_plots():

    #r=1200 pixels
    path_csv_prediction = '../data/20220524_TopHat_rosin_non_zero_1200_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI = '../data/20220524_TopHat_rosin_non_zero_1200/All_kits_phenotype_table_rosin_non_zero_20201201_1200_parsed.csv'


    out_folder = '../plots/fig_clusters_heatmap_1200/'
    out_csv_density=out_folder+'All_kits_phenotype_table_parsed_1200.csv'
    out_csv_density_WSI=out_folder+'All_kits_phenotype_table_parsed_WSI_1200.csv'


    out_csv_mean_of_min=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_1200.csv'
    out_csv_mean_of_mean=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_1200.csv'
    out_csv_mean_of_neighbour_density_mm=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_1200.csv'

    out_csv_mean_of_min_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI_1200.csv'
    out_csv_mean_of_mean_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI_1200.csv'
    out_csv_mean_of_neighbour_density_mm_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI_1200.csv'


    generate_tables_features_prediction(path_csv_prediction,out_csv_density,out_csv_mean_of_min,out_csv_mean_of_mean,out_csv_mean_of_neighbour_density_mm)
    generate_tables_features_WSI(path_csv_WSI,out_csv_density_WSI,out_csv_mean_of_min_WSI,out_csv_mean_of_mean_WSI,out_csv_mean_of_neighbour_density_mm_WSI)

   


    #Spatial features

    #Prediction data heatmap
    # Spatial Nearest neighbour  phenotype clustering
    # # this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_min #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_min_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_min_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_min_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_min_1200",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_mean     #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_mean_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_mean_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_mean_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_mean_1200",out_folder)    

    # #Spatial Mean neighbour density  phenotype clustering
    # # #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_neighbour_density_mm #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_neighbour_density_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_neighbour_density_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_neighbour_density_1200",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_neighbour_density_1200",out_folder)    

    #Whole Slide Image data heatmap

    #Spatial Nearest neighbour  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv=out_csv_mean_of_min_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_min_1200",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_mean_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_mean_1200",out_folder)    

    #Spatial Mean neighbour density  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_neighbour_density_mm_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_neighbour_density_1200",out_folder)   

    return 




def run_radius_1600_plots():

    #r=1600 pixels
    path_csv_prediction = '../data/20220524_TopHat_rosin_non_zero_1600_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI = '../data/20220524_TopHat_rosin_non_zero_1600/All_kits_phenotype_table_rosin_non_zero_20201201_1600_parsed.csv'


    out_folder = '../plots/fig_clusters_heatmap_1600/'
    out_csv_density=out_folder+'All_kits_phenotype_table_parsed_1600.csv'
    out_csv_density_WSI=out_folder+'All_kits_phenotype_table_parsed_WSI_1600.csv'


    out_csv_mean_of_min=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_1600.csv'
    out_csv_mean_of_mean=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_1600.csv'
    out_csv_mean_of_neighbour_density_mm=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_1600.csv'

    out_csv_mean_of_min_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI_1600.csv'
    out_csv_mean_of_mean_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI_1600.csv'
    out_csv_mean_of_neighbour_density_mm_WSI=out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI_1600.csv'


    generate_tables_features_prediction(path_csv_prediction,out_csv_density,out_csv_mean_of_min,out_csv_mean_of_mean,out_csv_mean_of_neighbour_density_mm)
    generate_tables_features_WSI(path_csv_WSI,out_csv_density_WSI,out_csv_mean_of_min_WSI,out_csv_mean_of_mean_WSI,out_csv_mean_of_neighbour_density_mm_WSI)

   


    #Spatial features

    #Prediction data heatmap
    # Spatial Nearest neighbour  phenotype clustering
    # # this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_min #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_min_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_min_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_min_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_min_1600",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_mean     #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_mean_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_mean_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_mean_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_mean_1600",out_folder)    

    # #Spatial Mean neighbour density  phenotype clustering
    # # #this file has been generated by generate_tables_features_prediction() above.

    in_csv=out_csv_mean_of_neighbour_density_mm #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed.csv'
    df = pd.read_csv(in_csv)
    df=df.drop(columns=['index'])
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_neighbour_density_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_neighbour_density_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_neighbour_density_1600",out_folder)    
    plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_neighbour_density_1600",out_folder)    

    #Whole Slide Image data heatmap

    #Spatial Nearest neighbour  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv=out_csv_mean_of_min_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_min_1600",out_folder)    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_mean_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_mean_1600",out_folder)    

    #Spatial Mean neighbour density  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv= out_csv_mean_of_neighbour_density_mm_WSI #out_folder+'All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_neighbour_density_1600",out_folder)   

    return 




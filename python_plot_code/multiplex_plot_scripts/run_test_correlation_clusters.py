from inspect import currentframe, getframeinfo
import os
import pandas as pd

# from plot_utils_correlation import plot_fig6_All_WSI,plot_fig6_6_3_plus_3_WSI, plot_fig6_6_3_plus_3_Stroma
# from plot_utils_correlation import plot_sns_fig6_All_WSI,plot_sns_fig6_6_3_plus_3_WSI, plot_sns_fig6_6_3_plus_3_Stroma
# from plot_utils_correlation import plot_biokit_fig6_All_WSI, plot_biokit_fig6_6_3_plus_3_WSI, plot_biokit_fig6_6_3_plus_3_Stroma

# from plot_utils_correlation import plot_fig6_7_3_plus_4_WSI,plot_fig6_7_4_plus_3_WSI,plot_fig6_9_4_plus_5_WSI
# from plot_utils_correlation import plot_sns_fig6_7_3_plus_4_WSI,plot_sns_fig6_7_4_plus_3_WSI,plot_sns_fig6_9_4_plus_5_WSI
# from plot_utils_correlation import plot_biokit_fig6_7_3_plus_4_WSI,plot_biokit_fig6_7_4_plus_3_WSI,plot_biokit_fig6_9_4_plus_5_WSI

from plot_utils_correlation import plot_sns_fig6_6_3_plus_3_WSI, plot_sns_fig6_7_3_plus_4_WSI, plot_sns_fig6_7_4_plus_3_WSI, plot_sns_fig6_9_4_plus_5_WSI, plot_sns_fig6_All_WSI, plot_sns_fig6_6_3_plus_3_Stroma, plot_sns_fig6_7_3_plus_4_Stroma, plot_sns_fig6_7_4_plus_3_Stroma, plot_sns_fig6_9_4_plus_5_Stroma, plot_sns_fig6_All_Stroma, plot_sns_fig6_6_3_plus_3_G3, plot_sns_fig6_7_3_plus_4_G3, plot_sns_fig6_7_4_plus_3_G3, plot_sns_fig6_9_4_plus_5_G3, plot_sns_fig6_All_G3, plot_sns_fig6_6_3_plus_3_G4, plot_sns_fig6_7_3_plus_4_G4, plot_sns_fig6_7_4_plus_3_G4, plot_sns_fig6_9_4_plus_5_G4, plot_sns_fig6_All_G4, plot_sns_fig6_6_3_plus_3_G5, plot_sns_fig6_7_3_plus_4_G5, plot_sns_fig6_7_4_plus_3_G5, plot_sns_fig6_9_4_plus_5_G5, plot_sns_fig6_All_G5, plot_sns_fig6_6_3_plus_3_Normal, plot_sns_fig6_7_3_plus_4_Normal, plot_sns_fig6_7_4_plus_3_Normal, plot_sns_fig6_9_4_plus_5_Normal, plot_sns_fig6_All_Normal
from plot_utils_correlation import plot_fig6_6_3_plus_3_WSI, plot_fig6_7_3_plus_4_WSI, plot_fig6_7_4_plus_3_WSI, plot_fig6_9_4_plus_5_WSI, plot_fig6_All_WSI, plot_fig6_6_3_plus_3_Stroma, plot_fig6_7_3_plus_4_Stroma, plot_fig6_7_4_plus_3_Stroma, plot_fig6_9_4_plus_5_Stroma, plot_fig6_All_Stroma, plot_fig6_6_3_plus_3_G3, plot_fig6_7_3_plus_4_G3, plot_fig6_7_4_plus_3_G3, plot_fig6_9_4_plus_5_G3, plot_fig6_All_G3, plot_fig6_6_3_plus_3_G4, plot_fig6_7_3_plus_4_G4, plot_fig6_7_4_plus_3_G4, plot_fig6_9_4_plus_5_G4, plot_fig6_All_G4, plot_fig6_6_3_plus_3_G5, plot_fig6_7_3_plus_4_G5, plot_fig6_7_4_plus_3_G5, plot_fig6_9_4_plus_5_G5, plot_fig6_All_G5, plot_fig6_6_3_plus_3_Normal, plot_fig6_7_3_plus_4_Normal, plot_fig6_7_4_plus_3_Normal, plot_fig6_9_4_plus_5_Normal, plot_fig6_All_Normal
from plot_utils_correlation import plot_biokit_fig6_6_3_plus_3_WSI, plot_biokit_fig6_7_3_plus_4_WSI, plot_biokit_fig6_7_4_plus_3_WSI, plot_biokit_fig6_9_4_plus_5_WSI, plot_biokit_fig6_All_WSI, plot_biokit_fig6_6_3_plus_3_Stroma, plot_biokit_fig6_7_3_plus_4_Stroma, plot_biokit_fig6_7_4_plus_3_Stroma, plot_biokit_fig6_9_4_plus_5_Stroma, plot_biokit_fig6_All_Stroma, plot_biokit_fig6_6_3_plus_3_G3, plot_biokit_fig6_7_3_plus_4_G3, plot_biokit_fig6_7_4_plus_3_G3, plot_biokit_fig6_9_4_plus_5_G3, plot_biokit_fig6_All_G3, plot_biokit_fig6_6_3_plus_3_G4, plot_biokit_fig6_7_3_plus_4_G4, plot_biokit_fig6_7_4_plus_3_G4, plot_biokit_fig6_9_4_plus_5_G4, plot_biokit_fig6_All_G4, plot_biokit_fig6_6_3_plus_3_G5, plot_biokit_fig6_7_3_plus_4_G5, plot_biokit_fig6_7_4_plus_3_G5, plot_biokit_fig6_9_4_plus_5_G5, plot_biokit_fig6_All_G5, plot_biokit_fig6_6_3_plus_3_Normal, plot_biokit_fig6_7_3_plus_4_Normal, plot_biokit_fig6_7_4_plus_3_Normal, plot_biokit_fig6_9_4_plus_5_Normal, plot_biokit_fig6_All_Normal


from plot_utils_correlation import generate_and_plot_R_matrix, plot_clustered_heatmaps,plot_clustered_heatmaps_spatial

from plot_utils_functions import get_spatial_phenotype_list,group_GS,filter_rows_by_values

import numpy as np
import time
import datetime

def generate_tables_features_WSI(path_csv):

    df = pd.read_csv(path_csv)
    print(df.head())

    df.rename({'Grading':'Gleason_Score'}, axis=1, inplace=True)
    df.insert(len(df.columns),'Grading','WSI')
    print(df.head())


    #iterating the columns
    # i=0
    # for col in df.columns:
    #     print(i,col)
    #     i = i + 1 

    data_mean_of_min = pd.read_csv('./filelists/list_columns_mean_of_min_WSI.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_min.head())
    # print('cols')

    l_mean_of_min = data_mean_of_min.iloc[:,0]
    l_mean_of_min = l_mean_of_min.to_numpy()
    print(l_mean_of_min)

    df_new = df.iloc[:,l_mean_of_min]

    # i=0
    # for col in df_new.columns:
    #     print(i,col)
    #     i = i + 1 
    # print(df_new.head())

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

    out_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI.csv'
    parsed_df.to_csv(out_csv,index=False)

    data_mean_of_mean = pd.read_csv('./filelists/list_columns_mean_of_mean_WSI.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_mean.head())
    # print('cols')

    l_mean_of_mean = data_mean_of_mean.iloc[:,0]
    l_mean_of_mean = l_mean_of_mean.to_numpy()
    print(l_mean_of_mean)


    df_new = df.iloc[:,l_mean_of_mean]

    # i=0
    # for col in df_new.columns:
    #     print(i,col)
    #     i = i + 1 
    # print(df_new.head())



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

    out_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI.csv'
    parsed_df.to_csv(out_csv,index=False)

    data_mean_of_neighbour_density_mm = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm_WSI.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_neighbour_density_mm.head())
    # print('cols')

    l_mean_of_neighbour_density_mm = data_mean_of_neighbour_density_mm.iloc[:,0]
    l_mean_of_neighbour_density_mm = l_mean_of_neighbour_density_mm.to_numpy()
    print(l_mean_of_neighbour_density_mm)


    df_new = df.iloc[:,l_mean_of_neighbour_density_mm]

    # i=0
    # for col in df_new.columns:
    #     print(i,col)
    #     i = i + 1 
    # print(df_new.head())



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

    out_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI.csv'
    parsed_df.to_csv(out_csv,index=False)



    data_density = pd.read_csv('./filelists/list_columns_density_WSI.txt',header=None,delim_whitespace=True)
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
    df_new.insert(len(df_new.columns),'Grading','WSI')
    print(df_new.head())
    parsed_df = df_new
    parsed_df.insert(1,'Grading',parsed_df.pop('Grading'))
    print(parsed_df.head())
    print(parsed_df.shape)
    print(parsed_df['Grouping'].unique())
    print(parsed_df['Grading'].unique())
    print(parsed_df['Gleason_Score'].unique())

    out_csv='../plots/fig6/All_kits_phenotype_table_parsed_WSI.csv'
    parsed_df.to_csv(out_csv,index=False)


    return


def generate_tables_features_prediction(path_csv):

    df = pd.read_csv(path_csv)
    # print(df.head())


    # #iterating the columns
    # i=0
    # for col in df.columns:
    #     print(i,col)
    #     i = i + 1 

    data_mean_of_min = pd.read_csv('./filelists/list_columns_mean_of_min.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_min.head())
    # print('cols')

    l_mean_of_min = data_mean_of_min.iloc[:,0]
    l_mean_of_min = l_mean_of_min.to_numpy()
    print(l_mean_of_min)


    df_new = df.iloc[:,l_mean_of_min]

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

    out_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_min_table_parsed.csv'
    parsed_df.to_csv(out_csv,index=False)




    data_mean_of_mean = pd.read_csv('./filelists/list_columns_mean_of_mean.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_mean.head())
    # print('cols')

    l_mean_of_mean = data_mean_of_mean.iloc[:,0]
    l_mean_of_mean = l_mean_of_mean.to_numpy()
    print(l_mean_of_mean)


    df_new = df.iloc[:,l_mean_of_mean]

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

    out_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_mean_table_parsed.csv'
    parsed_df.to_csv(out_csv,index=False)




    data_mean_of_neighbour_density_mm = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm.txt',header=None,delim_whitespace=True)
    # print(data_mean_of_neighbour_density_mm.head())
    # print('cols')

    l_mean_of_neighbour_density_mm = data_mean_of_neighbour_density_mm.iloc[:,0]
    l_mean_of_neighbour_density_mm = l_mean_of_neighbour_density_mm.to_numpy()
    print(l_mean_of_neighbour_density_mm)


    df_new = df.iloc[:,l_mean_of_neighbour_density_mm]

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

    out_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed.csv'
    parsed_df.to_csv(out_csv,index=False)



    data_density = pd.read_csv('./filelists/list_columns_density.txt',header=None,delim_whitespace=True)
    # print(data_density.head())
    # print('cols')

    l_density = data_density.iloc[:,0]
    l_density = l_density.to_numpy()
    print(l_density)

    df_new = df.iloc[:,l_density]

    i=0
    for col in df_new.columns:
        print(i,col)
        i = i + 1 
    print(df_new.head())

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

    out_csv='../plots/fig6/All_kits_phenotype_table_parsed.csv'
    parsed_df.to_csv(out_csv,index=False)



    return

if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()



    # path_csv = '../data/TopHat_rosin_non_zero/across_prediction_WSI/All_kits_phenotype_table.csv'
    # generate_tables_features_prediction(path_csv)


    # path_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    # generate_tables_features_WSI(path_csv)


    # #Density phenotype clustering
    # #this file has been generated by generate_tables_features_prediction() in plot_utils_correlation.py
    
    # in_csv='../plots/fig6/All_kits_phenotype_table_parsed.csv' 
    # df = pd.read_csv(in_csv)
    # df=df.drop(columns=['index'])
    # # print(df.head())

    # plot_clustered_heatmaps(df,"HE_G3")    
    # plot_clustered_heatmaps(df,"HE_G4")    
    # plot_clustered_heatmaps(df,"HE_Normal")    
    # plot_clustered_heatmaps(df,"HE_Stroma")    


    # Spatial Nearest neighbour  phenotype clustering
    # # this file has been generated by generate_tables_features_prediction() above.

    # in_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_min_table_parsed.csv'
    # df = pd.read_csv(in_csv)
    # df=df.drop(columns=['index'])
    # print(df.head())

    # plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_min")    
    # plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_min")    
    # plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_min")    
    # plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_min")    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_prediction() above.



    # in_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_mean_table_parsed.csv'
    # df = pd.read_csv(in_csv)
    # df=df.drop(columns=['index'])
    # print(df.head())

    # plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_mean")    
    # plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_mean")    
    # plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_mean")    
    # plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_mean")    

    # #Spatial Mean neighbour density  phenotype clustering
    # # #this file has been generated by generate_tables_features_prediction() above.

    # in_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed.csv'
    # df = pd.read_csv(in_csv)
    # df=df.drop(columns=['index'])
    # print(df.head())

    # plot_clustered_heatmaps_spatial(df,"HE_G3","mean_of_neighbour_density")    
    # plot_clustered_heatmaps_spatial(df,"HE_G4","mean_of_neighbour_density")    
    # plot_clustered_heatmaps_spatial(df,"HE_Normal","mean_of_neighbour_density")    
    # plot_clustered_heatmaps_spatial(df,"HE_Stroma","mean_of_neighbour_density")    



    #Whole Slide Image data heatmap
    #Density phenotype clustering
    #this file has been generated by generate_tables_features_WSI() in plot_utils_correlation.py
    
    in_csv='../plots/fig6/All_kits_phenotype_table_parsed_WSI.csv' 
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps(df,"WSI")    


    #Spatial Nearest neighbour  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_min_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_min")    

    #Spatial Mean neighbour distance  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.



    in_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_mean_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_mean")    

    #Spatial Mean neighbour density  phenotype clustering
    #this file has been generated by generate_tables_features_WSI() above.

    in_csv='../plots/fig6/All_kits_spatial_phenotype_mean_of_neighbour_density_mm_table_parsed_WSI.csv'
    df = pd.read_csv(in_csv)
    print(df.head())

    plot_clustered_heatmaps_spatial(df,"WSI","mean_of_neighbour_density")    




    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   

 
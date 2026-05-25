from inspect import currentframe, getframeinfo
import os
import pandas as pd

import sys

# from data_consolidation_plot_utils import plot_radius_wise_feature_group_plots
import numpy as np
import time
import datetime

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe
import seaborn as sns

import umap
import umap.plot

import argparse


from plot_utils_functions import filter_rows_by_values, print_column_names


sys.path.insert(0, '../../BII_Hwee_Kuan_VCFfiles/scripts/')
#These libraries are needed for UMAP analysis.

from UMAP_utils import  draw_umap, draw_umap_grid,draw_umap_high_dim,draw_umap_supervised

from benchmark_utils import run_supervised_umap, get_train_val_test_splits,run_supervised_umap_all_splits


def parse_mux_for_umap(all_mux_data,label_type):
    all_mux_data_t = all_mux_data.copy()

    # all_mux_data.to_csv('t_data.csv')
    all_mux_data_t = all_mux_data_t.dropna( axis=0) 
    
    # all_mux_data_t.to_csv('t_data_no_NA.csv')

    last_index = all_mux_data_t.shape[1]
    print("last_index: \n",last_index)
    
    num_samples = all_mux_data_t.shape[0]
    print('Num samples\n ', num_samples)

   
    #Convert to Numpy for subsequent processing
    

    if label_type in "Tissue_Type":
        dict_to_translate = {"HE_Stroma":1,"HE_Normal":2,"HE_G3":3,"HE_G4":4}

    if label_type in "GS_Grouping":        
        dict_to_translate = {"6(3+3)":1,"7(3+4)":2,"7(4+3)":3,"8 to 9":4}

    if label_type in "Local_Recurrence_Grouping":
        all_mux_data_t = filter_rows_by_values(all_mux_data_t, label_type,['Unkown'])
        dict_to_translate = {"No Local Recurrence":1, "Local Recurrence":2}

    if label_type in "Metastasis_Grouping":
        all_mux_data_t = filter_rows_by_values(all_mux_data_t, label_type,['Unkown'])
        dict_to_translate = {"No Metastasis":1, "Metastasis":2}


    all_mux_data_t = all_mux_data_t.replace({label_type: dict_to_translate})

    # all_mux_data_t.to_csv('t_data_no_NA_translated.csv')

    Mux_df = all_mux_data_t.iloc[:,6:last_index]

    # Mux_df.to_csv('Mux_df.csv')
    
    print('-----')
    print_column_names(Mux_df,'Mux_df')
    print("Mux_df all top 5 rows\n",Mux_df.head())
    print("Mux_df all bottom 5 rows\n",Mux_df.tail())
    print("Mux_df all shape\n",Mux_df.shape)
    

    Mux_data = Mux_df.to_numpy()
    num_samples = Mux_data.shape[0]
    num_features = Mux_data.shape[1]
    print('Num samples\n ', num_samples)
    print('Num Features\n ', num_features)

    Mux_label = all_mux_data_t[label_type].to_numpy()

    return Mux_label, Mux_data,  num_samples, last_index,all_mux_data_t


def plot_clustering_analysis_subtype(parsed_df,feature_type,unit,phenotype_type,label_type,colormap='jet',batch_id=1):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    
    out_folder = '../plots/consolidated/clustering_plots/'
    if batch_id==4:
        out_folder = '/18tb/mux/biopsy_results_20240320/plots/consolidated/clustering_plots/'

    root_dir = out_folder+'sns_'+feature_type+'_'+phenotype_type+'/'
    if not os.path.exists(root_dir):
        os.makedirs(root_dir)
    
    print('Saving to:',root_dir)  



    print("parsed_df top 5 rows\n",parsed_df.head())
    print("parsed_df bottom 5 rows\n",parsed_df.tail())
    print("parsed_df shape\n",parsed_df.shape)

    print_column_names(parsed_df,'parsed_df')    

    # 3. Load tissue type label
    # 4. Load grading type label 
    # 5. cluster with and without labels 
    # 6. we can cluster with all or specific groups of features.
    Mux_label, Mux_data, num_samples, last_index, all_mux_data = parse_mux_for_umap(parsed_df,label_type= label_type)
    # Mux_label, Mux_data, num_samples, last_index, all_mux_data = parse_mux_for_umap(parsed_df,label_type= "GS_Grouping")

    
    num_samples = Mux_data.shape[0]
    num_features = Mux_data.shape[1]
    num_labels  = len(np.unique(Mux_label))

    print('Label Type \n ', label_type)

    print('Num samples\n ', num_samples)
    print('Num Features\n ', num_features)
    print('Num Types\n ', num_labels)

    print('-----')
    print('Mux_data type ', type(Mux_data))

    print('-----')
    print('Mux_label type ', type(Mux_label))
    print('Mux_label \n ', Mux_label)
    
    all_mux_data.to_csv( root_dir+'Mux_'+phenotype_type+'_'+label_type+'_umap_{:d}_{:d}_data.csv'.format(num_samples,num_features))
    
    if(num_features>0):

        fig, axes = plt.subplots(figsize=(8,8),constrained_layout=True)


        reducer = umap.UMAP(random_state=42)
        reducer.fit(Mux_data,y=Mux_label)
        embedding = reducer.transform(Mux_data)
        # Verify that the result of calling transform is
        # idenitical to accessing the embedding_ attribute
        assert(np.all(embedding == reducer.embedding_))
        print('Mux data embedding.shape via Supervised UMAP',embedding.shape)

        # embedding = umap.UMAP().fit_transform(Mux_data, y=Mux_label) 
        plt.scatter(*embedding.T, s=100, c=Mux_label, cmap=colormap, alpha=1.0)
        # plt.scatter(*embedding.T, s=100, c=Mux_label, color=['red','blue','black','gray'], alpha=1.0)

# [
# 'flag',
# 'gnuplot',
# 'prism',
# 'ocean',
# 'gist_earth',
# 'terrain',
# 'gist_stern',
# 'gnuplot2',
# 'CMRmap',
# 'cubehelix',
# 'brg',
# 'gist_rainbow', --
# 'rainbow',
# 'jet',===
# 'turbo',
# 'nipy_spectral',
# 'gist_ncar'

        cbar = plt.colorbar(boundaries=np.arange(num_labels+2)-0.5)
        cbar.set_ticks(np.arange(num_labels+1))
        cbar.set_ticklabels(np.arange(num_labels+1))

        # plt.colorbar(boundaries=np.arange(4)).set_ticks(np.arange(4))
        axes.set_xlabel('UMAP Dimension 1',fontsize=12)
        axes.set_ylabel('UMAP Dimension 2',fontsize=12)
        plt.title("Supervised UMAP Projection N={:d}, #Features={:d}, {} #Types={:d}".format(num_samples,num_features,label_type,num_labels), wrap=True,fontsize=14);
        axes.yaxis.grid(True)
        axes.xaxis.grid(True)

        plt.savefig(root_dir+'Mux_'+phenotype_type+'_'+label_type+'_umap_{:d}_{:d}_all_supervised.png'.format(num_samples,num_features),dpi=600)

        axes.set_xlabel('',fontsize=12)
        axes.set_ylabel('',fontsize=12)
        plt.title('', wrap=True,fontsize=14);
        cbar.remove()

        plt.savefig(root_dir+'Mux_'+phenotype_type+'_'+label_type+'_umap_{:d}_{:d}_all_supervised_clean.png'.format(num_samples,num_features),dpi=600)
        plt.figure().clear()
        plt.close()
        plt.cla()
        plt.clf()



    # exit ()



    return







def get_clustering_params(feature_type,batch_id=1):


    #Define the columns in order of radius
    list_index = list(np.r_[0:6,55:78]) #cell phenotypes only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:29]) #cell phenotypes only with meta data for batch 4

    if feature_type == 'All':
        list_index = list(np.r_[0:6,55:378]) #All features
        if batch_id==4:
            list_index = list(np.r_[0:329])  #All features for batch 4

        unit = "Cells/mm2"
        phenotype_type = 'All'

    if feature_type == 'WSI':
        list_index = list(np.r_[0:6,55:78]) #WSI Cell based features
        if batch_id==4:
            list_index = list(np.r_[0:29]) #WSI Cell based features for batch 4

        unit = "Cells/mm2"
        phenotype_type = 'WSI'

    if feature_type == 'min_800':
        list_index = list(np.r_[0:6,78:98]) #spatial r=800 pixels Mean of min only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,29:49]) #spatial r=800 pixels Mean of min only with meta data for batch 4

        unit = "Micron"
        phenotype_type = 'mean_of_min'

    if feature_type == 'mean_800':
        list_index = list(np.r_[0:6,98:118]) #spatial r=800 pixels Mean of Mean only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,49:69]) #spatial r=800 pixels Mean of min only with meta data for batch 4
    
        unit = "Micron"
        phenotype_type = 'mean_of_mean'

    if feature_type == 'density_800':
        list_index = list(np.r_[0:6,118:138]) #spatial r=800 pixels Mean of Mean density only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,69:89]) #spatial r=800 pixels Mean of Mean density only with meta data for batch 4
        unit = "Cells/mm2"
        phenotype_type = 'mean_of_neighbour_density'


    if feature_type == 'min_200':    
        list_index = list(np.r_[0:6,138:158]) #spatial r=200 pixels Mean of min only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,89:109]) #spatial r=200 pixels Mean of min only with meta data for batch 4
        unit = "Micron"
        phenotype_type = 'mean_of_min'

    if feature_type == 'mean_200':
        list_index = list(np.r_[0:6,158:178]) #spatial r=200 pixels Mean of Mean only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,109:129]) #spatial r=200 pixels Mean of Mean only with meta data for batch 4
        unit = "Micron"
        phenotype_type = 'mean_of_mean'

    if feature_type == 'density_200':
        list_index = list(np.r_[0:6,178:198]) #spatial r=200 pixels Mean of Mean density only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,129:149]) #spatial r=200 pixels Mean of Mean density only with meta data for batch 4
        unit = "Cells/mm2"
        phenotype_type = 'mean_of_neighbour_density'


    if feature_type == 'min_400':    
        list_index = list(np.r_[0:6,198:218]) #spatial r=400 pixels Mean of min only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,149:169]) #spatial r=400 pixels Mean of min only with meta data for batch 4
        unit = "Micron"
        phenotype_type = 'mean_of_min'

    if feature_type == 'mean_400':
        list_index = list(np.r_[0:6,218:238]) #spatial r=400 pixels Mean of Mean only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,169:189]) #spatial r=400 pixels Mean of Mean only with meta data for batch 4
        unit = "Micron"
        phenotype_type = 'mean_of_mean'

    if feature_type == 'density_400':
        list_index = list(np.r_[0:6,238:258]) #spatial r=400 pixels Mean of Mean density only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,189:209]) #spatial r=400 pixels Mean of Mean density  only with meta data
    
        unit = "Cells/mm2"
        phenotype_type = 'mean_of_neighbour_density'


    if feature_type == 'min_1200':    
        list_index = list(np.r_[0:6,258:278]) #spatial r=1200 pixels Mean of min only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,209:229]) #spatial r=1200 pixels Mean of min only with meta data for batch 4
        unit = "Micron"
        phenotype_type = 'mean_of_min'

    if feature_type == 'mean_1200':
        list_index = list(np.r_[0:6,278:298]) #spatial r=1200 pixels Mean of Mean only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,229:249]) #spatial r=1200 pixels Mean of Mean only with meta data
        unit = "Micron"
        phenotype_type = 'mean_of_mean'


    if feature_type == 'density_1200':
        list_index = list(np.r_[0:6,298:318]) #spatial r=1200 pixels Mean of Mean density only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,249:269]) #spatial r=1200 pixels Mean of Mean density  only with meta data for batch 4
        unit = "Cells/mm2"
        phenotype_type = 'mean_of_neighbour_density'


    if feature_type == 'min_1600':
        list_index = list(np.r_[0:6,318:338]) #spatial r=1600 pixels Mean of min only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,269:289]) #spatial r=1600 pixels Mean of min only with meta data for batch 4
        unit = "Micron"
        phenotype_type = 'mean_of_min'

    if feature_type == 'mean_1600':
        list_index = list(np.r_[0:6,338:358]) #spatial r=1600 pixels Mean of Mean only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,289:309]) #spatial r=1600 pixels Mean of Mean only with meta data for batch 4
        unit = "Micron"
        phenotype_type = 'mean_of_mean'

    if feature_type == 'density_1600':
        list_index = list(np.r_[0:6,358:378]) #spatial r=1600 pixels Mean of Mean density only with meta data
        if batch_id==4:
            list_index = list(np.r_[0:6,309:329]) #spatial r=1600 pixels Mean of Mean density  only with meta data for batch 4
        unit = "Cells/mm2"
        phenotype_type = 'mean_of_neighbour_density'


    return list_index, unit, phenotype_type

def plot_clustering_analysis(in_csv_all,feature_type,batch_id=1):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)



    #Tasks:
    # 1. Load CSV
    # 2. Load phenotype features 

    df_all = pd.read_csv(in_csv_all)
    
    print("df_all top 5 rows\n",df_all.head())
    print("df_all bottom 5 rows\n",df_all.tail())
    print("df_all shape\n",df_all.shape)

    # print_column_names(df_all,'df_all')    
    list_index, unit, phenotype_type = get_clustering_params(feature_type,batch_id)

    parsed_df =    df_all.iloc[:,list_index]    

    print_column_names(parsed_df,'parsed_df') 


    parsed_df = filter_rows_by_values(parsed_df, 'Tissue_Type',['WSI','HE_G5'])

    colormap = 'jet'
    label_type= "GS_Grouping"
    plot_clustering_analysis_subtype(parsed_df,feature_type,unit,phenotype_type,label_type,colormap,batch_id)

    label_type= "Tissue_Type"
    plot_clustering_analysis_subtype(parsed_df,feature_type,unit,phenotype_type,label_type,colormap,batch_id)       

    colormap = 'Paired'
    label_type= "Local_Recurrence_Grouping"
    plot_clustering_analysis_subtype(parsed_df,feature_type,unit,phenotype_type,label_type,colormap,batch_id)

    label_type= "Metastasis_Grouping"
    plot_clustering_analysis_subtype(parsed_df,feature_type,unit,phenotype_type,label_type,colormap,batch_id)





    return

if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()


    parser = argparse.ArgumentParser(description=' To run different feature sets')

    parser.add_argument('--feature_type', default='All', help='Feature Type', dest='feature_type',type = str)
    parser.add_argument('--batch_id', default=1, help='Batch ID', dest='batch_id',type = int)


    FLAGS = parser.parse_args()
    FLAGS_dict = vars(FLAGS)

    print('# Run parameters:')
    for key in FLAGS_dict.keys():
        print('# {} = {}'.format(key, FLAGS_dict[key]))


    if FLAGS.batch_id ==1:
        #20220707 after cleaning the outliers and adding more information. 
        in_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_data_20220707_all_cleaned.csv'

    if FLAGS.batch_id ==4:
        #20240612: define new path
        in_csv_all  ='/18tb/mux/biopsy_results_20240320/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'



    #check radius wise plot code in run_plot_radius_wise_feature_group_plots.py
    #Done in Mar-Apr 2023. 
    #20230501: UMAP code 

    #Tasks:
    # 1. Load CSV
    # 2. Load phenotype features 
    # 3. Load tissue type label
    # 4. Load grading type label 
    # 5. cluster with and without labels 
    # 6. we can cluster with all or specific groups of features.

    # hypothesis:

    plot_clustering_analysis(in_csv_all,FLAGS.feature_type, FLAGS.batch_id) 


    #2023-



    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   


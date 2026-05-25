import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe
import seaborn as sns
from inspect import currentframe, getframeinfo
import os

import itertools

import time
import datetime

import sys

# A few helper functions:
from stat_annotation_utils import *
from scipy.stats import mannwhitneyu, normaltest
from statannotations.Annotator import Annotator





from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from scipy.spatial.distance import squareform

from scipy import stats

from plot_utils_functions import get_phenotype_list, get_spatial_phenotype_list, filter_rows_by_values,group_GS,tissue_full_name,group_Recurrence,group_Metastasis,print_column_names

sys.path.insert(0,'/18tb/home_drive/malays/codes/ITH/scripts/')
from run_data_consolidation import reorder_columns

def get_file_name_and_unit(phenotype_name):
    

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    unit_name = 'Cell Density (#cells/mm$^2$)'
    filename = phenotype_name.rpartition(':')[0]
    dirname = 'cell_density'

    #Check phenotype type and put proper names


    if "Mutual Information"  in phenotype_name: 
        unit_name = ''
        filename = phenotype_name
        dirname = 'registration_metrics'

    if "Square"  in phenotype_name: 
        unit_name = ''
        filename = phenotype_name
        dirname = 'registration_metrics'

    if "Threshold"  in phenotype_name: 
        unit_name = ''
        filename = phenotype_name.replace(':','_')
        dirname = 'threshold'

    if "Inclusive"  in phenotype_name: 
        unit_name = 'Cell Density (#cells/mm$^2$)'
        filename = phenotype_name.replace(':','_')
        filename = filename.replace('(Cells/mm2)','')
        dirname = 'inclusive_cell_density'

    if "Tissue Area"  in phenotype_name: 
        unit_name = 'mm$^2$'
        filename = phenotype_name.replace(' in mm2','')
        dirname = 'tissue_area'

    if "Mean of Nearest Neighbour Distance"  in phenotype_name: 
        unit_name = 'Mean of Nearest Neighbour Distance (Micron)'
        filename = phenotype_name.replace(": Mean of Nearest Neighbour Distance ", '_mean_of_min')
        dirname = 'mean_of_nearest_neighbour_distance'


    if "Mean of Mean Neighbour Distance"  in phenotype_name: 
        unit_name = 'Mean of Mean Neighbour Distance (Micron)'
        filename = phenotype_name.replace(": Mean of Mean Neighbour Distance ", '_mean_of_mean')
        dirname = 'mean_of_mean_neighbour_distance'

    if "Mean of Neighbour Density"  in phenotype_name: 
        unit_name = 'Mean of Neighbour Density Cell Density (#cells/mm$^2$)'
        filename = phenotype_name.replace(": Mean of Neighbour Density ", '_mean_of_neighbour_density_mm')
        dirname = 'mean_of_neighbour_density_mm'

    if "r=200"  in phenotype_name: 
        dirname = 'spatial_r_200_pixel/'+dirname

    if "r=400"  in phenotype_name: 
        dirname = 'spatial_r_400_pixel/'+dirname

    if "r=800"  in phenotype_name: 
        dirname = 'spatial_r_800_pixel/'+dirname

    if "r=1200"  in phenotype_name: 
        dirname = 'spatial_r_1200_pixel/'+dirname

    if "r=1600"  in phenotype_name: 
        dirname = 'spatial_r_1600_pixel/'+dirname

    #Replace special characters by _
    filename = filename.replace("-", "_")
    filename = filename.replace("=", "_")
    filename = filename.replace(",", "_")
    filename = filename.replace("(", "_")
    filename = filename.replace(")", "_")
    filename = filename.replace(" pixels", "px")

    filename = filename.replace(" ", "_")
    filename = filename.replace("__", "_")
    filename = filename.replace("Cells/mm2", "")
    filename = filename.replace("Micron", "")
    filename = filename+'.png'
    filename = filename.replace("_.png", ".png")
    filename = filename.replace("__", "_")
    filename = filename.replace("__", "_")
    filename = filename.replace("_.png", ".png")

    filename = dirname+'/'+filename

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return filename,unit_name

def  plot_violin_one_phenotype(path_root_save,df_all):



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    header= df_all.columns.to_list()
    phenotype_name = header[-1]

    filename,unit_name = get_file_name_and_unit(phenotype_name)



    path_save = path_root_save+'/'+filename
    print('Phenotype:',phenotype_name)
    print('Saving to:',path_save)


    df_phen = df_all.loc[df_all['Tissue_Type'] == 'WSI']

    df_phen['GS_Grouping'] = pd.Categorical(df_phen['GS_Grouping'],
                                       categories=["6(3+3)", "7(3+4)","7(4+3)","8 to 9"],
                                       ordered=True)

 
    #Sublots 1 to 4

    
    fig, axes = plt.subplots(2,2,figsize=(10,10),constrained_layout=True)


    #plt1
    sns.swarmplot(x='GS_Grouping',y=phenotype_name, data=df_phen, color="white",edgecolor="gray",alpha=0.6, size=5,ax=axes[0,0])
    sns.lineplot(x='GS_Grouping', y=phenotype_name, err_style="band",ci=None,estimator=np.median,data=df_phen, color="black",ax=axes[0,0])
    sns.violinplot(x='GS_Grouping',y=phenotype_name, data=df_phen, palette="muted",ax=axes[0,0])

    # Calculate number of obs per group & median to position labels
    medians = df_phen.groupby(['GS_Grouping'])[phenotype_name].median().values
    nobs = df_phen.groupby(['GS_Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]   

    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, axes[0,0].get_xticklabels()):
       axes[0,0].text(pos[tick], medians[tick]*1.01, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])



    violin_plot_params = {
        'data': df_phen,
        'x': 'GS_Grouping',
        'y': phenotype_name,
    }

    pairs = [
        [('6(3+3)'),('7(3+4)')],
        [('6(3+3)'),('7(4+3)')],
        [('6(3+3)'),('8 to 9')],
        [('7(3+4)'),('7(4+3)')],
        [('7(3+4)'),('8 to 9')],
        [('7(4+3)'),('8 to 9')],
    ]

    annotator = Annotator(axes[0,0], pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation        
    # axes[0,0].set_title(phenotype_name.replace('Cells/mm2','#cells/mm$^2$'),wrap=True)
    axes[0,0].set_xlabel('Grading (Gleason Score)')
    axes[0,0].set_ylabel(unit_name)
    y_max = max(df_phen[phenotype_name])


    xmin, xmax= axes[0,0].get_xlim()
    ymin, ymax= axes[0,0].get_ylim()
    axes[0,0].set_ylim([max(0,ymin), ymax]) 







    #plt2
    df_phen2 = filter_rows_by_values(df_all, 'Tissue_Type',['WSI','HE_G5'])




    # df_phen2['Grouping'] = pd.Categorical(df_phen2['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"],
    #                                    ordered=True)
    df_phen2['Grouping'] = pd.Categorical(df_phen2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)


    print(df_phen2.head())


    sns.swarmplot(x='Grouping',y=phenotype_name, data=df_phen2, color="white",edgecolor="gray",alpha=0.6, size=2.5,ax=axes[0,1]) #order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"])
    sns.lineplot(x="Grouping", y=phenotype_name, err_style="band",ci=None,estimator=np.median,data=df_phen2, color="black",ax=axes[0,1]) #hue_order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"])
    ax=sns.violinplot(x="Grouping", y=phenotype_name, data=df_phen2, alette="muted",ax=axes[0,1]),#order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"])
    
    
    # Calculate number of obs per group & median to position labels
    medians = df_phen2.groupby(['Grouping'])[phenotype_name].median().values
    nobs = df_phen2.groupby(['Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, axes[0,1].get_xticklabels()):
    # for tick, label in zip(pos,medians):
       axes[0,1].text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])

    violin_plot_params = {
        'data': df_phen2,
        'x': 'Grouping',
        'y': phenotype_name,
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
        [('HE_Normal'),('HE_G3')],
        [('HE_Normal'),('HE_G4')],
        [('HE_G3'),('HE_G4')]
    ]
    



    annotator = Annotator(axes[0,1], pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation       

    # axes[0,1].set_title(phenotype_name.replace('Cells/mm2','#cells/mm$^2$'),wrap=True)
    axes[0,1].set_xlabel('Tissue Type')
    axes[0,1].set_ylabel(unit_name)
    # axes[0,1].set_xticks(np.arange(5),labels=["Stroma", "Normal","Gleason 3","Gleason 4","Gleason 5"])
    axes[0,1].set_xticks(np.arange(4),labels=["Stroma", "Normal","Gleason 3","Gleason 4"])
    y_max = max(df_phen2[phenotype_name])


    xmin, xmax= axes[0,1].get_xlim()
    ymin, ymax= axes[0,1].get_ylim()

    axes[0,1].set_ylim([max(0,ymin), ymax])




    #plt3 

    df_phen = df_all.loc[df_all['Tissue_Type'] == 'WSI']
    df_phen = filter_rows_by_values(df_phen,'Metastasis_Grouping',["Unknown"])
    df_phen['Metastasis_Grouping'] = pd.Categorical(df_phen['Metastasis_Grouping'],
                                       categories=["No Metastasis", "Metastasis"],
                                       ordered=True)




    sns.swarmplot(x='Metastasis_Grouping',y=phenotype_name, data=df_phen,  color="white",edgecolor="gray",alpha=0.6, size=5,ax=axes[1,0])
    sns.lineplot(x="Metastasis_Grouping", y=phenotype_name, err_style="band",ci=None,estimator=np.median,data=df_phen, color="black",ax=axes[1,0])
    sns.violinplot(x='Metastasis_Grouping',y=phenotype_name, data=df_phen, palette="muted",ax=axes[1,0])

    
    # Calculate number of obs per group & median to position labels
    medians = df_phen.groupby(['Metastasis_Grouping'])[phenotype_name].median().values
    nobs = df_phen.groupby(['Metastasis_Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
         
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, axes[1,0].get_xticklabels()):
       ax=axes[1,0].text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])

    violin_plot_params = {
        'data': df_phen,
        'x': 'Metastasis_Grouping',
        'y': phenotype_name,
    }

    pairs = [
        [('No Metastasis'),('Metastasis')],
    ]

    annotator = Annotator(axes[1,0], pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation



    # axes[1,0].set_title(phenotype_name.replace('Cells/mm2','#cells/mm$^2$'),wrap=True)
    #axes.yaxis.grid(True)
    axes[1,0].set_xlabel('Metastasis Status')
    axes[1,0].set_ylabel(unit_name)
    y_max = max(df_phen[phenotype_name])


    xmin, xmax= axes[1,0].get_xlim()
    ymin, ymax= axes[1,0].get_ylim()

    # print(' xlim',axes[1,0].get_xlim())


    # print(' ylim',axes[1,0].get_ylim())

    axes[1,0].set_ylim([max(0,ymin), ymax])
    axes[1,0].set_xlim([-0.5, xmax*1.2])


    # plt4
    df_phen = df_all.loc[df_all['Tissue_Type'] == 'WSI']
    df_phen = filter_rows_by_values(df_phen,'Local_Recurrence_Grouping',["Unknown"])

    df_phen['Local_Recurrence_Grouping'] = pd.Categorical(df_phen['Local_Recurrence_Grouping'],
                                       categories=["No Local Recurrence", "Local Recurrence"],
                                       ordered=True)

    sns.swarmplot(x='Local_Recurrence_Grouping',y=phenotype_name, data=df_phen,  color="white",edgecolor="gray",alpha=0.6, size=5,ax=axes[1,1])
    sns.lineplot(x="Local_Recurrence_Grouping", y=phenotype_name, err_style="band",ci=None,estimator=np.median,data=df_phen, color="black",ax=axes[1,1])
    ax=sns.violinplot(x='Local_Recurrence_Grouping',y=phenotype_name, data=df_phen,  palette="muted",ax=axes[1,1])
    

     # Calculate number of obs per group & median to position labels
    medians = df_phen.groupby(['Local_Recurrence_Grouping'])[phenotype_name].median().values
    nobs = df_phen.groupby(['Local_Recurrence_Grouping']).size()      
    nobs = ["N=" + str(i) for i in nobs]
    # print(nobs)
     
    # Add text to the figure
    pos = range(len(nobs))
    for tick, label in zip(pos, axes[1,1].get_xticklabels()):
       axes[1,1].text(pos[tick], medians[tick]*1.1, nobs[tick],
                horizontalalignment='center',
                size='small',
                color='blue',
                weight='semibold',
                path_effects=[pe.withStroke(linewidth=2,foreground="white")])
 
    violin_plot_params = {
        'data': df_phen,
        'x': 'Local_Recurrence_Grouping',
        'y': phenotype_name,
    }

    pairs = [
        [('No Local Recurrence'),('Local Recurrence')],
    ]

    annotator = Annotator(axes[1,1], pairs, **violin_plot_params)
    annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() #These p values (without correction) have been checked w.r.t. values defined by MATLAB implementation


    # axes[1,1].set_title(phenotype_name.replace('Cells/mm2','#cells/mm$^2$'),wrap=True)
    #axes[1,1].yaxis.grid(True)
    axes[1,1].set_xlabel('Local Recurrence Status')
    axes[1,1].set_ylabel(unit_name)
    y_max = max(df_phen[phenotype_name])

    xmin, xmax= axes[1,1].get_xlim()
    ymin, ymax= axes[1,1].get_ylim()
    # print(' xlim',axes[1,1].get_xlim())
    # print(' ylim',axes[1,1].get_ylim())
    axes[1,1].set_ylim([max(0,ymin), ymax])

    phen_title = phenotype_name.replace('Cells/mm2','#cells/mm$^2$')
    phen_title = phenotype_name.replace('in mm2',' in mm$^2$')
    plt.suptitle(phen_title,wrap=True)
    plt.savefig(path_save,dpi=600)


    csv_path = path_save.replace(".png", "_data.csv")
    df_all.to_csv(csv_path,index=False)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    # exit()


    return


def  plot_boxplot_one_phenotype(path_root_save,df_all):



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    header= df_all.columns.to_list()
    phenotype_name = header[-1]

    filename,unit_name = get_file_name_and_unit(phenotype_name)



    path_save = path_root_save+'/'+filename
    print('Phenotype:',phenotype_name)
    print('Saving to:',path_save)

    print(df_all.head())


    df_phen = filter_rows_by_values(df_all,'Tissue_Type',["HE_G5","WSI"])
    df_phen = filter_rows_by_values(df_phen,'GS_Grouping',["6(3+3)"])

    print_column_names(df_phen,'df phen filtered')

    df_phen['Tissue_Type'] = pd.Categorical(df_phen['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)    
    print(df_phen.head())
    print_column_names(df_phen,'df phen sorted')

    

    pairs = [
        [('HE_Stroma', '7(3+4)'), ('HE_Stroma', '7(4+3)')],
        [('HE_Normal', '7(3+4)'), ('HE_Normal', '7(4+3)')],
        [('HE_G3', '7(3+4)'), ('HE_G3', '7(4+3)')],
        [('HE_G4', '7(3+4)'), ('HE_G4', '7(4+3)')],

        [('HE_Stroma', '7(3+4)'), ('HE_Stroma', '8 to 9')],
        [('HE_Normal', '7(3+4)'), ('HE_Normal', '8 to 9')],
        [('HE_G3', '7(3+4)'), ('HE_G3', '8 to 9')],
        [('HE_G4', '7(3+4)'), ('HE_G4', '8 to 9')],

        [('HE_Stroma', '7(4+3)'), ('HE_Stroma', '8 to 9')],
        [('HE_Normal', '7(4+3)'), ('HE_Normal', '8 to 9')],
        [('HE_G3', '7(4+3)'), ('HE_G3', '8 to 9')],
        [('HE_G4', '7(4+3)'), ('HE_G4', '8 to 9')],
    ]

    title_string = phenotype_name.replace('Cells/mm2','#cells/mm$^2$')
    title_string = phenotype_name.replace('in mm2',' in mm$^2$')
    
    ylabel_string=unit_name
    xlabel_string='Tissue Type'



    # p-value annotation legend:
    #   ns: p <= 1.00e+00
    #    *: 1.00e-02 < p <= 5.00e-02
    #   **: 1.00e-03 < p <= 1.00e-02
    #  ***: 1.00e-04 < p <= 1.00e-03
    # ****: p <= 1.00e-04



    swarm_colors=["red","blue","black"]


    hue_plot_params_boxplots = {
        'data': df_phen,
        'x': 'Tissue_Type',
        'y': phenotype_name,
        'hue':'GS_Grouping',
        'hue_order': ['7(3+4)','7(4+3)','8 to 9']
        }

    hue_plot_params_swarmplots = {
        'data': df_phen,
        'x': 'Tissue_Type',
        'y': phenotype_name,
        'hue':'GS_Grouping',
        'hue_order': ['7(3+4)','7(4+3)','8 to 9'],
        "dodge": True,
        "palette":swarm_colors,
        "edgecolor":"gray",
        "alpha":0.7,
        "size":4
        }

    with sns.plotting_context("notebook", font_scale=1.4):
        # Create new plot
        fig, axes = plt.subplots(1,1,figsize = (12, 6))
        # axes = get_log_ax()

        # Plot with seaborn

        sns.set_palette(sns.color_palette("colorblind"))

        sns.swarmplot(ax=axes, **hue_plot_params_swarmplots)
        axes = sns.boxplot(ax=axes, **hue_plot_params_boxplots)




        annotator = Annotator(axes, pairs, **hue_plot_params_boxplots)
        annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate()         

        # Label and show
        # add_legend(axes)

        ymin, ymax= plt.ylim()
        plt.ylim([0, ymax]) 

        axes.set_title(title_string,wrap=True)
        axes.set_xlabel(xlabel_string)
        axes.set_ylabel(ylabel_string)
        axes.set_xticks(np.arange(4),labels=["Stroma", "Normal","Gleason 3","Gleason 4"])
        # axes.legend(loc='upper left',title='Patient Groups')    
        handles, labels = axes.get_legend_handles_labels()
        axes.legend(handles[3:6], labels[3:6],title='Patient Groups By Gleason Score')
        #plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0, ,title='Patient Groups')
        # axes.legend_.remove()
        plt.savefig(path_save,dpi=600)





    
    plt.savefig(path_save,dpi=600)

    
    csv_path = path_save.replace(".png", "_data.csv")
    df_all.to_csv(csv_path,index=False)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    # exit()


    return



def plot_violins(df_all,batch_id=1):
    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    path_root_save = '../plots/consolidated/violin'
    list_phenotype =range(10,378)
    
    if batch_id==4:
        path_root_save = '/18tb/mux/biopsy_results_20240320/plots/consolidated/violin'
        list_phenotype =range(6,329)
       
    # create dataframe with one phenotype and metadata.
    for index in list_phenotype :
        list_index = list(np.r_[0:6])
        list_index.append(index)
        df_phen =    df_all.iloc[:,list_index]
        plot_violin_one_phenotype(path_root_save,df_phen)    

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return



def plot_boxplots(df_all,batch_id=1):
    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    path_root_save = '../plots/consolidated/boxplots'
    list_phenotype =range(10,378)
    
    if batch_id==4:
        path_root_save = '/18tb/mux/biopsy_results_20240320/plots/consolidated/boxplots'
        list_phenotype =range(6,329)
    
    # create dataframe with one phenotype and metadata.
    for index in list_phenotype:
        list_index = list(np.r_[0:6])
        list_index.append(index)
        df_phen =    df_all.iloc[:,list_index]
        plot_boxplot_one_phenotype(path_root_save,df_phen)    
        # exit()

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return


def plot_all_data(in_csv_all,batch_id=1):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_all = pd.read_csv(in_csv_all)
    
    print("df_all top 5 rows\n",df_all.head())
    print("df_all bottom 5 rows\n",df_all.tail())
    print("df_all shape\n",df_all.shape)


    print_column_names(df_all,'df_all')    
    # Violins with t test HB
    plot_violins(df_all,batch_id)
    plot_boxplots(df_all,batch_id)   

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return



def cluster_and_plot_cleaned(temp_3_4,temp_4_3,temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold):


    temp_3_4 = temp_3_4.iloc[:,6:29]
    temp_4_3 = temp_4_3.iloc[:,6:29]
    temp_8_9 = temp_8_9.iloc[:,6:29]
    
    phenotypes = get_phenotype_list()
    temp_3_4.columns = phenotypes
    temp_4_3.columns = phenotypes
    temp_8_9.columns = phenotypes

    

    print("temp_4_3 top 5 rows\n",temp_4_3.head())
    print("temp_4_3 bottom 5 rows\n",temp_4_3.tail())
    print("temp_4_3 shape\n",temp_4_3.shape)

    print("temp_3_4 top 5 rows\n",temp_3_4.head())
    print("temp_3_4 bottom 5 rows\n",temp_3_4.tail())
    print("temp_3_4 shape\n",temp_3_4.shape)


    print("temp_8_9 top 5 rows\n",temp_8_9.head())
    print("temp_8_9 bottom 5 rows\n",temp_8_9.tail())
    print("temp_8_9 shape\n",temp_8_9.shape)

    print_column_names(temp_4_3,'temp_4_3')    
    
    print_column_names(temp_3_4,'temp_3_4')    

    print_column_names(temp_8_9,'temp_8_9')    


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

    clustered_3_4 = temp_3_4.iloc[:, labels_order]

    clustered_4_3 = temp_4_3.iloc[:, labels_order]

    clustered_8_9 = temp_8_9.iloc[:, labels_order]

    #Making plots for three cases    
    correlations_3_4 = clustered_3_4.corr()
    correlations_4_3 = clustered_4_3.corr()
    correlations_8_9 = clustered_8_9.corr()


    mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
    np.fill_diagonal(mask, False)




    # fig, axes = plt.subplots(4,1,figsize=(12,45))
    fig, axes = plt.subplots(3,1,figsize=(20,30))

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


    #Mean

    correlations_mean = np.mean([correlations_3_4, correlations_4_3, correlations_8_9], axis=0)    

    #Sd 
    correlations_std = np.std([correlations_3_4, correlations_4_3, correlations_8_9], axis=0)
    #max
    correlations_max = np.maximum.reduce([correlations_3_4, correlations_4_3, correlations_8_9])
    #min
    correlations_min = np.minimum.reduce([correlations_3_4, correlations_4_3, correlations_8_9])




    fig, axes = plt.subplots(4,1,figsize=(12,45))
    

    #plt1
    sns.heatmap(correlations_mean, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=-1, vmax=1,linewidths=2,cbar=True,ax=axes[0]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('Mean Pearson Correlation Coefficient R'+', Reference:'+reference_string, size=15)

    # plt2
    sns.heatmap(correlations_std, cmap='jet', annot=False, mask=mask, xticklabels=False,linewidths=2,cbar=True,ax=axes[1]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('Standard Deviation Pearson Correlation Coefficient R' +', Reference:'+reference_string, size=15)


    #plt3    
    sns.heatmap(correlations_max, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=True,ax=axes[2]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('Maximum Pearson Correlation Coefficient R' +', Reference:'+reference_string, size=15)

    #plt4    
    sns.heatmap(correlations_min, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=True,ax=axes[3]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[3].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[3].set_yticklabels(axes[3].get_yticklabels(),size=15)
    axes[3].set_xlabel('Minimum Pearson Correlation Coefficient R' +', Reference:'+reference_string, size=15)

    fig.tight_layout()    
    plt.savefig(out_path_5.replace('_all.png','_all_metrics.png'),dpi=500)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()




    print("correlations_mean shape\n",correlations_mean.shape)
    return cluster_count.size



def cluster_and_plot_cleaned_spatial(temp_3_4,temp_4_3,temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type):

    print(temp_4_3.head())
    print(temp_3_4.head())
    print(temp_8_9.head())


    temp_3_4 = temp_3_4.iloc[:,6:26]
    temp_4_3 = temp_4_3.iloc[:,6:26]
    temp_8_9 = temp_8_9.iloc[:,6:26]

    phenotypes = get_spatial_phenotype_list()
    temp_3_4.columns = phenotypes
    temp_4_3.columns = phenotypes
    temp_8_9.columns = phenotypes






    print("temp_4_3 top 5 rows\n",temp_4_3.head())
    print("temp_4_3 bottom 5 rows\n",temp_4_3.tail())
    print("temp_4_3 shape\n",temp_4_3.shape)




    print("temp_3_4 top 5 rows\n",temp_3_4.head())
    print("temp_3_4 bottom 5 rows\n",temp_3_4.tail())
    print("temp_3_4 shape\n",temp_3_4.shape)



    print("temp_8_9 top 5 rows\n",temp_8_9.head())
    print("temp_8_9 bottom 5 rows\n",temp_8_9.tail())
    print("temp_8_9 shape\n",temp_8_9.shape)

    # print_column_names(temp_4_3,'temp_4_3')    
    
    # print_column_names(temp_3_4,'temp_3_4')    

    # print_column_names(temp_8_9,'temp_8_9')    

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
    
    print("correlations shape\n",correlations.shape)
    print("dissimilarity shape\n",dissimilarity.shape)

    # print("dissimilarity \n",dissimilarity)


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

    #Making plots for three cases    
    correlations_3_4 = clustered_3_4.corr()
    correlations_4_3 = clustered_4_3.corr()
    correlations_8_9 = clustered_8_9.corr()


    mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
    np.fill_diagonal(mask, False)





    # fig, axes = plt.subplots(4,1,figsize=(12,45))
    fig, axes = plt.subplots(3,1,figsize=(20,30))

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




    #Mean

    correlations_mean = np.mean([correlations_3_4, correlations_4_3, correlations_8_9], axis=0)    

    #Sd 
    correlations_std = np.std([correlations_3_4, correlations_4_3, correlations_8_9], axis=0)
    #max
    correlations_max = np.maximum.reduce([correlations_3_4, correlations_4_3, correlations_8_9])
    #min
    correlations_min = np.minimum.reduce([correlations_3_4, correlations_4_3, correlations_8_9])


    fig, axes = plt.subplots(4,1,figsize=(12,45))
    

    #plt1
    sns.heatmap(correlations_mean, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=-1, vmax=1,linewidths=2,cbar=True,ax=axes[0]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('Mean Pearson Correlation Coefficient R'+', Reference:'+reference_string, size=15)

    # plt2
    sns.heatmap(correlations_std, cmap='jet', annot=False, mask=mask, xticklabels=False,linewidths=2,cbar=True,ax=axes[1]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('Standard Deviation Pearson Correlation Coefficient R' +', Reference:'+reference_string, size=15)


    #plt3    
    sns.heatmap(correlations_max, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=True,ax=axes[2]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('Maximum Pearson Correlation Coefficient R' +', Reference:'+reference_string, size=15)

    #plt4    
    sns.heatmap(correlations_min, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=True,ax=axes[3]);
    for i, label in enumerate(correlations_3_4.columns):
        axes[3].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[3].set_yticklabels(axes[3].get_yticklabels(),size=15)
    axes[3].set_xlabel('Minimum Pearson Correlation Coefficient R' +', Reference:'+reference_string, size=15)



    fig.tight_layout()    
    plt.savefig(out_path_5.replace('_all.png','_all_metrics.png'),dpi=500)
    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    print("correlations_mean shape\n",correlations_mean.shape)

   


    return cluster_count.size



def plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,phenotype_type,out_folder):

    print('Tissue Type: ' + tissue_full_name(tissue_type)+ ' Spatial Phenotype Type: '+ phenotype_type)    

    start_time = time.time()

    out_csv_all=out_folder+'Cluster_counts_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_plot_all=out_folder+'Cluster_counts_'+ tissue_type+'_'+phenotype_type+'.png'

    temp =  parsed_df.loc[parsed_df['Tissue_Type'] == tissue_type]
    # temp = temp.dropna()

    out_csv_data=out_folder+'Cluster_Input_data_'+ tissue_type+'_'+phenotype_type+'.csv'
    temp.to_csv(out_csv_data,index=False)

    out_path=out_folder+'/R_Matrix_All_'+ tissue_type+'_'+phenotype_type+'.csv'

    correlations = temp.corr()
    correlations.to_csv(out_path,index=False)



    temp_3_4 =  temp.loc[temp['GS_Grouping'] ==  "7(3+4)"]


    temp_4_3 =  temp.loc[temp['GS_Grouping'] ==  "7(4+3)"]

    temp_8_9 =  temp.loc[temp['GS_Grouping'] ==  "8 to 9"]

    threshold_list = np.round(np.arange(0.05,1.05, 0.05),2)
    # threshold_list =[0.1,0.2] #0.3,0.4,0.5,0.6,0.7,0.8,0.9,1]
    


    root_dir = out_folder+'sns_clustered_spatial_'+phenotype_type
    if not os.path.exists(root_dir):
        os.makedirs(root_dir)
    



    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir+'/R_Matrix_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.csv'

    temp_3_4.to_csv(out_csv,index=False)
    correlations = temp_3_4.corr()
    correlations.to_csv(out_path,index=False)


    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir+'/R_Matrix_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.csv'
    temp_4_3.to_csv(out_csv,index=False)
    correlations = temp_4_3.corr()
    correlations.to_csv(out_path,index=False)



    out_csv=out_folder+'All_kits_phenotype_table_parsed_8_to_9_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir+'/R_Matrix_8_to_9_'+ tissue_type+'_'+phenotype_type+'.csv'
    temp_8_9.to_csv(out_csv,index=False)
    correlations = temp_8_9.corr()
    correlations.to_csv(out_path,index=False)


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
    
            #cluster on 3+4 and plot three. 
            ref =1
            out_path_1 = directory+tissue_type+'_7_3_plus_4_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_7_3_plus_4_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_7_3_plus_4_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_7_3_plus_4_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_7_3_plus_4_based_all.png'
            
            count_3_4 = cluster_and_plot_cleaned_spatial(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type)


            # #cluster on 4+3 and plot three. 
            # ref =2
            # out_path_1 = directory+tissue_type+'_7_4_plus_3_based_7_3_plus_4_.png'
            # out_path_2 = directory+tissue_type+'_7_4_plus_3_based_7_4_plus_3_.png'
            # out_path_3 = directory+tissue_type+'_7_4_plus_3_based_8_to_9.png'
            # out_path_4 = directory+tissue_type+'_7_4_plus_3_based_dendogram.png'
            # out_path_5 = directory+tissue_type+'_7_4_plus_3_based_all.png'
            
            # count_4_3 = cluster_and_plot_cleaned_spatial(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type)

            # #cluster on 8 to 9 and plot three. 
            # ref =3
            # out_path_1 = directory+tissue_type+'_8_to_9_based_7_3_plus_4_.png'
            # out_path_2 = directory+tissue_type+'_8_to_9_based_7_4_plus_3_.png'
            # out_path_3 = directory+tissue_type+'_8_to_9_based_8_to_9.png'
            # out_path_4 = directory+tissue_type+'_8_to_9_based_dendogram.png'
            # out_path_5 = directory+tissue_type+'_8_to_9_based_all.png'
            
            # count_8_9 =  cluster_and_plot_cleaned_spatial(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold,phenotype_type)
            # lst.append([threshold,count_3_4,count_4_3,count_8_9])

            print('Threshold:'+str(threshold)+ ' Time taken: ' + str(datetime.timedelta(seconds=(time.time() - start_time_iter))))

    #     df = pd.DataFrame(lst,columns=count_columns)
    #     df.to_csv(out_csv_all,index=False)


    # dfm = df.melt('threshold',var_name='Reference Groups',value_name='vals')        
    # fig, axes = plt.subplots()
    # colors = [ "black","blue","red"]
    # sns.set_palette(sns.color_palette(colors))

    # ax=sns.pointplot(x="threshold", y="vals", hue='Reference Groups', data=dfm)
    # # ax=df.plot(x='threshold',y=['#Clusters 7(3+4)','#Clusters 7(4+3)', '#Clusters 8 to 9'],kind="bar")
    # ax.set_title('Threshold vs Number of clusters for Tissue Type: ' + tissue_full_name(tissue_type))
    # ax.set_xlabel('Threshold')
    # ax.set_ylabel('#Clusters')

    # fig.tight_layout()    
    # plt.savefig(out_plot_all,dpi=500)
    print("Time taken: " + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\n\n')    
    return






def plot_clustered_heatmaps_cleaned_cell(parsed_df,tissue_type,out_folder):

    print('Tissue Type: ' + tissue_type)    

    start_time = time.time()

    out_csv_all=out_folder+'Cluster_counts_'+ tissue_type+'.csv'
    out_plot_all=out_folder+'Cluster_counts_'+ tissue_type+'.png'

    out_csv_data=out_folder+'Cluster_Input_data_'+ tissue_type+'.csv'
    temp =  parsed_df.loc[parsed_df['Tissue_Type'] == tissue_type]
    temp.to_csv(out_csv_data,index=False)


    out_path=out_folder+'R_Matrix_All_'+ tissue_type+'.csv'
    correlations = temp.corr()
    correlations.to_csv(out_path,index=False)




    # temp = temp.dropna()

    temp_3_4 =  temp.loc[temp['GS_Grouping'] ==  "7(3+4)"]
    # temp_3_4 = temp_3_4.iloc[:,4:27]    
    #print(temp_3_4)    


    temp_4_3 =  temp.loc[temp['GS_Grouping'] ==  "7(4+3)"]
    # temp_4_3 = temp_4_3.iloc[:,4:27]    
    #print(temp_4_3)    

    temp_8_9 =  temp.loc[temp['GS_Grouping'] ==  "8 to 9"]
    # temp_8_9 = temp_8_9.iloc[:,4:27]    
    #print(temp_4_3)    

    threshold_list = np.round(np.arange(0.05,1.05, 0.05),2)
    # threshold_list =[0.1,0.2] #0.3,0.4,0.5,0.6,0.7,0.8,0.9,1]
    

    root_dir = out_folder + 'sns_clustered/'

    if not os.path.exists(root_dir):
        os.makedirs(root_dir)
    

    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_3_plus_4_'+ tissue_type+'.csv'
    out_path=root_dir+'R_Matrix_7_3_plus_4_'+ tissue_type+'.csv'
    temp_3_4.to_csv(out_csv,index=False)
    correlations = temp_3_4.corr()
    correlations.to_csv(out_path,index=False)


    out_csv=out_folder+'All_kits_phenotype_table_parsed_7_4_plus_3_'+ tissue_type+'.csv'
    out_path=root_dir+'R_Matrix_7_4_plus_3_'+ tissue_type+'.csv'
    temp_4_3.to_csv(out_csv,index=False)
    correlations = temp_4_3.corr()
    correlations.to_csv(out_path,index=False)


    out_csv=out_folder+'All_kits_phenotype_table_parsed_8_to_9_'+ tissue_type+'.csv'
    out_path=root_dir+'R_Matrix_8_to_9_'+ tissue_type+'.csv'
    temp_8_9.to_csv(out_csv,index=False)
    correlations = temp_8_9.corr()
    correlations.to_csv(out_path,index=False)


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
    
            #cluster on 3+4 and plot three. 
            ref =1
            out_path_1 = directory+tissue_type+'_7_3_plus_4_based_7_3_plus_4_.png'
            out_path_2 = directory+tissue_type+'_7_3_plus_4_based_7_4_plus_3_.png'
            out_path_3 = directory+tissue_type+'_7_3_plus_4_based_8_to_9.png'
            out_path_4 = directory+tissue_type+'_7_3_plus_4_based_dendogram.png'
            out_path_5 = directory+tissue_type+'_7_3_plus_4_based_all.png'
            
            count_3_4 = cluster_and_plot_cleaned(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold)


            # #cluster on 4+3 and plot three. 
            # ref =2
            # out_path_1 = directory+tissue_type+'_7_4_plus_3_based_7_3_plus_4_.png'
            # out_path_2 = directory+tissue_type+'_7_4_plus_3_based_7_4_plus_3_.png'
            # out_path_3 = directory+tissue_type+'_7_4_plus_3_based_8_to_9.png'
            # out_path_4 = directory+tissue_type+'_7_4_plus_3_based_dendogram.png'
            # out_path_5 = directory+tissue_type+'_7_4_plus_3_based_all.png'
            
            # count_4_3 = cluster_and_plot_cleaned(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold)

            # #cluster on 8 to 9 and plot three. 
            # ref =3
            # out_path_1 = directory+tissue_type+'_8_to_9_based_7_3_plus_4_.png'
            # out_path_2 = directory+tissue_type+'_8_to_9_based_7_4_plus_3_.png'
            # out_path_3 = directory+tissue_type+'_8_to_9_based_8_to_9.png'
            # out_path_4 = directory+tissue_type+'_8_to_9_based_dendogram.png'
            # out_path_5 = directory+tissue_type+'_8_to_9_based_all.png'
            
            # count_8_9 =  cluster_and_plot_cleaned(temp_3_4,temp_4_3, temp_8_9,out_path_1,out_path_2,out_path_3,out_path_4,out_path_5,ref,threshold)
            # # lst.append([threshold,count_3_4,count_4_3,count_8_9])

            print('Threshold:'+str(threshold)+ ' Time taken: ' + str(datetime.timedelta(seconds=(time.time() - start_time_iter))))

        # df = pd.DataFrame(lst,columns=count_columns)
        # df.to_csv(out_csv_all,index=False)


    # dfm = df.melt('threshold',var_name='Reference Groups',value_name='vals')        
    # fig, axes = plt.subplots()
    # colors = [ "black","blue","red"]
    # sns.set_palette(sns.color_palette(colors))

    # ax=sns.pointplot(x="threshold", y="vals", hue='Reference Groups', data=dfm)
    # # ax=df.plot(x='threshold',y=['#Clusters 7(3+4)','#Clusters 7(4+3)', '#Clusters 8 to 9'],kind="bar")
    # ax.set_title('Threshold vs Number of clusters for Tissue Type: ' + tissue_full_name(tissue_type))
    # ax.set_xlabel('Threshold')
    # ax.set_ylabel('#Clusters')

    # fig.tight_layout()    
    # plt.savefig(out_plot_all,dpi=500)
    print("Time taken: " + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\n\n')    
    return




def plot_clustered_heatmaps_cleaned(df_all,batch_id=1):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    out_folder = '../plots/consolidated/cleaned_data_correlation_maps/'
    if batch_id==4:
        out_folder = '/18tb/mux/biopsy_results_20240320/plots/consolidated/cleaned_data_correlation_maps/'

    # create dataframe with one phenotype matrix and metadata.
    #for index in range(10,378):


    # #Cell phenotypes

    #20240611: define batch id

    
    print_column_names(df_all,'df_all') 
    list_index = list(np.r_[0:6,55:78]) #cell phenotypes only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:29]) #cell phenotypes only with meta data for batch 4

    parsed_df =    df_all.iloc[:,list_index]
    
    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_cell(parsed_df,tissue_type,out_folder)

    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_cell(parsed_df,tissue_type,out_folder)

    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_cell(parsed_df,tissue_type,out_folder)

    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_cell(parsed_df,tissue_type,out_folder)

    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_cell(parsed_df,tissue_type,out_folder)

    # #Spatial phenotypes


    #20240611: define batch id
    list_index = list(np.r_[0:6,78:98]) #spatial r=800 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,29:49]) #spatial r=800 pixels Mean of min only with meta data for batch 4

    parsed_df =    df_all.iloc[:,list_index]


    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_800',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_800',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_800',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_800',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_800',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,98:118]) #spatial r=800 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,49:69]) #spatial r=800 pixels Mean of min only with meta data for batch 4
    
    parsed_df =    df_all.iloc[:,list_index]
    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_800',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_800',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_800',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_800',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_800',out_folder)


    list_index = list(np.r_[0:6,118:138]) #spatial r=800 pixels Mean of Mean density only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,69:89]) #spatial r=800 pixels Mean of Mean density only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_800',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_800',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_800',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_800',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_800',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,138:158]) #spatial r=200 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,89:109]) #spatial r=200 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_200',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_200',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_200',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_200',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_200',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,158:178]) #spatial r=200 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,109:129]) #spatial r=200 pixels Mean of Mean only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_200',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_200',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_200',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_200',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_200',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,178:198]) #spatial r=200 pixels Mean of Mean density only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,129:149]) #spatial r=200 pixels Mean of Mean density only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_200',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_200',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_200',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_200',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_200',out_folder)



    #20240611: define batch id
    list_index = list(np.r_[0:6,198:218]) #spatial r=400 pixels Mean of min only with meta data
    if batch_id==4:
            list_index = list(np.r_[0:6,149:169]) #spatial r=400 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]


    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_400',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_400',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_400',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_400',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_400',out_folder)



    #20240611: define batch id
    list_index = list(np.r_[0:6,218:238]) #spatial r=400 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,169:189]) #spatial r=400 pixels Mean of Mean only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_400',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_400',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_400',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_400',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_400',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,238:258]) #spatial r=400 pixels Mean of Mean density  only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,189:209]) #spatial r=400 pixels Mean of Mean density  only with meta data
    parsed_df =    df_all.iloc[:,list_index]    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_400',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_400',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_400',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_400',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_400',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,258:278]) #spatial r=1200 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,209:229]) #spatial r=1200 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]


    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1200',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1200',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1200',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1200',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1200',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,278:298]) #spatial r=1200 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,229:249]) #spatial r=1200 pixels Mean of Mean only with meta data
    parsed_df =    df_all.iloc[:,list_index]
    
    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1200',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1200',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1200',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1200',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1200',out_folder)



    #20240611: define batch id  
    list_index = list(np.r_[0:6,298:318]) #spatial r=1200 pixels Mean of Mean density  only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,249:269]) #spatial r=1200 pixels Mean of Mean density  only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1200',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1200',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1200',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1200',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1200',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,318:338]) #spatial r=1600 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,269:289]) #spatial r=1600 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]

    #20240611: define batch id
    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1600',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1600',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1600',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1600',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_min_1600',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,338:358]) #spatial r=1600 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,289:309]) #spatial r=1600 pixels Mean of Mean only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1600',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1600',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1600',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1600',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_mean_1600',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,358:378]) #spatial r=1600 pixels Mean of Mean density  only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,309:329]) #spatial r=1600 pixels Mean of Mean density  only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    

    tissue_type = 'WSI'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1600',out_folder)
    tissue_type = 'HE_G3'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1600',out_folder)
    tissue_type = 'HE_G4'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1600',out_folder)
    tissue_type = 'HE_Normal'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1600',out_folder)
    tissue_type = 'HE_Stroma'    
    plot_clustered_heatmaps_cleaned_spatial(parsed_df,tissue_type,'mean_of_neighbour_density_1600',out_folder)



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    return


def get_correlation_maps(parsed_df,tissue_type,phenotype_type,root_dir_data,root_dir):

    temp =  parsed_df.loc[parsed_df['Tissue_Type'] == tissue_type]
    out_csv_data=root_dir_data+'Cluster_Input_data_'+ tissue_type+'_'+phenotype_type+'.csv'
    temp.to_csv(out_csv_data,index=False)

    out_path=root_dir_data+'R_Matrix_All_'+ tissue_type+'_'+phenotype_type+'.csv'
    correlations = temp.corr()
    correlations.to_csv(out_path,index=False)

    temp_3_4 =  temp.loc[temp['GS_Grouping'] ==  "7(3+4)"]

    temp_4_3 =  temp.loc[temp['GS_Grouping'] ==  "7(4+3)"]

    temp_8_9 =  temp.loc[temp['GS_Grouping'] ==  "8 to 9"]

    if 'cell_phenotypes' in phenotype_type:
        phenotypes = get_phenotype_list()

        temp_3_4 = temp_3_4.iloc[:,6:29]
        temp_4_3 = temp_4_3.iloc[:,6:29]
        temp_8_9 = temp_8_9.iloc[:,6:29]

    else:
        phenotypes = get_spatial_phenotype_list()


        temp_3_4 = temp_3_4.iloc[:,6:26]
        temp_4_3 = temp_4_3.iloc[:,6:26]
        temp_8_9 = temp_8_9.iloc[:,6:26]


    temp_3_4.columns = phenotypes
    temp_4_3.columns = phenotypes
    temp_8_9.columns = phenotypes   


    out_csv=root_dir_data+'All_kits_phenotype_table_parsed_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir_data+'R_Matrix_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.csv'
    temp_3_4.to_csv(out_csv,index=False)
    correlations_3_4 = temp_3_4.corr()
    correlations_3_4.to_csv(out_path,index=False)


    out_csv=root_dir_data+'All_kits_phenotype_table_parsed_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir_data+'R_Matrix_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.csv'
    temp_4_3.to_csv(out_csv,index=False)
    correlations_4_3 = temp_4_3.corr()
    correlations_4_3.to_csv(out_path,index=False)


    out_csv=root_dir_data+'All_kits_phenotype_table_parsed_8_to_9_'+ tissue_type+'_'+phenotype_type+'.csv'
    out_path=root_dir_data+'R_Matrix_8_to_9_'+ tissue_type+'_'+phenotype_type+'.csv'
    temp_8_9.to_csv(out_csv,index=False)
    correlations_8_9 = temp_8_9.corr()
    correlations_8_9.to_csv(out_path,index=False)

    N_3_4=temp_3_4.shape[0]
    N_4_3=temp_4_3.shape[0]
    N_8_9=temp_8_9.shape[0]

    return correlations_3_4, correlations_4_3, correlations_8_9 , N_3_4, N_4_3,N_8_9

def plot_R_matrix_matrix(phenotype_type,root_dir_data,root_dir,mask,v_min,v_max,\
    HE_Stroma_correlations_3_4, HE_Stroma_correlations_4_3, HE_Stroma_correlations_8_9, HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
    HE_Normal_correlations_3_4, HE_Normal_correlations_4_3, HE_Normal_correlations_8_9, HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
    HE_G3_correlations_3_4, HE_G3_correlations_4_3, HE_G3_correlations_8_9, HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
    HE_G4_correlations_3_4, HE_G4_correlations_4_3, HE_G4_correlations_8_9, HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9):




    if v_min>-1:
        out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_abs.png'
        out_path_matrix_legend=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_abs_legend.png'
    else:
        out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'.png'
        out_path_matrix_legend=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_legend.png'

    fig, axes = plt.subplots(3,4,figsize=(45,30))
    
    tissue_index=0    
    tissue_type='HE_Stroma'
    #plt1
    sns.heatmap(HE_Stroma_correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[0,tissue_index]);
    for i, label in enumerate(HE_Stroma_correlations_3_4.columns):
        axes[0,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0,tissue_index].set_yticklabels(axes[0,tissue_index].get_yticklabels(),size=15)
    axes[0,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(3+4), '+tissue_type+', N='+str(HE_Stroma_N_3_4), size=15)

    # plt2
    sns.heatmap(HE_Stroma_correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[1,tissue_index]);
    for i, label in enumerate(HE_Stroma_correlations_4_3.columns):
        axes[1,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1,tissue_index].set_yticklabels(axes[1,tissue_index].get_yticklabels(),size=15)
    axes[1,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(4+3), '+tissue_type+', N='+str(HE_Stroma_N_4_3), size=15)

    #plt3    
    sns.heatmap(HE_Stroma_correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[2,tissue_index]);
    for i, label in enumerate(HE_Stroma_correlations_8_9.columns):
        axes[2,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2,tissue_index].set_yticklabels(axes[2,tissue_index].get_yticklabels(),size=15)
    axes[2,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 8 to 9, '+tissue_type+', N='+str(HE_Stroma_N_8_9), size=15)

    tissue_index=tissue_index+1
    tissue_type='HE_Normal'

    #plt1
    sns.heatmap(HE_Normal_correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[0,tissue_index]);
    for i, label in enumerate(HE_Normal_correlations_3_4.columns):
        axes[0,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0,tissue_index].set_yticklabels(axes[0,tissue_index].get_yticklabels(),size=15)
    axes[0,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(3+4), '+tissue_type+', N='+str(HE_Normal_N_3_4), size=15)

    # plt2
    sns.heatmap(HE_Normal_correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[1,tissue_index]);
    for i, label in enumerate(HE_Normal_correlations_4_3.columns):
        axes[1,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1,tissue_index].set_yticklabels(axes[1,tissue_index].get_yticklabels(),size=15)
    axes[1,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(4+3), '+tissue_type+', N='+str(HE_Normal_N_4_3), size=15)

    #plt3    
    sns.heatmap(HE_Normal_correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[2,tissue_index]);
    for i, label in enumerate(HE_Normal_correlations_8_9.columns):
        axes[2,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2,tissue_index].set_yticklabels(axes[2,tissue_index].get_yticklabels(),size=15)
    axes[2,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 8 to 9, '+tissue_type+', N='+str(HE_Normal_N_8_9), size=15)

    tissue_index=tissue_index+1
    tissue_type='HE_G3'


    #plt1
    sns.heatmap(HE_G3_correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[0,tissue_index]);
    for i, label in enumerate(HE_G3_correlations_3_4.columns):
        axes[0,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0,tissue_index].set_yticklabels(axes[0,tissue_index].get_yticklabels(),size=15)
    axes[0,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(3+4), '+tissue_type+', N='+str(HE_G3_N_3_4), size=15)

    # plt2
    sns.heatmap(HE_G3_correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[1,tissue_index]);
    for i, label in enumerate(HE_G3_correlations_4_3.columns):
        axes[1,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1,tissue_index].set_yticklabels(axes[1,tissue_index].get_yticklabels(),size=15)
    axes[1,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(4+3), '+tissue_type+', N='+str(HE_G3_N_4_3), size=15)

    #plt3    
    sns.heatmap(HE_G3_correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[2,tissue_index]);
    for i, label in enumerate(HE_G3_correlations_8_9.columns):
        axes[2,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2,tissue_index].set_yticklabels(axes[2,tissue_index].get_yticklabels(),size=15)
    axes[2,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 8 to 9, '+tissue_type+', N='+str(HE_G3_N_8_9), size=15)

    tissue_index=tissue_index+1
    tissue_type='HE_G4'

    #plt1
    sns.heatmap(HE_G4_correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[0,tissue_index]);
    for i, label in enumerate(HE_G4_correlations_3_4.columns):
        axes[0,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0,tissue_index].set_yticklabels(axes[0,tissue_index].get_yticklabels(),size=15)
    axes[0,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(3+4), '+tissue_type+', N='+str(HE_G4_N_3_4), size=15)

    # plt2
    sns.heatmap(HE_G4_correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[1,tissue_index]);
    for i, label in enumerate(HE_G4_correlations_4_3.columns):
        axes[1,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1,tissue_index].set_yticklabels(axes[1,tissue_index].get_yticklabels(),size=15)
    axes[1,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(4+3), '+tissue_type+', N='+str(HE_G4_N_4_3), size=15)

    #plt3    
    sns.heatmap(HE_G4_correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max,linewidths=2,cbar=False,ax=axes[2,tissue_index]);
    for i, label in enumerate(HE_G4_correlations_8_9.columns):
        axes[2,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2,tissue_index].set_yticklabels(axes[2,tissue_index].get_yticklabels(),size=15)
    axes[2,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 8 to 9, '+tissue_type+', N='+str(HE_G4_N_8_9), size=15)

    tissue_index=tissue_index+1


    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    tissue_type='HE_Stroma'


    fig, axes = plt.subplots(1,figsize=(30,15))

    sns.heatmap(HE_Stroma_correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max,linewidths=2,cbar=True,ax=axes);
    for i, label in enumerate(HE_Stroma_correlations_3_4.columns):
        axes.text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes.set_yticklabels(axes.get_yticklabels(),size=15)
    axes.set_xlabel('Pearson Correlation Coefficient R: 7(3+4), '+tissue_type+', N='+str(HE_Stroma_N_3_4), size=20)



    fig.tight_layout()    
    plt.savefig(out_path_matrix_legend,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()




    return


def threshold_R_matrix_matrix_tissue_type(threshold, flag,correlations_3_4,correlations_4_3,correlations_8_9):
    
    temp=correlations_3_4

    temp_np_3_4 = correlations_3_4.to_numpy()
    temp_np_4_3 = correlations_4_3.to_numpy()
    temp_np_8_9 = correlations_8_9.to_numpy()

    
    if 'min' in flag:

        #to numpy 
        #np.where
        #to pd


       
        temp_np_3_4 = np.where(temp_np_3_4 <threshold,1,0)
        temp_np_4_3 = np.where(temp_np_4_3 <threshold,1,0)
        temp_np_8_9 = np.where(temp_np_8_9 <threshold,1,0)

    

    
        # correlations_3_4_t= pd.DataFrame(10.0, index=correlations_3_4.columns, columns=correlations_3_4.columns)
        # correlations_4_3_t= pd.DataFrame(10.0, index=correlations_4_3.columns, columns=correlations_4_3.columns)
        # correlations_8_9_t= pd.DataFrame(10.0, index=correlations_8_9.columns, columns=correlations_8_9.columns)

        # #threshold each within range


        # correlations_3_4  = correlations_3_4.where(correlations_3_4 > threshold, correlations_3_4_t)
        # correlations_4_3  = correlations_4_3.where(correlations_4_3 > threshold, correlations_4_3_t)
        # correlations_8_9  = correlations_8_9.where(correlations_8_9 > threshold, correlations_8_9_t)



    
        # correlations_3_4_t= pd.DataFrame(1.0, index=correlations_3_4.columns, columns=correlations_3_4.columns)
        # correlations_4_3_t= pd.DataFrame(1.0, index=correlations_4_3.columns, columns=correlations_4_3.columns)
        # correlations_8_9_t= pd.DataFrame(1.0, index=correlations_8_9.columns, columns=correlations_8_9.columns)


        # correlations_3_4  = correlations_3_4.where(correlations_3_4 >2, correlations_3_4_t)
        # correlations_4_3  = correlations_4_3.where(correlations_4_3 >2, correlations_4_3_t)
        # correlations_8_9  = correlations_8_9.where(correlations_8_9 >2, correlations_8_9_t)

        # correlations_3_4_t= pd.DataFrame(-1.0, index=correlations_3_4.columns, columns=correlations_3_4.columns)
        # correlations_4_3_t= pd.DataFrame(-1.0, index=correlations_4_3.columns, columns=correlations_4_3.columns)
        # correlations_8_9_t= pd.DataFrame(-1.0, index=correlations_8_9.columns, columns=correlations_8_9.columns)


        # correlations_3_4  = -1.0* correlations_3_4.where(correlations_3_4 <10, correlations_3_4_t)
        # correlations_4_3  = -1.0* correlations_4_3.where(correlations_4_3 <10, correlations_4_3_t)
        # correlations_8_9  = -1.0* correlations_8_9.where(correlations_8_9 <10, correlations_8_9_t)

    
        # correlations_3_4_t= pd.DataFrame(0.0, index=correlations_3_4.columns, columns=correlations_3_4.columns)
        # correlations_4_3_t= pd.DataFrame(0.0, index=correlations_4_3.columns, columns=correlations_4_3.columns)
        # correlations_8_9_t= pd.DataFrame(0.0, index=correlations_8_9.columns, columns=correlations_8_9.columns)



        # correlations_3_4  = correlations_3_4.where(correlations_3_4 >0, correlations_3_4_t)
        # correlations_4_3  = correlations_4_3.where(correlations_4_3 >0, correlations_4_3_t)
        # correlations_8_9  = correlations_8_9.where(correlations_8_9 >0, correlations_8_9_t)
    
        print('<threshold:',threshold)


        # mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
        # np.fill_diagonal(mask, False)

        # frameinfo = getframeinfo(currentframe())
        # print(os.path.basename(frameinfo.filename), frameinfo.lineno)


        # fig, axes = plt.subplots(1,2,figsize=(20,10))

        # v_min=0
        # v_max=3
        # #plt1
        # sns.heatmap(temp, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0]);
        # for i, label in enumerate(temp.columns):
        #     axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
        # axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
        # axes[0].set_xlabel('Original', size=15)

        # # plt2
        # sns.heatmap(correlations_3_4, cmap='jet', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[1]);
        # for i, label in enumerate(correlations_3_4.columns):
        #     axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
        # axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
        # axes[1].set_xlabel('Thresholded', size=15)

        



        # fig.tight_layout()    
        # plt.savefig('temp_low.png',dpi=500)

        # plt.figure().clear()
        # plt.close()
        # plt.cla()
        # plt.clf()

        # exit()


    else:




        #to numpy 
        #np.where
        #to pd

        temp_np_3_4 = np.where(temp_np_3_4 >threshold,1,0)
        temp_np_4_3 = np.where(temp_np_4_3 >threshold,1,0)
        temp_np_8_9 = np.where(temp_np_8_9 >threshold,1,0)

        # correlations_3_4_t= pd.DataFrame(-100.0, index=correlations_3_4.columns, columns=correlations_3_4.columns)
        # correlations_4_3_t= pd.DataFrame(-100.0, index=correlations_4_3.columns, columns=correlations_4_3.columns)
        # correlations_8_9_t= pd.DataFrame(-100.0, index=correlations_8_9.columns, columns=correlations_8_9.columns)


        # #threshold each within range


        # correlations_3_4  = correlations_3_4.where(correlations_3_4 > threshold, correlations_3_4_t)
        # correlations_4_3  = correlations_4_3.where(correlations_4_3 > threshold, correlations_4_3_t)
        # correlations_8_9  = correlations_8_9.where(correlations_8_9 > threshold, correlations_8_9_t)



        # correlations_3_4_t= pd.DataFrame(1.0, index=correlations_3_4.columns, columns=correlations_3_4.columns)
        # correlations_4_3_t= pd.DataFrame(1.0, index=correlations_4_3.columns, columns=correlations_4_3.columns)
        # correlations_8_9_t= pd.DataFrame(1.0, index=correlations_8_9.columns, columns=correlations_8_9.columns)

        # correlations_3_4  = correlations_3_4.where(correlations_3_4 < 0, correlations_3_4_t)
        # correlations_4_3  = correlations_4_3.where(correlations_4_3 < 0, correlations_4_3_t)
        # correlations_8_9  = correlations_8_9.where(correlations_8_9 < 0, correlations_8_9_t)


        # correlations_3_4_t= pd.DataFrame(0.0, index=correlations_3_4.columns, columns=correlations_3_4.columns)
        # correlations_4_3_t= pd.DataFrame(0.0, index=correlations_4_3.columns, columns=correlations_4_3.columns)
        # correlations_8_9_t= pd.DataFrame(0.0, index=correlations_8_9.columns, columns=correlations_8_9.columns)


        # correlations_3_4  = correlations_3_4.where(correlations_3_4 > 0, correlations_3_4_t)
        # correlations_4_3  = correlations_4_3.where(correlations_4_3 > 0, correlations_4_3_t)
        # correlations_8_9  = correlations_8_9.where(correlations_8_9 > 0, correlations_8_9_t)

        print('> threshold:',threshold)

        # frameinfo = getframeinfo(currentframe())
        # print(os.path.basename(frameinfo.filename), frameinfo.lineno)

        # mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
        # np.fill_diagonal(mask, False)

        # frameinfo = getframeinfo(currentframe())
        # print(os.path.basename(frameinfo.filename), frameinfo.lineno)


        # fig, axes = plt.subplots(1,2,figsize=(20,10))

        # v_min=0
        # v_max=3
        # #plt1
        # sns.heatmap(temp, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0]);
        # for i, label in enumerate(temp.columns):
        #     axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
        # axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
        # axes[0].set_xlabel('Original', size=15)

        # # plt2
        # sns.heatmap(correlations_3_4, cmap='jet', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[1]);
        # for i, label in enumerate(correlations_3_4.columns):
        #     axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
        # axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
        # axes[1].set_xlabel('Thresholded', size=15)

        # fig.tight_layout()    
        # plt.savefig('temp_high.png',dpi=500)

        # plt.figure().clear()
        # plt.close()
        # plt.cla()
        # plt.clf()

        # exit()

    correlations_3_4= pd.DataFrame(temp_np_3_4, index=correlations_3_4.columns, columns=correlations_3_4.columns)
    correlations_4_3= pd.DataFrame(temp_np_4_3, index=correlations_4_3.columns, columns=correlations_4_3.columns)
    correlations_8_9= pd.DataFrame(temp_np_8_9, index=correlations_8_9.columns, columns=correlations_8_9.columns)



    # mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
    # np.fill_diagonal(mask, False)

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    # fig, axes = plt.subplots(1,2,figsize=(20,10))

    # v_min=0
    # v_max=3
    # #plt1
    # sns.heatmap(temp, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0]);
    # for i, label in enumerate(temp.columns):
    #     axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    # axes[0].set_xlabel('Original', size=15)

    # # plt2
    # sns.heatmap(correlations_3_4, cmap='jet', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[1]);
    # for i, label in enumerate(correlations_3_4.columns):
    #     axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    # axes[1].set_xlabel('Thresholded', size=15)

    



    # fig.tight_layout()    
    # plt.savefig('temp.png',dpi=500)

    # plt.figure().clear()
    # plt.close()
    # plt.cla()
    # plt.clf()

    # print('threshold:',threshold)

    # print("temp top 5 rows\n",temp.head())
    # # print("temp bottom 5 rows\n",temp.tail())
    # print("temp shape\n",temp.shape)

    # # print_column_names(temp,'temp')    
    # # print('temp dtypes',temp.dtypes)

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    # print("correlations_3_4 top 5 rows\n",correlations_3_4.head())
    # # print("correlations_3_4 bottom 5 rows\n",correlations_3_4.tail())
    # print("correlations_3_4 shape\n",correlations_3_4.shape)

    # # print_column_names(correlations_3_4,'correlations_3_4')    
    # # print('correlations_3_4 dtypes',correlations_3_4.dtypes) 

    # print("correlations_3_4_t top 5 rows\n",correlations_3_4_t.head())
    # # print("correlations_3_4_t bottom 5 rows\n",correlations_3_4_t.tail())
    # print("correlations_3_4_t shape\n",correlations_3_4_t.shape)

    # # print_column_names(correlations_3_4_t,'correlations_3_4_t')    
    # # print('correlations_3_4_t dtypes',correlations_3_4_t.dtypes) 

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    # exit()


    #count for each cell--> sum the 3 groups

    # temp = correlations_3_4.add(correlations_4_3)
    # correlations_count = temp.add(correlations_8_9)



    correlations_count = correlations_3_4 + correlations_4_3+ correlations_8_9


    # mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
    # np.fill_diagonal(mask, False)

    # fig, axes = plt.subplots(1,4,figsize=(50,10))

    # v_min=0
    # v_max=3

    # #plt1
    # sns.heatmap(correlations_3_4, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0]);
    # for i, label in enumerate(correlations_3_4.columns):
    #     axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    # axes[0].set_xlabel('correlations_3_4 ', size=15)

    # #plt2
    # sns.heatmap(correlations_4_3, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[1]);
    # for i, label in enumerate(correlations_4_3.columns):
    #     axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    # axes[1].set_xlabel('correlations_4_3 ', size=15)


    # #plt3
    # sns.heatmap(correlations_8_9, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[2]);
    # for i, label in enumerate(correlations_8_9.columns):
    #     axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    # axes[2].set_xlabel('correlations_8_9 ', size=15)

    # # plt5
    # sns.heatmap(correlations_count, cmap='jet', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[3]);
    # for i, label in enumerate(correlations_count.columns):
    #     axes[3].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[3].set_yticklabels(axes[3].get_yticklabels(),size=15)
    # axes[3].set_xlabel('Sum all', size=15)


    # fig.tight_layout()    
    # plt.savefig('temp_sums.png',dpi=500)

    # plt.figure().clear()
    # plt.close()
    # plt.cla()
    # plt.clf()


    # exit()
    #return matrix

    correlations_count=correlations_count.astype('int32')
    return correlations_count



def threshold_R_matrix_matrix_patient_type(threshold, flag,HE_Stroma_correlations,HE_Normal_correlations,HE_G3_correlations,HE_G4_correlations):


    


    #threshold each within range


    temp_np_Stroma = HE_Stroma_correlations.to_numpy()
    temp_np_Normal = HE_Normal_correlations.to_numpy()
    temp_np_G3 = HE_G3_correlations.to_numpy()
    temp_np_G4 = HE_G4_correlations.to_numpy()

    if 'min' in flag:

        temp_np_Stroma = np.where(temp_np_Stroma <threshold,1,0)
        temp_np_Normal = np.where(temp_np_Normal <threshold,1,0)
        temp_np_G3 = np.where(temp_np_G3 <threshold,1,0)
        temp_np_G4 = np.where(temp_np_G4 <threshold,1,0)
        print('< threshold:',threshold)

    else:

        temp_np_Stroma = np.where(temp_np_Stroma >threshold,1,0)
        temp_np_Normal = np.where(temp_np_Normal >threshold,1,0)
        temp_np_G3 = np.where(temp_np_G3 >threshold,1,0)
        temp_np_G4 = np.where(temp_np_G4 >threshold,1,0)

        print('> threshold:',threshold)


    HE_Stroma_correlations= pd.DataFrame(temp_np_Stroma, index=HE_Stroma_correlations.columns, columns=HE_Stroma_correlations.columns)
    HE_Normal_correlations= pd.DataFrame(temp_np_Normal, index=HE_Normal_correlations.columns, columns=HE_Normal_correlations.columns)
    HE_G3_correlations= pd.DataFrame(temp_np_G3, index=HE_G3_correlations.columns, columns=HE_G3_correlations.columns)
    HE_G4_correlations= pd.DataFrame(temp_np_G4, index=HE_G4_correlations.columns, columns=HE_G4_correlations.columns)



    #count for each cell--> sum the 4 groups

    # temp = HE_Stroma_correlations.add(HE_Normal_correlations)
    # temp = temp.add(HE_G3_correlations)
    # correlations_count = temp.add(HE_G4_correlations)

    
    correlations_count = HE_Stroma_correlations + HE_Normal_correlations + HE_G3_correlations+HE_G4_correlations 

    correlations_count=correlations_count.astype('int32')

    #return matrix
    return correlations_count



    return 

    
def threshold_R_matrix_matrix(range_min, range_max,phenotype_type,root_dir_data,root_dir,mask,\
    HE_Stroma_correlations_3_4, HE_Stroma_correlations_4_3, HE_Stroma_correlations_8_9, HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
    HE_Normal_correlations_3_4, HE_Normal_correlations_4_3, HE_Normal_correlations_8_9, HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
    HE_G3_correlations_3_4, HE_G3_correlations_4_3, HE_G3_correlations_8_9, HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
    HE_G4_correlations_3_4, HE_G4_correlations_4_3, HE_G4_correlations_8_9, HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9):


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)



    #Across HE_Stroma
    #Across HE_Normal
    #Across HE_G3
    #Across HE_G4
    low_correlations_count_Stroma = threshold_R_matrix_matrix_tissue_type(range_min, 'min',HE_Stroma_correlations_3_4,HE_Stroma_correlations_4_3,HE_Stroma_correlations_8_9)
    low_correlations_count_Normal = threshold_R_matrix_matrix_tissue_type(range_min, 'min',HE_Normal_correlations_3_4,HE_Normal_correlations_4_3,HE_Normal_correlations_8_9)
    low_correlations_count_G3 = threshold_R_matrix_matrix_tissue_type(range_min, 'min',HE_G3_correlations_3_4,HE_G3_correlations_4_3,HE_G3_correlations_8_9)
    low_correlations_count_G4 = threshold_R_matrix_matrix_tissue_type(range_min, 'min',HE_G4_correlations_3_4,HE_G4_correlations_4_3,HE_G4_correlations_8_9)

    #Across 3+4
    #Across 4+3
    #Across 8 to 9
    low_correlations_count_3_4 = threshold_R_matrix_matrix_patient_type(range_min, 'min',HE_Stroma_correlations_3_4,HE_Normal_correlations_3_4,HE_G3_correlations_3_4,HE_G4_correlations_3_4)
    low_correlations_count_4_3 = threshold_R_matrix_matrix_patient_type(range_min, 'min',HE_Stroma_correlations_4_3,HE_Normal_correlations_4_3,HE_G3_correlations_4_3,HE_G4_correlations_4_3)
    low_correlations_count_8_9 = threshold_R_matrix_matrix_patient_type(range_min, 'min',HE_Stroma_correlations_8_9,HE_Normal_correlations_8_9,HE_G3_correlations_8_9,HE_G4_correlations_8_9)



    # temp_count = low_correlations_count_Stroma.add(low_correlations_count_Normal)
    # temp_count = temp_count.add(low_correlations_count_G3)
    # temp_count = temp_count.add(low_correlations_count_G4)
    # temp_count = temp_count.add(low_correlations_count_3_4)
    # temp_count = temp_count.add(low_correlations_count_4_3)
    # low_correlations_count_all = temp_count.add(low_correlations_count_8_9)
    low_correlations_count_all = low_correlations_count_Stroma +low_correlations_count_Normal +low_correlations_count_G3 +low_correlations_count_G4 + \
                                low_correlations_count_3_4 +low_correlations_count_4_3 + low_correlations_count_8_9 

    low_correlations_count_all= low_correlations_count_all/2





    #Across HE_Stroma
    #Across HE_Normal
    #Across HE_G3
    #Across HE_G4

    high_correlations_count_Stroma = threshold_R_matrix_matrix_tissue_type(range_max, 'max',HE_Stroma_correlations_3_4,HE_Stroma_correlations_4_3,HE_Stroma_correlations_8_9)
    high_correlations_count_Normal = threshold_R_matrix_matrix_tissue_type(range_max, 'max',HE_Normal_correlations_3_4,HE_Normal_correlations_4_3,HE_Normal_correlations_8_9)
    high_correlations_count_G3 = threshold_R_matrix_matrix_tissue_type(range_max, 'max',HE_G3_correlations_3_4,HE_G3_correlations_4_3,HE_G3_correlations_8_9)
    high_correlations_count_G4 = threshold_R_matrix_matrix_tissue_type(range_max, 'max',HE_G4_correlations_3_4,HE_G4_correlations_4_3,HE_G4_correlations_8_9)

    
    #Across 3+4
    #Across 4+3
    #Across 8 to 9
    high_correlations_count_3_4 = threshold_R_matrix_matrix_patient_type(range_max, 'max',HE_Stroma_correlations_3_4,HE_Normal_correlations_3_4,HE_G3_correlations_3_4,HE_G4_correlations_3_4)
    high_correlations_count_4_3 = threshold_R_matrix_matrix_patient_type(range_max, 'max',HE_Stroma_correlations_4_3,HE_Normal_correlations_4_3,HE_G3_correlations_4_3,HE_G4_correlations_4_3)
    high_correlations_count_8_9 = threshold_R_matrix_matrix_patient_type(range_max, 'max',HE_Stroma_correlations_8_9,HE_Normal_correlations_8_9,HE_G3_correlations_8_9,HE_G4_correlations_8_9)

    # temp_count = high_correlations_count_Stroma.add(high_correlations_count_Normal)
    # temp_count = temp_count.add(high_correlations_count_G3)
    # temp_count = temp_count.add(high_correlations_count_G4)
    # temp_count = temp_count.add(high_correlations_count_3_4)
    # temp_count = temp_count.add(high_correlations_count_4_3)
    # high_correlations_count_all = temp_count.add(high_correlations_count_8_9)

    high_correlations_count_all = high_correlations_count_Stroma +high_correlations_count_Normal +high_correlations_count_G3 +high_correlations_count_G4 + \
                                high_correlations_count_3_4 +high_correlations_count_4_3 + high_correlations_count_8_9 

    high_correlations_count_all= high_correlations_count_all/2
    print("high_correlations_count_all top 5 rows\n",high_correlations_count_all.head())
    print("high_correlations_count_all bottom 5 rows\n",high_correlations_count_all.tail())



    print("low_correlations_count_all top 5 rows\n",low_correlations_count_all.head())
    print("low_correlations_count_all bottom 5 rows\n",low_correlations_count_all.tail())


    # mask = np.triu(np.ones_like(high_correlations_count_G3, dtype=np.bool))
    # np.fill_diagonal(mask, False)

    # fig, axes = plt.subplots(4,2,figsize=(40,40))

    # v_min=0
    # v_max=3

    # #plt1
    # sns.heatmap(high_correlations_count_Stroma, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0,0]);
    # for i, label in enumerate(high_correlations_count_Stroma.columns):
    #     axes[0,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[0,0].set_yticklabels(axes[0,0].get_yticklabels(),size=15)
    # axes[0,0].set_xlabel('high_correlations_count_Stroma ', size=15)

    # #plt2
    # sns.heatmap(high_correlations_count_Normal, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0,1]);
    # for i, label in enumerate(high_correlations_count_Normal.columns):
    #     axes[0,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[0,1].set_yticklabels(axes[0,1].get_yticklabels(),size=15)
    # axes[0,1].set_xlabel('high_correlations_count_Normal ', size=15)


    # #plt3
    # sns.heatmap(high_correlations_count_G3, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[1,0]);
    # for i, label in enumerate(high_correlations_count_G3.columns):
    #     axes[1,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[1,0].set_yticklabels(axes[1,0].get_yticklabels(),size=15)
    # axes[1,0].set_xlabel('high_correlations_count_G3 ', size=15)

    # #plt3
    # sns.heatmap(high_correlations_count_G4, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[1,1]);
    # for i, label in enumerate(high_correlations_count_G4.columns):
    #     axes[1,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[1,1].set_yticklabels(axes[1,1].get_yticklabels(),size=15)
    # axes[1,1].set_xlabel('high_correlations_count_G4 ', size=15)

    # #plt3
    # sns.heatmap(high_correlations_count_3_4, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[2,0]);
    # for i, label in enumerate(high_correlations_count_3_4.columns):
    #     axes[2,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[2,0].set_yticklabels(axes[2,0].get_yticklabels(),size=15)
    # axes[2,0].set_xlabel('high_correlations_count_3_4 ', size=15)

    # #plt3
    # sns.heatmap(high_correlations_count_4_3, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[2,1]);
    # for i, label in enumerate(high_correlations_count_4_3.columns):
    #     axes[2,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[2,1].set_yticklabels(axes[2,1].get_yticklabels(),size=15)
    # axes[2,1].set_xlabel('high_correlations_count_4_3 ', size=15)

    # #plt3
    # sns.heatmap(high_correlations_count_8_9, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[3,0]);
    # for i, label in enumerate(high_correlations_count_8_9.columns):
    #     axes[3,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[3,0].set_yticklabels(axes[3,0].get_yticklabels(),size=15)
    # axes[3,0].set_xlabel('high_correlations_count_8_9 ', size=15)

    # # plt4
    # sns.heatmap(high_correlations_count_all, cmap='jet', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[3,1]);
    # for i, label in enumerate(high_correlations_count_all.columns):
    #     axes[3,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[3,1].set_yticklabels(axes[3,1].get_yticklabels(),size=15)
    # axes[3,1].set_xlabel('Sum all', size=15)


    # fig.tight_layout()    
    # plt.savefig('temp_sums_high.png',dpi=500)

    # plt.figure().clear()
    # plt.close()
    # plt.cla()
    # plt.clf()


    # mask = np.triu(np.ones_like(high_correlations_count_G3, dtype=np.bool))
    # np.fill_diagonal(mask, False)

    # fig, axes = plt.subplots(4,2,figsize=(40,40))

    # v_min=0
    # v_max=3

    # #plt1
    # sns.heatmap(low_correlations_count_Stroma, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0,0]);
    # for i, label in enumerate(low_correlations_count_Stroma.columns):
    #     axes[0,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[0,0].set_yticklabels(axes[0,0].get_yticklabels(),size=15)
    # axes[0,0].set_xlabel('low_correlations_count_Stroma ', size=15)

    # #plt2
    # sns.heatmap(low_correlations_count_Normal, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0,1]);
    # for i, label in enumerate(low_correlations_count_Normal.columns):
    #     axes[0,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[0,1].set_yticklabels(axes[0,1].get_yticklabels(),size=15)
    # axes[0,1].set_xlabel('low_correlations_count_Normal ', size=15)


    # #plt3
    # sns.heatmap(low_correlations_count_G3, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[1,0]);
    # for i, label in enumerate(low_correlations_count_G3.columns):
    #     axes[1,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[1,0].set_yticklabels(axes[1,0].get_yticklabels(),size=15)
    # axes[1,0].set_xlabel('low_correlations_count_G3 ', size=15)

    # #plt3
    # sns.heatmap(low_correlations_count_G4, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[1,1]);
    # for i, label in enumerate(low_correlations_count_G4.columns):
    #     axes[1,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[1,1].set_yticklabels(axes[1,1].get_yticklabels(),size=15)
    # axes[1,1].set_xlabel('low_correlations_count_G4 ', size=15)

    # #plt3
    # sns.heatmap(low_correlations_count_3_4, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[2,0]);
    # for i, label in enumerate(low_correlations_count_3_4.columns):
    #     axes[2,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[2,0].set_yticklabels(axes[2,0].get_yticklabels(),size=15)
    # axes[2,0].set_xlabel('low_correlations_count_3_4 ', size=15)

    # #plt3
    # sns.heatmap(low_correlations_count_4_3, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[2,1]);
    # for i, label in enumerate(low_correlations_count_4_3.columns):
    #     axes[2,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[2,1].set_yticklabels(axes[2,1].get_yticklabels(),size=15)
    # axes[2,1].set_xlabel('low_correlations_count_4_3 ', size=15)

    # #plt3
    # sns.heatmap(low_correlations_count_8_9, cmap='jet', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[3,0]);
    # for i, label in enumerate(low_correlations_count_8_9.columns):
    #     axes[3,0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[3,0].set_yticklabels(axes[3,0].get_yticklabels(),size=15)
    # axes[3,0].set_xlabel('low_correlations_count_8_9 ', size=15)

    # # plt4
    # sns.heatmap(low_correlations_count_all, cmap='jet', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[3,1]);
    # for i, label in enumerate(low_correlations_count_all.columns):
    #     axes[3,1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    # axes[3,1].set_yticklabels(axes[3,1].get_yticklabels(),size=15)
    # axes[3,1].set_xlabel('Sum all', size=15)

    # fig.tight_layout()    
    # plt.savefig('temp_sums_low.png',dpi=500)

    # plt.figure().clear()
    # plt.close()
    # plt.cla()
    # plt.clf()


    # exit()


    # sns.set_palette(sns.color_palette("colorblind"))

    #Combine the correlations in plot


    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_high_tissue.png'


    fig, axes = plt.subplots(1,4,figsize=(40,10))
    v_min=0
    v_max=3

    #plt1
    sns.heatmap(high_correlations_count_Stroma, cmap='Set3', annot=True, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[0]);
    for i, label in enumerate(high_correlations_count_Stroma.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('High Stroma, >'+str(range_max), size=15)

    # plt2
    sns.heatmap(high_correlations_count_Normal, cmap='Set3', annot=True, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[1]);
    for i, label in enumerate(high_correlations_count_Normal.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('High Normal, >'+str(range_max), size=15)

    #plt3    
    sns.heatmap(high_correlations_count_G3, cmap='Set3', annot=True, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[2]);
    for i, label in enumerate(high_correlations_count_G3.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('High G3, >'+str(range_max), size=15)

    #plt4    
    sns.heatmap(high_correlations_count_G4, cmap='Set3', annot=True, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[3]);
    for i, label in enumerate(high_correlations_count_G4.columns):
        axes[3].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[3].set_yticklabels(axes[3].get_yticklabels(),size=15)
    axes[3].set_xlabel('High G4, >'+str(range_max), size=15)



    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()




    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_high_patient.png'


    fig, axes = plt.subplots(3,1,figsize=(10,40))
    v_min=0
    v_max=4

    #plt1
    sns.heatmap(high_correlations_count_3_4, cmap='Set3', annot=True, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[0]);
    for i, label in enumerate(high_correlations_count_3_4.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('High 7(3+4), >'+str(range_max), size=15)

    # plt2
    sns.heatmap(high_correlations_count_4_3, cmap='Set3', annot=True, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[1]);
    for i, label in enumerate(high_correlations_count_4_3.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('High 7(4+3), >'+str(range_max), size=15)

    #plt3    
    sns.heatmap(high_correlations_count_8_9, cmap='Set3', annot=True, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[2]);
    for i, label in enumerate(high_correlations_count_8_9.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('High 8 to 9, >'+str(range_max), size=15)



    

    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()





    #Combine the correlations in plot


    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_low_tissue.png'


    fig, axes = plt.subplots(1,4,figsize=(40,10))

    v_min=0
    v_max=3
    #plt1
    sns.heatmap(low_correlations_count_Stroma, cmap='Set3', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0]);
    for i, label in enumerate(low_correlations_count_Stroma.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('Low Stroma,<'+str(range_min), size=15)

    # plt2
    sns.heatmap(low_correlations_count_Normal, cmap='Set3', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[1]);
    for i, label in enumerate(low_correlations_count_Normal.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('Low Normal , <'+str(range_min), size=15)

    #plt3    
    sns.heatmap(low_correlations_count_G3, cmap='Set3', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[2]);
    for i, label in enumerate(low_correlations_count_G3.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('Low G3 , <'+str(range_min), size=15)



    #plt4    
    sns.heatmap(low_correlations_count_G4, cmap='Set3', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[3]);
    for i, label in enumerate(low_correlations_count_G4.columns):
        axes[3].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[3].set_yticklabels(axes[3].get_yticklabels(),size=15)
    axes[3].set_xlabel('Low G4 , <'+str(range_min), size=15)



    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()




    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_low_patient.png'


    fig, axes = plt.subplots(3,1,figsize=(10,40))
    v_min=0
    v_max=4

    #plt1
    sns.heatmap(low_correlations_count_3_4, cmap='Set3', annot=True, mask=mask, xticklabels=False, linewidths=2,cbar=True,ax=axes[0]);
    for i, label in enumerate(low_correlations_count_3_4.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('Low 7(3+4), <'+str(range_min), size=15)

    # plt2
    sns.heatmap(low_correlations_count_4_3, cmap='Set3', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[1]);
    for i, label in enumerate(low_correlations_count_4_3.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('Low 7(4+3), <'+str(range_min), size=15)

    #plt3    
    sns.heatmap(low_correlations_count_8_9, cmap='Set3', annot=True, mask=mask, xticklabels=False,  linewidths=2,cbar=True,ax=axes[2]);
    for i, label in enumerate(low_correlations_count_8_9.columns):
        axes[2].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[2].set_yticklabels(axes[2].get_yticklabels(),size=15)
    axes[2].set_xlabel('Low 8 to 9, <'+str(range_min), size=15)


    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()



    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_high_low.png'


    fig, axes = plt.subplots(1,2,figsize=(30,10))
    v_min=0
    v_max=12

    #plt1
    sns.heatmap(high_correlations_count_all, cmap='Set3', annot=True, mask=mask, xticklabels=False, vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[0]);
    for i, label in enumerate(high_correlations_count_all.columns):
        axes[0].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[0].set_yticklabels(axes[0].get_yticklabels(),size=15)
    axes[0].set_xlabel('High All, >'+str(range_max), size=15)

    # plt2
    sns.heatmap(low_correlations_count_all, cmap='Set3', annot=True, mask=mask, xticklabels=False,  vmin=v_min, vmax=v_max, linewidths=2,cbar=True,ax=axes[1]);
    for i, label in enumerate(low_correlations_count_all.columns):
        axes[1].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    axes[1].set_yticklabels(axes[1].get_yticklabels(),size=15)
    axes[1].set_xlabel('Low All, <'+str(range_min), size=15)


    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()



    return


def parse_col_from_R_matrix(correlations):


    X = correlations.to_numpy()

    col_vector = X[np.triu_indices(X.shape[0], k = 0)]
    # print(col_vector)

    return col_vector




def parse_R_map(correlations_map):

    pair_order_list = correlations_map.index 
    pair_order_list2 = []
    for pair in pair_order_list:
        if pair[0] == pair[1]:
            pair_order_list2.append(pair)        

    correlations_map  =  correlations_map.drop(pair_order_list2)

    return correlations_map

def get_display_phenotype_name(phenotype_name,phenotype_type):

    column_name = phenotype_name

    if 'cell_phenotypes' in phenotype_type:
        column_name = phenotype_name  +': Cell Density ($\\frac{Cells}{mm^2}$)'

    if 'mean_of_min_800' in phenotype_type:
        column_name = phenotype_name  +' Min Distance (r=800px,$\mu m$)' 

    if 'mean_of_mean_800' in phenotype_type:
        column_name = phenotype_name  +' Mean Distance (r=800px,$\mu m$)'

    if 'mean_of_neighbour_density_800' in phenotype_type:
        column_name = phenotype_name  +' Density (r=800px,$\\frac{Cells}{mm^2}$)'

    if 'mean_of_min_200' in phenotype_type:
        column_name = phenotype_name  +' Min Distance (r=200px,$\mu m$)' 

    if 'mean_of_mean_200' in phenotype_type:
        column_name = phenotype_name  +' Mean Distance (r=200px,$\mu m$)'

    if 'mean_of_neighbour_density_200' in phenotype_type:
        column_name = phenotype_name  +' Density (r=200px,$\\frac{Cells}{mm^2}$)'

    if 'mean_of_min_400' in phenotype_type:
        column_name = phenotype_name  +' Min Distance (r=400px,$\mu m$)' 
    
    if 'mean_of_mean_400' in phenotype_type:
        column_name = phenotype_name  +' Mean Distance (r=400px,$\mu m$)'

    if 'mean_of_neighbour_density_400' in phenotype_type:
        column_name = phenotype_name  +' Density (r=400px,$\\frac{Cells}{mm^2}$)'
  
    if 'mean_of_min_1200' in phenotype_type:
        column_name = phenotype_name  +' Min Distance (r=1200px,$\mu m$)' 
  
    if 'mean_of_mean_1200' in phenotype_type:
        column_name = phenotype_name  +' Mean Distance (r=1200px,$\mu m$)'

    if 'mean_of_neighbour_density_1200' in phenotype_type:
        column_name = phenotype_name  +' Density (r=1200px,$\\frac{Cells}{mm^2}$)'

    if 'mean_of_min_1600' in phenotype_type:
        column_name = phenotype_name  +' Min Distance (r=1600px,$\mu m$)' 
   
    if 'mean_of_mean_1600' in phenotype_type:
        column_name = phenotype_name  +' Mean Distance (r=1600px,$\mu m$)'

    if 'mean_of_neighbour_density_1600' in phenotype_type:
        column_name = phenotype_name  +' Density (r=1600px,$\\frac{Cells}{mm^2}$)'

    return column_name



def get_full_phenotype_name(phenotype_name,phenotype_type):
    column_name = phenotype_name

    if 'cell_phenotypes' in phenotype_type:
        column_name = phenotype_name  +': Cell Density (Cells/mm2)'

    if 'mean_of_min_800' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Nearest Neighbour Distance (r=800 pixels, Micron)' 

    if 'mean_of_mean_800' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Mean Neighbour Distance (r=800 pixels, Micron)'

    if 'mean_of_neighbour_density_800' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Neighbour Density (r=800 pixels, Cells/mm2)'

    if 'mean_of_min_200' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Nearest Neighbour Distance (r=200 pixels, Micron)' 

    if 'mean_of_mean_200' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Mean Neighbour Distance (r=200 pixels, Micron)'

    if 'mean_of_neighbour_density_200' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Neighbour Density (r=200 pixels, Cells/mm2)'

    if 'mean_of_min_400' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Nearest Neighbour Distance (r=400 pixels, Micron)' 
    
    if 'mean_of_mean_400' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Mean Neighbour Distance (r=400 pixels, Micron)'

    if 'mean_of_neighbour_density_400' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Neighbour Density (r=400 pixels, Cells/mm2)'
  
    if 'mean_of_min_1200' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Nearest Neighbour Distance (r=1200 pixels, Micron)' 
  
    if 'mean_of_mean_1200' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Mean Neighbour Distance (r=1200 pixels, Micron)'


    if 'mean_of_neighbour_density_1200' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Neighbour Density (r=1200 pixels, Cells/mm2)'

    if 'mean_of_min_1600' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Nearest Neighbour Distance (r=1600 pixels, Micron)' 
   
    if 'mean_of_mean_1600' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Mean Neighbour Distance (r=1600 pixels, Micron)'

    if 'mean_of_neighbour_density_1600' in phenotype_type:
        column_name = phenotype_name  +' from Carcinoma: Mean of Neighbour Density (r=1600 pixels, Cells/mm2)'




    return column_name


def process_R_map(phenotype_type,root_dir_data,root_dir,threshold,correlations_map,parsed_df):


    #now process the R_map

    #threshold


    temp_np = correlations_map.to_numpy()       
    temp_np = np.where(temp_np >threshold,1,0)   

    correlations_map_threshold= pd.DataFrame(temp_np, index=correlations_map.index, columns=correlations_map.columns)

    correlations_map_threshold=correlations_map_threshold.astype('int32')


#    columns = ['HE_Stroma_correlations_3_4','HE_Stroma_correlations_4_3','HE_Stroma_correlations_8_9','HE_Normal_correlations_3_4','HE_Normal_correlations_4_3','HE_Normal_correlations_8_9',\
#    'HE_G3_correlations_3_4','HE_G3_correlations_4_3','HE_G3_correlations_8_9','HE_G4_correlations_3_4',\
#    'HE_G4_correlations_4_3','HE_G4_correlations_8_9']

    correlations_map_threshold['count_Stroma'] = correlations_map_threshold['HE_Stroma_correlations_3_4']     + correlations_map_threshold['HE_Stroma_correlations_4_3']    + correlations_map_threshold['HE_Stroma_correlations_8_9']
    correlations_map_threshold['count_Normal'] = correlations_map_threshold['HE_Normal_correlations_3_4']     + correlations_map_threshold['HE_Normal_correlations_4_3']    + correlations_map_threshold['HE_Normal_correlations_8_9']
    correlations_map_threshold['count_G3'] = correlations_map_threshold['HE_G3_correlations_3_4']     + correlations_map_threshold['HE_G3_correlations_4_3']    + correlations_map_threshold['HE_G3_correlations_8_9']
    correlations_map_threshold['count_G4'] = correlations_map_threshold['HE_G4_correlations_3_4']     + correlations_map_threshold['HE_G4_correlations_4_3']    + correlations_map_threshold['HE_G4_correlations_8_9']

    correlations_map_threshold['count_3_4'] = correlations_map_threshold['HE_Stroma_correlations_3_4'] +correlations_map_threshold['HE_Normal_correlations_3_4'] + correlations_map_threshold['HE_G3_correlations_3_4'] +    correlations_map_threshold['HE_G4_correlations_3_4'] 
    correlations_map_threshold['count_4_3'] = correlations_map_threshold['HE_Stroma_correlations_4_3'] +correlations_map_threshold['HE_Normal_correlations_4_3'] + correlations_map_threshold['HE_G3_correlations_4_3'] +    correlations_map_threshold['HE_G4_correlations_4_3'] 
    correlations_map_threshold['count_8_9'] = correlations_map_threshold['HE_Stroma_correlations_8_9'] +correlations_map_threshold['HE_Normal_correlations_8_9'] + correlations_map_threshold['HE_G3_correlations_8_9'] +    correlations_map_threshold['HE_G4_correlations_8_9']  

    correlations_map_threshold['count_All'] = correlations_map_threshold['count_Stroma'] + correlations_map_threshold['count_Normal'] +correlations_map_threshold['count_G3'] + correlations_map_threshold['count_G4']


    # correlations_map_threshold = correlations_map_threshold.sort_values(by=['count_All'])


    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_thresholded.png'
    out_csv_data=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_thresholded.csv'

    correlations_map_threshold.to_csv(out_csv_data)

    fig, axes = plt.subplots(figsize=(40,30))
    sns.heatmap(correlations_map_threshold, cmap='Set3', annot=True, xticklabels=True, linewidths=2,cbar=True,ax=axes);
    axes.set_yticklabels(axes.get_yticklabels(),size=15)
    axes.set_xlabel('Correlation Map Thresholded', size=15)
    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)
 




    correlations_map_threshold = correlations_map_threshold.loc[correlations_map_threshold['count_All'] >0]


    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_cleaned_thresholded.png'
    out_csv_data=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_cleaned_thresholded.csv'

    correlations_map_threshold.to_csv(out_csv_data)

    fig, axes = plt.subplots(figsize=(40,30))
    sns.heatmap(correlations_map_threshold, cmap='Set3', annot=True, xticklabels=True, linewidths=2,cbar=True,ax=axes);
    axes.set_yticklabels(axes.get_yticklabels(),size=15)
    axes.set_xlabel('Correlation Map Thresholded', size=15)
    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)
 

    index_list = correlations_map_threshold.index[correlations_map_threshold['count_All']>0]


    correlations_map = correlations_map.loc[index_list]


    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_cleaned.png'
    out_csv_data=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_cleaned.csv'

    correlations_map.to_csv(out_csv_data)

    fig, axes = plt.subplots(figsize=(40,30))
    sns.heatmap(correlations_map, cmap='jet', annot=True, xticklabels=True, linewidths=2,cbar=True,ax=axes);
    axes.set_yticklabels(axes.get_yticklabels(),size=15)
    axes.set_xlabel('Correlation Map Thresholded', size=15)
    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)
 


    # index_list_top_5 = correlations_map.sum(axis=1).sort_values(ascending=False).head(5).index
    #Top 5 rows with highest count of |R| > threshold

    index_list_top_5= correlations_map_threshold.count_All.sort_values(ascending=False).head(5).index

    correlations_map = correlations_map.loc[index_list_top_5]


    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_cleaned_top5.png'
    out_csv_data=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_cleaned_top5.csv'

    correlations_map.to_csv(out_csv_data)

    fig, axes = plt.subplots(figsize=(12,6))
    sns.heatmap(correlations_map, cmap='jet', annot=True, xticklabels=True, linewidths=2,cbar=True,ax=axes);
    axes.set_yticklabels(axes.get_yticklabels(),size=15)
    axes.set_xlabel('Correlation Map Thresholded', size=15)
    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    # correlations_map = correlations_map.transpose()
    
    # out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_cleaned_top5_line.png'

    # fig, axes = plt.subplots(figsize=(20,20))
    # b=sns.lineplot(data=correlations_map, ax=axes)
    # # axes.set_yticklabels(axes.get_yticklabels(),size=15)
    # axes.set_xlabel('Tissue and Patient Group', size=15)
    # axes.set_ylabel('Pearson Correlation Coefficient R', size=15)

    # # plt.xticks(rotation=45)

    # # b.set_yticklabels(correlations_map.columns, size = 15)
    # # b.set_xticklabels(b.get_xticks(), size = 15)
    # # b.set_xticks(range(len(correlations_map.columns))) # <--- set the ticks first
    # # b.set_xticklabels(correlations_map.columns,size=15)
    # axes.tick_params(axis='x', rotation=90)

    # axes.yaxis.grid(True)
    # axes.xaxis.grid(True)
    # fig.tight_layout()    
    # plt.savefig(out_path_matrix,dpi=500)
    # plt.figure().clear()
    # plt.close()
    # plt.cla()
    # plt.clf()


    #Get the columns names and extract dataframe

    parsed_df = filter_rows_by_values(parsed_df, 'Tissue_Type',['WSI','HE_G5'])
    parsed_df = filter_rows_by_values(parsed_df,'GS_Grouping',["6(3+3)"])

    print("parsed_df top 5 rows\n",parsed_df.head())
    print("parsed_df bottom 5 rows\n",parsed_df.tail())
    print("parsed_df shape\n",parsed_df.shape)


    print_column_names(parsed_df,'parsed_df')    

    pair_id=1
    for pair in correlations_map.index:
        print('Col1:',pair[0])
        print('Col2:',pair[1])

        column_name1 = get_full_phenotype_name(pair[0],phenotype_type)
        column_name2 = get_full_phenotype_name(pair[1],phenotype_type)


        display_name1 = get_display_phenotype_name(pair[0],phenotype_type)
        display_name2 = get_display_phenotype_name(pair[1],phenotype_type)


        print('Full  Col1:',column_name1)
        print('Full Col2:',column_name2)


        filtered_data = parsed_df[['Slide_ID','Tissue_Type','GS_Grouping',column_name1,column_name2]]


        filtered_data.rename({column_name1:display_name1}, axis=1, inplace=True)
        filtered_data.rename({column_name2:display_name2}, axis=1, inplace=True)


        column_name1 = display_name1
        column_name2 = display_name2


        print("filtered_data top 5 rows\n",filtered_data.head())
        print("filtered_data bottom 5 rows\n",filtered_data.tail())
        print("filtered_data shape\n",filtered_data.shape)
        print_column_names(filtered_data,'filtered_data filtered') 

        filtered_data = filtered_data.dropna()
        filtered_data= filtered_data.reset_index(drop=True)

        print("filtered_data shape after dropping NA\n",filtered_data.shape)
        print("filtered_data top 5 rows\n",filtered_data.head())        
        print("filtered_data shape\n",filtered_data.shape)



        directory=root_dir+'/scatter_plots/'

        if not os.path.exists(directory):
            os.makedirs(directory)

        out_path_matrix     = directory+'Scatter_'+phenotype_type+'_pair_'+str(pair_id)+'.png'
        out_path_matrix_csv = directory+'Scatter_'+phenotype_type+'_pair_'+str(pair_id)+'.csv'

        filtered_data.to_csv(out_path_matrix_csv)



        # fig, axes = plt.subplots(figsize=(20,20))
        fig, axes = plt.subplots(figsize=(11,7))

        # sns.set(style="ticks")
        sns.set_style("whitegrid")

        #sns.set_style("ticks",{'axes.grid' : True})
        
        # sns.set_palette(sns.color_palette("colorblind"))

        # sns.lmplot(data=filtered_data, x=column_name1, y=column_name2, hue="Tissue_Type",hue_order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"])
        # sns.lmplot(data=filtered_data, x=column_name1, y=column_name2,row="Tissue_Type",col="GS_Grouping")
        sns.lmplot(data=filtered_data, x=column_name1, y=column_name2,col="Tissue_Type",row="GS_Grouping",\
            col_order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],row_order=["7(3+4)", "7(4+3)","8 to 9"],\
             facet_kws=dict(sharex=False, sharey=False),\
             scatter_kws=dict(color='black',alpha=0.7))
            # line_kws=dict(color='blue'),\



        


        #Try to pul
        # for ax, feature in zip(g.axes.flat, g.col_names):
        #     r, pvalue = stats.pearsonr(filtered_data[column_name2], filtered_data[column_name1])
        #     ax.collections[0].set_label(f'Pearson = {r:.2f}')
        #     ax.legend()


        # sns.scatterplot(x=column_name1, y=column_name2, data=filtered_data, hue="Tissue_Type",hue_order=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"])
        # sns.scatterplot(x=column_name1, y=column_name2, data=filtered_data)


        # xmin, xmax = axes.get_xlim()
        # ymin, ymax = axes.get_ylim()

        # min_val = min(xmin, ymin)
        # max_val = max(xmax, ymax)


        # axes.plot([min_val,max_val],[min_val,max_val],'k-',alpha=0.75,zorder=0)

        # axes.set_xlabel(column_name1, size=15)
        # axes.set_ylabel(column_name2, size=15)

        # plt.xticks(rotation=45)

        # b.set_yticklabels(correlations_map.columns, size = 15)
        # b.set_xticklabels(b.get_xticks(), size = 15)
        # b.set_xticks(range(len(correlations_map.columns))) # <--- set the ticks first
        # b.set_xticklabels(correlations_map.columns,size=15)

        # plt.grid()  #just add this

        # axes.yaxis.grid(True)
        # axes.xaxis.grid(True)

        fig.tight_layout()    
        plt.savefig(out_path_matrix,dpi=500)
        plt.figure().clear()
        plt.close()
        plt.cla()
        plt.clf()




        # exit()   

        pair_id= pair_id+1


    # exit()
    return


    
def generate_R_map(range_min, range_max,phenotype_type,root_dir_data,root_dir,mask,\
    HE_Stroma_correlations_3_4, HE_Stroma_correlations_4_3, HE_Stroma_correlations_8_9, HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
    HE_Normal_correlations_3_4, HE_Normal_correlations_4_3, HE_Normal_correlations_8_9, HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
    HE_G3_correlations_3_4, HE_G3_correlations_4_3, HE_G3_correlations_8_9, HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
    HE_G4_correlations_3_4, HE_G4_correlations_4_3, HE_G4_correlations_8_9, HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9):


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    # HE_Stroma_correlations_3_4, HE_Stroma_correlations_4_3, HE_Stroma_correlations_8_9, HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
    # HE_Normal_correlations_3_4, HE_Normal_correlations_4_3, HE_Normal_correlations_8_9, HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
    # HE_G3_correlations_3_4, HE_G3_correlations_4_3, HE_G3_correlations_8_9, HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
    # HE_G4_correlations_3_4, HE_G4_correlations_4_3, HE_G4_correlations_8_9, HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9

    index_list = HE_Stroma_correlations_3_4.columns
    column_list = HE_Stroma_correlations_3_4.columns
    

    # HE_Stroma_correlations_3_4 will go to one col. 
    
    
    pair_index_list = itertools.combinations_with_replacement(column_list, 2)   

    column_correlation_list = ['HE_Stroma_correlations_3_4','HE_Stroma_correlations_4_3','HE_Stroma_correlations_8_9','HE_Normal_correlations_3_4','HE_Normal_correlations_4_3','HE_Normal_correlations_8_9',\
    'HE_G3_correlations_3_4','HE_G3_correlations_4_3','HE_G3_correlations_8_9','HE_G4_correlations_3_4',\
    'HE_G4_correlations_4_3','HE_G4_correlations_8_9']






    col_data_0 = parse_col_from_R_matrix(HE_Stroma_correlations_3_4)
    col_data_1 = parse_col_from_R_matrix(HE_Stroma_correlations_4_3)
    col_data_2 = parse_col_from_R_matrix(HE_Stroma_correlations_8_9)

    col_data_3 = parse_col_from_R_matrix(HE_Normal_correlations_3_4)
    col_data_4 = parse_col_from_R_matrix(HE_Normal_correlations_4_3)
    col_data_5 = parse_col_from_R_matrix(HE_Normal_correlations_8_9)

    col_data_6 = parse_col_from_R_matrix(HE_G3_correlations_3_4)
    col_data_7 = parse_col_from_R_matrix(HE_G3_correlations_4_3)
    col_data_8 = parse_col_from_R_matrix(HE_G3_correlations_8_9)

    col_data_9 = parse_col_from_R_matrix(HE_G4_correlations_3_4)
    col_data_10 = parse_col_from_R_matrix(HE_G4_correlations_4_3)
    col_data_11 = parse_col_from_R_matrix(HE_G4_correlations_8_9)


    temp_np = np.column_stack((col_data_0,col_data_1,col_data_2,col_data_3,col_data_4,col_data_5,col_data_6,col_data_7,col_data_8,col_data_9,col_data_10,col_data_11))

    # # printing the elements belonging to permutations
    # for pair in pair_order_list:
    #     print(pair)
    # # print(list(pair_order_list))

    correlations_map= pd.DataFrame(temp_np, index=pair_index_list, columns=column_correlation_list)



    # print("correlations_map top 5 rows\n",correlations_map.head())
    # print("correlations_map bottom 5 rows\n",correlations_map.tail())
    print("correlations_map shape\n",correlations_map.shape)


    print_column_names(correlations_map,'correlations_map')    


    correlations_map =parse_R_map(correlations_map)

    print("cleaned correlations_map shape\n",correlations_map.shape)

    out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map.png'
    out_csv_data=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map.csv'

    correlations_map.to_csv(out_csv_data)


    fig, axes = plt.subplots(figsize=(40,30))
    sns.heatmap(correlations_map, cmap='Set3', annot=True, xticklabels=True, linewidths=2,cbar=True,ax=axes);
    axes.set_yticklabels(axes.get_yticklabels(),size=15)
    axes.set_xlabel('Correlation Map', size=15)
    fig.tight_layout()    
    plt.savefig(out_path_matrix,dpi=500)

    # out_path_matrix=root_dir+'R_Matrix_Matrix_'+phenotype_type+'_R_map_dendogram.png'
    # dissimilarity = 1 - abs(correlations_map)
    # dissimilarity=np.clip(dissimilarity,0,1)
    # Z = linkage(squareform(dissimilarity), 'complete')

    # # Clusterize the data
    # # threshold = 0.8
    # labels = fcluster(Z, threshold, criterion='distance')

    # # Show the cluster
    # cluster_count=np.unique(np.array(labels))
    # print('Threshold:'+str(threshold)+',#Clusters:'+str(cluster_count.size))

    # #Dendograms
    # fig, axes = plt.subplots(figsize=(15,8))
    # dendrogram(Z, labels=data.columns, orientation='top', leaf_rotation=90);
    # axes.set_title('Threshold:'+str(threshold)+', #Clusters='+str(cluster_count.size)+', Reference:'+reference_string+', , N='+str(data.shape[0]), size=15)
    # fig.tight_layout()    
    # plt.savefig(out_path_matrix,dpi=500)


    return correlations_map



def plot_heatmaps_cleaned_R_matrix(parsed_df,phenotype_type,out_folder):

    print('Phenotype Type: ' + phenotype_type)    

    start_time = time.time()

    if 'cell_phenotypes' in phenotype_type:
        root_dir = out_folder + 'sns/'
    else:
        root_dir = out_folder+'sns_spatial_'+phenotype_type+'/'

    root_dir_data = root_dir+'data/'

    if not os.path.exists(root_dir):
        os.makedirs(root_dir)

    if not os.path.exists(root_dir_data):
        os.makedirs(root_dir_data)






    tissue_type = 'HE_Stroma'   
    HE_Stroma_correlations_3_4, HE_Stroma_correlations_4_3, HE_Stroma_correlations_8_9, HE_Stroma_N_3_4, HE_Stroma_N_4_3,HE_Stroma_N_8_9 = get_correlation_maps(parsed_df,tissue_type,phenotype_type,root_dir_data,root_dir)        

    print("HE_Stroma_correlations_3_4 shape\n",HE_Stroma_correlations_3_4.shape)
    print("HE_Stroma_correlations_3_4 type\n",type(HE_Stroma_correlations_3_4))

    mask = np.triu(np.ones_like(HE_Stroma_correlations_3_4, dtype=np.bool))
    np.fill_diagonal(mask, False)


    #Repeat
    tissue_type = 'HE_Normal'   
    HE_Normal_correlations_3_4, HE_Normal_correlations_4_3, HE_Normal_correlations_8_9, HE_Normal_N_3_4, HE_Normal_N_4_3,HE_Normal_N_8_9 = get_correlation_maps(parsed_df,tissue_type,phenotype_type,root_dir_data,root_dir)        

    #Repeat
    tissue_type = 'HE_G3'   
    HE_G3_correlations_3_4, HE_G3_correlations_4_3, HE_G3_correlations_8_9, HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9 = get_correlation_maps(parsed_df,tissue_type,phenotype_type,root_dir_data,root_dir)        

    #Repeat
    tissue_type = 'HE_G4'   
    HE_G4_correlations_3_4, HE_G4_correlations_4_3, HE_G4_correlations_8_9, HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9 = get_correlation_maps(parsed_df,tissue_type,phenotype_type,root_dir_data,root_dir)        

    range_min = 0.3
    range_max = 0.7


    plot_R_matrix_matrix(phenotype_type,root_dir_data,root_dir,mask,-1,1,\
        HE_Stroma_correlations_3_4, HE_Stroma_correlations_4_3, HE_Stroma_correlations_8_9, HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
        HE_Normal_correlations_3_4, HE_Normal_correlations_4_3, HE_Normal_correlations_8_9, HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
        HE_G3_correlations_3_4, HE_G3_correlations_4_3, HE_G3_correlations_8_9, HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
        HE_G4_correlations_3_4, HE_G4_correlations_4_3, HE_G4_correlations_8_9, HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9)

    #Modulus

    plot_R_matrix_matrix(phenotype_type,root_dir_data,root_dir,mask,0,1,\
        HE_Stroma_correlations_3_4.abs(), HE_Stroma_correlations_4_3.abs(), HE_Stroma_correlations_8_9.abs(), HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
        HE_Normal_correlations_3_4.abs(), HE_Normal_correlations_4_3.abs(), HE_Normal_correlations_8_9.abs(), HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
        HE_G3_correlations_3_4.abs(), HE_G3_correlations_4_3.abs(), HE_G3_correlations_8_9.abs(), HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
        HE_G4_correlations_3_4.abs(), HE_G4_correlations_4_3.abs(), HE_G4_correlations_8_9.abs(), HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9)



    threshold_R_matrix_matrix(range_min, range_max,phenotype_type,root_dir_data,root_dir,mask,\
        HE_Stroma_correlations_3_4.abs(), HE_Stroma_correlations_4_3.abs(), HE_Stroma_correlations_8_9.abs(), HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
        HE_Normal_correlations_3_4.abs(), HE_Normal_correlations_4_3.abs(), HE_Normal_correlations_8_9.abs(), HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
        HE_G3_correlations_3_4.abs(), HE_G3_correlations_4_3.abs(), HE_G3_correlations_8_9.abs(), HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
        HE_G4_correlations_3_4.abs(), HE_G4_correlations_4_3.abs(), HE_G4_correlations_8_9.abs(), HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9)



    # #Make the pair wise R dataframe. each row is one pair. columns are tissue patient group

    correlations_map = generate_R_map(range_min, range_max,phenotype_type,root_dir_data,root_dir,mask,\
        HE_Stroma_correlations_3_4.abs(), HE_Stroma_correlations_4_3.abs(), HE_Stroma_correlations_8_9.abs(), HE_Stroma_N_3_4, HE_Stroma_N_4_3, HE_Stroma_N_8_9,\
        HE_Normal_correlations_3_4.abs(), HE_Normal_correlations_4_3.abs(), HE_Normal_correlations_8_9.abs(), HE_Normal_N_3_4, HE_Normal_N_4_3, HE_Normal_N_8_9,\
        HE_G3_correlations_3_4.abs(), HE_G3_correlations_4_3.abs(), HE_G3_correlations_8_9.abs(), HE_G3_N_3_4, HE_G3_N_4_3,HE_G3_N_8_9,\
        HE_G4_correlations_3_4.abs(), HE_G4_correlations_4_3.abs(), HE_G4_correlations_8_9.abs(), HE_G4_N_3_4, HE_G4_N_4_3,HE_G4_N_8_9)

    #now process the R_map to ma

    process_R_map(phenotype_type,root_dir_data,root_dir,range_max,correlations_map,parsed_df)


    # exit()


    # tissue_index=0
    # for tissue_type in ['HE_Stroma','HE_Normal','HE_G3','HE_G4']:        


    #     temp =  parsed_df.loc[parsed_df['Tissue_Type'] == tissue_type]
    #     out_csv_data=root_dir_data+'Cluster_Input_data_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     temp.to_csv(out_csv_data,index=False)

    #     out_path=root_dir_data+'R_Matrix_All_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     correlations = temp.corr()
    #     correlations.to_csv(out_path,index=False)

    #     temp_3_4 =  temp.loc[temp['GS_Grouping'] ==  "7(3+4)"]

    #     temp_4_3 =  temp.loc[temp['GS_Grouping'] ==  "7(4+3)"]

    #     temp_8_9 =  temp.loc[temp['GS_Grouping'] ==  "8 to 9"]

    #     if 'cell_phenotypes' in phenotype_type:
    #         phenotypes = get_phenotype_list()

    #         temp_3_4 = temp_3_4.iloc[:,6:29]
    #         temp_4_3 = temp_4_3.iloc[:,6:29]
    #         temp_8_9 = temp_8_9.iloc[:,6:29]

    #     else:
    #         phenotypes = get_spatial_phenotype_list()


    #         temp_3_4 = temp_3_4.iloc[:,6:26]
    #         temp_4_3 = temp_4_3.iloc[:,6:26]
    #         temp_8_9 = temp_8_9.iloc[:,6:26]


    #     temp_3_4.columns = phenotypes
    #     temp_4_3.columns = phenotypes
    #     temp_8_9.columns = phenotypes   


        

    #     out_csv=root_dir_data+'All_kits_phenotype_table_parsed_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     out_path=root_dir_data+'R_Matrix_7_3_plus_4_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     temp_3_4.to_csv(out_csv,index=False)
    #     correlations_3_4 = temp_3_4.corr()
    #     correlations_3_4.to_csv(out_path,index=False)


    #     out_csv=root_dir_data+'All_kits_phenotype_table_parsed_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     out_path=root_dir_data+'R_Matrix_7_4_plus_3_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     temp_4_3.to_csv(out_csv,index=False)
    #     correlations_4_3 = temp_4_3.corr()
    #     correlations_4_3.to_csv(out_path,index=False)


    #     out_csv=root_dir_data+'All_kits_phenotype_table_parsed_8_to_9_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     out_path=root_dir_data+'R_Matrix_8_to_9_'+ tissue_type+'_'+phenotype_type+'.csv'
    #     temp_8_9.to_csv(out_csv,index=False)
    #     correlations_8_9 = temp_8_9.corr()
    #     correlations_8_9.to_csv(out_path,index=False)


    #     mask = np.triu(np.ones_like(correlations_3_4, dtype=np.bool))
    #     np.fill_diagonal(mask, False)


    #     print("correlations_3_4 shape\n",correlations_3_4.shape)
    #     print("correlations_3_4 type\n",type(correlations_3_4))

    #     #plt1
    #     sns.heatmap(correlations_3_4, cmap='jet', annot=False, mask=mask, xticklabels=False, vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[0,tissue_index]);
    #     for i, label in enumerate(correlations_3_4.columns):
    #         axes[0,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    #     axes[0,tissue_index].set_yticklabels(axes[0,tissue_index].get_yticklabels(),size=15)
    #     axes[0,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(3+4), '+tissue_type+', N='+str(temp_3_4.shape[0]), size=15)

    #     # plt2
    #     sns.heatmap(correlations_4_3, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[1,tissue_index]);
    #     for i, label in enumerate(correlations_4_3.columns):
    #         axes[1,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    #     axes[1,tissue_index].set_yticklabels(axes[1,tissue_index].get_yticklabels(),size=15)
    #     axes[1,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 7(4+3), '+tissue_type+', N='+str(temp_4_3.shape[0]), size=15)

    #     #plt3    
    #     sns.heatmap(correlations_8_9, cmap='jet', annot=False, mask=mask, xticklabels=False,  vmin=-1, vmax=1,linewidths=2,cbar=False,ax=axes[2,tissue_index]);
    #     for i, label in enumerate(correlations_8_9.columns):
    #         axes[2,tissue_index].text(i + 0.3, i , label,ha="left",rotation_mode="anchor",  rotation=45,fontsize=15)
    #     axes[2,tissue_index].set_yticklabels(axes[2,tissue_index].get_yticklabels(),size=15)
    #     axes[2,tissue_index].set_xlabel('Pearson Correlation Coefficient R: 8 to 9, '+tissue_type+', N='+str(temp_8_9.shape[0]), size=15)


    #     tissue_index=tissue_index+1



    
    print("Time taken: " + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\n\n')    
    return




def plot_heatmaps_cleaned(df_all,batch_id=1):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    out_folder = '../plots/consolidated/cleaned_data_correlation_maps_matrix/'
    if batch_id==4:
        out_folder = '/18tb/mux/biopsy_results_20240320/plots/consolidated/cleaned_data_correlation_maps_matrix/'

    

    # create dataframe with one phenotype matrix and metadata.
    #for index in range(10,378):


    # #Cell phenotypes
    #20240611: define batch id
    list_index = list(np.r_[0:6,55:78]) #cell phenotypes only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:29]) #cell phenotypes only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]


    plot_heatmaps_cleaned_R_matrix(parsed_df,'cell_phenotypes',out_folder)
    # #Spatial phenotypes
    
    #20240611: define batch id
    list_index = list(np.r_[0:6,78:98]) #spatial r=800 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,29:49]) #spatial r=800 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]

    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_min_800',out_folder)

    # exit()
    #20240611: define batch id
    list_index = list(np.r_[0:6,98:118]) #spatial r=800 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,49:69]) #spatial r=800 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
    
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_mean_800',out_folder)
    
    #20240611: define batch id
    list_index = list(np.r_[0:6,118:138]) #spatial r=800 pixels Mean of Mean Density only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,69:89]) #spatial r=800 pixels Mean of Mean density only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    

    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_neighbour_density_800',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,138:158]) #spatial r=200 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,89:109]) #spatial r=200 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]

    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_min_200',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,158:178]) #spatial r=200 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,109:129]) #spatial r=200 pixels Mean of Mean only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
    
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_mean_200',out_folder)
    
    #20240611: define batch id
    list_index = list(np.r_[0:6,178:198]) #spatial r=200 pixels Mean of Mean density only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,129:149]) #spatial r=200 pixels Mean of Mean density only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    

    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_neighbour_density_200',out_folder)
    
    #20240611: define batch id
    list_index = list(np.r_[0:6,198:218]) #spatial r=400 pixels Mean of min only with meta data
    if batch_id==4:
            list_index = list(np.r_[0:6,149:169]) #spatial r=400 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]

    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_min_400',out_folder)
  #--------
    #20240611: define batch id
    list_index = list(np.r_[0:6,218:238]) #spatial r=400 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,169:189]) #spatial r=400 pixels Mean of Mean only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
    
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_mean_400',out_folder)
    
    #20240611: define batch id
    list_index = list(np.r_[0:6,238:258]) #spatial r=400 pixels Mean of Mean density only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,189:209]) #spatial r=400 pixels Mean of Mean density  only with meta data
    parsed_df =    df_all.iloc[:,list_index]    

    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_neighbour_density_400',out_folder)
    
    #20240611: define batch id
    list_index = list(np.r_[0:6,258:278]) #spatial r=1200 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,209:229]) #spatial r=1200 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
  
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_min_1200',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,278:298]) #spatial r=1200 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,229:249]) #spatial r=1200 pixels Mean of Mean only with meta data
    
    parsed_df =    df_all.iloc[:,list_index]
      
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_mean_1200',out_folder)
    
    #20240611: define batch id
    list_index = list(np.r_[0:6,298:318]) #spatial r=1200 pixels Mean of Mean density only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,249:269]) #spatial r=1200 pixels Mean of Mean density  only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    

    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_neighbour_density_1200',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,318:338]) #spatial r=1600 pixels Mean of min only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,269:289]) #spatial r=1600 pixels Mean of min only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
  
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_min_1600',out_folder)

    #20240611: define batch id
    list_index = list(np.r_[0:6,338:358]) #spatial r=1600 pixels Mean of Mean only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,289:309]) #spatial r=1600 pixels Mean of Mean only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]
      
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_mean_1600',out_folder)


    #20240611: define batch id
    list_index = list(np.r_[0:6,358:378]) #spatial r=1600 pixels Mean of Mean density  only with meta data
    if batch_id==4:
        list_index = list(np.r_[0:6,309:329]) #spatial r=1600 pixels Mean of Mean density  only with meta data for batch 4
    parsed_df =    df_all.iloc[:,list_index]    
  
    plot_heatmaps_cleaned_R_matrix(parsed_df,'mean_of_neighbour_density_1600',out_folder)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    return



def plot_all_correlation_maps(in_csv_all,batch_id = 1):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_all = pd.read_csv(in_csv_all)
    
    print("df_all top 5 rows\n",df_all.head())
    print("df_all bottom 5 rows\n",df_all.tail())
    print("df_all shape\n",df_all.shape)
    
    print_column_names(df_all,'df_all')      


    # 1. Code for all feature matrices
    # 2. Run the script 

    # 202211
    #20240611: define batch id
    #This will give issues for batch 4 as we don't have many 7(3+4) samples 
    # plot_clustered_heatmaps_cleaned(df_all,batch_id) #Correlation matrix heatmaps for all the phenotypes. we also do clustering 

    # 202212
    #20240611: define batch id
    plot_heatmaps_cleaned(df_all,batch_id) #Square heatmaps after selecting the top 5 pairs



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    return

def get_correlation_for_phenotype_pair(df_grade_tissue, radius, x_index, y_index):

    mean_ratio=0
    median_ratio=0
    R=0
    p=0
    print('radius:', radius)
    print('x_index:', x_index)
    print('y_index:', y_index)

    list_index = list([0,1,2,x_index,y_index])

    print('list_index:', list_index)

    df_grade_tissue_at_radius =df_grade_tissue.iloc[:,list_index]    

    print("df_grade_tissue_at_radius top 5 rows\n",df_grade_tissue_at_radius.head())
    print("df_grade_tissue_at_radius bottom 5 rows\n",df_grade_tissue_at_radius.tail())
    print("df_grade_tissue_at_radius shape\n",df_grade_tissue_at_radius.shape)
    print_column_names(df_grade_tissue_at_radius,'df_grade_tissue_at_radius')    
    f1_list = df_grade_tissue_at_radius.iloc[:,3].to_numpy()
    f2_list = df_grade_tissue_at_radius.iloc[:,4].to_numpy()


    # output_array
    ratio_list = np.divide(f1_list, f2_list)
    # print('f1_list:', f1_list)
    # print('f2_list:', f2_list)
    # print('ratio_list:', ratio_list)
    R, p = stats.pearsonr(f1_list, f2_list)

    return  f1_list, f2_list,ratio_list, R, p

def plot_tissue_grade_pairs_data_radius_wise(root_dir,phenotype_type,pair_id, radius_wise_ratio_df_all,radius_wise_ratio_pearson_metric_all):

    path_root  = root_dir+'pair_'+str(pair_id)
    if not os.path.exists(path_root):
        os.makedirs(path_root)

    for tissue_type in ["HE_Stroma", "HE_Normal","HE_G3","HE_G4"]:
        df_tissue_data = radius_wise_ratio_df_all.loc[radius_wise_ratio_df_all['Tissue_Type'] == tissue_type]
        df_tissue_metric = radius_wise_ratio_pearson_metric_all.loc[radius_wise_ratio_pearson_metric_all['Tissue_Type'] == tissue_type]               


        # df_tissue_data.to_csv('t_'+tissue_type+'.csv',index=False)
        path_data_plot_save = path_root+'/ratio_boxplot_'+tissue_type+'.png'
        path_data_metric_save = path_root+'/ratio_metrics_'+tissue_type+'.png'
        # print(path_data_plot_save)

        #Data Plot --->

        Feature_1_vec = df_tissue_data.Feature_1.values
        Feature_2_vec = df_tissue_data.Feature_2.values
        phen_unit  = Feature_1_vec[0].split(':')[1].strip()
        # print('phen unit  --> ',phen_unit)

        f1 = Feature_1_vec[0].split('from')[0].strip()
        f2 = Feature_2_vec[0].split('from')[0].strip()

        title_string= f1 +' by '+ f2 +',' + tissue_type.split('_')[1] + ' ('+ phen_unit +' in Carcinoma Neighbourhood)' 
        xlabel_string='Radius (Microns)'
        ylabel_string=f1 + ' by  '+ f2

        # print(f1)
        # print(f2)
        # print(title_string)
        # print(xlabel_string)
        # print(ylabel_string)
        #Cleaning box plots
        colors=["red","blue","black"]
        hue_plot_params_boxplots = {
            'data': df_tissue_data,
            'x': 'Radius',
            'y': 'Ratio',
            "hue": "GS_Grouping"
        }    
   
        hue_plot_params_boxplots_all = {
            'data': df_tissue_data,
            'x': 'Radius',
            'y': 'Ratio'
        }    

        hue_plot_params_barplots = {
            'data': df_tissue_data,
            'x': 'Radius',
            'y': 'Ratio',
            "hue": "GS_Grouping",
            'capsize':.10,
            'zorder':10,
            'edgecolor':"white",
            'errorbar':('ci', 68)
        } #Standard Error of Mean  for error bars when ci = 68



        hue_plot_params_swarmplots = {
            'data': df_tissue_data,
            'x': 'Radius',
            'y': 'Ratio',
            "hue": "GS_Grouping",
            "dodge": True,
            # "color":"white",
            "palette":colors,
            "edgecolor":"gray",
            "alpha":0.7,
            "size":4
        }

        hue_plot_params_swarmplots_all = {
            'data': df_tissue_data,
            'x': 'Radius',
            'y': 'Ratio',
            "dodge": True,
            "edgecolor":"gray",
            "alpha":0.7,
            "size":4
        }


        #Boxplot

        fig, axes = plt.subplots(1,1,figsize = (12, 6))
        # Plot with seaborn
        sns.set_palette(sns.color_palette("colorblind"))
        sns.swarmplot(ax=axes, **hue_plot_params_swarmplots)
        axes = sns.boxplot(ax=axes, **hue_plot_params_boxplots)
        y_max = max(df_tissue_data['Ratio'])
        xmin, xmax= axes.get_xlim()
        ymin, ymax= axes.get_ylim()
        axes.set_ylim([max(0,ymin), ymax]) 
        axes.set_title(title_string,wrap=True)
        axes.set_xlabel(xlabel_string)
        axes.set_ylabel(ylabel_string)
        axes.set_xticks(np.arange(5),labels=["100", "200","400","600","800"])
        handles, labels = axes.get_legend_handles_labels()
        axes.legend(handles[3:6], labels[3:6],title='Patient Groups By Gleason Score')
        plt.savefig(path_data_plot_save,dpi=600)


        #Boxplot All

        fig, axes = plt.subplots(1,1,figsize = (12, 6))
        # Plot with seaborn
        sns.set_palette(sns.color_palette("colorblind"))
        sns.swarmplot(ax=axes, **hue_plot_params_swarmplots_all)
        axes = sns.boxplot(ax=axes, **hue_plot_params_boxplots_all)
        y_max = max(df_tissue_data['Ratio'])
        xmin, xmax= axes.get_xlim()
        ymin, ymax= axes.get_ylim()
        axes.set_ylim([max(0,ymin), ymax]) 
        axes.set_title(title_string,wrap=True)
        axes.set_xlabel(xlabel_string)
        axes.set_ylabel(ylabel_string)
        axes.set_xticks(np.arange(5),labels=["100", "200","400","600","800"])
        handles, labels = axes.get_legend_handles_labels()
        # axes.legend(handles[3:6], labels[3:6],title='Patient Groups By Gleason Score')
        plt.savefig(path_data_plot_save.replace('.png','_all.png'),dpi=600)
        plt.close(fig)

        #Barplot

        fig, axes = plt.subplots(1,1,figsize = (12, 6))
        # Plot with seaborn
        sns.set_palette(sns.color_palette("colorblind"))
        axes = sns.barplot(ax=axes, **hue_plot_params_barplots)
        y_max = max(df_tissue_data['Ratio'])
        xmin, xmax= axes.get_xlim()
        ymin, ymax= axes.get_ylim()
        axes.set_ylim([max(0,ymin), ymax]) 
        axes.set_title(title_string,wrap=True)
        axes.set_xlabel(xlabel_string)
        axes.set_ylabel(ylabel_string)
        axes.set_xticks(np.arange(5),labels=["100", "200","400","600","800"])
        handles, labels = axes.get_legend_handles_labels()
        axes.legend(title='Patient Groups By Gleason Score')
        plt.savefig(path_data_plot_save.replace('box','bar'),dpi=600)
        plt.close(fig)
        
        #Metric Plot --->

        Feature_1_vec = df_tissue_metric.Feature_1.values
        Feature_2_vec = df_tissue_metric.Feature_2.values
        phen_unit  = Feature_1_vec[0].split(':')[1].strip()
        # print('phen unit  --> ',phen_unit)

        f1 = Feature_1_vec[0].split('from')[0].strip()
        f2 = Feature_2_vec[0].split('from')[0].strip()

        title_string= f1 +' with '+ f2 +',' + tissue_type.split('_')[1] + ' ('+ phen_unit +' in Carcinoma Neighbourhood)' 
        xlabel_string='Radius (Microns)'
        ylabel_string='Pearson Correlation Coefficient R'

        # print(f1)
        # print(f2)
        # print(title_string)
        # print(xlabel_string)
        # print(ylabel_string)
        #Cleaning box plots

        fig, axes = plt.subplots(1,1,figsize = (12, 6))
        # Plot with seaborn
        sns.set_palette(sns.color_palette("colorblind"))
        sns.pointplot(data = df_tissue_metric,  x='Radius', y ='Pearson_R',hue='GS_Grouping', hue_order=['7(3+4)','7(4+3)','8 to 9'], linestyles = ['-','-.','-'], markers=['o','^','*'])
        axes.set_title(title_string,wrap=True)
        axes.set_xlabel(xlabel_string)
        axes.set_ylabel(ylabel_string)
        axes.set_xticks(np.arange(5),labels=["100", "200","400","600","800"])
        axes.yaxis.grid(True)
        axes.xaxis.grid(True)
        axes.legend(title='Patient Groups By Gleason Score')
        plt.savefig(path_data_metric_save,dpi=600)        

        plt.figure().clear()
        plt.close(fig)
        plt.cla()
        plt.clf()

        # exit()
    return

def parse_tissue_grade_pairs_data_radius_wise(df_pair_info):

    radius_wise_ratio_pearson_metric_list = []
    radius_wise_ratio_df_list = []
    for tissue_type in ["HE_Stroma", "HE_Normal","HE_G3","HE_G4"]:
        df_tissue = df_pair_info.loc[df_pair_info['Tissue_Type'] == tissue_type]
        for grading in ["7(3+4)", "7(4+3)","8 to 9"]:
            df_grade_tissue = df_tissue.loc[df_tissue['GS_Grouping'] == grading]

            # print("df_grade_tissue top 5 rows\n",df_grade_tissue.head())
            # print("df_grade_tissue bottom 5 rows\n",df_grade_tissue.tail())
            # print("df_grade_tissue shape\n",df_grade_tissue.shape)
            # print_column_names(df_grade_tissue,'df_grade_tissue')

            #Now get all the metrics and save


            feature_name_1 = df_grade_tissue.columns[3].split('(r=')[0]
            feature_name_2 = df_grade_tissue.columns[8].split('(r=')[0]
            print('Tissue:-', tissue_type)
            print('GS_Grouping-:', grading)
            print('feature name 1:-', feature_name_1)
            print('feature name 2:-', feature_name_2)

            #get data as per radius
            # for each radius get scatter, ratio, R, p. 

            radius_list  = [200,400,800,1200,1600]
            f1_index_list  = [3,4,5,6,7]
            f2_index_list  = [8,9,10,11,12]
            mean_ratio_list=[]
            median_ratio_list=[]
            R_list=[]
            p_list=[]

            for radius, x_index, y_index in zip(radius_list,f1_index_list,f2_index_list):
                f1_list, f2_list,ratio_list, R, p= get_correlation_for_phenotype_pair(df_grade_tissue, radius, x_index, y_index)

                ratio_np = np.array(ratio_list)
                mean_ratio = np.mean(ratio_np)
                median_ratio = np.median(ratio_np)

                R_list.append(R)
                p_list.append(p)
                mean_ratio_list.append(mean_ratio)
                median_ratio_list.append(median_ratio)


                radius_wise_ratio_df = pd.DataFrame(np.column_stack([f1_list, f2_list,ratio_list]), 
                                   columns=['Feature_value_1', 'Feature_value_2','Ratio'])
                radius_wise_ratio_df['Feature_1'] = feature_name_1
                radius_wise_ratio_df['Feature_2'] = feature_name_2
                radius_wise_ratio_df['Tissue_Type'] = tissue_type
                radius_wise_ratio_df['GS_Grouping'] = grading
                radius_wise_ratio_df['Radius'] = radius

                radius_wise_ratio_df_list.append(radius_wise_ratio_df)


            #Make CSV out mean_ratio_list,median_ratio_list,R_list,p_list at given tissue-grading pair

            radius_wise_ratio_pearson_metric = pd.DataFrame(np.column_stack([radius_list, R_list, p_list, mean_ratio_list, median_ratio_list]), 
                               columns=['Radius', 'Pearson_R', 'Pearson_p','mean_ratio','median_ratio'])
            radius_wise_ratio_pearson_metric['Feature_1'] = feature_name_1
            radius_wise_ratio_pearson_metric['Feature_2'] = feature_name_2
            radius_wise_ratio_pearson_metric['Tissue_Type'] = tissue_type
            radius_wise_ratio_pearson_metric['GS_Grouping'] = grading


            # print("radius_wise_ratio_pearson_metric top 5 rows\n",radius_wise_ratio_pearson_metric.head())
            # print("radius_wise_ratio_pearson_metric bottom 5 rows\n",radius_wise_ratio_pearson_metric.tail())
            # print("radius_wise_ratio_pearson_metric shape\n",radius_wise_ratio_pearson_metric.shape)
            # print_column_names(radius_wise_ratio_pearson_metric,'radius_wise_ratio_pearson_metric')    

            radius_wise_ratio_pearson_metric_list.append(radius_wise_ratio_pearson_metric)

    radius_wise_ratio_pearson_metric_all = pd.concat([df.set_index(['Feature_1','Feature_2','Tissue_Type','GS_Grouping']) for df in radius_wise_ratio_pearson_metric_list], axis=0).reset_index()   

    my_list = radius_wise_ratio_pearson_metric_all.columns.tolist()                
    reordered_cols = reorder_columns(my_list, first_cols=['Tissue_Type','GS_Grouping','Feature_1','Feature_2','Radius'], last_cols=['Pearson_R', 'Pearson_p','mean_ratio','median_ratio'])
    radius_wise_ratio_pearson_metric_all = radius_wise_ratio_pearson_metric_all[reordered_cols]
    # radius_wise_ratio_pearson_metric_all.to_csv('t_metric.csv',index=False)

    #Make CSV out of ratio 

    radius_wise_ratio_df_all = pd.concat([df.set_index(['Feature_1','Feature_2','Tissue_Type','GS_Grouping','Radius']) for df in radius_wise_ratio_df_list], axis=0).reset_index()   

    my_list = radius_wise_ratio_df_all.columns.tolist()                
    reordered_cols = reorder_columns(my_list, first_cols=['Tissue_Type','GS_Grouping','Feature_1','Feature_2', 'Radius'], last_cols=['Feature_value_1', 'Feature_value_2','Ratio'])
    radius_wise_ratio_df_all = radius_wise_ratio_df_all[reordered_cols]
    # radius_wise_ratio_df_all.to_csv('t_ratio.csv',index=False)

    return radius_wise_ratio_pearson_metric_all, radius_wise_ratio_df_all

def plot_radius_wise_feature_group_plots_for_subtype(parsed_df,subtype_feature_name_list,unit,phenotype_type):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    out_folder = '../plots/consolidated/radius_wise_plots/'
    root_dir = out_folder+'sns_spatial_'+phenotype_type+'/'
    if not os.path.exists(root_dir):
        os.makedirs(root_dir)
    
    with open(subtype_feature_name_list) as f:
        feature_list = [line.rstrip('\n') for line in f]

    num = len(feature_list)
    print(subtype_feature_name_list,':--->',num)

    pair_id =0
    pair_index_list = []
    feature_1_list = []
    feature_2_list = []

    for feature_index1 in list(np.r_[0:num-1]):
        for feature_index2 in list(np.r_[feature_index1+1:num]):

            pair_id = pair_id+1
            pair_index_list.append(pair_id)
            feature1 = feature_list[feature_index1]
            feature2 = feature_list[feature_index2]
            print(feature_index1, ' and ', feature_index2)
            print(feature1, ' and ', feature2)
            print('Across radius-')
            out_filename =root_dir +'' 

            feature_1_list.append(feature1)
            feature_2_list.append(feature2)


            # out_path_radius     = root_dir+'Ratio_'+phenotype_type+'_pair_'+str(pair_id)+'.png'
            out_path_radius_csv = root_dir+'Ratio_pair_'+str(pair_id)+'.csv'
            out_path_radius_metric_csv = root_dir+'Ratio_radius_metric_pair_'+str(pair_id)+'.csv'
            out_path_radius_ratio_csv = root_dir+'Ratio_radius_data_pair_'+str(pair_id)+'.csv'

            df_val_list = []
            column_name_listx =[]
            column_name_listy =[]
            for radius in ['200','400','800','1200','1600']:
                column_name1 = feature1+' (r='+radius +unit
                column_name2 = feature2+' (r='+radius +unit
                print(column_name1, ' and ', column_name2)
                column_name_listx.append(column_name1)
                column_name_listy.append(column_name2)
                column_name = 'ratio '+' r='+radius
                ratio_data = parsed_df[['Slide_ID','Tissue_Type','GS_Grouping',column_name1,column_name2]]
                ratio_data = ratio_data.dropna()
                ratio_data= ratio_data.reset_index(drop=True)

                print("ratio_data top 5 rows\n",ratio_data.head())
                print("ratio_data bottom 5 rows\n",ratio_data.tail())
                print("ratio_data shape\n",ratio_data.shape)

                ratio_vector=ratio_data[column_name1]/ratio_data[column_name2]
                print("ratio_vector shape\n",ratio_vector.shape)
                print("ratio_vector\n",ratio_vector)
                # ratio_data = ratio_data.insert(len(ratio_data.columns),column=column_name,value=ratio_vector)
                ratio_data[column_name] = ratio_vector

                print_column_names(ratio_data,'ratio_data')
                # ratio_data.to_csv('t_radius_'+radius+'.csv',index=False)
                df_val_list.append(ratio_data)

            #merge for all radii
            df_val_all = pd.concat([df.set_index(['Slide_ID','Tissue_Type','GS_Grouping']) for df in df_val_list], axis=1, join='inner').reset_index()   
            # df_val_all.to_csv('t_radius_all.csv',index=False)

            df_phen = filter_rows_by_values(df_val_all,'Tissue_Type',["HE_G5","WSI"])
            df_val_all = filter_rows_by_values(df_phen,'GS_Grouping',["6(3+3)"])
            
            df_val_all = df_val_all.sort_values(by=['Slide_ID'])
            column_list_all = []
            column_list_all.extend(column_name_listx)
            column_list_all.extend(column_name_listy)
            column_list_all.extend(['ratio  r=200','ratio  r=400','ratio  r=800','ratio  r=1200','ratio  r=1600'])
            print(column_list_all)

            my_list = df_val_all.columns.tolist()                
            reordered_cols = reorder_columns(my_list, first_cols=['Slide_ID','Tissue_Type','GS_Grouping'], last_cols=column_list_all)
            df_val_all = df_val_all[reordered_cols]


            radius_wise_ratio_pearson_metric_all, radius_wise_ratio_df_all=parse_tissue_grade_pairs_data_radius_wise(df_val_all)

            #Saving all raw data 

            df_val_all.to_csv(out_path_radius_csv,index=False)
            radius_wise_ratio_pearson_metric_all.to_csv(out_path_radius_metric_csv,index=False)
            radius_wise_ratio_df_all.to_csv(out_path_radius_ratio_csv,index=False)

            print(out_path_radius_ratio_csv)

            #Now plots

            plot_tissue_grade_pairs_data_radius_wise(root_dir,phenotype_type, pair_id,radius_wise_ratio_df_all,radius_wise_ratio_pearson_metric_all)


            # exit()

    print('=====')

    pair_dataframe = pd.DataFrame({'pair_id': pair_index_list,'feature_1': feature_1_list,'feature_2': feature_2_list})
    pair_id_information_csv = root_dir+'pair_id_information.csv'
    pair_dataframe.to_csv(pair_id_information_csv,index=False)

    return



def plot_radius_wise_feature_group_plots(in_csv_all,feature_type):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_all = pd.read_csv(in_csv_all)
    
    print("df_all top 5 rows\n",df_all.head())
    print("df_all bottom 5 rows\n",df_all.tail())
    print("df_all shape\n",df_all.shape)

    # print_column_names(df_all,'df_all')    

    list_index = list(np.r_[0:6,78:378])
    parsed_df =    df_all.iloc[:,list_index]    

    print_column_names(parsed_df,'parsed_df')    

    #Define the columns in order of radius


    if feature_type == 'density':
        print('# Running density:')
        # plot_radius_wise_feature_group_plots(in_csv_all,1) # density  #Takes 30 mins to do all three phenotypes.
        subtype_feature_name_list = './feature_list/density_list.txt'
        plot_radius_wise_feature_group_plots_for_subtype(parsed_df,subtype_feature_name_list," pixels, Cells/mm2)",'mean_of_neighbour_density')

    if feature_type == 'min':        
        print('# Running mean of min:')
        # plot_radius_wise_feature_group_plots(in_csv_all,2) # mean of min
        subtype_feature_name_list = './feature_list/nearest_list.txt'
        plot_radius_wise_feature_group_plots_for_subtype(parsed_df,subtype_feature_name_list," pixels, Micron)",'mean_of_min')

    if feature_type == 'mean':
        print('# Running mean of mean:')
        subtype_feature_name_list = './feature_list/distance_list.txt'
        plot_radius_wise_feature_group_plots_for_subtype(parsed_df,subtype_feature_name_list," pixels, Micron)",'mean_of_mean')




    # if case_id ==1:
    #     subtype_feature_name_list = './feature_list/density_list.txt'
    #     plot_radius_wise_feature_group_plots_for_subtype(parsed_df,subtype_feature_name_list," pixels, Cells/mm2)",'mean_of_neighbour_density')

    # if case_id ==2:
    #     subtype_feature_name_list = './feature_list/distance_list.txt'
    #     plot_radius_wise_feature_group_plots_for_subtype(parsed_df,subtype_feature_name_list," pixels, Micron)",'mean_of_mean')

    # if case_id ==3:
    #     subtype_feature_name_list = './feature_list/nearest_list.txt'
    #     plot_radius_wise_feature_group_plots_for_subtype(parsed_df,subtype_feature_name_list," pixels, Micron)",'mean_of_min')

    

    return




def generate_orange_dataset(in_csv_all,batch_id=1):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_all = pd.read_csv(in_csv_all)
    
    print("df_all top 5 rows\n",df_all.head())
    print("df_all bottom 5 rows\n",df_all.tail())
    print("df_all shape\n",df_all.shape)

    list_index = list(np.r_[0:6,55:118]) #cell phenotypes and spatial 800 pixels phenotypes with meta data
    # list_index = list(np.r_[0:6,55:78]) #cell phenotypes  phenotypes with meta data
    
    if batch_id==4:
        list_index = list(np.r_[0:89]) #cell phenotypes and spatial 800 pixels phenotypes with meta data for batch 4
        # list_index = list(np.r_[0:29]) #cell phenotypes  phenotypes with meta data for batch 4

    print_column_names(df_all,'df_all')    

    parsed_df =    df_all.iloc[:,list_index]    

    print_column_names(parsed_df,'parsed_df')      

    
    print("parsed_df top 5 rows\n",parsed_df.head())
    print("parsed_df bottom 5 rows\n",parsed_df.tail())
    print("parsed_df shape\n",parsed_df.shape)
    print_column_names(parsed_df,'parsed_df filtered') 


    parsed_df = filter_rows_by_values(parsed_df, 'Tissue_Type',['WSI','HE_G5'])
    
    if batch_id==1:
        parsed_df = parsed_df.dropna()

    
    parsed_df= parsed_df.reset_index(drop=True)

    print("parsed_df shape after dropping NA\n",parsed_df.shape)
    print("parsed_df top 5 rows\n",parsed_df.head())        
    print("parsed_df shape\n",parsed_df.shape)


    csv_path = in_csv_all.replace(".csv", "_Orange.csv")
    parsed_df.to_csv(csv_path,index=False)


    parsed_df_Tissue_type = parsed_df
    
    dict_tissue_type = {"HE_Stroma": 1, "HE_Normal": 2,"HE_G3": 3,"HE_G4": 4}
    parsed_df_Tissue_type = parsed_df_Tissue_type.replace({"Tissue_Type": dict_tissue_type})

    parsed_df_GS_grouping = parsed_df
    dict_GS_grouping = {"6(3+3)": 1, "7(3+4)": 2,"7(4+3)": 3,"8 to 9": 4}

    
    parsed_df_GS_grouping = parsed_df_GS_grouping.replace({"GS_Grouping": dict_GS_grouping})
    
    csv_path = in_csv_all.replace(".csv", "_Orange_Tissue_Type.csv")
    parsed_df_Tissue_type.to_csv(csv_path,index=False)

    csv_path = in_csv_all.replace(".csv", "_Orange_GS_grouping.csv")
    parsed_df_GS_grouping.to_csv(csv_path,index=False)

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    return

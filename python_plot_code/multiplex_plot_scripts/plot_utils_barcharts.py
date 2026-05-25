import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe
import seaborn as sns
from inspect import currentframe, getframeinfo
import os
from biokit.viz import corrplot

from heatmap_utils import heatmap, annotate_heatmap

from plot_utils_functions import get_phenotype_list, filter_rows_by_values,group_GS


# A few helper functions:
from stat_annotation_utils import *
from scipy.stats import mannwhitneyu, normaltest
from statannotations.Annotator import Annotator





def parse_barchart_data(path_csv):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    df = pd.read_csv(path_csv)
    print(df.head())

    del df["Phenotype_Name"]
    del df["Grading"]
    # del df["Local_recurrence"]
    # del df["Metastasis"]

    parsed_df = df
    parsed_df = df.melt(id_vars=['Slide_ID','Gleason_Score'], value_vars=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5"], var_name='Tissue_Type',value_name='Phenotype_Val')
    print(parsed_df.head())

    return  parsed_df


def parse_WSI_data(path_csv,phenotype_name):

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    df = pd.read_csv(path_csv)
    print(df.head())

    parsed_df = df

    parsed_df['Grading'] = parsed_df['Grading'].apply(group_GS) 
    
    parsed_df.rename({phenotype_name:'WSI'}, axis=1, inplace=True)
    parsed_df.rename({'Grading':'Gleason_Score'}, axis=1, inplace=True)

    parsed_df = parsed_df.melt(id_vars=['Slide_ID','Gleason_Score'], value_vars=["WSI"], var_name='Tissue_Type',value_name='Phenotype_Val')

    print(parsed_df.head())
    
    return  parsed_df


def plot_barchart(parsed_df,path_save,title_string, xlabel_string,ylabel_string, is_mean_error_bar=True):

    fontsize = 10
    fig, axes = plt.subplots()

    sns.set_palette(sns.color_palette("colorblind"))

    if is_mean_error_bar:
        ax = sns.barplot(x="Tissue_Type", y="Phenotype_Val", hue="Gleason_Score",capsize=.10,ci=68,data=parsed_df,zorder=10,edgecolor="white")  #Standard Error of Mean
    else:
        ax = sns.barplot(x="Tissue_Type", y="Phenotype_Val", hue="Gleason_Score",capsize=.10,data=parsed_df,zorder=10,edgecolor="white")  #Standard Deviation


    axes.set_title(title_string,wrap=True)
    #axes.yaxis.grid(True)
    axes.set_xlabel(xlabel_string)
    axes.set_ylabel(ylabel_string)
    # axes.set_xticks(np.arange(6),labels=["Stroma", "Normal","Gleason 3","Gleason 4","Gleason 5","WSI"])
    axes.set_xticks(np.arange(4),labels=["Stroma", "Normal","Gleason 3","Gleason 4"])

    plt.legend(title='Patient Groups')

    # y_max = max(parsed_df['Phenotype_Val'])
    # xmin, xmax= plt.xlim()
    # Ymin, ymax= plt.ylim()
    # print(' xlim',plt.xlim())
    # print(' ylim',plt.ylim())
    # plt.ylim([0, y_max*1.05])
    #plt.xlim([-0.5, xmax*1.05])

    plt.savefig(path_save,dpi=500)

    return 


def plot_barchart_with_t_test(parsed_df,path_save,title_string, xlabel_string,ylabel_string, pairs,is_mean_error_bar=True):

    fontsize = 10

    # p-value annotation legend:
    #   ns: p <= 1.00e+00
    #    *: 1.00e-02 < p <= 5.00e-02
    #   **: 1.00e-03 < p <= 1.00e-02
    #  ***: 1.00e-04 < p <= 1.00e-03
    # ****: p <= 1.00e-04



    #Cleaning bar plots
    hue_plot_params_barplots = {
        'data': parsed_df,
        'x': 'Tissue_Type',
        'y': 'Phenotype_Val',
        "hue": "Gleason_Score",
        "capsize":.10,
        "ci":68,
        "zorder":10,
        "edgecolor":"white"
    }



    with sns.plotting_context("notebook", font_scale=1.4):
        # Create new plot
        fig, axes = plt.subplots(1,1,figsize = (12, 6))
        # axes = get_log_ax()

        # Plot with seaborn

        sns.set_palette(sns.color_palette("colorblind"))
        axes = sns.barplot(ax=axes, **hue_plot_params_barplots)

        if pairs is not None:
            # Add annotations
            annotator = Annotator(axes, pairs, **hue_plot_params_barplots)
            annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() 


            # annotator.configure(test="t-test_ind").apply_and_annotate() #These p values have been checked w.r.t. values defined by MATLAB implementation
            #These p values have been checked w.r.t. values defined by MATLAB implementation
            # [~,p]=ttest2(x,y) as defined in https://www.mathworks.com/help/stats/ttest2.html
            # h = ttest2(x,y) returns a test decision for the null hypothesis that the data in vectors x and y comes from independent random samples from normal distributions with equal means and equal but unknown variances,
            # using the two-sample t-test. The alternative hypothesis is that the data in x and y comes from populations with unequal means.
            # The result h is 1 if the test rejects the null hypothesis at the 5% significance level, and 0 otherwise.
            # [h,p] = ttest2(___) also returns the p-value, p, of the test, using any of the input arguments in the previous syntaxes.
            # test_ind() as defined in https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html 
            # Calculate the T-test for the means of two independent samples of scores.

            # annotator.configure(test="t-test_welch").apply_and_annotate()
            # annotator.configure(test="Mann-Whitney").apply_and_annotate()
            # annotator.configure(test="Mann-Whitney-gt").apply_and_annotate()
            # annotator.configure(test="Mann-Whitney-ls").apply_and_annotate()
            # annotator.configure(test="Levene").apply_and_annotate()
            # annotator.configure(test="Wilcoxon").apply_and_annotate()
            # annotator.configure(test="Kruskal").apply_and_annotate()
            #Test Options:
            #t-test_ind, t-test_welch, t-test_paired, Mann-Whitney, Mann-Whitney-gt, Mann-Whitney-ls, Levene, Wilcoxon, Kruskal.

            # Correcting for multiple testing (introduction)    
            # Bonferroni ("bonf")
            # Benjamini-Hochberg ("BH")
            # Holm-Bonferroni ("HB")
            # Benjamini-Yekutieli ("BY")

        

        # Label and show
        # add_legend(axes)

        

        axes.set_title(title_string,wrap=True)
        axes.set_xlabel(xlabel_string)
        axes.set_ylabel(ylabel_string)
        axes.set_xticks(np.arange(4),labels=["Stroma", "Normal","Gleason 3","Gleason 4"])
        #axes.legend(loc='lower left',title='Patient Groups')    
        #plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0, ,title='Patient Groups')
        axes.legend_.remove()
        plt.savefig(path_save,dpi=500)

    return 




def plot_boxplots_with_t_test(parsed_df,path_save,title_string, xlabel_string,ylabel_string, pairs,is_mean_error_bar=True):

    fontsize = 10

    # p-value annotation legend:
    #   ns: p <= 1.00e+00
    #    *: 1.00e-02 < p <= 5.00e-02
    #   **: 1.00e-03 < p <= 1.00e-02
    #  ***: 1.00e-04 < p <= 1.00e-03
    # ****: p <= 1.00e-04



    #Cleaning box plots
    hue_plot_params_boxplots = {
        'data': parsed_df,
        'x': 'Tissue_Type',
        'y': 'Phenotype_Val',
        "hue": "Gleason_Score",
        }
    colors=["red","blue","black"]
    hue_plot_params_swarmplots = {
        'data': parsed_df,
        'x': 'Tissue_Type',
        'y': 'Phenotype_Val',
        "hue": "Gleason_Score",
        "dodge": True,
        # "color":"white",
        "palette":colors,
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

        if pairs is not None:
            # Add annotations
            annotator = Annotator(axes, pairs, **hue_plot_params_boxplots)
            annotator.configure(test="t-test_ind",comparisons_correction="HB").apply_and_annotate() 


            # annotator.configure(test="t-test_ind").apply_and_annotate() #These p values have been checked w.r.t. values defined by MATLAB implementation
            #These p values have been checked w.r.t. values defined by MATLAB implementation
            # [~,p]=ttest2(x,y) as defined in https://www.mathworks.com/help/stats/ttest2.html
            # h = ttest2(x,y) returns a test decision for the null hypothesis that the data in vectors x and y comes from independent random samples from normal distributions with equal means and equal but unknown variances,
            # using the two-sample t-test. The alternative hypothesis is that the data in x and y comes from populations with unequal means.
            # The result h is 1 if the test rejects the null hypothesis at the 5% significance level, and 0 otherwise.
            # [h,p] = ttest2(___) also returns the p-value, p, of the test, using any of the input arguments in the previous syntaxes.
            # test_ind() as defined in https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html 
            # Calculate the T-test for the means of two independent samples of scores.

            # annotator.configure(test="t-test_welch").apply_and_annotate()
            # annotator.configure(test="Mann-Whitney").apply_and_annotate()
            # annotator.configure(test="Mann-Whitney-gt").apply_and_annotate()
            # annotator.configure(test="Mann-Whitney-ls").apply_and_annotate()
            # annotator.configure(test="Levene").apply_and_annotate()
            # annotator.configure(test="Wilcoxon").apply_and_annotate()
            # annotator.configure(test="Kruskal").apply_and_annotate()
            #Test Options:
            #t-test_ind, t-test_welch, t-test_paired, Mann-Whitney, Mann-Whitney-gt, Mann-Whitney-ls, Levene, Wilcoxon, Kruskal.

            # Correcting for multiple testing (introduction)    
            # Bonferroni ("bonf")
            # Benjamini-Hochberg ("BH")
            # Holm-Bonferroni ("HB")
            # Benjamini-Yekutieli ("BY")

        

        # Label and show
        # add_legend(axes)

        ymin, ymax= plt.ylim()
        plt.ylim([0, ymax]) 

        axes.set_title(title_string,wrap=True)
        axes.set_xlabel(xlabel_string)
        axes.set_ylabel(ylabel_string)
        axes.set_xticks(np.arange(4),labels=["Stroma", "Normal","Gleason 3","Gleason 4"])
        # axes.legend(loc='lower left',title='Patient Groups')    
        #plt.legend(bbox_to_anchor=(1.02, 1), loc='upper left', borderaxespad=0, ,title='Patient Groups')
        axes.legend_.remove()
        plt.savefig(path_save,dpi=500)

    return 





def plot_fig5A():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_density//PDL1 CD68 Exclusive density_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5A_PDL1_CD68_Exclusive_density_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="PDL1_CD68_Exclusive_density"
    title_string='PD-L1 Kit: CD68$^+$ Exclusive Cell Density'
    ylabel_string='Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)
    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)

    # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)
    # print("Ordered:",df_all_rows2.head())

    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 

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

    # pairs=None
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 

    return



def plot_fig5B():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_spatial_mean_of_neighbour_density_mm/PDL1 CD68 Exclusive from panCK Exclusive_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5B_PDL1_CD68_Exclusive_from_panCK_Exclusive_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="PDL1_phenotype_pair_id_17_mean_of_neighbour_density_mm"
    title_string='PD-L1 Kit: CD68$^+$ Exclusive Cell Density in panCK/SoX10$^+$ Cell Neighbourhood'
    ylabel_string='Mean Neighbourhood Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)
    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)

        # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)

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

    # pairs=None



    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 

    return



def plot_fig5C():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_density/PD1 CD45RO PD1 Exclusive Exhausted Memory Cell density_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5C_PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_density_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_density"
    title_string='PD-1 Kit: CD45RO$^+$ PD1$^+$ Exclusive Exhausted Memory Cell Density'
    ylabel_string='Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)
    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)
        # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)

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


    # pairs = [
    # [('HE_Stroma', '7(3+4)'), ('HE_Stroma', '8 to 9')],
    # ]

    # pairs=None

    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 

    return



def plot_fig5D():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_spatial_mean_of_neighbour_density_mm/PD1 CD45RO PD1 Exclusive Exhausted Memory Cell from panCK Exclusive_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5D_PD1_CD45RO_PD1_Exclusive_Exhausted_Memory_Cell_from_panCK_Exclusive_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="PD1_phenotype_pair_id_25_mean_of_neighbour_density_mm"
    title_string='PD-1 Kit: CD45RO$^+$ PD1$^+$ Exclusive Exhausted Memory Cell Density in panCK/SoX10$^+$ Cell Neighbourhood'
    ylabel_string='Mean Neighbourhood Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)
    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)
    # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)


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


    # pairs = [
    # [('HE_Normal', '7(3+4)'), ('HE_Normal', '8 to 9')],
    # ]

    # pairs=None

    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    return



def plot_fig5E():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_density/PD1 CD45RO PD1 CD3 Exclusive ExhaustedMemoryTCell density_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5E_PD1_CD45RO_PD1_CD3_Exclusive_Exhausted_Memory_T_Cell_density_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="PD1_CD45RO_PD1_CD3_Exclusive_ExhaustedMemoryTCell_density"
    title_string='PD-1 Kit: CD45RO$^+$ PD1$^+$ CD3$^+$ Exclusive Exhausted Memory T Cell Density'
    ylabel_string='Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)
    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)

        # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)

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

    # pairs=None

    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 

    return



def plot_fig5F():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_spatial_mean_of_neighbour_density_mm/PD1 CD45RO PD1 CD3 Exclusive Exhausted Memory T Cell from panCK Exclusive_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5F_PD1_CD45RO_PD1_CD3_Exclusive_Exhausted_Memory_T_Cell_from_panCK_Exclusive_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="PD1_phenotype_pair_id_28_mean_of_neighbour_density_mm"
    title_string='PD-1 Kit: CD45RO$^+$ PD1$^+$ CD3$^+$ Exclusive Exhausted Memory T Cell Density in panCK/SoX10$^+$ Cell Neighbourhood'
    ylabel_string='Mean Neighbourhood Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)
    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)

        # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)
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

    # pairs=None

    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 

    return







def plot_fig5G():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_density/Tact Ki67GranB Excl ActivatedCytotoxicLymphocyte density_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5G_Tact_Ki67_GranzymeB_Exclusive_Activated_Cytotoxic_Lymphocyte_density_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="Tact_Ki67GranB_Excl_ActivatedCytotoxicLymphocyte_density"
    title_string='T-act Kit: Ki67$^+$ GranzymeB$^+$ Exclusive Activated Cytotoxic Lymphocyte Cell Density'
    ylabel_string='Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)

    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)

        # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)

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

    # pairs=None

    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 

    return



def plot_fig5H():

    path_csv = '../data/TopHat_rosin_non_zero/barcharts/All_kits_spatial_mean_of_neighbour_density_mm/Tact Ki67 GranzymeB Exclusive Activated Cytotoxic Lymphocyte from panCK Exclusive_grouped_8_9.csv'
    path_WSI_csv = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'
    path_save = '../plots/fig5/5H_Tact_Ki67_GranzymeB_Exclusive_Activated_Cytotoxic_Lymphocyte_from_panCK_Exclusive_grouped_8_9_bar.png'

    is_mean_error_bar = True

    phenotype_name="Tact_phenotype_pair_id_28_mean_of_neighbour_density_mm"
    title_string='T-act Kit: Ki67$^+$ GranzymeB$^+$ Exclusive Activated Cytotoxic Lymphocyte Cell Density in panCK/SoX10$^+$ Cell Neighbourhood'
    ylabel_string='Mean Neighbourhood Cell Density (#cells/mm$^2$)'
    xlabel_string='Tissue Type'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    parsed_df=parse_barchart_data(path_csv)
    # parsed_WSI_df=parse_WSI_data(path_WSI_csv,phenotype_name)

    # df_all_rows = pd.concat([parsed_df, parsed_WSI_df], ignore_index=True)

    # df_all_rows['Tissue_Type'] = pd.Categorical(df_all_rows['Tissue_Type'],
    #                                    categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4","HE_G5","WSI"],
    #                                    ordered=True)

        # print("all:",parsed_df.head())
    df_all_rows2 = filter_rows_by_values(parsed_df,"Tissue_Type",["HE_G5"])
    # print("No G4+:",df_all_rows2.head())

    df_all_rows2 = filter_rows_by_values(df_all_rows2,"Gleason_Score",["6(3+3)"])
    # print("No 3+3",df_all_rows2.head())

    df_all_rows2['Tissue_Type'] = pd.Categorical(df_all_rows2['Tissue_Type'],
                                       categories=["HE_Stroma", "HE_Normal","HE_G3","HE_G4"],
                                       ordered=True)
    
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

    # pairs=None
    # plot_barchart(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,is_mean_error_bar) 
    # plot_barchart_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 
    plot_boxplots_with_t_test(df_all_rows2,path_save,title_string,xlabel_string,ylabel_string,pairs,is_mean_error_bar) 

    return






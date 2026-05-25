from inspect import currentframe, getframeinfo
import os
import pandas as pd

 # from data_consolidation_plot_utils import plot_all_data
import numpy as np
import time
import datetime



import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe
import seaborn as sns



from plot_utils_functions import get_phenotype_list, get_spatial_phenotype_list, filter_rows_by_values,group_GS,tissue_full_name,group_Recurrence,group_Metastasis,print_column_names

def get_stats(array):
    mean_val = np.mean(array)
    std_dev = np.std(array)
    print('mean ',mean_val)
    print('std_dev ',std_dev)
    return mean_val,std_dev


def define_threshold(array):
    mean_val, std_dev = get_stats(array)
    return mean_val+3*std_dev


def get_outliers(df_phen):
    parsed_df = df_phen.dropna()
    col_1 = parsed_df.iloc[:,0]
    col_2 = parsed_df.iloc[:,1]
    col_3 = parsed_df.iloc[:,2]
    col_4 = parsed_df.iloc[:,3]

    #Col1
    col1_threshold = define_threshold(col_1)
    
    parsed_df['Valid_1'] = ['Invalid' if t>col1_threshold else 'Valid' for t in col_1] 
    #np.where(col_1>col1_threshold,'Invalid','Valid')

    #Col2
    col2_threshold = define_threshold(col_2)
    # parsed_df['Valid_2'] = np.where(col_2>col2_threshold,'Invalid','Valid')
    parsed_df['Valid_2'] = ['Invalid' if t>col2_threshold else 'Valid' for t in col_2] 

    #Col3
    col3_threshold = define_threshold(col_3)
    # parsed_df['Valid_3'] = np.where(col_3>col3_threshold,'Invalid','Valid')
    parsed_df['Valid_3'] = ['Invalid' if t>col3_threshold else 'Valid' for t in col_3] 


    #Col4
    col4_threshold = define_threshold(col_4)
    # parsed_df['Valid_4'] = np.where(col_4>col4_threshold,'Invalid','Valid')
    parsed_df['Valid_4'] = ['Invalid' if t>col4_threshold else 'Valid' for t in col_4] 

    print("parsed_df all top 5 rows\n",parsed_df.head())
    print("parsed_df all bottom 5 rows\n",parsed_df.tail())
    print("parsed_df all shape\n",parsed_df.shape)


    return parsed_df

def plot_area_inclusive_scatter(out_plot_save,tissue_type,df_phen,kit_name,tissue_name):

    xlabel_string = kit_name+ ' Tissue Area in mm$^2$'

    title_string = kit_name+ ' Inclusive Cell Density vs Tissue Area in mm$^2$ Scatter for '+ tissue_name + ' Region'



    path_save = out_plot_save+'/'+kit_name+'/'+kit_name+'_'+tissue_type+'_'+'Inclusive_tissue_area_scatter.png'
    csv_path_save = out_plot_save+'/'+kit_name+'/'+kit_name+'_'+tissue_type+'_'+'Inclusive_tissue_area_parsed.csv'

    column_names = df_phen.columns
    column_name_1 = column_names[0]
    column_name_2 = column_names[1]
    column_name_3 = column_names[2]
    column_name_4 = column_names[3]
    x_name = column_names[4]

    # column_name_1 =     column_name_1.replace('_',' ')
    # column_name_2 =     column_name_2.replace('_',' ')
    # column_name_3 =     column_name_3.replace('_',' ')
    # column_name_4 =     column_name_4.replace('_',' ')

    
    #x is column 4
    col_1 = df_phen.iloc[:,0]
    col_2 = df_phen.iloc[:,1]
    col_3 = df_phen.iloc[:,2]
    col_4 = df_phen.iloc[:,3]
    x = df_phen.iloc[:,4]
    slide_id = df_phen.iloc[:,5]

    parsed_df = get_outliers(df_phen)
    parsed_df['Kit']=kit_name
    parsed_df.to_csv(csv_path_save,index=False)


    csv_path_save = out_plot_save+'/'+kit_name+'/'+kit_name+'_'+tissue_type+'_'+'Inclusive_tissue_area_parsed_invalid.csv'


    invalid_df = parsed_df.loc[(parsed_df['Valid_1'] == 'Invalid') | (parsed_df['Valid_2'] == 'Invalid') |  (parsed_df['Valid_3'] == 'Invalid') |  (parsed_df['Valid_4'] == 'Invalid')]

    invalid_df.to_csv(csv_path_save,index=False)

    # title_string  = title_string +'['+ '{:10.2f}'.format(min(x))+','+'{:10.2f}'.format(max(x))+']'

    #Sublots 1 to 4


    colors = ["black", "red"]
    sns.set_palette(sns.color_palette(colors))

    
    fig, axes = plt.subplots(2,2,figsize=(10,10),constrained_layout=True)

    # parsed_df[column_name_1] = pd.Categorical(parsed_df[column_name_1],categories=['Valid', 'Invalid'],ordered=True)



    #plt1
    # axes[0,0].scatter(x=x, y= col_1,label=column_name_1,c='black')
    sns.scatterplot(x=x_name,y=column_name_1, data=parsed_df, hue = 'Valid_1', hue_order=['Valid','Invalid'],ax=axes[0,0])
    axes[0,0].set_xlabel(xlabel_string)
    axes[0,0].set_ylabel(column_name_1.replace('_',' '))
    axes[0,0].yaxis.grid(True)
    axes[0,0].xaxis.grid(True)
    axes[0,0].legend()

    # parsed_df[column_name_2] = pd.Categorical(parsed_df[column_name_2],categories=['Valid', 'Invalid'],ordered=True)
    #plt2
    # axes[0,1].scatter(x=x, y= col_2,label=column_name_2,c='black')
    sns.scatterplot(x=x_name,y=column_name_2, data=parsed_df, hue = 'Valid_2', hue_order=['Valid','Invalid'],ax=axes[0,1])
    axes[0,1].set_xlabel(xlabel_string)
    axes[0,1].set_ylabel(column_name_2.replace('_',' '))
    axes[0,1].yaxis.grid(True)
    axes[0,1].xaxis.grid(True)
    axes[0,1].legend()


    # parsed_df[column_name_3] = pd.Categorical(parsed_df[column_name_3],categories=['Valid', 'Invalid'],ordered=True)
    #plt3 
    # axes[1,0].scatter(x=x, y= col_3,label=column_name_3,c='black')
    sns.scatterplot(x=x_name,y=column_name_3, data=parsed_df, hue = 'Valid_3', hue_order=['Valid','Invalid'],ax=axes[1,0])
    axes[1,0].set_xlabel(xlabel_string)
    axes[1,0].set_ylabel(column_name_3.replace('_',' '))
    axes[1,0].yaxis.grid(True)
    axes[1,0].xaxis.grid(True)
    axes[1,0].legend()

    # parsed_df[column_name_4] = pd.Categorical(parsed_df[column_name_4],categories=['Valid', 'Invalid'],ordered=True)
    #plt4
    # axes[1,1].scatter(x=x, y= col_4,label=column_name_4,c='black')
    sns.scatterplot(x=x_name,y=column_name_4, data=parsed_df, hue = 'Valid_4', hue_order=['Valid','Invalid'],ax=axes[1,1])
    axes[1,1].set_xlabel(xlabel_string)
    axes[1,1].set_ylabel(column_name_4.replace('_',' '))
    axes[1,1].yaxis.grid(True)
    axes[1,1].xaxis.grid(True)
    axes[1,1].legend()

    plt.suptitle(title_string,wrap=True)
    plt.savefig(path_save,dpi=600)

    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    # #Sublots 1 to 4
    
    # fig, axes = plt.subplots(2,2,figsize=(10,10),constrained_layout=True)

    # #plt1
    # axes[0,0].scatter(x=x, y= col_1,label=column_name_1,c='black')
    # axes[0,0].set_xlabel(xlabel_string)
    # axes[0,0].set_ylabel(column_name_1)
    # axes[0,0].yaxis.grid(True)
    # axes[0,0].xaxis.grid(True)
    # axes[0,0].set_xlim([-1,25])
    # axes[0,0].legend()

    # #plt2
    # axes[0,1].scatter(x=x, y= col_2,label=column_name_2,c='black')
    # axes[0,1].set_xlabel(xlabel_string)
    # axes[0,1].set_ylabel(column_name_2)
    # axes[0,1].yaxis.grid(True)
    # axes[0,1].xaxis.grid(True)
    # axes[0,1].set_xlim([-1,25])
    # axes[0,1].legend()

    # #plt3 
    # axes[1,0].scatter(x=x, y= col_3,label=column_name_3,c='black')
    # axes[1,0].set_xlabel(xlabel_string)
    # axes[1,0].set_ylabel(column_name_3)
    # axes[1,0].yaxis.grid(True)
    # axes[1,0].xaxis.grid(True)
    # axes[1,0].set_xlim([-1,25])
    # axes[1,0].legend()

    # #plt4
    # axes[1,1].scatter(x=x, y= col_4,label=column_name_4,c='black')
    # axes[1,1].set_xlabel(xlabel_string)
    # axes[1,1].set_ylabel(column_name_4)
    # axes[1,1].yaxis.grid(True)
    # axes[1,1].xaxis.grid(True)
    # axes[1,1].set_xlim([-1,25])
    # axes[1,1].legend()

    # plt.suptitle(title_string+' area $\leq 25 mm^2$',wrap=True)
    # plt.savefig(path_save.replace('.png','_zoom_25.png'),dpi=600)


    # plt.figure().clear()
    # plt.close()
    # plt.cla()
    # plt.clf()


    # #Sublots 1 to 4
    
    # fig, axes = plt.subplots(2,2,figsize=(10,10),constrained_layout=True)

    # #plt1
    # axes[0,0].scatter(x=x, y= col_1,label=column_name_1,c='black')
    # axes[0,0].set_xlabel(xlabel_string)
    # axes[0,0].set_ylabel(column_name_1)
    # axes[0,0].yaxis.grid(True)
    # axes[0,0].xaxis.grid(True)
    # axes[0,0].set_xlim([-0.4,5])
    # axes[0,0].legend()

    # #plt2
    # axes[0,1].scatter(x=x, y= col_2,label=column_name_2,c='black')
    # axes[0,1].set_xlabel(xlabel_string)
    # axes[0,1].set_ylabel(column_name_2)
    # axes[0,1].yaxis.grid(True)
    # axes[0,1].xaxis.grid(True)
    # axes[0,1].set_xlim([-0.4,5])
    # axes[0,1].legend()

    # #plt3 
    # axes[1,0].scatter(x=x, y= col_3,label=column_name_3,c='black')
    # axes[1,0].set_xlabel(xlabel_string)
    # axes[1,0].set_ylabel(column_name_3)
    # axes[1,0].yaxis.grid(True)
    # axes[1,0].xaxis.grid(True)
    # axes[1,0].set_xlim([-0.4,5])
    # axes[1,0].legend()

    # #plt4
    # axes[1,1].scatter(x=x, y= col_4,label=column_name_4,c='black')
    # axes[1,1].set_xlabel(xlabel_string)
    # axes[1,1].set_ylabel(column_name_4)
    # axes[1,1].yaxis.grid(True)
    # axes[1,1].xaxis.grid(True)
    # axes[1,1].set_xlim([-0.5,5])
    # axes[1,1].legend()

    # plt.suptitle(title_string+' area $\leq 5 mm^2$',wrap=True)
    # plt.savefig(path_save.replace('.png','_zoom_05.png'),dpi=600)

    # plt.figure().clear()
    # plt.close()
    # plt.cla()
    # plt.clf()

    return invalid_df

def plot_group_wise_inclusive_area(df_all,out_plot_save,tissue_type):

    df_phen = df_all

    if 'HE_G3' in tissue_type:
        tissue_name ='Gleason 3'
        df_phen = filter_rows_by_values(df_all, 'Tissue_Type',['WSI','HE_G5','HE_G4','HE_Normal','HE_Stroma'])

    if 'HE_G4' in tissue_type:  
        tissue_name ='Gleason 4'      
        df_phen = filter_rows_by_values(df_all, 'Tissue_Type',['WSI','HE_G5','HE_G3','HE_Normal','HE_Stroma'])

    if 'HE_G5' in tissue_type:        
        tissue_name ='Gleason 5'
        df_phen = filter_rows_by_values(df_all, 'Tissue_Type',['WSI','HE_G3','HE_G4','HE_Normal','HE_Stroma'])
        
    if 'HE_Normal' in tissue_type:        
        tissue_name ='Normal'
        df_phen = filter_rows_by_values(df_all, 'Tissue_Type',['WSI','HE_G5','HE_G4','HE_G3','HE_Stroma'])
        
    if 'HE_Stroma' in tissue_type:        
        tissue_name ='Stroma'
        df_phen = filter_rows_by_values(df_all, 'Tissue_Type',['WSI','HE_G5','HE_G4','HE_Normal','HE_G3'])

    if 'WSI' in tissue_type: 
        tissue_name ='WSI'       
        df_phen = filter_rows_by_values(df_all, 'Tissue_Type',['HE_G3','HE_G5','HE_G4','HE_Normal','HE_Stroma'])
                



    print('Tissue type scatter for ',tissue_type)
    print("df_phen all top 5 rows\n",df_phen.head())
    print("df_phen all bottom 5 rows\n",df_phen.tail())
    print("df_phen all shape\n",df_phen.shape)

    #PDL1 scatter
    #4 plots using channels 
    # x  = 5, y= 6,7,8,9
    list_index = list(np.r_[6:10])
    list_index.append(5)
    list_index.append(0)
    list_index.append(1)    
    df_phen_PDL1 =    df_phen.iloc[:,list_index]


    #PD1 scatter
    #4 plots using channels 
    # x  = 10, y= 11,12,13,14
    list_index = list(np.r_[11:15])
    list_index.append(10)
    list_index.append(0)
    list_index.append(1)    
    df_phen_PD1 =    df_phen.iloc[:,list_index]


    #Tact scatter
    #4 plots using channels 
    # x  = 15, y= 16,17,18,19

    list_index = list(np.r_[16:20])
    list_index.append(15)
    list_index.append(0)
    list_index.append(1)    
    df_phen_Tact =    df_phen.iloc[:,list_index]



    print("df_phen_PDL1 all top 5 rows\n",df_phen_PDL1.head())
    print("df_phen_PDL1 all bottom 5 rows\n",df_phen_PDL1.tail())
    print("df_phen_PDL1 all shape\n",df_phen_PDL1.shape)


    print("df_phen_PD1 all top 5 rows\n",df_phen_PD1.head())
    print("df_phen_PD1 all bottom 5 rows\n",df_phen_PD1.tail())
    print("df_phen_PD1 all shape\n",df_phen_PD1.shape)

    print("df_phen_Tact all top 5 rows\n",df_phen_Tact.head())
    print("df_phen_Tact all bottom 5 rows\n",df_phen_Tact.tail())
    print("df_phen_Tact all shape\n",df_phen_Tact.shape)


    print_column_names(df_phen_PDL1,'PDL1')
    print_column_names(df_phen_PD1,'PD1')
    print_column_names(df_phen_Tact,'Tact')

    invalid_df_PDL1 = plot_area_inclusive_scatter(out_plot_save,tissue_type,df_phen_PDL1,'PDL1',tissue_name)
    invalid_df_PD1 =  plot_area_inclusive_scatter(out_plot_save,tissue_type,df_phen_PD1,'PD1',tissue_name)
    invalid_df_Tact =  plot_area_inclusive_scatter(out_plot_save,tissue_type,df_phen_Tact,'Tact',tissue_name)

    # print("invalid_df_PDL1 all top 5 rows\n",invalid_df_PDL1.head())
    # print("invalid_df_PDL1 all bottom 5 rows\n",invalid_df_PDL1.tail())
    # print("invalid_df_PDL1 all shape\n",invalid_df_PDL1.shape)


    pd_invalid = invalid_df_PDL1[['Slide_ID','Tissue_Type','Kit']]
    t_pd1 = invalid_df_PD1[['Slide_ID','Tissue_Type','Kit']]
    t_tact = invalid_df_Tact[['Slide_ID','Tissue_Type','Kit']]
    pd_invalid = pd_invalid.append(t_pd1)
    pd_invalid = pd_invalid.append(t_tact)

    # print("pd_invalid all top 5 rows\n",pd_invalid.head())
    # print("pd_invalid all bottom 5 rows\n",pd_invalid.tail())
    # print("pd_invalid all shape\n",pd_invalid.shape)

    csv_path_save = out_plot_save+'/'+tissue_type+'_invalid.csv'

    pd_invalid.to_csv(csv_path_save,index=False)
    return pd_invalid



def clean_plot_registration_metrics(out_plot_save,df_1):
    df_all = filter_rows_by_values(df_1, 'Tissue_Type',['HE_G3','HE_G5','HE_G4','HE_Normal','HE_Stroma'])

    df_all_diff = df_all.sort_values(by='diff_MI_PDL1')
    df_all_diff.insert(0, 'x_MI', range(1, 1 + len(df_all_diff)))


    print("df_all_diff all top 5 rows\n",df_all_diff.head())
    print("df_all_diff all bottom 5 rows\n",df_all_diff.tail())
    print("df_all_diff all shape\n",df_all_diff.shape)
    df_all_diff.to_csv(out_plot_save+'Registration_metrics_clean_MI.csv',index=False)



    df_all_PDL1 = df_all.sort_values(by='final_MI_PDL1')
    df_all_PDL1.insert(0, 'x_MI', range(1, 1 + len(df_all_PDL1)))


    df_all_PD1 = df_all.sort_values(by='final_MI_PD1')
    df_all_PD1.insert(0, 'x_MI', range(1, 1 + len(df_all_PD1)))


    df_all_Tact = df_all.sort_values(by='final_MI_Tact')
    df_all_Tact.insert(0, 'x_MI', range(1, 1 + len(df_all_Tact)))

    # print(result.head())
    # convert to long (tidy) form
    result_melted_diff = df_all_diff.melt(id_vars=['Slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_diff.head())

    

    result_melted_PDL1 = df_all_PDL1.melt(id_vars=['Slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PDL1.head())


    result_melted_PD1 = df_all_PD1.melt(id_vars=['Slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PD1.head())



    result_melted_Tact = df_all_Tact.melt(id_vars=['Slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_Tact.head())


    out_plot_all =out_plot_save +'Registration_MI_cleaned.png'

    fontsize = 10
    colors = ["blue", "black","red"]

    # fig, axes = plt.subplots()


    
    fig, axes = plt.subplots(4,1,figsize=(20,20),constrained_layout=True)
    # fig, axes = plt.subplots(2,2,figsize=(25,10),constrained_layout=True)
    # sns.set_palette(sns.color_palette(colors))
    sns.set_palette(sns.color_palette("colorblind"))

    #plt1


    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'], data=result_melted_diff,ax=axes[0])


    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[0].set_title('Final - Initial Mutual Information for all Kits',wrap=True)
    axes[0].yaxis.grid(True)
    axes[0].set_xlabel('Images')
    axes[0].set_ylabel('Final - Initial Mutual Information')

    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[0].set_ylim([y_min, y_max*1.05])
    # plt.xlim([0, 255])
    axes[0].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xticks(rotation=90)


     #plt2

    # colors = ["blue"]
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['initial_MI_PDL1','final_MI_PDL1','diff_MI_PDL1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PDL1,ax=axes[1])


    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[1].set_title('Final - Initial Mutual Information for PDL1 Kit',wrap=True)
    axes[1].yaxis.grid(True)
    axes[1].set_xlabel('Images')
    axes[1].set_ylabel('Final - Initial Mutual Information')

    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[1].set_ylim([y_min, y_max*1.05])
    axes[1].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xlim([0, 255])

    # plt.xticks(rotation=90)

    #  #plt3
    # colors = ["black"]
    sns.set_palette(sns.color_palette(colors))


    # plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['diff_MI_PD1'], linestyles = ['-'], markers=['^'], data=result_melted_diff,ax=axes[1])


    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['initial_MI_PD1','final_MI_PD1','diff_MI_PD1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PD1,ax=axes[2])

    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[2].set_title('Final - Initial Mutual Information for PD1 Kit',wrap=True)
    axes[2].yaxis.grid(True)
    axes[2].set_xlabel('Images')
    axes[2].set_ylabel('Final - Initial Mutual Information')

    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[2].set_ylim([y_min, y_max*1.05])
    axes[2].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xlim([0, 255])

    plt.xticks(rotation=90)

     #plt4
    # colors = ["red"]
    sns.set_palette(sns.color_palette(colors))


    # plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['diff_MI_Tact'], linestyles = ['-'], markers=['*'], data=result_melted_diff,ax=axes[3])
    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['initial_MI_Tact','final_MI_Tact','diff_MI_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_Tact,ax=axes[3])


    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[3].set_title('Final - Initial Mutual Information for Tact Kit',wrap=True)
    axes[3].yaxis.grid(True)
    axes[3].set_xlabel('Images')
    axes[3].set_ylabel('Final - Initial Mutual Information')


    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[3].set_ylim([y_min, y_max*1.05])
    axes[3].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xlim([0, 255])

    plt.xticks(rotation=90)


    plt.savefig(out_plot_all,dpi=300)




    # #MSE plots



    df_all_diff = df_all.sort_values(by='diff_MSE_PDL1')
    df_all_diff.insert(0, 'x_MSE', range(1, 1 + len(df_all_diff)))


    print("df_all_diff all top 5 rows\n",df_all_diff.head())
    print("df_all_diff all bottom 5 rows\n",df_all_diff.tail())
    print("df_all_diff all shape\n",df_all_diff.shape)
    df_all_diff.to_csv(out_plot_save+'Registration_metrics_clean_MSE.csv',index=False)

    df_all_PDL1 = df_all.sort_values(by='final_MSE_PDL1')
    df_all_PDL1.insert(0, 'x_MSE', range(1, 1 + len(df_all_PDL1)))


    df_all_PD1 = df_all.sort_values(by='final_MSE_PD1')
    df_all_PD1.insert(0, 'x_MSE', range(1, 1 + len(df_all_PD1)))


    df_all_Tact = df_all.sort_values(by='final_MSE_Tact')
    df_all_Tact.insert(0, 'x_MSE', range(1, 1 + len(df_all_Tact)))

    # print(result.head())
    # convert to long (tidy) form
    result_melted_diff = df_all_diff.melt(id_vars=['Slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_diff.head())

    

    result_melted_PDL1 = df_all_PDL1.melt(id_vars=['Slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PDL1.head())


    result_melted_PD1 = df_all_PD1.melt(id_vars=['Slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PD1.head())



    result_melted_Tact = df_all_Tact.melt(id_vars=['Slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_Tact.head())

    out_plot_all =out_plot_save +'Registration_MSE_cleaned.png'

    fig, axes = plt.subplots(4,1,figsize=(20,20),constrained_layout=True)
    # fig, axes = plt.subplots(2,2,figsize=(25,10),constrained_layout=True)
    # sns.set_palette(sns.color_palette(colors))
    sns.set_palette(sns.color_palette("colorblind"))

    #plt1


    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'], data=result_melted_diff,ax=axes[0])


    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[0].set_title('Final - Initial Mean Square Error for all Kits',wrap=True)
    axes[0].yaxis.grid(True)
    axes[0].set_xlabel('Images')
    axes[0].set_ylabel('Final - Initial Mean Square Error')

    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[0].set_ylim([y_min, y_max*1.05])
    # plt.xlim([0, 255])
    axes[0].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xticks(rotation=90)


     #plt2

    # colors = ["blue"]
    sns.set_palette(sns.color_palette(colors))


    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['initial_MSE_PDL1','final_MSE_PDL1','diff_MSE_PDL1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PDL1,ax=axes[1])


    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[1].set_title('Final - Initial Mean Square Error for PDL1 Kit',wrap=True)
    axes[1].yaxis.grid(True)
    axes[1].set_xlabel('Images')
    axes[1].set_ylabel('Final - Initial Mean Square Error')

    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[1].set_ylim([y_min, y_max*1.05])
    axes[1].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xlim([0, 255])

    # plt.xticks(rotation=90)

    #  #plt3
    # colors = ["black"]
    sns.set_palette(sns.color_palette(colors))


    # plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['diff_MSE_PD1'], linestyles = ['-'], markers=['^'], data=result_melted_diff,ax=axes[1])


    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['initial_MSE_PD1','final_MSE_PD1','diff_MSE_PD1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PD1,ax=axes[2])

    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[2].set_title('Final - Initial Mean Square Error for PD1 Kit',wrap=True)
    axes[2].yaxis.grid(True)
    axes[2].set_xlabel('Images')
    axes[2].set_ylabel('Final - Initial Mean Square Error')

    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[2].set_ylim([y_min, y_max*1.05])
    axes[2].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xlim([0, 255])

    plt.xticks(rotation=90)

     #plt4
    # colors = ["red"]
    sns.set_palette(sns.color_palette(colors))


    # plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['diff_MSE_Tact'], linestyles = ['-'], markers=['*'], data=result_melted_diff,ax=axes[3])
    plot_sns= sns.pointplot(x="Slide_ID", y="vals", hue='MI', hue_order=['initial_MSE_Tact','final_MSE_Tact','diff_MSE_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_Tact,ax=axes[3])


    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes[3].set_title('Final - Initial Mean Square Error for Tact Kit',wrap=True)
    axes[3].yaxis.grid(True)
    axes[3].set_xlabel('Images')
    axes[3].set_ylabel('Final - Initial Mean Square Error')


    y_max = max(result_melted_diff['vals'])
    y_min = 1.1*min(result_melted_diff['vals'])
    axes[3].set_ylim([y_min, y_max*1.05])
    axes[3].tick_params(axis="x", direction="in", labelrotation=90,labelsize='small')
    # plt.xlim([0, 255])

    plt.xticks(rotation=90)


    plt.savefig(out_plot_all,dpi=300)

    return


if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()



    in_csv_1  ='../data/consolidated/TopHat_rosin_non_zero/Inclusive_phenotypes_area_Registration_metrics_20220706.csv'
    out_plot_save = '../plots/consolidated/HE_area_inclusive/'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_1 = pd.read_csv(in_csv_1)



    print("df_1 all top 5 rows\n",df_1.head())
    print("df_1 all bottom 5 rows\n",df_1.tail())
    print("df_1 all shape\n",df_1.shape)


    df_invalid = plot_group_wise_inclusive_area(df_1,out_plot_save,'HE_G3')
    df_t=plot_group_wise_inclusive_area(df_1,out_plot_save,'HE_G4')
    df_invalid = df_invalid.append(df_t)
    df_t=plot_group_wise_inclusive_area(df_1,out_plot_save,'HE_G5')
    df_invalid = df_invalid.append(df_t)
    df_t=plot_group_wise_inclusive_area(df_1,out_plot_save,'HE_Normal')
    df_invalid = df_invalid.append(df_t)
    df_t=plot_group_wise_inclusive_area(df_1,out_plot_save,'HE_Stroma')
    df_invalid = df_invalid.append(df_t)
    df_t=plot_group_wise_inclusive_area(df_1,out_plot_save,'WSI')
    df_invalid = df_invalid.append(df_t)

    df_invalid = df_invalid.sort_values(by=['Slide_ID','Tissue_Type'])

    df_invalid.to_csv(out_plot_save+'All_invalid.csv',index=False)


    patient_profile_csv ='../data/Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'

    patient_profile = pd.read_csv(patient_profile_csv)

    patient_profile = patient_profile[['Slide_ID','Grading','Local_recurrence','Metastasis','batch']]
   
    unique_list =  df_invalid['Slide_ID'].unique().tolist()
    df_list = pd.DataFrame(unique_list, columns =['Slide_ID'])
    df_list.to_csv(out_plot_save+'All_invalid_Slide_ID.csv',index=False)


    df_list_profiled = pd.merge(df_invalid,patient_profile) #Joins based on intersecting columns
    df_list_profiled.to_csv(out_plot_save+'All_invalid_Slide_ID_with_metatdata.csv',index=False)


    df_invalid = filter_rows_by_values(df_invalid, 'Tissue_Type',['WSI','HE_G5'])
    df_invalid.to_csv(out_plot_save+'G3_G4_Normal_Stroma_invalid.csv',index=False)

    unique_list =  df_invalid['Slide_ID'].unique().tolist()
    df_list = pd.DataFrame(unique_list, columns =['Slide_ID'])
    df_list.to_csv(out_plot_save+'G3_G4_Normal_Stroma_invalid_Slide_ID.csv',index=False)
    
    df_list_profiled = pd.merge(df_invalid,patient_profile) #Joins based on intersecting columns
    df_list_profiled.to_csv(out_plot_save+'G3_G4_Normal_Stroma_invalid_Slide_ID_with_metatdata.csv',index=False)

    out_plot_save = '../plots/consolidated/registration_metrics/'

    clean_plot_registration_metrics(out_plot_save,df_1)



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   


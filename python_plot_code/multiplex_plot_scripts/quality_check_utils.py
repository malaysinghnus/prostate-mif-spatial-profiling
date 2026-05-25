import os
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patheffects as pe

from inspect import currentframe, getframeinfo

def plot_HE_areas_histogram(df_all,xlabel,ylabel,title_string,out_plot_all):




    print(df_all.head())
    print(df_all.tail())

    df_all2 = df_all[['slide_ID','Prediction','total_tissue_area_in_mm']]

    # #pivot
    df_pivot = df_all2.pivot('slide_ID','Prediction','total_tissue_area_in_mm').stack(dropna=False).reset_index(name='total_tissue_area_in_mm')

    # df_all.groupby('slide_ID').pivot(index='Prediction',columns='total_tissue_area_in_mm')

    print('df pivot',df_pivot.head())
    print(df_pivot.tail())

    df_all = df_pivot   
  

    # plot_sns= sns.pointplot(x="slide_ID", y="total_tissue_area_in_mm", hue='Prediction', hue_order=['HE_Normal','HE_Normal','HE_G3','HE_G4','HE_G5'], linestyles = ['-','-','-','-','-'], markers=['o','^','*','o','x'], data=df_all,ax=axes)

    # plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    # plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())

  

    # from raw value to percentage
    total = df_all.groupby('slide_ID')['total_tissue_area_in_mm'].sum().reset_index()
    print('total', total.head())
    print('total', total.tail())

    HE_Stroma = df_all[df_all.Prediction=='HE_Stroma'].groupby('slide_ID')['total_tissue_area_in_mm'].sum().reset_index()
    HE_Stroma['total_tissue_area_in_mm'] = [i / j * 100 for i,j in zip(HE_Stroma['total_tissue_area_in_mm'], total['total_tissue_area_in_mm'])]



    HE_Normal = df_all[df_all.Prediction=='HE_Normal'].groupby('slide_ID')['total_tissue_area_in_mm'].sum().reset_index()
    HE_Normal['total_tissue_area_in_mm'] = [i / j * 100 for i,j in zip(HE_Normal['total_tissue_area_in_mm'], total['total_tissue_area_in_mm'])]


    HE_G3 = df_all[df_all.Prediction=='HE_G3'].groupby('slide_ID')['total_tissue_area_in_mm'].sum().reset_index()
    HE_G3['total_tissue_area_in_mm'] = [i / j * 100 for i,j in zip(HE_G3['total_tissue_area_in_mm'], total['total_tissue_area_in_mm'])]



    HE_G4 = df_all[df_all.Prediction=='HE_G4'].groupby('slide_ID')['total_tissue_area_in_mm'].sum().reset_index()
    HE_G4['total_tissue_area_in_mm'] = [i / j * 100 for i,j in zip(HE_G4['total_tissue_area_in_mm'], total['total_tissue_area_in_mm'])]

    HE_G5 = df_all[df_all.Prediction=='HE_G5'].groupby('slide_ID')['total_tissue_area_in_mm'].sum().reset_index()
    HE_G5['total_tissue_area_in_mm'] = [i / j * 100 for i,j in zip(HE_G5['total_tissue_area_in_mm'], total['total_tissue_area_in_mm'])]



    HE_G5.rename({'total_tissue_area_in_mm':'G5_area_in_mm'}, axis=1, inplace=True)
    HE_G4.rename({'total_tissue_area_in_mm':'G4_area_in_mm'}, axis=1, inplace=True)
    HE_G3.rename({'total_tissue_area_in_mm':'G3_area_in_mm'}, axis=1, inplace=True)
    HE_Normal.rename({'total_tissue_area_in_mm':'Normal_area_in_mm'}, axis=1, inplace=True)
    HE_Stroma.rename({'total_tissue_area_in_mm':'Stroma_area_in_mm'}, axis=1, inplace=True)

    df_merged = pd.merge(HE_Stroma,HE_Normal) #Joins based on intersecting columns
    df_merged = pd.merge(df_merged,HE_G3) #Joins based on intersecting columns
    df_merged = pd.merge(df_merged,HE_G4) #Joins based on intersecting columns
    df_merged = pd.merge(df_merged,HE_G5) #Joins based on intersecting columns


    df_all_sorted = df_merged.sort_values(by=['Stroma_area_in_mm','Normal_area_in_mm'])

    df_all_sorted_G5 = df_merged.sort_values(by=['G5_area_in_mm'])



    fontsize = 10

    colors = ["green", "yellow","red","cyan","orange"]
    fig, axes = plt.subplots(figsize=(20,10),constrained_layout=True)

    # sns.set_palette(sns.color_palette(colors))    
    sns.set_palette(sns.color_palette("colorblind"))


    # print("total all top 5 rows\n",total.head())
    # print("total all bottom 5 rows\n",total.tail())
    print("total all shape\n",total.shape)

    bar_width = 0.75


    plt.bar(df_all_sorted['slide_ID'], df_all_sorted['Stroma_area_in_mm'], color='black',width=bar_width,lw=0.5, ec='k',label='Stroma')
    plt.bar(df_all_sorted['slide_ID'], df_all_sorted['Normal_area_in_mm'], color='blue', width=bar_width,bottom=df_all_sorted['Stroma_area_in_mm'], lw=0.5, ec='k',label='Normal')
    plt.bar(df_all_sorted['slide_ID'], df_all_sorted['G3_area_in_mm'], color='yellow', width=bar_width,bottom=df_all_sorted['Normal_area_in_mm']+df_all_sorted['Stroma_area_in_mm'], lw=0.5, ec='k',label='Gleason 3')
    plt.bar(df_all_sorted['slide_ID'], df_all_sorted['G4_area_in_mm'], color='orange', width=bar_width,bottom=df_all_sorted['G3_area_in_mm']+df_all_sorted['Normal_area_in_mm']+df_all_sorted['Stroma_area_in_mm'], lw=0.5, ec='k',label='Gleason 4')
    plt.bar(df_all_sorted['slide_ID'], df_all_sorted['G5_area_in_mm'], color='red', width=bar_width,bottom=df_all_sorted['G4_area_in_mm']+df_all_sorted['G3_area_in_mm']+df_all_sorted['Normal_area_in_mm']+ df_all_sorted['Stroma_area_in_mm'], lw=0.5, ec='k',label='Gleason 5')

    plt.legend(loc='upper center', bbox_to_anchor=(0.5, 0.95), ncol=5,frameon=False)

    axes.set_title(title_string,wrap=True)
    axes.yaxis.grid(True)
    # axes.xaxis.grid(True)
    axes.set_xlabel(xlabel)
    axes.set_ylabel(ylabel)

    # y_max = max(df_all['total_tissue_area_in_mm'])
    # y_min = 0.8*min(df_all['total_tissue_area_in_mm'])
    axes.set_ylim([0, 110])
    plt.xlim([-1, 155])
    plt.xticks(rotation=90)
    plt.savefig(out_plot_all,dpi=300)


    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()


    fig, axes = plt.subplots(figsize=(20,10),constrained_layout=True)

    # sns.set_palette(sns.color_palette(colors))    
    sns.set_palette(sns.color_palette("colorblind"))


    # print("total all top 5 rows\n",total.head())
    # print("total all bottom 5 rows\n",total.tail())
    print("total all shape\n",total.shape)

    bar_width = 0.75


    plt.bar(df_all_sorted_G5['slide_ID'], df_all_sorted_G5['Stroma_area_in_mm'], color='black',width=bar_width,lw=0.5, ec='k',label='Stroma')
    plt.bar(df_all_sorted_G5['slide_ID'], df_all_sorted_G5['Normal_area_in_mm'], color='blue', width=bar_width,bottom=df_all_sorted_G5['Stroma_area_in_mm'], lw=0.5, ec='k',label='Normal')
    plt.bar(df_all_sorted_G5['slide_ID'], df_all_sorted_G5['G3_area_in_mm'], color='yellow', width=bar_width,bottom=df_all_sorted_G5['Normal_area_in_mm']+df_all_sorted_G5['Stroma_area_in_mm'], lw=0.5, ec='k',label='Gleason 3')
    plt.bar(df_all_sorted_G5['slide_ID'], df_all_sorted_G5['G4_area_in_mm'], color='orange', width=bar_width,bottom=df_all_sorted_G5['G3_area_in_mm']+df_all_sorted_G5['Normal_area_in_mm']+df_all_sorted_G5['Stroma_area_in_mm'], lw=0.5, ec='k',label='Gleason 4')
    plt.bar(df_all_sorted_G5['slide_ID'], df_all_sorted_G5['G5_area_in_mm'], color='red', width=bar_width,bottom=df_all_sorted_G5['G4_area_in_mm']+df_all_sorted_G5['G3_area_in_mm']+df_all_sorted_G5['Normal_area_in_mm']+ df_all_sorted_G5['Stroma_area_in_mm'], lw=0.5, ec='k',label='Gleason 5')

    plt.legend(loc='upper center', bbox_to_anchor=(0.5, 0.95), ncol=5,frameon=False)

    axes.set_title(title_string,wrap=True)
    axes.yaxis.grid(True)
    # axes.xaxis.grid(True)
    axes.set_xlabel(xlabel)
    axes.set_ylabel(ylabel)

    # y_max = max(df_all['total_tissue_area_in_mm'])
    # y_min = 0.8*min(df_all['total_tissue_area_in_mm'])
    axes.set_ylim([0, 110])
    plt.xlim([-1, 155])
    plt.xticks(rotation=90)
    plt.savefig(out_plot_all.replace('.png','_G5.png'),dpi=300)


    return



def plot_HE_areas_pointplot(df_all,xlabel,ylabel,title_string,out_plot_all):

    print(df_all.head())
    print(df_all.tail())

    fontsize = 10

    # colors = ["green", "yellow","red","cyan"]
    fig, axes = plt.subplots(figsize=(20,10),constrained_layout=True)

    # sns.set_palette(sns.color_palette(colors))    
    sns.set_palette(sns.color_palette("colorblind"))

    plot_sns= sns.pointplot(x="slide_ID", y="total_tissue_area_in_mm", hue='Prediction', hue_order=['HE_Stroma','HE_Normal','HE_G3','HE_G4','HE_G5'], linestyles = ['-','-','-','-','-'], markers=['o','^','*','o','x'], data=df_all,ax=axes)

    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title(title_string,wrap=True)
    axes.yaxis.grid(True)
    axes.xaxis.grid(True)
    axes.set_xlabel(xlabel)
    axes.set_ylabel(ylabel)

    y_max = max(df_all['total_tissue_area_in_mm'])
    y_min = 0.8*min(df_all['total_tissue_area_in_mm'])
    axes.set_ylim([y_min, y_max*1.05])
    # plt.xlim([0, 255])

    plt.savefig(out_plot_all,dpi=300)

    return

def plot_thresholds_PDL1(df_all,xlabel,ylabel,title_string,out_plot_all):


    df_all = df_all.sort_values(by='panCK_Threshold')
    df_all.insert(0, 'x', range(1, 1 + len(df_all)))

    print(df_all.head())
    print(df_all.tail())




    result_melted = df_all.melt(id_vars=['slide_ID','x'], value_vars=['CD8_Threshold','CD68_Threshold','PDL1_Threshold','panCK_Threshold'],  var_name='Threshold', value_name='vals')
    print(result_melted.head())
    print(result_melted.tail())

    fontsize = 10

    # colors = ["green", "yellow","red","cyan"]
    fig, axes = plt.subplots(figsize=(20,10),constrained_layout=True)
    # sns.set_palette(sns.color_palette(colors))    
    sns.set_palette(sns.color_palette("colorblind"))

    plot_sns= sns.pointplot(x="x", y="vals", hue='Threshold', hue_order=['CD8_Threshold','CD68_Threshold','PDL1_Threshold','panCK_Threshold'], linestyles = ['-','-','-','-'], markers=['o','^','*','o'], data=result_melted,ax=axes)

    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title(title_string,wrap=True)
    axes.yaxis.grid(True)
    axes.xaxis.grid(True)
    axes.set_xlabel(xlabel)
    axes.set_ylabel(ylabel)

    y_max = max(result_melted['vals'])
    y_min = 0.8*min(result_melted['vals'])
    axes.set_ylim([y_min, y_max*1.05])
    # plt.xlim([0, 255])

    plt.savefig(out_plot_all,dpi=300)

    return


def plot_thresholds_PD1(df_all,xlabel,ylabel,title_string,out_plot_all):


    df_all = df_all.sort_values(by='panCK_Threshold')
    df_all.insert(0, 'x', range(1, 1 + len(df_all)))

    print(df_all.head())
    print(df_all.tail())




    result_melted = df_all.melt(id_vars=['slide_ID','x'], value_vars=['CD45RO_Threshold','PD1_Threshold','CD3_Threshold','panCK_Threshold'],  var_name='Threshold', value_name='vals')
    print(result_melted.head())
    print(result_melted.tail())

    fontsize = 10

    # colors = ["green", "yellow","red","cyan"]
    fig, axes = plt.subplots(figsize=(20,10),constrained_layout=True)
    # sns.set_palette(sns.color_palette(colors))    
    sns.set_palette(sns.color_palette("colorblind"))

    plot_sns= sns.pointplot(x="x", y="vals", hue='Threshold', hue_order=['CD45RO_Threshold','PD1_Threshold','CD3_Threshold','panCK_Threshold'], linestyles = ['-','-','-','-'], markers=['o','^','*','o'], data=result_melted,ax=axes)

    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title(title_string,wrap=True)
    axes.yaxis.grid(True)
    axes.xaxis.grid(True)
    axes.set_xlabel(xlabel)
    axes.set_ylabel(ylabel)

    y_max = max(result_melted['vals'])
    y_min = 0.8*min(result_melted['vals'])
    axes.set_ylim([y_min, y_max*1.05])
    # plt.xlim([0, 255])
    plt.savefig(out_plot_all,dpi=300)

    return


def plot_thresholds_Tact(df_all,xlabel,ylabel,title_string,out_plot_all):


    df_all = df_all.sort_values(by='panCK_Threshold')
    df_all.insert(0, 'x', range(1, 1 + len(df_all)))

    print(df_all.head())
    print(df_all.tail())




    result_melted = df_all.melt(id_vars=['slide_ID','x'], value_vars=['Ki67_Threshold','GranzymeB_Threshold','CD3_Threshold','panCK_Threshold'],  var_name='Threshold', value_name='vals')
    print(result_melted.head())
    print(result_melted.tail())

    fontsize = 10

    # colors = ["green", "yellow","red","cyan"]
    fig, axes = plt.subplots(figsize=(20,10),constrained_layout=True)
    # sns.set_palette(sns.color_palette(colors))    
    sns.set_palette(sns.color_palette("colorblind"))

    plot_sns= sns.pointplot(x="x", y="vals", hue='Threshold', hue_order=['Ki67_Threshold','GranzymeB_Threshold','CD3_Threshold','panCK_Threshold'], linestyles = ['-','-','-','-'], markers=['o','^','*','o'], data=result_melted,ax=axes)

    plot_sns.xaxis.set_major_locator(ticker.MultipleLocator(10))
    plot_sns.xaxis.set_major_formatter(ticker.ScalarFormatter())


    axes.set_title(title_string,wrap=True)
    axes.yaxis.grid(True)
    axes.xaxis.grid(True)
    axes.set_xlabel(xlabel)
    axes.set_ylabel(ylabel)

    y_max = max(result_melted['vals'])
    y_min = 0.8*min(result_melted['vals'])
    axes.set_ylim([y_min, y_max*1.05])
    # plt.xlim([0, 255])
    plt.savefig(out_plot_all,dpi=300)

    return




def consolidate_plot_HE_areas(in_csv_1,in_csv_2,in_csv_3,in_csv_4,in_csv_5,in_csv_6,out_csv_all):


    df_1 = pd.read_csv(in_csv_1)
    df_2 = pd.read_csv(in_csv_2)
    df_3 = pd.read_csv(in_csv_3)
    df_4 = pd.read_csv(in_csv_4)
    df_5 = pd.read_csv(in_csv_5)
    df_6 = pd.read_csv(in_csv_6)


    df_all =  df_1.append(df_2,ignore_index=True)
    df_all =  df_all.append(df_3,ignore_index=True)
    df_all =  df_all.append(df_4,ignore_index=True)
    df_all =  df_all.append(df_5,ignore_index=True)
    df_all =  df_all.append(df_6,ignore_index=True)


    df_all = df_all.sort_values(by='slide_ID')
    
    print("df_all all top 5 rows\n",df_all.head())
    print("df_all all bottom 5 rows\n",df_all.tail())
    print("df_all all shape\n",df_all.shape)
    df_all.to_csv(out_csv_all,index=False)



    #split according to kits
    df_PDL1 = df_all.loc[df_all['Kit'] == 'pd-l1']
    df_PD1 = df_all.loc[df_all['Kit'] == 'pd-1']
    df_Tact = df_all.loc[df_all['Kit'] == 't-act']


    df_PDL1.to_csv(out_csv_all.replace('.csv','_S2_PDL1.csv'),index=False)
    df_PD1.to_csv(out_csv_all.replace('.csv','_S3_PD1.csv'),index=False)
    df_Tact.to_csv(out_csv_all.replace('.csv','_S4_Tact.csv'),index=False)

    out_plot_PDL1 = '../plots/consolidated/HE_area_metrics/HE_areas_S2_PDL1.png'
    plot_HE_areas_pointplot(df_PDL1,'Images','Tissue Area in $mm^2$','Tissue Area in $mm^2$: PD-L1 Kit',out_plot_PDL1)

    out_plot_PD1 = '../plots/consolidated/HE_area_metrics/HE_areas_S3_PD1.png'
    plot_HE_areas_pointplot(df_PD1,'Images','Tissue Area in $mm^2$','Tissue Area in $mm^2$: PD-1 Kit',out_plot_PD1)


    out_plot_Tact = '../plots/consolidated/HE_area_metrics/HE_areas_S4_Tact.png'
    plot_HE_areas_pointplot(df_Tact,'Images','Tissue Area in $mm^2$','Tissue Area in $mm^2$: T-act Kit',out_plot_Tact)



    out_plot_PDL1 = '../plots/consolidated/HE_area_metrics/Histogram_HE_areas_S2_PDL1.png'
    plot_HE_areas_histogram(df_PDL1,'Images','Tissue Area percentage','Tissue Area percentage: PD-L1 Kit',out_plot_PDL1)

    out_plot_PD1 = '../plots/consolidated/HE_area_metrics/Histogram_HE_areas_S3_PD1.png'
    plot_HE_areas_histogram(df_PD1,'Images','Tissue Area percentage','Tissue Area percentage: PD-1 Kit',out_plot_PD1)


    out_plot_Tact = '../plots/consolidated/HE_area_metrics/Histogram_HE_areas_S4_Tact.png'
    plot_HE_areas_histogram(df_Tact,'Images','Tissue Area percentage','Tissue Area percentage: T-act Kit',out_plot_Tact)




    return



def consolidate_plot_thresholds(in_csv_1,in_csv_2,out_csv_all):

    df_1 = pd.read_csv(in_csv_1)
    df_2 = pd.read_csv(in_csv_2)


    df_all =  df_1.append(df_2,ignore_index=True)


    
    print("df_all all top 5 rows\n",df_all.head())
    print("df_all all bottom 5 rows\n",df_all.tail())
    print("df_all all shape\n",df_all.shape)
    df_all.to_csv(out_csv_all,index=False)

    #split according to kits
    df_PDL1 = df_all.loc[df_all['Kit'] == 'pd-l1']
    df_PD1 = df_all.loc[df_all['Kit'] == 'pd-1']
    df_Tact = df_all.loc[df_all['Kit'] == 't-act']


    df_PDL1.rename({'Channel_2_Threshold':'CD8_Threshold'}, axis=1, inplace=True)
    df_PDL1.rename({'Channel_3_Threshold':'CD68_Threshold'}, axis=1, inplace=True)
    df_PDL1.rename({'Channel_4_Threshold':'PDL1_Threshold'}, axis=1, inplace=True)
    df_PDL1.rename({'Channel_5_Threshold':'panCK_Threshold'}, axis=1, inplace=True)

    df_PD1.rename({'Channel_2_Threshold':'CD45RO_Threshold'}, axis=1, inplace=True)
    df_PD1.rename({'Channel_3_Threshold':'PD1_Threshold'}, axis=1, inplace=True)
    df_PD1.rename({'Channel_4_Threshold':'CD3_Threshold'}, axis=1, inplace=True)
    df_PD1.rename({'Channel_5_Threshold':'panCK_Threshold'}, axis=1, inplace=True)


    df_Tact.rename({'Channel_2_Threshold':'Ki67_Threshold'}, axis=1, inplace=True)
    df_Tact.rename({'Channel_3_Threshold':'GranzymeB_Threshold'}, axis=1, inplace=True)
    df_Tact.rename({'Channel_4_Threshold':'CD3_Threshold'}, axis=1, inplace=True)
    df_Tact.rename({'Channel_5_Threshold':'panCK_Threshold'}, axis=1, inplace=True)



    print("df_PDL1 all top 5 rows\n",df_PDL1.head())
    print("df_PDL1 all bottom 5 rows\n",df_PDL1.tail())
    print("df_PDL1 all shape\n",df_PDL1.shape)


    print("df_PD1 all top 5 rows\n",df_PD1.head())
    print("df_PD1 all bottom 5 rows\n",df_PD1.tail())
    print("df_PD1 all shape\n",df_PD1.shape)


    print("df_Tact all top 5 rows\n",df_Tact.head())
    print("df_Tact all bottom 5 rows\n",df_Tact.tail())
    print("df_Tact all shape\n",df_Tact.shape)



    df_PDL1.to_csv(out_csv_all.replace('_all.csv','_S2_PDL1.csv'),index=False)
    df_PD1.to_csv(out_csv_all.replace('_all.csv','_S3_PD1.csv'),index=False)
    df_Tact.to_csv(out_csv_all.replace('_all.csv','_S4_Tact.csv'),index=False)



    out_plot_PDL1 = '../plots/consolidated/threshold_metrics/Tophat_rosin_non_zero_Threshold_S2_PDL1.png'
    plot_thresholds_PDL1(df_PDL1,'Images','Channel Threshold','Channel Threshold by TopHat Rosin Non Zero: PD-L1 Kit',out_plot_PDL1)



    out_plot_PD1 = '../plots/consolidated/threshold_metrics/Tophat_rosin_non_zero_Threshold_S3_PD1.png'
    plot_thresholds_PD1(df_PD1,'Images','Channel Threshold','Channel Threshold by TopHat Rosin Non Zero: PD-1 Kit',out_plot_PD1)


    out_plot_Tact = '../plots/consolidated/threshold_metrics/Tophat_rosin_non_zero_Threshold_S4_Tact.png'
    plot_thresholds_Tact(df_Tact,'Images','Channel Threshold','Channel Threshold by TopHat Rosin Non Zero: T-act Kit',out_plot_Tact)



    return

def consolidate_plot_registration_metrics(in_csv_1,in_csv_2,in_csv_3,out_csv_all):

    df_1 = pd.read_csv(in_csv_1)
    df_2 = pd.read_csv(in_csv_2)
    df_3 = pd.read_csv(in_csv_3)


    df_all =  df_1.append(df_2,ignore_index=True)
    df_all =  df_all.append(df_3,ignore_index=True)

    
    print("df_all all top 5 rows\n",df_all.head())
    print("df_all all bottom 5 rows\n",df_all.tail())
    print("df_all all shape\n",df_all.shape)


    df_all['diff_MI_PDL1'] = df_all['final_MI_PDL1'] - df_all['initial_MI_PDL1']
    df_all['diff_MI_PD1'] = df_all['final_MI_PD1'] - df_all['initial_MI_PD1']
    df_all['diff_MI_Tact'] = df_all['final_MI_Tact'] - df_all['initial_MI_Tact']

    df_all['diff_MSE_PDL1'] = df_all['final_MSE_PDL1'] - df_all['initial_MSE_PDL1']
    df_all['diff_MSE_PD1'] = df_all['final_MSE_PD1'] - df_all['initial_MSE_PD1']
    df_all['diff_MSE_Tact'] = df_all['final_MSE_Tact'] - df_all['initial_MSE_Tact']


    df_all_diff = df_all.sort_values(by='diff_MI_PDL1')
    df_all_diff.insert(0, 'x_MI', range(1, 1 + len(df_all_diff)))


    print("df_all_diff all top 5 rows\n",df_all_diff.head())
    print("df_all_diff all bottom 5 rows\n",df_all_diff.tail())
    print("df_all_diff all shape\n",df_all_diff.shape)
    df_all_diff.to_csv(out_csv_all,index=False)



    df_all_PDL1 = df_all.sort_values(by='final_MI_PDL1')
    df_all_PDL1.insert(0, 'x_MI', range(1, 1 + len(df_all_PDL1)))


    df_all_PD1 = df_all.sort_values(by='final_MI_PD1')
    df_all_PD1.insert(0, 'x_MI', range(1, 1 + len(df_all_PD1)))


    df_all_Tact = df_all.sort_values(by='final_MI_Tact')
    df_all_Tact.insert(0, 'x_MI', range(1, 1 + len(df_all_Tact)))

    # print(result.head())
    # convert to long (tidy) form
    result_melted_diff = df_all_diff.melt(id_vars=['slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_diff.head())

    

    result_melted_PDL1 = df_all_PDL1.melt(id_vars=['slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PDL1.head())


    result_melted_PD1 = df_all_PD1.melt(id_vars=['slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PD1.head())



    result_melted_Tact = df_all_Tact.melt(id_vars=['slide_ID','x_MI'], value_vars=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact','initial_MI_PDL1','initial_MI_PD1','initial_MI_Tact', 'final_MI_PDL1','final_MI_PD1','final_MI_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_Tact.head())


    out_plot_all = '../plots/consolidated/registration_metrics/Registration_MI_all.png'

    fontsize = 10
    colors = ["blue", "black","red"]

    # fig, axes = plt.subplots()


    
    fig, axes = plt.subplots(4,1,figsize=(20,20),constrained_layout=True)
    # fig, axes = plt.subplots(2,2,figsize=(25,10),constrained_layout=True)
    # sns.set_palette(sns.color_palette(colors))
    sns.set_palette(sns.color_palette("colorblind"))

    #plt1


    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['diff_MI_PDL1','diff_MI_PD1','diff_MI_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'], data=result_melted_diff,ax=axes[0])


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


    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['initial_MI_PDL1','final_MI_PDL1','diff_MI_PDL1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PDL1,ax=axes[1])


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


    # plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['diff_MI_PD1'], linestyles = ['-'], markers=['^'], data=result_melted_diff,ax=axes[1])


    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['initial_MI_PD1','final_MI_PD1','diff_MI_PD1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PD1,ax=axes[2])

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


    # plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['diff_MI_Tact'], linestyles = ['-'], markers=['*'], data=result_melted_diff,ax=axes[3])
    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['initial_MI_Tact','final_MI_Tact','diff_MI_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_Tact,ax=axes[3])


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
    df_all_diff.to_csv(out_csv_all,index=False)



    df_all_PDL1 = df_all.sort_values(by='final_MSE_PDL1')
    df_all_PDL1.insert(0, 'x_MSE', range(1, 1 + len(df_all_PDL1)))


    df_all_PD1 = df_all.sort_values(by='final_MSE_PD1')
    df_all_PD1.insert(0, 'x_MSE', range(1, 1 + len(df_all_PD1)))


    df_all_Tact = df_all.sort_values(by='final_MSE_Tact')
    df_all_Tact.insert(0, 'x_MSE', range(1, 1 + len(df_all_Tact)))

    # print(result.head())
    # convert to long (tidy) form
    result_melted_diff = df_all_diff.melt(id_vars=['slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_diff.head())

    

    result_melted_PDL1 = df_all_PDL1.melt(id_vars=['slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PDL1.head())


    result_melted_PD1 = df_all_PD1.melt(id_vars=['slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_PD1.head())



    result_melted_Tact = df_all_Tact.melt(id_vars=['slide_ID','x_MSE'], value_vars=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact','initial_MSE_PDL1','initial_MSE_PD1','initial_MSE_Tact', 'final_MSE_PDL1','final_MSE_PD1','final_MSE_Tact'],  var_name='MI', value_name='vals')
    print(result_melted_Tact.head())



    out_plot_all = '../plots/consolidated/registration_metrics/Registration_MSE_all.png'

    fig, axes = plt.subplots(4,1,figsize=(20,20),constrained_layout=True)
    # fig, axes = plt.subplots(2,2,figsize=(25,10),constrained_layout=True)
    # sns.set_palette(sns.color_palette(colors))
    sns.set_palette(sns.color_palette("colorblind"))

    #plt1


    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['diff_MSE_PDL1','diff_MSE_PD1','diff_MSE_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'], data=result_melted_diff,ax=axes[0])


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


    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['initial_MSE_PDL1','final_MSE_PDL1','diff_MSE_PDL1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PDL1,ax=axes[1])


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


    # plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['diff_MSE_PD1'], linestyles = ['-'], markers=['^'], data=result_melted_diff,ax=axes[1])


    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['initial_MSE_PD1','final_MSE_PD1','diff_MSE_PD1'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_PD1,ax=axes[2])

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


    # plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['diff_MSE_Tact'], linestyles = ['-'], markers=['*'], data=result_melted_diff,ax=axes[3])
    plot_sns= sns.pointplot(x="slide_ID", y="vals", hue='MI', hue_order=['initial_MSE_Tact','final_MSE_Tact','diff_MSE_Tact'], linestyles = ['-','-','-'], markers=['o','^','*'],data=result_melted_Tact,ax=axes[3])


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




    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    plt.figure().clear()
    plt.close()
    plt.cla()
    plt.clf()

    return
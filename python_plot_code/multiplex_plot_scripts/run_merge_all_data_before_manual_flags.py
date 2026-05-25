from inspect import currentframe, getframeinfo
import os
import pandas as pd

 # from data_consolidation_plot_utils import plot_all_data
import numpy as np
import time
import datetime

if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()



    in_csv_1  ='../data/consolidated/TopHat_rosin_non_zero/Inclusive_phenotypes_area_Registration_metrics_all.csv'
    in_csv_2  ='../data/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'
    out_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_data_before_flag.csv'


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_1 = pd.read_csv(in_csv_1)
    df_2 = pd.read_csv(in_csv_2)



    print("df_1 all top 5 rows\n",df_1.head())
    print("df_1 all bottom 5 rows\n",df_1.tail())
    print("df_1 all shape\n",df_1.shape)

    print("df_2 all top 5 rows\n",df_2.head())
    print("df_2 all bottom 5 rows\n",df_2.tail())
    print("df_2 all shape\n",df_2.shape)

    df_merged = pd.merge(df_1,df_2,how='outer') #Joins based on intersecting columns

    df_merged.rename({'Slide_ID':'slide_ID'}, axis=1, inplace=True)
    df_merged = df_merged.sort_values(by=['slide_ID','Tissue_Type'])

    print("df_merged all top 5 rows\n",df_merged.head())
    print("df_merged all bottom 5 rows\n",df_merged.tail())
    print("df_merged all shape\n",df_merged.shape)
    df_merged.to_csv(out_csv_all,index=False)





    in_csv_1  ='../data/consolidated/TopHat_rosin_non_zero/Inclusive_phenotypes_area_Registration_metrics_20220706.csv'
    in_csv_2  ='../data/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'

    in_csv_3  ='../data/consolidated/TopHat_rosin_non_zero/Thresholds_4_rosin_non_zero_prediction_qupath_feature_adaptive_S2_PDL1.csv'
    in_csv_4  ='../data/consolidated/TopHat_rosin_non_zero/Thresholds_4_rosin_non_zero_prediction_qupath_feature_adaptive_S3_PD1.csv'
    in_csv_5  ='../data/consolidated/TopHat_rosin_non_zero/Thresholds_4_rosin_non_zero_prediction_qupath_feature_adaptive_S4_Tact.csv'

    out_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_data_before_flag_20220706.csv'


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_1 = pd.read_csv(in_csv_1)
    df_2 = pd.read_csv(in_csv_2)
    df_3 = pd.read_csv(in_csv_3)
    df_4 = pd.read_csv(in_csv_4)
    df_5 = pd.read_csv(in_csv_5)


    
    # df_3['Slide_ID'] = df_3.slide_ID.str.extract(pat = '(*_S.)',expand = True)
    # df_4['Slide_ID'] = df_4.slide_ID.str.extract(pat = '(*_S.)',expand = True)
    # df_5['Slide_ID'] = df_5.slide_ID.str.extract(pat = '(*_S.)',expand = True)

    print("df_1 all top 5 rows\n",df_1.head())
    print("df_1 all bottom 5 rows\n",df_1.tail())
    print("df_1 all shape\n",df_1.shape)

    print("df_2 all top 5 rows\n",df_2.head())
    print("df_2 all bottom 5 rows\n",df_2.tail())
    print("df_2 all shape\n",df_2.shape)

    print("df_3 all top 5 rows\n",df_3.head())
    print("df_3 all bottom 5 rows\n",df_3.tail())
    print("df_3 all shape\n",df_3.shape)


    print("df_4 all top 5 rows\n",df_4.head())
    print("df_4 all bottom 5 rows\n",df_4.tail())
    print("df_4 all shape\n",df_4.shape)


    print("df_5 all top 5 rows\n",df_5.head())
    print("df_5 all bottom 5 rows\n",df_5.tail())
    print("df_5 all shape\n",df_5.shape)



    df_merged = pd.merge(df_1,df_3,how='outer') #Joins based on intersecting columns
    df_merged = pd.merge(df_merged,df_4,how='outer') #Joins based on intersecting columns
    df_merged = pd.merge(df_merged,df_5,how='outer') #Joins based on intersecting columns
    df_merged = pd.merge(df_merged,df_2,how='outer') #Joins based on intersecting columns

    df_merged.rename({'Slide_ID':'slide_ID'}, axis=1, inplace=True)
    df_merged = df_merged.sort_values(by=['slide_ID','Tissue_Type'])

    print("df_merged all top 5 rows\n",df_merged.head())
    print("df_merged all bottom 5 rows\n",df_merged.tail())
    print("df_merged all shape\n",df_merged.shape)
    df_merged.to_csv(out_csv_all,index=False)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   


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


    in_csv_1  ='../data/consolidated/TopHat_rosin_non_zero/All_kits_inclusive_phenotypes_all.csv'
    in_csv_2  ='../data/consolidated/TopHat_rosin_non_zero/Registration_metrics_all.csv'
    out_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/Inclusive_phenotypes_area_Registration_metrics_all.csv'


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_1 = pd.read_csv(in_csv_1)
    df_2 = pd.read_csv(in_csv_2)


    df_merged = pd.merge(df_1,df_2,how='outer') #Joins based on intersecting columns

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


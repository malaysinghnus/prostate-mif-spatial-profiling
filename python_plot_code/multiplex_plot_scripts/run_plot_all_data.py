from inspect import currentframe, getframeinfo
import os
import pandas as pd

from data_consolidation_plot_utils import plot_all_data
import numpy as np
import time
import datetime



if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()


    #20220601
    # in_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'
    # batch_id =1

    #20220707 after cleaning the outliers and adding more information. 
    # in_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_data_20220707_all_cleaned.csv'
    # batch_id =1

    # 20240609 with biopsy dataset
    in_csv_all  ='/18tb/mux/biopsy_results_20240320/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'
    batch_id =4

    plot_all_data(in_csv_all,batch_id)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   

    #20221107
    #check "run_plot_correlation_clusters_cleaned.py" for correlation plot for cleaned data

 
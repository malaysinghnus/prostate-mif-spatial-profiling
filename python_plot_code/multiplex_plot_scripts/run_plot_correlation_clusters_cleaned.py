from inspect import currentframe, getframeinfo
import os
import pandas as pd

from data_consolidation_plot_utils import plot_all_correlation_maps
import numpy as np
import time
import datetime



if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()


    #20220707 after cleaning the outliers and adding more information. 
    # in_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_data_20220707_all_cleaned.csv'

    #20240612: define new path
    in_csv_all  ='/18tb/mux/biopsy_results_20240320/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'


    #20221107
    #check "run_plot_all_data.py" for all box/violin plots for cleaned data

    #20221208 
    #For all correaltion maps -> It takes some time to run...  ~12 hrs
    #20240611: define batch id
    batch_id = 4
    plot_all_correlation_maps(in_csv_all,batch_id) 



    #20230319
    #We want to do a box plot across the radius to see the trends.


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   

 
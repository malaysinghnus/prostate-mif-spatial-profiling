from inspect import currentframe, getframeinfo
import os
import pandas as pd

 # from data_consolidation_plot_utils import plot_all_data
import numpy as np
import time
import datetime

from quality_check_utils import consolidate_plot_registration_metrics,consolidate_plot_thresholds,consolidate_plot_HE_areas



if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()


    in_csv_1  ='../data/consolidated/TopHat_rosin_non_zero/Registration_metrics_4_batch_1.csv'
    in_csv_2  ='../data/consolidated/TopHat_rosin_non_zero/Registration_metrics_4_batch_2.csv'
    in_csv_3  ='../data/consolidated/TopHat_rosin_non_zero/Registration_metrics_4_batch_3.csv'

    out_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/Registration_metrics_4_all_batches.csv'

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)



    consolidate_plot_registration_metrics(in_csv_1,in_csv_2,in_csv_3,out_csv_all)



    in_csv_1  ='../data/consolidated/TopHat_rosin_non_zero/Thresholds_4_batch_1_rosin_non_zero_prediction_qupath_feature_adaptive_all.csv'
    in_csv_3  ='../data/consolidated/TopHat_rosin_non_zero/Thresholds_4_batch_3_rosin_non_zero_prediction_qupath_feature_adaptive_all.csv'
    out_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/Thresholds_4_rosin_non_zero_prediction_qupath_feature_adaptive_all.csv'


    consolidate_plot_thresholds(in_csv_1,in_csv_3,out_csv_all)


    in_csv_1 = '../data/consolidated/TopHat_rosin_non_zero/Time_elapsed_4_batch_1_manual_mean_prediction_qupath_feature_adaptive_PD1.csv'
    in_csv_2 = '../data/consolidated/TopHat_rosin_non_zero/Time_elapsed_4_batch_1_manual_mean_prediction_qupath_feature_adaptive_PDL1.csv'
    in_csv_3 = '../data/consolidated/TopHat_rosin_non_zero/Time_elapsed_4_batch_1_manual_mean_prediction_qupath_feature_adaptive_Tact.csv'
    in_csv_4 = '../data/consolidated/TopHat_rosin_non_zero/Time_elapsed_4_batch_3_manual_mean_prediction_qupath_feature_adaptive_PD1.csv'
    in_csv_5 = '../data/consolidated/TopHat_rosin_non_zero/Time_elapsed_4_batch_3_manual_mean_prediction_qupath_feature_adaptive_PDL1.csv'
    in_csv_6 = '../data/consolidated/TopHat_rosin_non_zero/Time_elapsed_4_batch_3_manual_mean_prediction_qupath_feature_adaptive_Tact.csv'

    out_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/HE_area_all_batches.csv'

    consolidate_plot_HE_areas(in_csv_1,in_csv_2,in_csv_3,in_csv_4,in_csv_5,in_csv_6,out_csv_all)




    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   


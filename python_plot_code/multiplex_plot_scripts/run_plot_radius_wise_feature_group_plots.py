from inspect import currentframe, getframeinfo
import os
import pandas as pd
import sys
import numpy as np
import time
import datetime


from data_consolidation_plot_utils import plot_radius_wise_feature_group_plots

import argparse

if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()


    parser = argparse.ArgumentParser(description=' To run different feature sets')

    parser.add_argument('--feature_type', default='density', help='Feature Type', dest='feature_type')


    FLAGS = parser.parse_args()
    FLAGS_dict = vars(FLAGS)

    print('# Run parameters:')
    for key in FLAGS_dict.keys():
        print('# {} = {}'.format(key, FLAGS_dict[key]))


    #20220707 after cleaning the outliers and adding more information. 
    in_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_data_20220707_all_cleaned.csv'

    #20221107
    #check "run_plot_all_data.py" for all box/violin plots for cleaned data

    #20221208 
    #Check "run_plot_correlation_clusters_cleaned.py" for correlation triangle and square heatmaps

    #20230319 and 26 March with updated and cleaned plots
    #We want to do a box plot across the radius to see the trends. 
    plot_radius_wise_feature_group_plots(in_csv_all,FLAGS.feature_type) 




    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   

 
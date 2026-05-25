from inspect import currentframe, getframeinfo
import os
import pandas as pd

from data_consolidation_utils import consolidate_phenotypes, consolidate_phenotypes_batch_4

import numpy as np
import time
import datetime



if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()


    # out_csv_prediction  ='../data/consolidated/TopHat_rosin_non_zero/prediction/All_kits_phenotype_table_prediction.csv'
    # out_csv_WSI  ='../data/consolidated/TopHat_rosin_non_zero/WSI/All_kits_phenotype_table_WSI.csv'
    # out_csv_all  ='../data/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'

    # consolidate_phenotypes(out_csv_prediction,out_csv_WSI,out_csv_all) 


    #These are all 
    out_csv_prediction  ='/18tb/mux/biopsy_results_20240320/consolidated/TopHat_rosin_non_zero/prediction/All_kits_phenotype_table_prediction.csv'
    out_csv_WSI  ='/18tb/mux/biopsy_results_20240320/consolidated/TopHat_rosin_non_zero/WSI/All_kits_phenotype_table_WSI.csv'
    out_csv_all  ='/18tb/mux/biopsy_results_20240320/consolidated/TopHat_rosin_non_zero/All_kits_phenotype_table.csv'

    consolidate_phenotypes_batch_4(out_csv_prediction,out_csv_WSI,out_csv_all) 



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting consolidation')   
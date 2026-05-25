from inspect import currentframe, getframeinfo
import os
import pandas as pd

from plot_utils_correlation import run_default_plots,run_radius_200_plots, run_radius_400_plots,run_radius_1200_plots,run_radius_1600_plots

import numpy as np
import time
import datetime



if __name__ == '__main__':

    # sns.set_theme()

    start_time = time.time()

    run_default_plots() #r=800

    # run_radius_200_plots() #r=200

    # run_radius_400_plots() #r=400

    # run_radius_1200_plots() #r=1200
    # run_radius_1600_plots() #r=1600

 

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    print("Time taken:" + str(datetime.timedelta(seconds=(time.time() - start_time))))
    print('\nExiting plots')   

 
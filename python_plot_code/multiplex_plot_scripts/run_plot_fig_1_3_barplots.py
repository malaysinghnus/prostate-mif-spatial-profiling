from inspect import currentframe, getframeinfo
import os

from plot_utils import plot_patient_profile, plot_method_ranking


if __name__ == '__main__':

    # sns.set_theme()


    plot_patient_profile()
    plot_method_ranking()


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    print('Exiting plots')
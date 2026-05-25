from inspect import currentframe, getframeinfo
import os



from plot_utils import plot_figS2


if __name__ == '__main__':

    # sns.set_theme()

    plot_figS2()
    

    

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    print('Exiting plots')


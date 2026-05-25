from inspect import currentframe, getframeinfo
import os


from plot_utils_barcharts import plot_fig5A,plot_fig5B
from plot_utils_barcharts import plot_fig5C,plot_fig5D
from plot_utils_barcharts import plot_fig5E,plot_fig5F
from plot_utils_barcharts import plot_fig5G,plot_fig5H


if __name__ == '__main__':

    # sns.set_theme()


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    plot_fig5A()
    plot_fig5B()

    plot_fig5C()    
    plot_fig5D()

    plot_fig5E()
    plot_fig5F()


    plot_fig5G()
    plot_fig5H()


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    print('Exiting plots')

    
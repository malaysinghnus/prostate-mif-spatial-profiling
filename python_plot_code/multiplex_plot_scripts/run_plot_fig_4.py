from inspect import currentframe, getframeinfo
import os

from plot_utils import  plot_fig4A,plot_fig4B1,plot_fig4B2,plot_fig4C1,plot_fig4C2,plot_fig4D1,plot_fig4D2


if __name__ == '__main__':

    # sns.set_theme()

    # p-value annotation legend:
    #   ns: p <= 1.00e+00
    #    *: 1.00e-02 < p <= 5.00e-02
    #   **: 1.00e-03 < p <= 1.00e-02
    #  ***: 1.00e-04 < p <= 1.00e-03
    # ****: p <= 1.00e-04


    plot_fig4A()
    
    plot_fig4B1()
    plot_fig4B2()

    plot_fig4C1()
    plot_fig4C2()

    plot_fig4D1()
    plot_fig4D2()


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    print('Exiting plots')
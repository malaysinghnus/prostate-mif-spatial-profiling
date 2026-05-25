
from inspect import currentframe, getframeinfo
import os

from plot_utils import plot_figS1A,plot_figS1B, plot_figS2A,plot_figS2B,plot_figS2C,plot_figS2D

from plot_utils import plot_figS3A,plot_figS3B,plot_figS3C,plot_figS3D,plot_figS4A,plot_figS4B,plot_figS4C,plot_figS4D

from plot_utils import plot_figS5, plot_figS5A, plot_figS5B



if __name__ == '__main__':

    # sns.set_theme()

    # plot_figS1A()
    # plot_figS1B()

    # plot_figS2A()
    # plot_figS2B()
    # plot_figS2C()
    # plot_figS2D()

    # plot_figS3A()
    # plot_figS3B()
    # plot_figS3C()        
    # plot_figS3D()

    # plot_figS4A()   
    # plot_figS4B()      
    # plot_figS4C()    
    # plot_figS4D()

    # plot_figS5()
    plot_figS5A()
    plot_figS5B()

    

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    print('Exiting plots')
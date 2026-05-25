from inspect import currentframe, getframeinfo
import os

# from plot_utils_correlation import plot_fig6_All_WSI,plot_fig6_6_3_plus_3_WSI, plot_fig6_6_3_plus_3_Stroma
# from plot_utils_correlation import plot_sns_fig6_All_WSI,plot_sns_fig6_6_3_plus_3_WSI, plot_sns_fig6_6_3_plus_3_Stroma
# from plot_utils_correlation import plot_biokit_fig6_All_WSI, plot_biokit_fig6_6_3_plus_3_WSI, plot_biokit_fig6_6_3_plus_3_Stroma

# from plot_utils_correlation import plot_fig6_7_3_plus_4_WSI,plot_fig6_7_4_plus_3_WSI,plot_fig6_9_4_plus_5_WSI
# from plot_utils_correlation import plot_sns_fig6_7_3_plus_4_WSI,plot_sns_fig6_7_4_plus_3_WSI,plot_sns_fig6_9_4_plus_5_WSI
# from plot_utils_correlation import plot_biokit_fig6_7_3_plus_4_WSI,plot_biokit_fig6_7_4_plus_3_WSI,plot_biokit_fig6_9_4_plus_5_WSI

from plot_utils_correlation import plot_sns_fig6_6_3_plus_3_WSI, plot_sns_fig6_7_3_plus_4_WSI, plot_sns_fig6_7_4_plus_3_WSI, plot_sns_fig6_9_4_plus_5_WSI, plot_sns_fig6_All_WSI, plot_sns_fig6_6_3_plus_3_Stroma, plot_sns_fig6_7_3_plus_4_Stroma, plot_sns_fig6_7_4_plus_3_Stroma, plot_sns_fig6_9_4_plus_5_Stroma, plot_sns_fig6_All_Stroma, plot_sns_fig6_6_3_plus_3_G3, plot_sns_fig6_7_3_plus_4_G3, plot_sns_fig6_7_4_plus_3_G3, plot_sns_fig6_9_4_plus_5_G3, plot_sns_fig6_All_G3, plot_sns_fig6_6_3_plus_3_G4, plot_sns_fig6_7_3_plus_4_G4, plot_sns_fig6_7_4_plus_3_G4, plot_sns_fig6_9_4_plus_5_G4, plot_sns_fig6_All_G4, plot_sns_fig6_6_3_plus_3_G5, plot_sns_fig6_7_3_plus_4_G5, plot_sns_fig6_7_4_plus_3_G5, plot_sns_fig6_9_4_plus_5_G5, plot_sns_fig6_All_G5, plot_sns_fig6_6_3_plus_3_Normal, plot_sns_fig6_7_3_plus_4_Normal, plot_sns_fig6_7_4_plus_3_Normal, plot_sns_fig6_9_4_plus_5_Normal, plot_sns_fig6_All_Normal
from plot_utils_correlation import plot_fig6_6_3_plus_3_WSI, plot_fig6_7_3_plus_4_WSI, plot_fig6_7_4_plus_3_WSI, plot_fig6_9_4_plus_5_WSI, plot_fig6_All_WSI, plot_fig6_6_3_plus_3_Stroma, plot_fig6_7_3_plus_4_Stroma, plot_fig6_7_4_plus_3_Stroma, plot_fig6_9_4_plus_5_Stroma, plot_fig6_All_Stroma, plot_fig6_6_3_plus_3_G3, plot_fig6_7_3_plus_4_G3, plot_fig6_7_4_plus_3_G3, plot_fig6_9_4_plus_5_G3, plot_fig6_All_G3, plot_fig6_6_3_plus_3_G4, plot_fig6_7_3_plus_4_G4, plot_fig6_7_4_plus_3_G4, plot_fig6_9_4_plus_5_G4, plot_fig6_All_G4, plot_fig6_6_3_plus_3_G5, plot_fig6_7_3_plus_4_G5, plot_fig6_7_4_plus_3_G5, plot_fig6_9_4_plus_5_G5, plot_fig6_All_G5, plot_fig6_6_3_plus_3_Normal, plot_fig6_7_3_plus_4_Normal, plot_fig6_7_4_plus_3_Normal, plot_fig6_9_4_plus_5_Normal, plot_fig6_All_Normal
from plot_utils_correlation import plot_biokit_fig6_6_3_plus_3_WSI, plot_biokit_fig6_7_3_plus_4_WSI, plot_biokit_fig6_7_4_plus_3_WSI, plot_biokit_fig6_9_4_plus_5_WSI, plot_biokit_fig6_All_WSI, plot_biokit_fig6_6_3_plus_3_Stroma, plot_biokit_fig6_7_3_plus_4_Stroma, plot_biokit_fig6_7_4_plus_3_Stroma, plot_biokit_fig6_9_4_plus_5_Stroma, plot_biokit_fig6_All_Stroma, plot_biokit_fig6_6_3_plus_3_G3, plot_biokit_fig6_7_3_plus_4_G3, plot_biokit_fig6_7_4_plus_3_G3, plot_biokit_fig6_9_4_plus_5_G3, plot_biokit_fig6_All_G3, plot_biokit_fig6_6_3_plus_3_G4, plot_biokit_fig6_7_3_plus_4_G4, plot_biokit_fig6_7_4_plus_3_G4, plot_biokit_fig6_9_4_plus_5_G4, plot_biokit_fig6_All_G4, plot_biokit_fig6_6_3_plus_3_G5, plot_biokit_fig6_7_3_plus_4_G5, plot_biokit_fig6_7_4_plus_3_G5, plot_biokit_fig6_9_4_plus_5_G5, plot_biokit_fig6_All_G5, plot_biokit_fig6_6_3_plus_3_Normal, plot_biokit_fig6_7_3_plus_4_Normal, plot_biokit_fig6_7_4_plus_3_Normal, plot_biokit_fig6_9_4_plus_5_Normal, plot_biokit_fig6_All_Normal


from plot_utils_correlation import generate_and_plot_R_matrix


if __name__ == '__main__':

    # sns.set_theme()


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    # #WSI 
    # plot_fig6_6_3_plus_3_WSI()
    # plot_fig6_7_3_plus_4_WSI()
    # plot_fig6_7_4_plus_3_WSI()
    # plot_fig6_9_4_plus_5_WSI()
    # plot_fig6_All_WSI()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    # plot_sns_fig6_6_3_plus_3_WSI()
    # plot_sns_fig6_7_3_plus_4_WSI()
    # plot_sns_fig6_7_4_plus_3_WSI()
    # plot_sns_fig6_9_4_plus_5_WSI()
    # plot_sns_fig6_All_WSI()

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    

    # plot_biokit_fig6_6_3_plus_3_WSI()
    # plot_biokit_fig6_7_3_plus_4_WSI()
    # plot_biokit_fig6_7_4_plus_3_WSI()
    # plot_biokit_fig6_9_4_plus_5_WSI()
    # plot_biokit_fig6_All_WSI()
    
    
    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    #Stroma 
    # plot_fig6_6_3_plus_3_Stroma()
    # plot_fig6_7_3_plus_4_Stroma()
    # plot_fig6_7_4_plus_3_Stroma()
    # plot_fig6_9_4_plus_5_Stroma()
    # plot_fig6_All_Stroma()    

    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    # plot_sns_fig6_6_3_plus_3_Stroma()
    plot_sns_fig6_7_3_plus_4_Stroma()
    plot_sns_fig6_7_4_plus_3_Stroma()
    # plot_sns_fig6_9_4_plus_5_Stroma()
    # plot_sns_fig6_All_Stroma()    

    frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    # plot_biokit_fig6_6_3_plus_3_Stroma()
    # plot_biokit_fig6_7_3_plus_4_Stroma()
    # plot_biokit_fig6_7_4_plus_3_Stroma()
    # plot_biokit_fig6_9_4_plus_5_Stroma()
    # plot_biokit_fig6_All_Stroma()    




    # #G3 
    # plot_fig6_6_3_plus_3_G3()
    # plot_fig6_7_3_plus_4_G3()
    # plot_fig6_7_4_plus_3_G3()
    # plot_fig6_9_4_plus_5_G3()
    # plot_fig6_All_G3()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    # plot_sns_fig6_6_3_plus_3_G3()
    plot_sns_fig6_7_3_plus_4_G3()
    plot_sns_fig6_7_4_plus_3_G3()
    # plot_sns_fig6_9_4_plus_5_G3()
    # plot_sns_fig6_All_G3()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    # plot_biokit_fig6_6_3_plus_3_G3()
    # plot_biokit_fig6_7_3_plus_4_G3()
    # plot_biokit_fig6_7_4_plus_3_G3()
    # plot_biokit_fig6_9_4_plus_5_G3()
    # plot_biokit_fig6_All_G3()    






    # #G4 
    # plot_fig6_6_3_plus_3_G4()
    # plot_fig6_7_3_plus_4_G4()
    # plot_fig6_7_4_plus_3_G4()
    # plot_fig6_9_4_plus_5_G4()
    # plot_fig6_All_G4()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    # plot_sns_fig6_6_3_plus_3_G4()
    # plot_sns_fig6_7_3_plus_4_G4()
    # plot_sns_fig6_7_4_plus_3_G4()
    # plot_sns_fig6_9_4_plus_5_G4()
    # plot_sns_fig6_All_G4()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    # plot_biokit_fig6_6_3_plus_3_G4()
    # plot_biokit_fig6_7_3_plus_4_G4()
    # plot_biokit_fig6_7_4_plus_3_G4()
    # plot_biokit_fig6_9_4_plus_5_G4()
    # plot_biokit_fig6_All_G4()    



    # #G5
    # plot_fig6_6_3_plus_3_G5()
    # plot_fig6_7_3_plus_4_G5()
    # plot_fig6_7_4_plus_3_G5()
    # plot_fig6_9_4_plus_5_G5()
    # plot_fig6_All_G5()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    # plot_sns_fig6_6_3_plus_3_G5()
    # plot_sns_fig6_7_3_plus_4_G5()
    # plot_sns_fig6_7_4_plus_3_G5()
    # plot_sns_fig6_9_4_plus_5_G5()
    # plot_sns_fig6_All_G5()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    # plot_biokit_fig6_6_3_plus_3_G5()
    # plot_biokit_fig6_7_3_plus_4_G5()
    # plot_biokit_fig6_7_4_plus_3_G5()
    # plot_biokit_fig6_9_4_plus_5_G5()
    # plot_biokit_fig6_All_G5()    



    # #Normal
    # plot_fig6_6_3_plus_3_Normal()
    # plot_fig6_7_3_plus_4_Normal()
    # plot_fig6_7_4_plus_3_Normal()
    # plot_fig6_9_4_plus_5_Normal()
    # plot_fig6_All_Normal()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    



    # plot_sns_fig6_6_3_plus_3_Normal()
    # plot_sns_fig6_7_3_plus_4_Normal()
    # plot_sns_fig6_7_4_plus_3_Normal()
    # plot_sns_fig6_9_4_plus_5_Normal()
    # plot_sns_fig6_All_Normal()    

    # frameinfo = getframeinfo(currentframe())
    # print(os.path.basename(frameinfo.filename), frameinfo.lineno)    


    # plot_biokit_fig6_6_3_plus_3_Normal()
    # plot_biokit_fig6_7_3_plus_4_Normal()
    # plot_biokit_fig6_7_4_plus_3_Normal()
    # plot_biokit_fig6_9_4_plus_5_Normal()
    # plot_biokit_fig6_All_Normal()    


    # path_csv = '../data/TopHat_rosin_non_zero/across_prediction_WSI/All_kits_phenotype_table.csv'
    # generate_and_plot_R_matrix(path_csv)



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)
    print('Exiting plots')   
 
from inspect import currentframe, getframeinfo
import os
import pandas as pd

from plot_utils_functions import get_phenotype_list, get_spatial_phenotype_list, filter_rows_by_values,group_GS,tissue_full_name,group_Recurrence,group_Metastasis,print_column_names

def get_suffix(phenotype_type,radius_pixels):
    if phenotype_type =='density':
        unit = 'Cells/mm2'
        unit_name = 'Cell Density'


    if phenotype_type =='mean_of_min':
        unit = 'Micron'
        unit_name = 'Mean of Nearest Neighbour Distance'

    if phenotype_type =='mean_of_mean':
        unit = 'Micron'
        unit_name = 'Mean of Mean Neighbour Distance'

    if phenotype_type =='mean_of_neighbour_density_mm':
        unit = 'Cells/mm2'
        unit_name = 'Mean of Neighbour Density'

    if phenotype_type =='density':
        suffix = ': '+unit_name +' ('+unit+')'
    else:
        suffix = ' from Carcinoma: ' + unit_name +' (r='+str(radius_pixels)+' pixels, '+unit+')'

    print("phenotype_type", phenotype_type)
    print("Radius:", radius_pixels)
    print("Suffix:", suffix)


    return suffix


def parse_and_update_column_names(input_df,phenotype_type,radius_pixels,is_WSI):

    suffix = get_suffix(phenotype_type,radius_pixels)

    output_df=input_df        

    col = list(input_df.columns)
    #print(col)
    #print('#Cols:',len(col))
    if is_WSI:
        new_col = col[0:2]
    else:
        new_col = col[0:3]

    if phenotype_type =='density':
        phenotypes = get_phenotype_list()
    else:
        phenotypes = get_spatial_phenotype_list()

    phenotypes_new =   [s + suffix for s in phenotypes]
    new_col.extend(phenotypes_new)     
    output_df.columns = new_col


    return output_df

def parse_and_update_column_names_prediction(input_df,phenotype_type,radius_pixels):
    
    # suffix = get_suffix(phenotype_type,radius_pixels)


    #print("input\n",input_df.head())
    #print("input shape\n",input_df.shape)   
    
    # output_df=input_df        

    # col = list(input_df.columns)
    # #print(col)
    # #print('#Cols:',len(col))
    # new_col = col[0:3]

    # if phenotype_type =='density':
    #     phenotypes = get_phenotype_list()
    # else:
    #     phenotypes = get_spatial_phenotype_list()

    # phenotypes_new =   [s + suffix for s in phenotypes]
    # new_col.extend(phenotypes_new)     
    # output_df.columns = new_col

    return parse_and_update_column_names(input_df,phenotype_type,radius_pixels,False)




def parse_and_update_column_names_WSI(input_df,phenotype_type,radius_pixels):

    
    #print("input\n",input_df.head())
    #print("input shape\n",input_df.shape)

    # output_df=input_df        

    # col = list(input_df.columns)
    # #print(col)
    # #print('#Cols:',len(col))
    # new_col = col[0:2]

    # if phenotype_type =='density':
    #     phenotypes = get_phenotype_list()
    # else:
    #     phenotypes = get_spatial_phenotype_list()

    # phenotypes_new =   [s + suffix for s in phenotypes]
    # new_col.extend(phenotypes_new)     
    # output_df.columns = new_col

    return parse_and_update_column_names(input_df,phenotype_type,radius_pixels,True)

def consolidate_prediction_phenotypes(path_csv_prediction_200,path_csv_prediction_400, path_csv_prediction_800,path_csv_prediction_1200,path_csv_prediction_1600,patient_profile,out_csv_prediction):


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    print('Consolidating Prediction Data..')

    

    df_200 = pd.read_csv(path_csv_prediction_200)
    df_400 = pd.read_csv(path_csv_prediction_400)
    df_800 = pd.read_csv(path_csv_prediction_800)
    df_1200 = pd.read_csv(path_csv_prediction_1200)
    df_1600 = pd.read_csv(path_csv_prediction_1600)


    print('df 200 pixels',df_200.shape)
    print('df 400 pixels',df_400.shape)
    print('df 800 pixels',df_800.shape)
    print('df 1200 pixels',df_1200.shape)
    print('df 1600 pixels',df_1600.shape)



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    data_density_id = pd.read_csv('./filelists/list_columns_density.txt',header=None,delim_whitespace=True)
    density_index = data_density_id.iloc[:,0]
    density_index = density_index.to_numpy()
    print(density_index)

    data_mean_of_min_id = pd.read_csv('./filelists/list_columns_mean_of_min.txt',header=None,delim_whitespace=True)
    mean_of_min_index = data_mean_of_min_id.iloc[:,0]
    mean_of_min_index = mean_of_min_index.to_numpy()
    print(mean_of_min_index)


    data_mean_of_mean_id = pd.read_csv('./filelists/list_columns_mean_of_mean.txt',header=None,delim_whitespace=True)
    mean_of_mean_index = data_mean_of_mean_id.iloc[:,0]
    mean_of_mean_index = mean_of_mean_index.to_numpy()
    print(mean_of_mean_index)


    data_mean_of_neighbour_density_mm_id = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm.txt',header=None,delim_whitespace=True)
    mean_of_neighbour_density_mm_index = data_mean_of_neighbour_density_mm_id.iloc[:,0]
    mean_of_neighbour_density_mm_index = mean_of_neighbour_density_mm_index.to_numpy()
    print(mean_of_neighbour_density_mm_index)


    # df_density_200 = df_200.iloc[:,density_index]
    # print('200 pixels radius')

    #print_column_names(df_density_200,'df_density_200')
    # i=0
    # for col in df_density_200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    # print(df_density_200.head())


    # df_density_400 = df_400.iloc[:,density_index]
    # print('400 pixels radius')

    #print_column_names(df_density_400,'df_density_400')
    # i=0
    # for col in df_density_400.columns:
    #     print(i,':',col)
    #     i = i + 1 
    # print(df_density_400.head())



    df_density_800 = df_800.iloc[:,density_index]
    print('800 pixels radius')
    #print_column_names(df_density_800,'df_density_800')

    # i=0
    # for col in df_density_800.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_density_800.head())


    # df_density_1200 = df_1200.iloc[:,density_index]
    # print('1200 pixels radius')

    #print_column_names(df_density_1200,'df_density_1200')
    # i=0
    # for col in df_density_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    # print(df_density_1200.head())


    # df_density_1600 = df_1600.iloc[:,density_index]
    # print('1600 pixels radius')

    #print_column_names(df_density_1600,'df_density_1600')
    # i=0
    # for col in df_density_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    # print(df_density_1600.head())





    df_mean_of_min_800 = df_800.iloc[:,mean_of_min_index]
    print('800 pixels radius mean of min')

    print_column_names(df_mean_of_min_800,'df_mean_of_min_800')

    # i=0
    # for col in df_mean_of_min_800.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_800.head())


    df_mean_of_mean_800 = df_800.iloc[:,mean_of_mean_index]
    print('800 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_800,'df_mean_of_mean_800')

    # i=0
    # for col in df_mean_of_mean_800.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_800.head())



    df_mean_of_neighbour_density_mm_800 = df_800.iloc[:,mean_of_neighbour_density_mm_index]
    print('800 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_800,'df_mean_of_neighbour_density_mm_800')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_800.columns:
    #     print(i,':',col)
    #     i = i + 1 

    print(df_mean_of_neighbour_density_mm_800.head())




    df_mean_of_min_200 = df_200.iloc[:,mean_of_min_index]
    print('200 pixels radius mean of min')

    print_column_names(df_mean_of_min_200,'df_mean_of_min_200')

    # i=0
    # for col in df_mean_of_min_200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_200.head())


    df_mean_of_mean_200 = df_200.iloc[:,mean_of_mean_index]
    print('200 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_200,'df_mean_of_mean_200')

    # i=0
    # for col in df_mean_of_mean_200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_200.head())



    df_mean_of_neighbour_density_mm_200 = df_200.iloc[:,mean_of_neighbour_density_mm_index]
    print('200 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_200,'df_mean_of_neighbour_density_mm_200')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_200.head())




    df_mean_of_min_400 = df_400.iloc[:,mean_of_min_index]
    print('400 pixels radius mean of min')

    print_column_names(df_mean_of_min_400,'df_mean_of_min_400')

    # i=0
    # for col in df_mean_of_min_400.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_400.head())


    df_mean_of_mean_400 = df_400.iloc[:,mean_of_mean_index]
    print('400 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_400,'df_mean_of_mean_400')

    # i=0
    # for col in df_mean_of_mean_400.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_400.head())



    df_mean_of_neighbour_density_mm_400 = df_400.iloc[:,mean_of_neighbour_density_mm_index]
    print('400 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_400,'df_mean_of_neighbour_density_mm_400')
    
    # i=0
    # for col in df_mean_of_neighbour_density_mm_400.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_400.head())


    df_mean_of_min_1200 = df_1200.iloc[:,mean_of_min_index]
    print('1200 pixels radius mean of min')

    print_column_names(df_mean_of_min_1200,'df_mean_of_min_1200')

    # i=0
    # for col in df_mean_of_min_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_1200.head())


    df_mean_of_mean_1200 = df_1200.iloc[:,mean_of_mean_index]
    print('1200 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1200,'df_mean_of_mean_1200')

    # i=0
    # for col in df_mean_of_mean_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_1200.head())



    df_mean_of_neighbour_density_mm_1200 = df_1200.iloc[:,mean_of_neighbour_density_mm_index]
    print('1200 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1200,'df_mean_of_neighbour_density_mm_1200')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_1200.head())




    df_mean_of_min_1600 = df_1600.iloc[:,mean_of_min_index]
    print('1600 pixels radius mean of min')

    print_column_names(df_mean_of_min_1600,'df_mean_of_min_1600')
    # i=0
    # for col in df_mean_of_min_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_1600.head())


    df_mean_of_mean_1600 = df_1600.iloc[:,mean_of_mean_index]
    print('1600 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1600,'df_mean_of_mean_1600')

    # i=0
    # for col in df_mean_of_mean_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_1600.head())



    df_mean_of_neighbour_density_mm_1600 = df_1600.iloc[:,mean_of_neighbour_density_mm_index]
    print('1600 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1600,'df_mean_of_neighbour_density_mm_1600')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_1600.head())




    #Make proper column names in the pandas dataframe
    df_density_800 = parse_and_update_column_names_prediction(df_density_800,'density',800)
    df_mean_of_min_800= parse_and_update_column_names_prediction(df_mean_of_min_800,'mean_of_min',800)
    df_merged = pd.merge(df_density_800,df_mean_of_min_800) #Joins based on intersecting columns

    # print("df_density_800 top 5 rows\n",df_density_800.head())
    # print("df_density_800 shape\n",df_density_800.shape)
    # print('df_density_800')
    # print_column_names(df_density_800,'df_density_800')

    # i=0
    # for col in df_density_800.columns:
    #     print(i,':',col)
    #     i = i + 1 


    # print("df_mean_of_min_800 top 5 rows\n",df_mean_of_min_800.head())
    # print("df_mean_of_min_800 shape\n",df_mean_of_min_800.shape)
    # print('df_mean_of_min_800')
    # print_column_names(df_mean_of_min_800,'df_mean_of_min_800')
    # i=0
    # for col in df_mean_of_min_800.columns:
    #     print(i,':',col)
    #     i = i + 1 




   
    df_mean_of_mean_800= parse_and_update_column_names_prediction(df_mean_of_mean_800,'mean_of_mean',800)
    df_merged = pd.merge(df_merged,df_mean_of_mean_800) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_800= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_800,'mean_of_neighbour_density_mm',800)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_800) #Joins based on intersecting columns


    df_mean_of_min_200= parse_and_update_column_names_prediction(df_mean_of_min_200,'mean_of_min',200)
    df_merged = pd.merge(df_merged,df_mean_of_min_200) #Joins based on intersecting columns

    df_mean_of_mean_200= parse_and_update_column_names_prediction(df_mean_of_mean_200,'mean_of_mean',200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_200) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_200= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_200,'mean_of_neighbour_density_mm',200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_200) #Joins based on intersecting columns


    df_mean_of_min_400= parse_and_update_column_names_prediction(df_mean_of_min_400,'mean_of_min',400)
    df_merged = pd.merge(df_merged,df_mean_of_min_400) #Joins based on intersecting columns

    df_mean_of_mean_400= parse_and_update_column_names_prediction(df_mean_of_mean_400,'mean_of_mean',400)
    df_merged = pd.merge(df_merged,df_mean_of_mean_400) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_400= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_400,'mean_of_neighbour_density_mm',400)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_400) #Joins based on intersecting columns



    df_mean_of_min_1200= parse_and_update_column_names_prediction(df_mean_of_min_1200,'mean_of_min',1200)
    df_merged = pd.merge(df_merged,df_mean_of_min_1200) #Joins based on intersecting columns

    df_mean_of_mean_1200= parse_and_update_column_names_prediction(df_mean_of_mean_1200,'mean_of_mean',1200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1200) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_1200= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_1200,'mean_of_neighbour_density_mm',1200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1200) #Joins based on intersecting columns


    df_mean_of_min_1600= parse_and_update_column_names_prediction(df_mean_of_min_1600,'mean_of_min',1600)
    df_merged = pd.merge(df_merged,df_mean_of_min_1600) #Joins based on intersecting columns

    df_mean_of_mean_1600= parse_and_update_column_names_prediction(df_mean_of_mean_1600,'mean_of_mean',1600)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1600) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_1600= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_1600,'mean_of_neighbour_density_mm',1600)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1600) #Joins based on intersecting columns

    df_merged.rename({'Grading':'Tissue_Type'}, axis=1, inplace=True)

    df_merged['GS_Grouping'] = df_merged['Gleason_Score'].apply(group_GS)

    df_merged.insert(3, 'GS_Grouping', df_merged.pop('GS_Grouping'))

    df_merged = pd.merge(df_merged,patient_profile) #Joins based on intersecting columns
    df_merged.insert(4, 'Local_Recurrence_Grouping', df_merged.pop('Local_Recurrence_Grouping'))
    df_merged.insert(5, 'Metastasis_Grouping', df_merged.pop('Metastasis_Grouping'))


    print("df_merged prediction top 5 rows\n",df_merged.head())
    print("df_merged prediction bottom 5 rows\n",df_merged.tail())
    print("df_merged prediction shape\n",df_merged.shape)



   
    print_column_names(df_merged,'df_merged prediction')    

    df_merged.to_csv(out_csv_prediction,index=False)
    

    df_header = pd.DataFrame(list(zip(range(0,len(df_merged.columns.to_list())), df_merged.columns.to_list())),columns =['Column_ID', 'Column_Name'])

    print("df_header prediction top 5 rows\n",df_header.head())
    print("df_header prediction bottom 5 rows\n",df_header.tail())
    print("df_header prediction shape\n",df_header.shape)


    header_path = out_csv_prediction.replace(".csv", "_header.csv")
    df_header.to_csv(header_path,index=False)

    print('Consolidated Prediction Data..')

    return df_merged

def consolidate_WSI_phenotypes(path_csv_WSI_200,path_csv_WSI_400, path_csv_WSI_800,path_csv_WSI_1200,path_csv_WSI_1600,patient_profile,out_csv_WSI):
    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    print('Consolidating WSI Data..')

    df_200 = pd.read_csv(path_csv_WSI_200)
    df_400 = pd.read_csv(path_csv_WSI_400)
    df_800 = pd.read_csv(path_csv_WSI_800)
    df_1200 = pd.read_csv(path_csv_WSI_1200)
    df_1600 = pd.read_csv(path_csv_WSI_1600)


    print('df 200 pixels',df_200.shape)
    print('df 400 pixels',df_400.shape)
    print('df 800 pixels',df_800.shape)
    print('df 1200 pixels',df_1200.shape)
    print('df 1600 pixels',df_1600.shape)



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    data_density_id = pd.read_csv('./filelists/list_columns_density_WSI.txt',header=None,delim_whitespace=True)
    density_index = data_density_id.iloc[:,0]
    density_index = density_index.to_numpy()
    print(density_index)

    data_mean_of_min_id = pd.read_csv('./filelists/list_columns_mean_of_min_WSI.txt',header=None,delim_whitespace=True)
    mean_of_min_index = data_mean_of_min_id.iloc[:,0]
    mean_of_min_index = mean_of_min_index.to_numpy()
    print(mean_of_min_index)


    data_mean_of_mean_id = pd.read_csv('./filelists/list_columns_mean_of_mean_WSI.txt',header=None,delim_whitespace=True)
    mean_of_mean_index = data_mean_of_mean_id.iloc[:,0]
    mean_of_mean_index = mean_of_mean_index.to_numpy()
    print(mean_of_mean_index)


    data_mean_of_neighbour_density_mm_id = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm_WSI.txt',header=None,delim_whitespace=True)
    mean_of_neighbour_density_mm_index = data_mean_of_neighbour_density_mm_id.iloc[:,0]
    mean_of_neighbour_density_mm_index = mean_of_neighbour_density_mm_index.to_numpy()
    print(mean_of_neighbour_density_mm_index)


    # df_density_200 = df_200.iloc[:,density_index]
    # print('200 pixels radius')

    #print_column_names(df_density_200,'df_density_200')

    # print(df_density_200.head())


    # df_density_400 = df_400.iloc[:,density_index]
    # print('400 pixels radius')
    #print_column_names(df_density_400,'df_density_400')
    # print(df_density_400.head())



    df_density_800 = df_800.iloc[:,density_index]
    print('800 pixels radius')
    #print_column_names(df_density_800,'df_density_800')

    # i=0
    # for col in df_density_800.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_density_800.head())


    # df_density_1200 = df_1200.iloc[:,density_index]
    # print('1200 pixels radius')

    #print_column_names(df_density_1200,'df_density_1200')
    # i=0
    # for col in df_density_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    # print(df_density_1200.head())


    # df_density_1600 = df_1600.iloc[:,density_index]
    # print('1600 pixels radius')

    #print_column_names(df_density_1600,'df_density_1600')
    # i=0
    # for col in df_density_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    # print(df_density_1600.head())





    df_mean_of_min_800 = df_800.iloc[:,mean_of_min_index]
    print('800 pixels radius mean of min')

    print_column_names(df_mean_of_min_800,'df_mean_of_min_800')

    # i=0
    # for col in df_mean_of_min_800.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_800.head())


    df_mean_of_mean_800 = df_800.iloc[:,mean_of_mean_index]
    print('800 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_800,'df_mean_of_mean_800')

    # i=0
    # for col in df_mean_of_mean_800.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_800.head())



    df_mean_of_neighbour_density_mm_800 = df_800.iloc[:,mean_of_neighbour_density_mm_index]
    print('800 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_800,'df_mean_of_neighbour_density_mm_800')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_800.columns:
    #     print(i,':',col)
    #     i = i + 1 

    print(df_mean_of_neighbour_density_mm_800.head())




    df_mean_of_min_200 = df_200.iloc[:,mean_of_min_index]
    print('200 pixels radius mean of min')

    print_column_names(df_mean_of_min_200,'df_mean_of_min_200')

    # i=0
    # for col in df_mean_of_min_200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_200.head())


    df_mean_of_mean_200 = df_200.iloc[:,mean_of_mean_index]
    print('200 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_200,'df_mean_of_mean_200')

    # i=0
    # for col in df_mean_of_mean_200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_200.head())



    df_mean_of_neighbour_density_mm_200 = df_200.iloc[:,mean_of_neighbour_density_mm_index]
    print('200 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_200,'df_mean_of_neighbour_density_mm_200')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_200.head())




    df_mean_of_min_400 = df_400.iloc[:,mean_of_min_index]
    print('400 pixels radius mean of min')

    print_column_names(df_mean_of_min_400,'df_mean_of_min_400')

    # i=0
    # for col in df_mean_of_min_400.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_400.head())


    df_mean_of_mean_400 = df_400.iloc[:,mean_of_mean_index]
    print('400 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_400,'df_mean_of_mean_400')

    # i=0
    # for col in df_mean_of_mean_400.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_400.head())



    df_mean_of_neighbour_density_mm_400 = df_400.iloc[:,mean_of_neighbour_density_mm_index]
    print('400 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_400,'df_mean_of_neighbour_density_mm_400')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_400.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_400.head())


    df_mean_of_min_1200 = df_1200.iloc[:,mean_of_min_index]
    print('1200 pixels radius mean of min')

    print_column_names(df_mean_of_min_1200,'df_mean_of_min_1200')

    # i=0
    # for col in df_mean_of_min_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_1200.head())


    df_mean_of_mean_1200 = df_1200.iloc[:,mean_of_mean_index]
    print('1200 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1200,'df_mean_of_mean_1200')

    # i=0
    # for col in df_mean_of_mean_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_1200.head())



    df_mean_of_neighbour_density_mm_1200 = df_1200.iloc[:,mean_of_neighbour_density_mm_index]
    print('1200 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1200,'df_mean_of_neighbour_density_mm_1200')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_1200.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_1200.head())




    df_mean_of_min_1600 = df_1600.iloc[:,mean_of_min_index]
    print('1600 pixels radius mean of min')

    print_column_names(df_mean_of_min_1600,'df_mean_of_min_1600')
    # i=0
    # for col in df_mean_of_min_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_min_1600.head())


    df_mean_of_mean_1600 = df_1600.iloc[:,mean_of_mean_index]
    print('1600 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1600,'df_mean_of_mean_1600')

    # i=0
    # for col in df_mean_of_mean_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_mean_1600.head())



    df_mean_of_neighbour_density_mm_1600 = df_1600.iloc[:,mean_of_neighbour_density_mm_index]
    print('1600 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1600,'df_mean_of_neighbour_density_mm_1600')

    # i=0
    # for col in df_mean_of_neighbour_density_mm_1600.columns:
    #     print(i,':',col)
    #     i = i + 1 
    print(df_mean_of_neighbour_density_mm_1600.head())




    #Make proper column names in the pandas dataframe
    df_density_800 = parse_and_update_column_names_WSI(df_density_800,'density',800)
    df_mean_of_min_800= parse_and_update_column_names_WSI(df_mean_of_min_800,'mean_of_min',800)
    df_merged = pd.merge(df_density_800,df_mean_of_min_800) #Joins based on intersecting columns

    # print("df_density_800 top 5 rows\n",df_density_800.head())
    # print("df_density_800 shape\n",df_density_800.shape)
    # print('df_density_800')
    # print_column_names(df_density_800,'df_density_800')

    # i=0
    # for col in df_density_800.columns:
    #     print(i,':',col)
    #     i = i + 1 


    # print("df_mean_of_min_800 top 5 rows\n",df_mean_of_min_800.head())
    # print("df_mean_of_min_800 shape\n",df_mean_of_min_800.shape)
    # print('df_mean_of_min_800')
    # print_column_names(df_mean_of_min_800,'df_mean_of_min_800')
    # i=0
    # for col in df_mean_of_min_800.columns:
    #     print(i,':',col)
    #     i = i + 1 





    df_mean_of_mean_800= parse_and_update_column_names_WSI(df_mean_of_mean_800,'mean_of_mean',800)
    df_merged = pd.merge(df_merged,df_mean_of_mean_800) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_800= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_800,'mean_of_neighbour_density_mm',800)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_800) #Joins based on intersecting columns


    df_mean_of_min_200= parse_and_update_column_names_WSI(df_mean_of_min_200,'mean_of_min',200)
    df_merged = pd.merge(df_merged,df_mean_of_min_200) #Joins based on intersecting columns

    df_mean_of_mean_200= parse_and_update_column_names_WSI(df_mean_of_mean_200,'mean_of_mean',200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_200) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_200= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_200,'mean_of_neighbour_density_mm',200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_200) #Joins based on intersecting columns


    df_mean_of_min_400= parse_and_update_column_names_WSI(df_mean_of_min_400,'mean_of_min',400)
    df_merged = pd.merge(df_merged,df_mean_of_min_400) #Joins based on intersecting columns

    df_mean_of_mean_400= parse_and_update_column_names_WSI(df_mean_of_mean_400,'mean_of_mean',400)
    df_merged = pd.merge(df_merged,df_mean_of_mean_400) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_400= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_400,'mean_of_neighbour_density_mm',400)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_400) #Joins based on intersecting columns



    df_mean_of_min_1200= parse_and_update_column_names_WSI(df_mean_of_min_1200,'mean_of_min',1200)
    df_merged = pd.merge(df_merged,df_mean_of_min_1200) #Joins based on intersecting columns

    df_mean_of_mean_1200= parse_and_update_column_names_WSI(df_mean_of_mean_1200,'mean_of_mean',1200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1200) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_1200= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_1200,'mean_of_neighbour_density_mm',1200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1200) #Joins based on intersecting columns


    df_mean_of_min_1600= parse_and_update_column_names_WSI(df_mean_of_min_1600,'mean_of_min',1600)
    df_merged = pd.merge(df_merged,df_mean_of_min_1600) #Joins based on intersecting columns

    df_mean_of_mean_1600= parse_and_update_column_names_WSI(df_mean_of_mean_1600,'mean_of_mean',1600)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1600) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_1600= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_1600,'mean_of_neighbour_density_mm',1600)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1600) #Joins based on intersecting columns

    df_merged.rename({'Grading':'Gleason_Score'}, axis=1, inplace=True)
    df_merged['GS_Grouping'] = df_merged['Gleason_Score'].apply(group_GS)

    df_merged.insert(2, 'GS_Grouping', df_merged.pop('GS_Grouping'))
    df_merged.insert(1,'Tissue_Type','WSI')


    df_merged = pd.merge(df_merged,patient_profile) #Joins based on intersecting columns
    df_merged.insert(4, 'Local_Recurrence_Grouping', df_merged.pop('Local_Recurrence_Grouping'))
    df_merged.insert(5, 'Metastasis_Grouping', df_merged.pop('Metastasis_Grouping'))



    print("df_merged WSI top 5 rows\n",df_merged.head())
    print("df_merged WSI bottom 5 rows\n",df_merged.tail())
    print("df_merged WSI shape\n",df_merged.shape)


    print_column_names(df_merged,'df_merged WSI')



    df_merged.to_csv(out_csv_WSI,index=False)

    df_header = pd.DataFrame(list(zip(range(0,len(df_merged.columns.to_list())), df_merged.columns.to_list())),columns =['Column_ID', 'Column_Name'])

    print("df_header WSI top 5 rows\n",df_header.head())
    print("df_header WSI bottom 5 rows\n",df_header.tail())
    print("df_header WSI shape\n",df_header.shape)

    header_path = out_csv_WSI.replace(".csv", "_header.csv")
    df_header.to_csv(header_path,index=False)


    print('Consolidated WSI Data..')


    return df_merged

    
def consolidate_phenotypes(out_csv_prediction,out_csv_WSI,out_csv_all):

    #r=800 pixels
    path_csv_prediction_800 = '../data/TopHat_rosin_non_zero/across_prediction_WSI/All_kits_phenotype_table.csv'
    path_csv_WSI_800 = '../data/TopHat_rosin_non_zero/across_grading_WSI/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'

    #r=200 pixels
    path_csv_prediction_200 = '../data/20220524_TopHat_rosin_non_zero_200_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_200 = '../data/20220524_TopHat_rosin_non_zero_200/All_kits_phenotype_table_rosin_non_zero_20201201_200_parsed.csv'

    #r=400 pixels
    path_csv_prediction_400 = '../data/20220524_TopHat_rosin_non_zero_400_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_400 = '../data/20220524_TopHat_rosin_non_zero_400/All_kits_phenotype_table_rosin_non_zero_20201201_400_parsed.csv'

    #r=1200 pixels
    path_csv_prediction_1200 = '../data/20220524_TopHat_rosin_non_zero_1200_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_1200 = '../data/20220524_TopHat_rosin_non_zero_1200/All_kits_phenotype_table_rosin_non_zero_20201201_1200_parsed.csv'

    #r=1600 pixels
    path_csv_prediction_1600 = '../data/20220524_TopHat_rosin_non_zero_1600_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_1600 = '../data/20220524_TopHat_rosin_non_zero_1600/All_kits_phenotype_table_rosin_non_zero_20201201_1600_parsed.csv'


    patient_profile_csv ='../data/Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'


    #metastasis and recurrence information

    patient_profile = pd.read_csv(patient_profile_csv)

    print_column_names(patient_profile,'patient_profile')    

    print(patient_profile.head())
    patient_profile = patient_profile[["Slide_ID","Local_recurrence","Metastasis"]]

    patient_profile['Local_Recurrence_Grouping'] = patient_profile['Local_recurrence'].apply(group_Recurrence)
    patient_profile['Metastasis_Grouping'] = patient_profile['Metastasis'].apply(group_Metastasis)

    print_column_names(patient_profile,'patient_profile')    

    patient_profile = patient_profile[["Slide_ID","Local_Recurrence_Grouping","Metastasis_Grouping"]]

    print_column_names(patient_profile,'patient_profile')    

    print(patient_profile.head())





    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_prediction  = consolidate_prediction_phenotypes(path_csv_prediction_200,path_csv_prediction_400, path_csv_prediction_800,path_csv_prediction_1200,path_csv_prediction_1600,patient_profile,out_csv_prediction)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_WSI  = consolidate_WSI_phenotypes(path_csv_WSI_200,path_csv_WSI_400, path_csv_WSI_800,path_csv_WSI_1200,path_csv_WSI_1600,patient_profile,out_csv_WSI)


    df_all = pd.concat([df_prediction,df_WSI])

    df_all=df_all.sort_values(by=['Slide_ID','Tissue_Type'])


    print("df_all all top 5 rows\n",df_all.head())
    print("df_all all bottom 5 rows\n",df_all.tail())
    print("df_all all shape\n",df_all.shape)

    df_all.to_csv(out_csv_all,index=False)

    df_header = pd.DataFrame(list(zip(range(0,len(df_all.columns.to_list())), df_all.columns.to_list())),columns =['Column_ID', 'Column_Name'])

    print("df_header all top 5 rows\n",df_header.head())
    print("df_header all bottom 5 rows\n",df_header.tail())
    print("df_header all shape\n",df_header.shape)

    header_path = out_csv_all.replace(".csv", "_header.csv")
    df_header.to_csv(header_path,index=False)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)



    return

def consolidate_prediction_phenotypes_batch_4(path_csv_prediction_200,path_csv_prediction_400, path_csv_prediction_800,path_csv_prediction_1200,path_csv_prediction_1600,patient_profile,out_csv_prediction):


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    print('Consolidating Prediction Data..')

    

    df_200 = pd.read_csv(path_csv_prediction_200)
    df_400 = pd.read_csv(path_csv_prediction_400)
    df_800 = pd.read_csv(path_csv_prediction_800)
    df_1200 = pd.read_csv(path_csv_prediction_1200)
    df_1600 = pd.read_csv(path_csv_prediction_1600)


    print('df 200 pixels',df_200.shape)
    print('df 400 pixels',df_400.shape)
    print('df 800 pixels',df_800.shape)
    print('df 1200 pixels',df_1200.shape)
    print('df 1600 pixels',df_1600.shape)

    # print_column_names(df_200,'df_200')
    # exit()

    df_200 = df_200.drop('Pathology_ID',axis=1)
    df_400 = df_400.drop('Pathology_ID',axis=1)
    df_800 = df_800.drop('Pathology_ID',axis=1)
    df_1200 = df_1200.drop('Pathology_ID',axis=1)
    df_1600 = df_1600.drop('Pathology_ID',axis=1)
    
    
    # print_column_names(df_200,'df_200 after dropping')




    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    data_density_id = pd.read_csv('./filelists/list_columns_density.txt',header=None,delim_whitespace=True)
    density_index = data_density_id.iloc[:,0]
    density_index = density_index.to_numpy()
    print(density_index)

    data_mean_of_min_id = pd.read_csv('./filelists/list_columns_mean_of_min.txt',header=None,delim_whitespace=True)
    mean_of_min_index = data_mean_of_min_id.iloc[:,0]
    mean_of_min_index = mean_of_min_index.to_numpy()
    print(mean_of_min_index)


    data_mean_of_mean_id = pd.read_csv('./filelists/list_columns_mean_of_mean.txt',header=None,delim_whitespace=True)
    mean_of_mean_index = data_mean_of_mean_id.iloc[:,0]
    mean_of_mean_index = mean_of_mean_index.to_numpy()
    print(mean_of_mean_index)


    data_mean_of_neighbour_density_mm_id = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm.txt',header=None,delim_whitespace=True)
    mean_of_neighbour_density_mm_index = data_mean_of_neighbour_density_mm_id.iloc[:,0]
    mean_of_neighbour_density_mm_index = mean_of_neighbour_density_mm_index.to_numpy()
    print(mean_of_neighbour_density_mm_index)

    df_density_800 = df_800.iloc[:,density_index]
    print('800 pixels radius')
    print(df_density_800.head())

    df_mean_of_min_800 = df_800.iloc[:,mean_of_min_index]
    print('800 pixels radius mean of min')

    print_column_names(df_mean_of_min_800,'df_mean_of_min_800')

    print(df_mean_of_min_800.head())


    df_mean_of_mean_800 = df_800.iloc[:,mean_of_mean_index]
    print('800 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_800,'df_mean_of_mean_800')

    print(df_mean_of_mean_800.head())



    df_mean_of_neighbour_density_mm_800 = df_800.iloc[:,mean_of_neighbour_density_mm_index]
    print('800 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_800,'df_mean_of_neighbour_density_mm_800')

    print(df_mean_of_neighbour_density_mm_800.head())




    df_mean_of_min_200 = df_200.iloc[:,mean_of_min_index]
    print('200 pixels radius mean of min')

    print_column_names(df_mean_of_min_200,'df_mean_of_min_200')

    print(df_mean_of_min_200.head())


    df_mean_of_mean_200 = df_200.iloc[:,mean_of_mean_index]
    print('200 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_200,'df_mean_of_mean_200')

  
    print(df_mean_of_mean_200.head())



    df_mean_of_neighbour_density_mm_200 = df_200.iloc[:,mean_of_neighbour_density_mm_index]
    print('200 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_200,'df_mean_of_neighbour_density_mm_200')

    print(df_mean_of_neighbour_density_mm_200.head())




    df_mean_of_min_400 = df_400.iloc[:,mean_of_min_index]
    print('400 pixels radius mean of min')

    print_column_names(df_mean_of_min_400,'df_mean_of_min_400')


    print(df_mean_of_min_400.head())


    df_mean_of_mean_400 = df_400.iloc[:,mean_of_mean_index]
    print('400 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_400,'df_mean_of_mean_400')


    print(df_mean_of_mean_400.head())



    df_mean_of_neighbour_density_mm_400 = df_400.iloc[:,mean_of_neighbour_density_mm_index]
    print('400 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_400,'df_mean_of_neighbour_density_mm_400')
    

    print(df_mean_of_neighbour_density_mm_400.head())


    df_mean_of_min_1200 = df_1200.iloc[:,mean_of_min_index]
    print('1200 pixels radius mean of min')

    print_column_names(df_mean_of_min_1200,'df_mean_of_min_1200')

    print(df_mean_of_min_1200.head())


    df_mean_of_mean_1200 = df_1200.iloc[:,mean_of_mean_index]
    print('1200 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1200,'df_mean_of_mean_1200')


    print(df_mean_of_mean_1200.head())



    df_mean_of_neighbour_density_mm_1200 = df_1200.iloc[:,mean_of_neighbour_density_mm_index]
    print('1200 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1200,'df_mean_of_neighbour_density_mm_1200')

    print(df_mean_of_neighbour_density_mm_1200.head())




    df_mean_of_min_1600 = df_1600.iloc[:,mean_of_min_index]
    print('1600 pixels radius mean of min')

    print_column_names(df_mean_of_min_1600,'df_mean_of_min_1600')
  
    print(df_mean_of_min_1600.head())


    df_mean_of_mean_1600 = df_1600.iloc[:,mean_of_mean_index]
    print('1600 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1600,'df_mean_of_mean_1600')

  
    print(df_mean_of_mean_1600.head())



    df_mean_of_neighbour_density_mm_1600 = df_1600.iloc[:,mean_of_neighbour_density_mm_index]
    print('1600 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1600,'df_mean_of_neighbour_density_mm_1600')

    print(df_mean_of_neighbour_density_mm_1600.head())




    #Make proper column names in the pandas dataframe
    df_density_800 = parse_and_update_column_names_prediction(df_density_800,'density',800)
    df_mean_of_min_800= parse_and_update_column_names_prediction(df_mean_of_min_800,'mean_of_min',800)
    df_merged = pd.merge(df_density_800,df_mean_of_min_800) #Joins based on intersecting columns
      
    df_mean_of_mean_800= parse_and_update_column_names_prediction(df_mean_of_mean_800,'mean_of_mean',800)
    df_merged = pd.merge(df_merged,df_mean_of_mean_800) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_800= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_800,'mean_of_neighbour_density_mm',800)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_800) #Joins based on intersecting columns


    df_mean_of_min_200= parse_and_update_column_names_prediction(df_mean_of_min_200,'mean_of_min',200)
    df_merged = pd.merge(df_merged,df_mean_of_min_200) #Joins based on intersecting columns

    df_mean_of_mean_200= parse_and_update_column_names_prediction(df_mean_of_mean_200,'mean_of_mean',200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_200) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_200= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_200,'mean_of_neighbour_density_mm',200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_200) #Joins based on intersecting columns


    df_mean_of_min_400= parse_and_update_column_names_prediction(df_mean_of_min_400,'mean_of_min',400)
    df_merged = pd.merge(df_merged,df_mean_of_min_400) #Joins based on intersecting columns

    df_mean_of_mean_400= parse_and_update_column_names_prediction(df_mean_of_mean_400,'mean_of_mean',400)
    df_merged = pd.merge(df_merged,df_mean_of_mean_400) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_400= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_400,'mean_of_neighbour_density_mm',400)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_400) #Joins based on intersecting columns



    df_mean_of_min_1200= parse_and_update_column_names_prediction(df_mean_of_min_1200,'mean_of_min',1200)
    df_merged = pd.merge(df_merged,df_mean_of_min_1200) #Joins based on intersecting columns

    df_mean_of_mean_1200= parse_and_update_column_names_prediction(df_mean_of_mean_1200,'mean_of_mean',1200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1200) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_1200= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_1200,'mean_of_neighbour_density_mm',1200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1200) #Joins based on intersecting columns


    df_mean_of_min_1600= parse_and_update_column_names_prediction(df_mean_of_min_1600,'mean_of_min',1600)
    df_merged = pd.merge(df_merged,df_mean_of_min_1600) #Joins based on intersecting columns

    df_mean_of_mean_1600= parse_and_update_column_names_prediction(df_mean_of_mean_1600,'mean_of_mean',1600)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1600) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_1600= parse_and_update_column_names_prediction(df_mean_of_neighbour_density_mm_1600,'mean_of_neighbour_density_mm',1600)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1600) #Joins based on intersecting columns

    df_merged.rename({'Grading':'Tissue_Type'}, axis=1, inplace=True)

    df_merged['GS_Grouping'] = df_merged['Gleason_Score'].apply(group_GS)

    df_merged.insert(3, 'GS_Grouping', df_merged.pop('GS_Grouping'))

    df_merged = pd.merge(df_merged,patient_profile) #Joins based on intersecting columns
    df_merged.insert(4, 'Local_Recurrence_Grouping', df_merged.pop('Local_Recurrence_Grouping'))
    df_merged.insert(5, 'Metastasis_Grouping', df_merged.pop('Metastasis_Grouping'))


    print("df_merged prediction top 5 rows\n",df_merged.head())
    print("df_merged prediction bottom 5 rows\n",df_merged.tail())
    print("df_merged prediction shape\n",df_merged.shape)



   
    print_column_names(df_merged,'df_merged prediction')    

    df_merged.to_csv(out_csv_prediction,index=False)
    

    df_header = pd.DataFrame(list(zip(range(0,len(df_merged.columns.to_list())), df_merged.columns.to_list())),columns =['Column_ID', 'Column_Name'])

    print("df_header prediction top 5 rows\n",df_header.head())
    print("df_header prediction bottom 5 rows\n",df_header.tail())
    print("df_header prediction shape\n",df_header.shape)


    header_path = out_csv_prediction.replace(".csv", "_header.csv")
    df_header.to_csv(header_path,index=False)

    print('Consolidated Prediction Data..')

    return df_merged

def consolidate_WSI_phenotypes_batch_4(path_csv_WSI_200,path_csv_WSI_400, path_csv_WSI_800,path_csv_WSI_1200,path_csv_WSI_1600,patient_profile,out_csv_WSI):
    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    print('Consolidating WSI Data..')

    df_200 = pd.read_csv(path_csv_WSI_200)
    df_400 = pd.read_csv(path_csv_WSI_400)
    df_800 = pd.read_csv(path_csv_WSI_800)
    df_1200 = pd.read_csv(path_csv_WSI_1200)
    df_1600 = pd.read_csv(path_csv_WSI_1600)


    print('df 200 pixels',df_200.shape)
    print('df 400 pixels',df_400.shape)
    print('df 800 pixels',df_800.shape)
    print('df 1200 pixels',df_1200.shape)
    print('df 1600 pixels',df_1600.shape)


    # print_column_names(df_200,'df_200 WSI')
    # exit()
    df_200 = df_200.drop('Pathology_ID',axis=1)
    df_400 = df_400.drop('Pathology_ID',axis=1)
    df_800 = df_800.drop('Pathology_ID',axis=1)
    df_1200 = df_1200.drop('Pathology_ID',axis=1)
    df_1600 = df_1600.drop('Pathology_ID',axis=1)
    
    
    # print_column_names(df_200,'df_200 WSI after dropping')



    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)


    data_density_id = pd.read_csv('./filelists/list_columns_density_WSI.txt',header=None,delim_whitespace=True)
    density_index = data_density_id.iloc[:,0]
    density_index = density_index.to_numpy()
    print(density_index)

    data_mean_of_min_id = pd.read_csv('./filelists/list_columns_mean_of_min_WSI.txt',header=None,delim_whitespace=True)
    mean_of_min_index = data_mean_of_min_id.iloc[:,0]
    mean_of_min_index = mean_of_min_index.to_numpy()
    print(mean_of_min_index)


    data_mean_of_mean_id = pd.read_csv('./filelists/list_columns_mean_of_mean_WSI.txt',header=None,delim_whitespace=True)
    mean_of_mean_index = data_mean_of_mean_id.iloc[:,0]
    mean_of_mean_index = mean_of_mean_index.to_numpy()
    print(mean_of_mean_index)


    data_mean_of_neighbour_density_mm_id = pd.read_csv('./filelists/list_columns_mean_of_neighbour_density_mm_WSI.txt',header=None,delim_whitespace=True)
    mean_of_neighbour_density_mm_index = data_mean_of_neighbour_density_mm_id.iloc[:,0]
    mean_of_neighbour_density_mm_index = mean_of_neighbour_density_mm_index.to_numpy()
    print(mean_of_neighbour_density_mm_index)

    df_density_800 = df_800.iloc[:,density_index]
    print('800 pixels radius')
    #print_column_names(df_density_800,'df_density_800')

    print(df_density_800.head())

    df_mean_of_min_800 = df_800.iloc[:,mean_of_min_index]
    print('800 pixels radius mean of min')

    print_column_names(df_mean_of_min_800,'df_mean_of_min_800')

    print(df_mean_of_min_800.head())


    df_mean_of_mean_800 = df_800.iloc[:,mean_of_mean_index]
    print('800 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_800,'df_mean_of_mean_800')

    print(df_mean_of_mean_800.head())



    df_mean_of_neighbour_density_mm_800 = df_800.iloc[:,mean_of_neighbour_density_mm_index]
    print('800 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_800,'df_mean_of_neighbour_density_mm_800')

    
    print(df_mean_of_neighbour_density_mm_800.head())

    df_mean_of_min_200 = df_200.iloc[:,mean_of_min_index]
    print('200 pixels radius mean of min')

    print_column_names(df_mean_of_min_200,'df_mean_of_min_200')
    
    print(df_mean_of_min_200.head())


    df_mean_of_mean_200 = df_200.iloc[:,mean_of_mean_index]
    print('200 pixels radius mean of mean')

    print_column_names(df_mean_of_mean_200,'df_mean_of_mean_200')

    print(df_mean_of_mean_200.head())



    df_mean_of_neighbour_density_mm_200 = df_200.iloc[:,mean_of_neighbour_density_mm_index]
    print('200 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_200,'df_mean_of_neighbour_density_mm_200')

    print(df_mean_of_neighbour_density_mm_200.head())

    df_mean_of_min_400 = df_400.iloc[:,mean_of_min_index]
    print('400 pixels radius mean of min')

    print_column_names(df_mean_of_min_400,'df_mean_of_min_400')

    print(df_mean_of_min_400.head())


    df_mean_of_mean_400 = df_400.iloc[:,mean_of_mean_index]
    print('400 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_400,'df_mean_of_mean_400')


    print(df_mean_of_mean_400.head())



    df_mean_of_neighbour_density_mm_400 = df_400.iloc[:,mean_of_neighbour_density_mm_index]
    print('400 pixels radius mean of neighbour_density_mm')

    print_column_names(df_mean_of_neighbour_density_mm_400,'df_mean_of_neighbour_density_mm_400')


    print(df_mean_of_neighbour_density_mm_400.head())


    df_mean_of_min_1200 = df_1200.iloc[:,mean_of_min_index]
    print('1200 pixels radius mean of min')

    print_column_names(df_mean_of_min_1200,'df_mean_of_min_1200')

    print(df_mean_of_min_1200.head())


    df_mean_of_mean_1200 = df_1200.iloc[:,mean_of_mean_index]
    print('1200 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1200,'df_mean_of_mean_1200')


    print(df_mean_of_mean_1200.head())



    df_mean_of_neighbour_density_mm_1200 = df_1200.iloc[:,mean_of_neighbour_density_mm_index]
    print('1200 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1200,'df_mean_of_neighbour_density_mm_1200')

 
    print(df_mean_of_neighbour_density_mm_1200.head())




    df_mean_of_min_1600 = df_1600.iloc[:,mean_of_min_index]
    print('1600 pixels radius mean of min')

    print_column_names(df_mean_of_min_1600,'df_mean_of_min_1600')

    print(df_mean_of_min_1600.head())


    df_mean_of_mean_1600 = df_1600.iloc[:,mean_of_mean_index]
    print('1600 pixels radius mean of mean')
    print_column_names(df_mean_of_mean_1600,'df_mean_of_mean_1600')

    print(df_mean_of_mean_1600.head())



    df_mean_of_neighbour_density_mm_1600 = df_1600.iloc[:,mean_of_neighbour_density_mm_index]
    print('1600 pixels radius mean of neighbour_density_mm')
    print_column_names(df_mean_of_neighbour_density_mm_1600,'df_mean_of_neighbour_density_mm_1600')


    print(df_mean_of_neighbour_density_mm_1600.head())




    #Make proper column names in the pandas dataframe
    df_density_800 = parse_and_update_column_names_WSI(df_density_800,'density',800)
    df_mean_of_min_800= parse_and_update_column_names_WSI(df_mean_of_min_800,'mean_of_min',800)
    df_merged = pd.merge(df_density_800,df_mean_of_min_800) #Joins based on intersecting columns
    
    # print("df_merged top 5 rows\n",df_merged.head())
    # print("df_merged shape\n",df_merged.shape)
    # print('df_merged')
    # # print_column_names(df_merged,'df_merged')
    # df_merged =df_merged.drop_duplicates()
    # print('df_merged dropped duplicates')
    # print("df_merged shape\n",df_merged.shape)
    

    df_mean_of_mean_800= parse_and_update_column_names_WSI(df_mean_of_mean_800,'mean_of_mean',800)
    df_merged = pd.merge(df_merged,df_mean_of_mean_800) #Joins based on intersecting columns
    
    # print("df_merged top 5 rows\n",df_merged.head())
    # print("df_merged shape\n",df_merged.shape)
    # print('df_merged')
    # # print_column_names(df_merged,'df_merged')
    # df_merged =df_merged.drop_duplicates()
    # print('df_merged dropped duplicates')
    # print("df_merged shape\n",df_merged.shape)

    df_mean_of_neighbour_density_mm_800= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_800,'mean_of_neighbour_density_mm',800)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_800) #Joins based on intersecting columns

    # print("df_merged top 5 rows\n",df_merged.head())
    # print("df_merged shape\n",df_merged.shape)
    # print('df_merged')
    # # print_column_names(df_merged,'df_merged')
    # df_merged =df_merged.drop_duplicates()
    # print('df_merged dropped duplicates')
    # print("df_merged shape\n",df_merged.shape)

    df_mean_of_min_200= parse_and_update_column_names_WSI(df_mean_of_min_200,'mean_of_min',200)
    df_merged = pd.merge(df_merged,df_mean_of_min_200) #Joins based on intersecting columns
    
    # print("df_merged top 5 rows\n",df_merged.head())
    # print("df_merged shape\n",df_merged.shape)
    # print('df_merged')
    # # print_column_names(df_merged,'df_merged')
    # df_merged =df_merged.drop_duplicates()
    # print('df_merged dropped duplicates')
    # print("df_merged shape\n",df_merged.shape)

    df_mean_of_mean_200= parse_and_update_column_names_WSI(df_mean_of_mean_200,'mean_of_mean',200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_200) #Joins based on intersecting columns

    df_mean_of_neighbour_density_mm_200= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_200,'mean_of_neighbour_density_mm',200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_200) #Joins based on intersecting columns

    
    df_mean_of_min_400= parse_and_update_column_names_WSI(df_mean_of_min_400,'mean_of_min',400)
    df_merged = pd.merge(df_merged,df_mean_of_min_400) #Joins based on intersecting columns
   
    df_mean_of_mean_400= parse_and_update_column_names_WSI(df_mean_of_mean_400,'mean_of_mean',400)
    df_merged = pd.merge(df_merged,df_mean_of_mean_400) #Joins based on intersecting columns
    
    df_mean_of_neighbour_density_mm_400= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_400,'mean_of_neighbour_density_mm',400)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_400) #Joins based on intersecting columns


    df_mean_of_min_1200= parse_and_update_column_names_WSI(df_mean_of_min_1200,'mean_of_min',1200)
    df_merged = pd.merge(df_merged,df_mean_of_min_1200) #Joins based on intersecting columns

   
    
    df_mean_of_mean_1200= parse_and_update_column_names_WSI(df_mean_of_mean_1200,'mean_of_mean',1200)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1200) #Joins based on intersecting columns


    df_mean_of_neighbour_density_mm_1200= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_1200,'mean_of_neighbour_density_mm',1200)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1200) #Joins based on intersecting columns

    df_mean_of_min_1600= parse_and_update_column_names_WSI(df_mean_of_min_1600,'mean_of_min',1600)
    df_merged = pd.merge(df_merged,df_mean_of_min_1600) #Joins based on intersecting columns

    df_mean_of_mean_1600= parse_and_update_column_names_WSI(df_mean_of_mean_1600,'mean_of_mean',1600)
    df_merged = pd.merge(df_merged,df_mean_of_mean_1600) #Joins based on intersecting columns
  
    df_mean_of_neighbour_density_mm_1600= parse_and_update_column_names_WSI(df_mean_of_neighbour_density_mm_1600,'mean_of_neighbour_density_mm',1600)
    df_merged = pd.merge(df_merged,df_mean_of_neighbour_density_mm_1600) #Joins based on intersecting columns

    #Merging done

    df_merged.rename({'Grading':'Gleason_Score'}, axis=1, inplace=True)
    df_merged['GS_Grouping'] = df_merged['Gleason_Score'].apply(group_GS)

    df_merged.insert(2, 'GS_Grouping', df_merged.pop('GS_Grouping'))
    df_merged.insert(1,'Tissue_Type','WSI')


    df_merged = pd.merge(df_merged,patient_profile) #Joins based on intersecting columns
    df_merged.insert(4, 'Local_Recurrence_Grouping', df_merged.pop('Local_Recurrence_Grouping'))
    df_merged.insert(5, 'Metastasis_Grouping', df_merged.pop('Metastasis_Grouping'))



    print("df_merged WSI top 5 rows\n",df_merged.head())
    print("df_merged WSI bottom 5 rows\n",df_merged.tail())
    print("df_merged WSI shape\n",df_merged.shape)


    print_column_names(df_merged,'df_merged WSI')



    df_merged.to_csv(out_csv_WSI,index=False)

    df_header = pd.DataFrame(list(zip(range(0,len(df_merged.columns.to_list())), df_merged.columns.to_list())),columns =['Column_ID', 'Column_Name'])

    print("df_header WSI top 5 rows\n",df_header.head())
    print("df_header WSI bottom 5 rows\n",df_header.tail())
    print("df_header WSI shape\n",df_header.shape)

    header_path = out_csv_WSI.replace(".csv", "_header.csv")
    df_header.to_csv(header_path,index=False)


    print('Consolidated WSI Data..')


    return df_merged


def consolidate_phenotypes_batch_4(out_csv_prediction,out_csv_WSI,out_csv_all):

    #r=800 pixels
    path_csv_prediction_800 = '/18tb/mux/biopsy_results_20240320/20240601_TopHat_rosin_non_zero_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_800 = '/18tb/mux/biopsy_results_20240320/20240505_TopHat_rosin_non_zero/All_kits_phenotype_table_rosin_non_zero_20201201_parsed.csv'

    #r=200 pixels
    path_csv_prediction_200 = '/18tb/mux/biopsy_results_20240320/20240601_TopHat_rosin_non_zero_200_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_200 = '/18tb/mux/biopsy_results_20240320/20240505_TopHat_rosin_non_zero_200/All_kits_phenotype_table_rosin_non_zero_20201201_200_parsed.csv'

    #r=400 pixels
    path_csv_prediction_400 = '/18tb/mux/biopsy_results_20240320/20240601_TopHat_rosin_non_zero_400_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_400 = '/18tb/mux/biopsy_results_20240320/20240505_TopHat_rosin_non_zero_400/All_kits_phenotype_table_rosin_non_zero_20201201_400_parsed.csv'

    #r=1200 pixels
    path_csv_prediction_1200 = '/18tb/mux/biopsy_results_20240320/20240601_TopHat_rosin_non_zero_1200_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_1200 = '/18tb/mux/biopsy_results_20240320/20240505_TopHat_rosin_non_zero_1200/All_kits_phenotype_table_rosin_non_zero_20201201_1200_parsed.csv'

    #r=1600 pixels
    path_csv_prediction_1600 = '/18tb/mux/biopsy_results_20240320/20240601_TopHat_rosin_non_zero_1600_prediction/All_kits_phenotype_table.csv'
    path_csv_WSI_1600 = '/18tb/mux/biopsy_results_20240320/20240505_TopHat_rosin_non_zero_1600/All_kits_phenotype_table_rosin_non_zero_20201201_1600_parsed.csv'


    patient_profile_csv ='/18tb/mux/biopsy_results_20240320/_docs/Slide_ID_with_date_batch_recurrence_metastasis_4.csv'


    #metastasis and recurrence information

    patient_profile = pd.read_csv(patient_profile_csv)

    print_column_names(patient_profile,'patient_profile')    

    print(patient_profile.head())
    patient_profile = patient_profile[["Slide_ID","Local_recurrence","Metastasis"]]

    patient_profile['Local_Recurrence_Grouping'] = patient_profile['Local_recurrence'].apply(group_Recurrence)
    patient_profile['Metastasis_Grouping'] = patient_profile['Metastasis'].apply(group_Metastasis)

    print_column_names(patient_profile,'patient_profile')    

    patient_profile = patient_profile[["Slide_ID","Local_Recurrence_Grouping","Metastasis_Grouping"]]

    print_column_names(patient_profile,'patient_profile')    

    print(patient_profile.head())





    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_prediction  = consolidate_prediction_phenotypes_batch_4(path_csv_prediction_200,path_csv_prediction_400, path_csv_prediction_800,path_csv_prediction_1200,path_csv_prediction_1600,patient_profile,out_csv_prediction)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)

    df_WSI  = consolidate_WSI_phenotypes_batch_4(path_csv_WSI_200,path_csv_WSI_400, path_csv_WSI_800,path_csv_WSI_1200,path_csv_WSI_1600,patient_profile,out_csv_WSI)


    df_all = pd.concat([df_prediction,df_WSI])

    df_all=df_all.sort_values(by=['Slide_ID','Tissue_Type'])


    print("df_all all top 5 rows\n",df_all.head())
    print("df_all all bottom 5 rows\n",df_all.tail())
    print("df_all all shape\n",df_all.shape)

    df_all.to_csv(out_csv_all,index=False)

    df_header = pd.DataFrame(list(zip(range(0,len(df_all.columns.to_list())), df_all.columns.to_list())),columns =['Column_ID', 'Column_Name'])

    print("df_header all top 5 rows\n",df_header.head())
    print("df_header all bottom 5 rows\n",df_header.tail())
    print("df_header all shape\n",df_header.shape)

    header_path = out_csv_all.replace(".csv", "_header.csv")
    df_header.to_csv(header_path,index=False)


    frameinfo = getframeinfo(currentframe())
    print(os.path.basename(frameinfo.filename), frameinfo.lineno)



    return

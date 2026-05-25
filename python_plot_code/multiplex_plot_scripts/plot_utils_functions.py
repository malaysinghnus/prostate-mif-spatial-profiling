# phenotypes =["PD-L1: CD8 Exclusive",
# "PD-L1: CD68 Exclusive",
# "PD-L1: PDL1 Exclusive",
# "PD-L1: panCK Exclusive",
# "PD-L1: CD68 PDL1 Exclusive Pro Tumor Macrophage",
# "PD-L1: PDL1 panCK Exclusive Immune Evading Carcinoma",
# "PD-1: CD45RO Exclusive",
# "PD-1: PD1 Exclusive",
# "PD-1: CD3 Exclusive",
# "PD-1: panCK Exclusive",
# "PD-1: CD45RO PD1 Exclusive Exhausted Memory Cell",
# "PD-1: CD45RO CD3 Exclusive Memory T Cell",
# "PD-1: PD1 CD3 Exclusive Exhausted T Cell",
# "PD-1: CD45RO PD1 CD3 Exclusive Exhausted Memory T Cell",
# "T-act: Ki67 Exclusive",
# "T-act: GranzymeB Exclusive",
# "T-act: CD3 Exclusive",
# "T-act: panCK Exclusive",
# "T-act: Ki67 GranzymeB Exclusive Activated Cytotoxic Lymphocyte",
# "T-act: Ki67 CD3 Exclusive Activated T Cell",
# "T-act: Ki67 panCK Exclusive Proliferative Tumor Index",
# "T-act: GranzymeB CD3 Exclusive Cytotoxic T Cell",
# "T-act: Ki67 GranzymeB CD3 Exclusive Activated Cytotoxic T Cell"]

def get_phenotype_list():
    phenotypes =["Cytotoxic T Cell and NK Cell",
            "Macrophage and Monocytes",
            "PD-L1 Checkpoint Expression",
            "Carcinoma (PD-L1 kit)",
            "Pro Tumor Macrophage",
            "Immune Evading Carcinoma",
            "Memory Cell",
            "Exhausted Cell",
            "T Cell (PD-1 kit)",
            "Carcinoma (PD-1 kit)",
            "Exhausted Memory Cell",
            "Memory T Cell",
            "Exhausted T Cell",
            "Exhausted Memory T Cell",
            "Proliferating Cell",
            "Cytotoxic Immune Cell",
            "T Cell (T-act kit)",
            "Carcinoma (T-act kit)",
            "Activated Cytotoxic Lymphocyte",
            "Activated T Cell",
            "Proliferative Tumor Index",
            "Cytotoxic T Cell",
            "Activated Cytotoxic T Cell"]




    return phenotypes


def get_spatial_phenotype_list():
    phenotypes =["Cytotoxic T Cell and NK Cell",
            "Macrophage and Monocytes",
            "PD-L1 Checkpoint Expression",
            "Pro Tumor Macrophage",
            "Immune Evading Carcinoma",
            "Memory Cell",
            "Exhausted Cell",
            "T Cell (PD-1 kit)",
            "Exhausted Memory Cell",
            "Memory T Cell",
            "Exhausted T Cell",
            "Exhausted Memory T Cell",
            "Proliferating Cell",
            "Cytotoxic Immune Cell",
            "T Cell (T-act kit)",
            "Activated Cytotoxic Lymphocyte",
            "Activated T Cell",
            "Proliferative Tumor Index",
            "Cytotoxic T Cell",
            "Activated Cytotoxic T Cell"]

            
    
    return phenotypes



def group_GS(GS_value):
     return {
        '8(3+5)': '8 to 9',
        '8(4+4)': '8 to 9',
        '8(5+3)': '8 to 9',
        '9(4+5)': '8 to 9',
        '9(5+4)': '8 to 9',
    }.get(GS_value, GS_value)




def group_Recurrence(recurrence_val):
     return {
        'Y': 'Local Recurrence',
        'N': 'No Local Recurrence',
        'X': 'Unkown',
    }.get(recurrence_val, recurrence_val)


def group_Metastasis(metastasis_val):
     return {
        'Y': 'Metastasis',
        'N': 'No Metastasis',
        'X': 'Unkown',
    }.get(metastasis_val, metastasis_val)



def filter_rows_by_values(df, col, values):
    return df[~df[col].isin(values)]


def tissue_full_name(tissue_type):
     return {
        'HE_G3': 'Gleason 3',
        'HE_G4': 'Gleason 4',
        'HE_G5': 'Gleason 5',
        'HE_Normal': 'Normal',
        'HE_Stroma': 'Stroma',
    }.get(tissue_type, tissue_type)



def print_column_names(df,df_name):
    print('dataframe name:',df_name)
    print('index:column name')
    i=0
    for col in df.columns:
        print(i,':',col)
        i = i + 1 

    return



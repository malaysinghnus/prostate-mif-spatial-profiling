%Function  to do cleaner barplots
%INPUT
%csv_name: Batch ID for the data
% phenotype_table_slide: slideID of slides to process

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [unit,phen_list,p_list,N_class_1,Mean_class_1,Standard_Deviation_class_1,Standard_Error_class_1,N_class_2,Mean_class_2,Standard_Deviation_class_2,Standard_Error_class_2, class_name_1, class_name_2] =parse_barplot_ttest(pvalue_phenotype_table)

    name_list_all=pvalue_phenotype_table.Properties.VariableNames;
    class_name_1 = char(extractAfter(name_list_all(4),'N_'));
    class_name_2 = char(extractAfter(name_list_all(8),'N_'));
    
    row_index = (pvalue_phenotype_table.Significance>0);

    phen_list = [table2array(pvalue_phenotype_table(row_index,1))];
    p_list = [table2array(pvalue_phenotype_table(row_index,2))];
    N_class_1 = [table2array(pvalue_phenotype_table(row_index,4))];
    Mean_class_1 = [table2array(pvalue_phenotype_table(row_index,5))];
    Standard_Deviation_class_1 = [table2array(pvalue_phenotype_table(row_index,6))];
    Standard_Error_class_1 = [table2array(pvalue_phenotype_table(row_index,7))];
    N_class_2 = [table2array(pvalue_phenotype_table(row_index,8))];
    Mean_class_2 = [table2array(pvalue_phenotype_table(row_index,9))];
    Standard_Deviation_class_2 = [table2array(pvalue_phenotype_table(row_index,10))];
    Standard_Error_class_2 = [table2array(pvalue_phenotype_table(row_index,11))];
    
    column_name = char(table2array(pvalue_phenotype_table(1,1)));
    title_string = strrep(column_name,'_',' ');

    if(contains(lower(title_string),'distance'))
        unit = 'Micron';
    end
    if(contains(lower(title_string),'density'))
        unit = '#cells/mm^2';
    end
    if(contains(title_string,'Mean of'))
        title_string1 = extractBefore(title_string,'Mean of');
        title_string2 = extractAfter(title_string,title_string1);
        title_string = title_string1;
        unit = strcat(title_string2,32,'(',unit,')');
    else
        unit = strcat('Cell Density',32,'(',unit,')');
    end

end
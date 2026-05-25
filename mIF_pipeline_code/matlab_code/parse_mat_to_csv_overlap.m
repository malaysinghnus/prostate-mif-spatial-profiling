function parse_mat_to_csv_overlap(folder_name,mat_list)
x_index = [0:255];
for mat_index = 1:length(mat_list)
    mat_name = strcat(folder_name,filesep, mat_list(mat_index).name);
    load(mat_name,'pixel_list');
    [tt, x_index]= ksdensity(pixel_list,x_index);



    phenotype_table_temp=  table(x_index',tt', 'VariableNames', {'x','pdf_manual'});

    writetable(phenotype_table_temp,strrep(mat_name,'.mat','.csv'));

end

end
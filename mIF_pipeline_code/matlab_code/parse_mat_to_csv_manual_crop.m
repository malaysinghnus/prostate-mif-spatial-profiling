function parse_mat_to_csv_manual_crop(folder_name,mat_list)
    
    
    for mat_index = 1:length(mat_list)
        mat_name = strcat(folder_name,filesep, mat_list(mat_index).name);
        load(mat_name,'x_index','pdf_manual','pdf_all');
    
    
        phenotype_table_temp=  table(x_index',pdf_manual,pdf_all, 'VariableNames', {'x','pdf_manual','pdf_all'});
    
        writetable(phenotype_table_temp,strrep(mat_name,'.mat','.csv'));
    
    end
end
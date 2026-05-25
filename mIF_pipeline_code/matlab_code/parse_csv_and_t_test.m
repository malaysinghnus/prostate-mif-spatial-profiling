%Function to parse the input table and run t-test across all classes.
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
%data_type: Kind of data of we are parsing

%OUTPUT
%All analysis files are saved in input_folder  according to class name
%pairs


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parse_csv_and_t_test(input_folder,phenotype_table,column_index_list,data_type)

    class_name_list = sort(unique( [phenotype_table.Grading]));

    for class_index_1 = 1:length(class_name_list)-1

        class_name_1= cell2mat(class_name_list(class_index_1));
        class_filename_1 = strrep(class_name_1,'(','_');
        class_filename_1 = strrep(class_filename_1,')','');
        class_filename_1 = strrep(class_filename_1,'+','_plus_');


        switch data_type
            case {'All_kits','All_kits_density','All_kits_mean','All_kits_median','All_kits_mode',...
                    'All_kits_spatial_median_of_min','All_kits_spatial_mode_of_min',  'All_kits_spatial_mean_of_mean',...
                    'All_kits_spatial_mean_of_min','All_kits_spatial_mean_of_neighbour_density_mm','All_kits_spatial_median_of_neighbour_density_mm','All_kits_spatial_mode_of_neighbour_density_mm'}
                rows_index_1 = (string(cell2mat(phenotype_table.Grading)) == string(class_name_1));
            case {'All_kits_merged', 'All_kits_merged_mean','All_kits_merged_median','All_kits_merged_mode' ,...
                    'All_kits_merged_spatial_median_of_min','All_kits_merged_spatial_mode_of_min',  'All_kits_merged_spatial_mean_of_mean',...
                    'All_kits_merged_spatial_mean_of_min','All_kits_merged_spatial_mean_of_neighbour_density_mm','All_kits_merged_spatial_median_of_neighbour_density_mm',...
                    'All_kits_density_Metastasis_Recurrence',  'All_kits_spatial_mean_of_min_Metastasis_Recurrence',  'All_kits_spatial_mean_of_neighbour_density_mm_Metastasis_Recurrence',...
                    'All_kits_spatial_mean_of_mean_Metastasis_Recurrence'}
                rows_index_1 = (string(phenotype_table.Grading) == string(class_name_1));
        end


        features_table_1 = phenotype_table(rows_index_1,:);


        for class_index_2 = class_index_1+1:length(class_name_list)


            class_name_2 = cell2mat(class_name_list(class_index_2));
            class_filename_2 = strrep(class_name_2,'(','_');
            class_filename_2 = strrep(class_filename_2,')','');
            class_filename_2 = strrep(class_filename_2,'+','_plus_');


            class_filename_1=strrep(class_filename_1,'Gleason_grade_3_','G3_');
            class_filename_1=strrep(class_filename_1,'Gleason_grade_4_','G4_');
            class_filename_1=strrep(class_filename_1,'Gleason_grade_5_','G5_');

            class_filename_2=strrep(class_filename_2,'Gleason_grade_3_','G3_');
            class_filename_2=strrep(class_filename_2,'Gleason_grade_4_','G4_');
            class_filename_2=strrep(class_filename_2,'Gleason_grade_5_','G5_');


            folder_root = strcat(input_folder, data_type, filesep, class_filename_1, '_vs_' ,class_filename_2);
            folder_root_plot = strcat(folder_root, filesep, 'plots');

            folder_root=strrep(folder_root,'__','_');
            folder_root_plot=strrep(folder_root_plot,'__','_');


            fprintf('Qupath feature analysis  %s vs %s saved to %s\n',class_name_1,class_name_2,folder_root);


            switch data_type
                case {'All_kits','All_kits_density','All_kits_mean','All_kits_median','All_kits_mode',...
                        'All_kits_spatial_median_of_min','All_kits_spatial_mode_of_min',  'All_kits_spatial_mean_of_mean',...
                        'All_kits_spatial_mean_of_min','All_kits_spatial_mean_of_neighbour_density_mm','All_kits_spatial_median_of_neighbour_density_mm','All_kits_spatial_mode_of_neighbour_density_mm'}
                    rows_index_2 = (string(cell2mat(phenotype_table.Grading)) == string(class_name_2));
                    
                case {'All_kits_merged', 'All_kits_merged_mean','All_kits_merged_median','All_kits_merged_mode' ,...
                    'All_kits_merged_spatial_median_of_min','All_kits_merged_spatial_mode_of_min',  'All_kits_merged_spatial_mean_of_mean',...
                    'All_kits_merged_spatial_mean_of_min','All_kits_merged_spatial_mean_of_neighbour_density_mm','All_kits_merged_spatial_median_of_neighbour_density_mm',...
                    'All_kits_density_Metastasis_Recurrence',  'All_kits_spatial_mean_of_min_Metastasis_Recurrence',  'All_kits_spatial_mean_of_neighbour_density_mm_Metastasis_Recurrence',...
                    'All_kits_spatial_mean_of_mean_Metastasis_Recurrence'}
                    rows_index_2 = (string(phenotype_table.Grading) == string(class_name_2));
            end

            features_table_2 = phenotype_table(rows_index_2,:);


            t_test_two_class_multiplex(folder_root_plot,folder_root,features_table_1,features_table_2,class_name_1,class_name_2,column_index_list,class_filename_1,class_filename_2,data_type)

            close all;
        end
    end
end
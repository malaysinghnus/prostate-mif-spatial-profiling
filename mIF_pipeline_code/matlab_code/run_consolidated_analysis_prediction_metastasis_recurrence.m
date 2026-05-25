
%Function to do parse all the consolidated data for all detection methods
%INPUT
% histogram_data_path: path to CSV files
% output_path: consolidated data output path
% threshold_type: type of threshold to define folder names
%OUTPUT
% Data is saved to output_path folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function run_consolidated_analysis_prediction_metastasis_recurrence(input_path,threshold_type,batch_list,prediction_name)

    tStart = tic;

    switch lower(threshold_type)

        case 'rosin_non_zero'
            mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_adaptive'); % Rosin non zero and tophat background removal.

        case 'mu_3sigma_moderate'
            mat_suffix_date = strcat('mu_3sigma_moderate_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  moderate and tophat background removal.

        case 'mu_3sigma_strong'
            mat_suffix_date =  strcat( 'mu_3sigma_strong_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  strong and tophat background removal.

        case 'manual_gmm'
            mat_suffix_date = strcat(prediction_name, '_20200820_adaptive'); % Original Mesaurements

        case 'manual_mean'
            mat_suffix_date = strcat(prediction_name, '_20220501_adaptive'); % Original Mesaurements

        case 'moments'
            mat_suffix_date = strcat(prediction_name, '_20201201_adaptive'); % Moments and tophat background removal.

        case 'mu_3sigma'
            mat_suffix_date = strcat('mu_3sigma_', prediction_name,'_20201201_adaptive'); % Mu +3 sigma and tophat background removal.

        case 'moments_tri_first_non_zero'
            mat_suffix_date = strcat('moments_tri_first_non_zero_',prediction_name, '_20201201_adaptive'); % Moments Trilevel First Non Zero and tophat background removal.

        otherwise
            fprintf('Please input one of the following detection methods. Exiting.\n');
            fprintf('rosin_non_zero\n');
            fprintf('mu_3sigma_moderate\n');
            fprintf('mu_3sigma_strong\n');
            fprintf('manual_gmm\n');
            fprintf('moments\n');
            fprintf('mu_3sigma\n');
            fprintf('moments_tri_first_non_zero\n');
            return;

    end

    path_batch_all = strcat(input_path,filesep,'All_kits_phenotype_table_',mat_suffix_date,'_parsed.csv');
    phenotype_table_all = readtable(path_batch_all,'PreserveVariableNames',true);

    %     All parsing done
    close all;


    for group_type = ["Metastasis","Local_recurrence"]
        fprintf('Grouping by %s...\n',group_type);
        tstart_group = tic;

        for batch_id  = batch_list 
            switch batch_id
                case 0

                    phenotype_table_all_use = phenotype_table_all;
                    output_folder  = strcat(input_path,filesep,prediction_name,'_all_batch_',group_type,filesep);
                    if(~isfolder(output_folder))
                        mkdir(output_folder);
                    end
                    fprintf('Saving to:\n%s\n',output_folder);
                    
                case {1,2,3}
                    rows_index = (phenotype_table_all.batch == batch_id);
                    phenotype_table_all_use = phenotype_table_all(rows_index,:);
                    output_folder  = strcat(input_path,filesep,prediction_name,'_batch_',num2str(batch_id,'%d'),'_',group_type,filesep);                    
                    if(~isfolder(output_folder))
                        mkdir(output_folder);
                    end
                    fprintf('Saving to:\n%s\n',output_folder);
            end

            phenotype_table_all_use.Gleason_Score_grading =  phenotype_table_all_use.Grading;

            switch group_type
                case 'Metastasis'
                    phenotype_table_all_use.Grading= phenotype_table_all_use.Metastasis;
                    phenotype_table_all_use.Grading = strrep(phenotype_table_all_use.Grading,'Y','Metastasis');
                    phenotype_table_all_use.Grading = strrep(phenotype_table_all_use.Grading,'N','No_Metastasis');
                    phenotype_table_all_use.Grading = strrep(phenotype_table_all_use.Grading,'X','Unknown_Metastasis');

                case 'Local_recurrence'
                    phenotype_table_all_use.Grading= phenotype_table_all_use.Local_recurrence;

                    phenotype_table_all_use.Grading = strrep(phenotype_table_all_use.Grading,'Y','Local_recurrence');
                    phenotype_table_all_use.Grading = strrep(phenotype_table_all_use.Grading,'N','No_Local_recurrence');
                    phenotype_table_all_use.Grading = strrep(phenotype_table_all_use.Grading,'X','Unknown_Local_recurrence');

            end


            name_list_all=phenotype_table_all_use.Properties.VariableNames;
            index_list = 1:length(name_list_all);


            %T-test and bar plot

            %Bar plots and t-tests
            fprintf('\n\nBar and box plots and t-tests...\n');
            %         Bar and box plots
            fprintf('\n\nBar and box plots...\n');
            fprintf('\n\n Barplot..\n');
            column_index_list_all= index_list(and(~contains(name_list_all,'neighbour'),or( contains(name_list_all,'mean_vector_mean'),or( contains(name_list_all,'count'),or( contains(name_list_all,'tissue'),or(contains(name_list_all,'percentage'),contains(name_list_all,'density')))))));
            parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density_Metastasis_Recurrence');

            %     %Spatial
            column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
            parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min_Metastasis_Recurrence');

            column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3  kits spatial
            parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm_Metastasis_Recurrence');
            
            column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
            parse_csv_and_bar_plot_across_classes(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean_Metastasis_Recurrence');


            fprintf('\n\n T-tests..\n');
%                 All kits t-test: density
            column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
            parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density_Metastasis_Recurrence');

            column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
            parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min_Metastasis_Recurrence');

            column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3  kits spatial
            parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm_Metastasis_Recurrence');

            column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
            parse_csv_and_t_test(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean_Metastasis_Recurrence');

        end
        tend_group = toc(tstart_group);
        fprintf('Grouping by %s, time taken :%s\n',group_type,convert_tic_to_time(tend_group));
    end
    tend = toc(tStart);
    fprintf('Time taken : %s\n',convert_tic_to_time(tend));
end
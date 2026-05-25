%Script to analyse qupath features for all across annotations.
%The analysis for the qupath features is done using ttest and bar chart.
% Steps:
%1) Read the CSV files
%2) compute grading wise bar chart
%3) compute p value using parse_csv_and_t_test()
%4) plot bar chart with p value. Save the phenotype with corresponding p value
%5) compute patient wise phenotype across kits in bar plot
%6) compute all the correlation between various phenotypes within and
%across kits using analyse_correlation_on_all_phenotypes()
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
% clear all;clc;close all
function run_consolidated_analysis_across_predictions(input_path,threshold_type,prediction_name_list)

    tStart = tic;
    
    t=1;
    
    
    for prediction_index = 1:length(prediction_name_list)-1
        prediction_name = char(strrep(prediction_name_list{prediction_index},' ','_'));
    
        tStart_iter = tic;
    
        fprintf('Qupath feature %s\nPrediction %s\n\n',input_path,prediction_name);
    
        switch lower(threshold_type)
    
            case 'rosin_non_zero'
                mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_adaptive'); % Rosin non zero and tophat background removal.
    
            case 'rosin_non_zero_200'
                mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_200_adaptive'); % Rosin non zero and tophat background removal.radius = 200 pixel
    
            case 'rosin_non_zero_400'
                mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_400_adaptive'); % Rosin non zero and tophat background removal.radius = 400 pixel
    
            case 'rosin_non_zero_1200'
                mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_1200_adaptive'); % Rosin non zero and tophat background removal.radius = 1200 pixel
    
            case 'rosin_non_zero_1600'
                mat_suffix_date =  strcat('rosin_non_zero_',prediction_name,'_20201201_1600_adaptive'); % Rosin non zero and tophat background removal.radius = 1600 pixel
    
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
                fprintf('rosin_non_zero_200\n');
                fprintf('rosin_non_zero_400\n');
                fprintf('rosin_non_zero_1200\n');
                fprintf('rosin_non_zero_1600\n');
                fprintf('mu_3sigma_moderate\n');
                fprintf('mu_3sigma_strong\n');
                fprintf('manual_gmm\n');
                fprintf('moments\n');
                fprintf('mu_3sigma\n');
                fprintf('moments_tri_first_non_zero\n');
    
    
                return;
        end
    
        path_batch_all = strcat(input_path,filesep,'All_kits_phenotype_table_',mat_suffix_date,'_parsed.csv');
        phenotype_table_all =  readtable(path_batch_all,'PreserveVariableNames',true);
        fprintf('Prediction:%s\n Table:%d %d\n',prediction_name, height(phenotype_table_all),width(phenotype_table_all));
    
        name_list_all=phenotype_table_all.Properties.VariableNames;
        index_list = 1:length(name_list_all);
    
        column_index_list_scatter=    index_list(and(~contains(name_list_all,'Negative'),contains(name_list_all,'density')));
        %         parse_csv_and_scatter_plot_across_classes(input_path,phenotype_table_all,column_index_list_scatter,'All_kits_merged',prediction_name);
    
        phenotype_table_all.Properties.VariableNames([2]) = { 'Gleason_Score'};
        if(height(phenotype_table_all)>0) %In tables with any records
            annotation_vector = repmat(string(prediction_name), size(phenotype_table_all,1), 1);                  % Create ‘Vector’ Of Prediction Name
            phenotype_table_all = [ table(annotation_vector, 'VariableNames', {'Grading'})  phenotype_table_all];
            phenotype_table_all=movevars(phenotype_table_all,{'Grading';'Gleason_Score';'date_of_diagnosis';'dob';'batch';'block_age_month';'block_age_year';'patient_age_year'},'After','Slide_ID');
            Prediction_phenotype_table{t}=phenotype_table_all;
            t = t+1;
        end
    
    
        tEnd_iter = toc(tStart_iter);
        fprintf('Prediction %s parsed in  %d hours %d minutes and %2.2f seconds for slides.\n',prediction_name, floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
    
    end
    
    name_list_all=phenotype_table_all.Properties.VariableNames;
    index_list = 1:length(name_list_all);
    
    Merged_phenotype_table = cell2table(cell(0,width(phenotype_table_all)), 'VariableNames', name_list_all);
    for t=1:length(Prediction_phenotype_table)
        Merged_phenotype_table=[Merged_phenotype_table;Prediction_phenotype_table{t}];
    end
    
    % Merged_phenotype_table.Grading = char(Merged_phenotype_table.Grading);
    Merged_phenotype_table =sortrows(Merged_phenotype_table,'Gleason_Score','ascend');
    
    %All parsing done
    close all;
    %
    filename_all = strcat(input_path,'All_kits_phenotype_table.csv');
    writetable(Merged_phenotype_table, filename_all);
    
    
    %
    %     % % In case we want to resume analysis from CSV
    %     % path_index=1;
    %     % input_path = input_path_list(path_index);
    %     % filename_all = strcat(input_path,'All_kits_phenotype_table.csv');
    %     % Merged_phenotype_table = readtable(filename_all,'PreserveVariableNames',true);
    %     % name_list_all=Merged_phenotype_table.Properties.VariableNames;
    %     % index_list = 1:length(name_list_all);
    %
    %     folder_scatter_plot  = strcat(input_path,'prediction_correlation_plots/');
    %
    %     if(~isfolder(folder_scatter_plot))
    %         mkdir(folder_scatter_plot);
    %     end
    %
    %     % Correlation analysis
    %     fprintf('Correlation analysis...\n');
    %     analyse_correlation_on_all_phenotypes(folder_scatter_plot,Merged_phenotype_table);
    %
    %     % Scatter Heatmap using date informations
    %     parse_csv_and_analyse_tissue_block_age(folder_scatter_plot,Merged_phenotype_table);
    %
    %     %%Scatter Heatmap using recurrence
    %     parse_csv_and_analyse_tissue_recurrence(folder_scatter_plot,Merged_phenotype_table);
    %
    %     %%Scatter Heatmap using recurrence
    %     parse_csv_and_analyse_tissue_grading(folder_scatter_plot,Merged_phenotype_table);
    %
    %
    %     %Bar plots and t-tests
    %     fprintf('Bar plots and t tests...\n');
    %     fprintf('Bar plots ...\n');
    %     %         Bar and box plots
    %     column_index_list_bar= index_list(and(~contains(name_list_all,'neighbour'),or( contains(name_list_all,'mean_vector_mean'),or( contains(name_list_all,'count'),or( contains(name_list_all,'tissue'),or(contains(name_list_all,'percentage'),contains(name_list_all,'density')))))));
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged');
    %
    %
    %     column_index_list_bar=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mean'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mean'))))))); %Only  +ves and mean phenotypes
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_mean');
    %
    %
    %     column_index_list_bar=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_median'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_median'))))))); %Only  +ves and median phenotypes
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_median');
    %
    %     column_index_list_bar=  index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mode'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mode'))))))); %Only  +ves and median phenotypes
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_mode');
    %
    %     %     %Spatial
    %     column_index_list_bar=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_spatial_mean_of_min');
    %
    %     column_index_list_bar=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'mean_of_neighbour_density_mm'))); %PDL1 kits spatial
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_spatial_mean_of_neighbour_density_mm');
    %
    %     column_index_list_bar=  index_list(and(contains(name_list_all,'PDL1'),contains(name_list_all,'median_of_neighbour_density_mm'))); %PDL1 kits spatial
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_spatial_median_of_neighbour_density_mm');
    %
    %     column_index_list_bar=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_spatial_mean_of_mean');
    %
    %     column_index_list_bar=  index_list(contains(name_list_all,'median_of_min')); %All 3 kits spatial
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_spatial_median_of_min');
    %
    %     column_index_list_bar=  index_list(contains(name_list_all,'mode_of_min')); %All 3 kits spatial
    %     parse_csv_and_bar_plot_across_classes(input_path,Merged_phenotype_table,column_index_list_bar,'All_kits_merged_spatial_mode_of_min');
    %
    %     fprintf('T tests...\n');
    %     %     All kits t-test: density
    %     column_index_list_t_test=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
    %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged');
    %
    % %     %         All kits t-test: mean of mean cell intensity
    % %     column_index_list_t_test=    index_list(and(~contains(name_list_all,'_DAPI_mean'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mean'))))); %Only  +ves and mean phenotypes
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_mean');
    % %
    % %     %         All kits t-test: median of mean cell intensity
    % %     column_index_list_t_test=    index_list(and(~contains(name_list_all,'_DAPI_median'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_median'))))); %Only  +ves and median phenotypes
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_median');
    % %
    % %     %         All kits t-test: median of mean cell intensity
    % %     column_index_list_t_test=    index_list(and(~contains(name_list_all,'_DAPI_mode'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mode'))))); %Only  +ves and mode phenotypes
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_mode');
    % %
    % %     %         All kits t-test: mean of mean cell intensity
    % %     column_index_list_t_test=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mean'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mean'))))))); %Only  +ves and mean phenotypes
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_mean');
    % %
    % %     %         All kits t-test: median of mean cell intensity
    % %     column_index_list_t_test=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_median'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_median'))))))); %Only  +ves and median phenotypes
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_median');
    % %
    % %     %         All kits t-test: mode of mean cell intensity
    % %     column_index_list_t_test=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'_DAPI_mode'),and(~contains(name_list_all,'vector'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'_mode'))))))); %Only  +ves and mode phenotypes
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_mode');
    %
    %     column_index_list_t_test=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
    %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_spatial_mean_of_min');
    %
    %     column_index_list_t_test=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3  kits spatial
    %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_spatial_mean_of_neighbour_density_mm');
    %
    % %     column_index_list_t_test=  index_list(contains(name_list_all,'median_of_neighbour_density_mm')); %All 3 kits spatial
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_spatial_median_of_neighbour_density_mm');
    % %
    % %     column_index_list_t_test=  index_list(contains(name_list_all,'mode_of_neighbour_density_mm')); %All 3 kits spatial
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_spatial_mode_of_neighbour_density_mm');
    % %
    % %     column_index_list_t_test=  index_list(contains(name_list_all,'median_of_min')); %All 3 kits spatial
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_spatial_median_of_min');
    % %
    % %     column_index_list_t_test=  index_list(contains(name_list_all,'mode_of_min')); %All 3 kits spatial
    % %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_spatial_mode_of_min');
    %
    %     column_index_list_t_test=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
    %     parse_csv_and_t_test(input_path,Merged_phenotype_table,column_index_list_t_test,'All_kits_merged_spatial_mean_of_mean');
    
    tEnd = toc(tStart);
    fprintf('All Qupath feature analysis done for all images in: %s for slides.\n', convert_tic_to_time(tEnd));
end
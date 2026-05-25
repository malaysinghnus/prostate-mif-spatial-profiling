%Script to plot trend plots  for all phenotypes in various detection method
%and grading groups.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021

clear all;
close all; clc;


tStart = tic;

in_path= 'F:\OneDrive\tem\figure_plots_trends\';
significant_path_root ='F:\OneDrive\tem\figure_plots\';

function_params.type='tophat';
function_params.disk_radius=27;
function_params.smooth=2;

in_folder_list= dir(in_path);
for in_folder_index = 3:length(in_folder_list)
    
    path = strcat(in_path,filesep, in_folder_list(in_folder_index).name,filesep);
    if(isfolder(path))
        switch in_folder_list(in_folder_index).name
            case 'Manual_GMM'
                detection_method_name = 'Original QPTIFF and Manual GMM';
            case 'TopHat_moments'
                detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments');
            case 'TopHat_moments_tri_first_non_zero'
                detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero');
            case 'TopHat_mu_3sigma'
                detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma');
            case 'TopHat_mu_3sigma_moderate'
                detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate');
            case 'TopHat_mu_3sigma_strong'
                detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong');
            case 'TopHat_rosin_non_zero'
                detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero');
                
        end
        
        folder_list= dir(path);
        for folder_index = 3:length(folder_list)
            folder_name = strcat(path,filesep, folder_list(folder_index).name,filesep);
            if(isfolder(folder_name))
                
                switch folder_list(folder_index).name
                    case {'across_grading_HE_G3','across_metastasis_HE_G3','across_recurrence_HE_G3'}
                        detection_method_name_title = strcat(detection_method_name,': HE G3');
                        significant_path_root2 = strcat(significant_path_root,in_folder_list(in_folder_index).name, '_HE_G3_significant_pairwise_phenotype_name_');
                        
                    case {'across_grading_HE_G4','across_metastasis_HE_G4','across_recurrence_HE_G4'}
                        detection_method_name_title = strcat(detection_method_name,': HE G4');
                        significant_path_root2 = strcat(significant_path_root,in_folder_list(in_folder_index).name, '_HE_G4_significant_pairwise_phenotype_name_');
                        
                    case {'across_grading_HE_G5','across_metastasis_HE_G5','across_recurrence_HE_G5'}
                        detection_method_name_title = strcat(detection_method_name,': HE G5');
                        significant_path_root2 = strcat(significant_path_root,in_folder_list(in_folder_index).name, '_HE_G5_significant_pairwise_phenotype_name_');
                        
                    case {'across_grading_HE_Normal','across_metastasis_HE_Normal','across_recurrence_HE_Normal'}
                        detection_method_name_title = strcat(detection_method_name,': HE Normal');
                        significant_path_root2 = strcat(significant_path_root,in_folder_list(in_folder_index).name, '_HE_Normal_significant_pairwise_phenotype_name_');
                        
                    case {'across_grading_HE_Stroma','across_metastasis_HE_Stroma','across_recurrence_HE_Stroma'}
                        detection_method_name_title = strcat(detection_method_name,': HE Stroma');
                        significant_path_root2 = strcat(significant_path_root,in_folder_list(in_folder_index).name, '_HE_Stroma_significant_pairwise_phenotype_name_');
                        
                    case {'across_grading_WSI','across_prediction_WSI','across_metastasis_WSI','across_recurrence_WSI'}
                        detection_method_name_title = strcat(detection_method_name,': WSI');
                        significant_path_root2 = strcat(significant_path_root,in_folder_list(in_folder_index).name, '_significant_pairwise_phenotype_name_');
                end
                
                switch folder_list(folder_index).name
                    case {'across_grading_HE_G3','across_grading_HE_G4', 'across_grading_HE_G5', 'across_grading_HE_Normal', 'across_grading_HE_Stroma', 'across_grading_WSI'}
                        class_type='Grading (Gleason Score)';
                        
                    case {'across_metastasis_HE_G3','across_metastasis_HE_G4', 'across_metastasis_HE_G5', 'across_metastasis_HE_Normal', 'across_metastasis_HE_Stroma', 'across_metastasis_WSI'}
                        class_type='Metastasis';
                        
                    case {'across_recurrence_HE_G3','across_recurrence_HE_G4', 'across_recurrence_HE_G5', 'across_recurrence_HE_Normal', 'across_recurrence_HE_Stroma', 'across_recurrence_WSI'}
                        class_type='Recurrence';
                        
                    case 'across_prediction_WSI'
                        class_type='HE Prediction';
                        
                end
                
                
                
                csv_list= dir(folder_name);
                for csv_index = 3:length(csv_list)
                    if(contains(csv_list(csv_index).name,'.csv'))
                        csv_name = strcat(folder_name,filesep, csv_list(csv_index).name);
                        
                        output_folder=strcat(folder_name,filesep);
                        fprintf('\nReading file:%s\nDetection Method Name:\n%s\nClass Type: %s\n',csv_name,detection_method_name_title,class_type);
                        phenotype_table_all_use = readtable(csv_name,'PreserveVariableNames',true);
                        
                        name_list_all=phenotype_table_all_use.Properties.VariableNames;
                        index_list = 1:length(name_list_all);
                        
                        %
                        % % Corelation matrix heatmaps
                        switch class_type
                            case {'Grading (Gleason Score)','HE Prediction'}
                                %Do nothing as already done
                                % %
                                % % %                                 Corelation matrix heatmaps
                                % %                                 kit_group= ''; %All Information with 87 cell density and 158x3 spatial features
                                % %
                                % %                                 column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                % %
                                % %
                                % %                                 %%Corelation matrix heatmaps in individual kits
                                % %
                                % %
                                % %                                 kit_group= 'Ultivue_Only';
                                % %                                 column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                % %                                 spatial_phenotype_index_list_PDL1 = [16:19,23,25];
                                % %                                 spatial_phenotype_index_list_temp = [16:21,23,26];
                                % %                                 spatial_phenotype_index_list_PD1 = spatial_phenotype_index_list_temp+29;
                                % %                                 spatial_phenotype_index_list_temp = [16:23,26];
                                % %                                 spatial_phenotype_index_list_Tact = spatial_phenotype_index_list_temp+58;
                                % %                                 spatial_phenotype_index_list_Ultivue = [spatial_phenotype_index_list_PDL1,spatial_phenotype_index_list_PD1,spatial_phenotype_index_list_Tact];
                                % %
                                % %                                 column_index_list_all = column_index_list_all(spatial_phenotype_index_list_Ultivue);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                % %
                                % %
                                % %
                                % %                                 kit_group= 'PDL1_Only';
                                % %
                                % %                                 column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                % %                                 column_index_list_all = column_index_list_all(spatial_phenotype_index_list_PDL1);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(1:30);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(1:30);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(1:30);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 kit_group= 'PD1_Only';
                                % %                                 column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                % %                                 column_index_list_all = column_index_list_all(spatial_phenotype_index_list_PD1);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(31:86);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(31:86);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(31:86);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                % %
                                % %
                                % %                                 kit_group= 'Tact_Only';
                                % %                                 column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                % %                                 column_index_list_all = column_index_list_all(spatial_phenotype_index_list_Tact);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(87:158);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(87:158);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                % %
                                % %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                % %                                 column_index_list_all = column_index_list_all(87:158);
                                % %                                 parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                %
                            case {'Recurrence','Metastasis'}
                                
                                
                                %
                                %                                 %                         Corelation matrix heatmaps
                                kit_group= ''; %All Information with 87 cell density and 158x3 spatial features
                                
                                column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                
                                
                                %%Corelation matrix heatmaps in individual kits
                                
                                
                                kit_group= 'Ultivue_Only';
                                column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                spatial_phenotype_index_list_PDL1 = [16:19,23,25];
                                spatial_phenotype_index_list_temp = [16:21,23,26];
                                spatial_phenotype_index_list_PD1 = spatial_phenotype_index_list_temp+29;
                                spatial_phenotype_index_list_temp = [16:23,26];
                                spatial_phenotype_index_list_Tact = spatial_phenotype_index_list_temp+58;
                                spatial_phenotype_index_list_Ultivue = [spatial_phenotype_index_list_PDL1,spatial_phenotype_index_list_PD1,spatial_phenotype_index_list_Tact];
                                
                                column_index_list_all = column_index_list_all(spatial_phenotype_index_list_Ultivue);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                
                                
                                
                                kit_group= 'PDL1_Only';
                                
                                column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                column_index_list_all = column_index_list_all(spatial_phenotype_index_list_PDL1);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(1:30);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(1:30);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(1:30);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                
                                kit_group= 'PD1_Only';
                                column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                column_index_list_all = column_index_list_all(spatial_phenotype_index_list_PD1);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(31:86);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(31:86);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(31:86);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                
                                
                                kit_group= 'Tact_Only';
                                column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                column_index_list_all = column_index_list_all(spatial_phenotype_index_list_Tact);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(87:158);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(87:158);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,kit_group);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                column_index_list_all = column_index_list_all(87:158);
                                parse_csv_and_condensed_correlation_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,kit_group);
                                %                                 %
                                %                                 %
                        end
                        %
                        %
                        %                         % % Box plot with trend and group GS >=8 into one for across grading groups only
                        %                         switch class_type
                        %                             case 'Grading (Gleason Score)'
                        %                                 %Do nothing this time already done
                        %                                 %
                        %                                 %
                        %                                 %                                 column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                        %                                 %                                 significant_csv_path = strcat(significant_path_root2,'density_pvalue_data.csv');
                        %                                 %                                 significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                                 %                                 parse_csv_and_condensed_trend_violin_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %                                 %
                        %                                 %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                        %                                 %                                 significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_mean_pvalue_data.csv');
                        %                                 %                                 significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                                 %                                 parse_csv_and_condensed_trend_violin_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %                                 %
                        %                                 %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                        %                                 %                                 significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_min_pvalue_data.csv');
                        %                                 %                                 significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                                 %                                 parse_csv_and_condensed_trend_violin_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %                                 %
                        %                                 %                                 column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                        %                                 %                                 significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_neighbour_density_mm_pvalue_data.csv');
                        %                                 %                                 significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                                 %                                 parse_csv_and_condensed_trend_violin_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %                             otherwise
                        %                                 %do nothing
                        %                         end
                        %
                        % % Box plot with trend and colored scatter
                        switch class_type
                            case {'Grading (Gleason Score)','HE Prediction'}
                                %Do nothing
                                %
                                % %                                 Box plot with trend and colored scatter
                                % %                                 Already plotted for grading and predictions
                                %                         column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                %                         significant_csv_path = strcat(significant_path_root2,'density_pvalue_data.csv');
                                %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                %                         parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                %
                                %
                                %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                %                         significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_mean_pvalue_data.csv');
                                %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                %                         parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                %
                                %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                %                         significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_min_pvalue_data.csv');
                                %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                %                         parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                %
                                %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                %                         significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_neighbour_density_mm_pvalue_data.csv');
                                %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                %                         parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                %
                            case {'Recurrence','Metastasis'}
                                %                                     Box plot with trend and colored scatter
                                %                                 Already plotted for grading and predictions
                                column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                                significant_csv_path = strcat(significant_path_root2,'density_pvalue_data.csv');
                                significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                                significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_mean_pvalue_data.csv');
                                significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                                significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_min_pvalue_data.csv');
                                significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                
                                column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                                significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_neighbour_density_mm_pvalue_data.csv');
                                significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                                parse_csv_and_condensed_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                                
                                
                                
                        end
                        
                        
                        
                        %Box plot with trend, no scatter
                        %Not so useful
                        %                         column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                        %                         significant_csv_path = strcat(significant_path_root2,'density_pvalue_data.csv');
                        %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                         parse_csv_and_condensed_trend_box_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %
                        %
                        %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                        %                         significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_mean_pvalue_data.csv');
                        %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                         parse_csv_and_condensed_trend_box_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %
                        %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                        %                         significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_min_pvalue_data.csv');
                        %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                         parse_csv_and_condensed_trend_box_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %
                        %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                        %                         significant_csv_path = strcat(significant_path_root2,'spatial_mean_of_neighbour_density_mm_pvalue_data.csv');
                        %                         significant_phenotype_table_all_use = readtable(significant_csv_path,'PreserveVariableNames',true);
                        %                         parse_csv_and_condensed_trend_box_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title,significant_phenotype_table_all_use);
                        %
                        %Bar/Box/Line Trend plots
                        %Not so useful
                        %                         column_index_list_all=    index_list(and(~contains(name_list_all,'pair'),and(~contains(name_list_all,'neighbour'),and(~contains(name_list_all,'Negative'),contains(name_list_all,'density'))))); %Only  +ves and density phenotypes
                        %                         parse_csv_and_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_density',class_type,detection_method_name_title);
                        %
                        %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_mean')); %All 3 kits spatial
                        %                         parse_csv_and_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_mean',class_type,detection_method_name_title);
                        %
                        %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_min')); %All 3 kits spatial
                        %                         parse_csv_and_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_min',class_type,detection_method_name_title);
                        %
                        %                         column_index_list_all=  index_list(contains(name_list_all,'mean_of_neighbour_density_mm')); %All 3 kits spatial
                        %                         parse_csv_and_trend_plot(output_folder,phenotype_table_all_use,column_index_list_all,'All_kits_spatial_mean_of_neighbour_density_mm',class_type,detection_method_name_title);
                        
                        
                    end
                end
            end
        end
    end
end
tEnd = toc(tStart);
fprintf('Done for all images, time taken (hh:mm::ss) %s.\n', convert_tic_to_time(tEnd));
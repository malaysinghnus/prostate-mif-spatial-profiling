%Script to plot trend plots  for all phenotypes in various detection method
%and grading groups.

% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2021
clear all;
close all; clc;


tStart = tic;

in_path= 'C:\Patient_trends_Multiplex_PCa\';
output_path  ='C:\Patient_trends_Multiplex_PCa\';

function_params.type='tophat';
function_params.disk_radius=27;
function_params.smooth=2;


kit_names{1} ='All_kits_density';
kit_names{2}= 'All_kits_spatial_mean_of_mean';
kit_names{3}= 'All_kits_spatial_mean_of_min';
kit_names{4}= 'All_kits_spatial_mean_of_neighbour_density_mm';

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
        output_folder = strcat(output_path,filesep, in_folder_list(in_folder_index).name);
        
        folder_list= dir(path);
        for folder_index = 3:length(folder_list)
            folder_name = strcat(path,filesep, folder_list(folder_index).name,filesep);
            if(isfolder(folder_name))
                if(contains(folder_list(folder_index).name,'across_prediction_WSI'))
                    csv_list= dir(folder_name);
                    for csv_index = 3:length(csv_list)
                        if(contains(csv_list(csv_index).name,'.csv'))
                            csv_name = strcat(folder_name,filesep, csv_list(csv_index).name);
                            fprintf('\nReading file:%s\n\n',csv_name);
                            phenotype_table_all_use = readtable(csv_name,'PreserveVariableNames',true);
                            GS_list = sort(unique(phenotype_table_all_use.Gleason_Score));
                            for GS_id = 1:length(GS_list)
                                class_name =GS_list{GS_id};
                                rows_index = (string(cell2mat(phenotype_table_all_use.Gleason_Score)) == string(class_name));
                                features_table = phenotype_table_all_use(rows_index,:);
                                %                                 fprintf('Table extracted\n');
                                
                                tStrart_Grade = tic;
                                parse_and_plot_patient_wise_trend(features_table, class_name,output_folder,kit_names,detection_method_name);                                
                                tEnd_grade = toc(tStrart_Grade);
                                fprintf('Done for one GS group, time taken (hh:mm::ss) %s.\n', convert_tic_to_time(tEnd_grade));
                            end
                        end
                    end
                end
            end
        end
    end
end
tEnd = toc(tStart);
fprintf('Done for extracted data, time taken (hh:mm::ss) %s.\n', convert_tic_to_time(tEnd));
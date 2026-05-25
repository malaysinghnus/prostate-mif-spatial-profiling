%Script to plot trend plots  for all phenotypes in various detection method
%and grading groups.

% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2022
clear all;
close all; clc;


tStart = tic;

in_path= 'C:\Patient_trends_Multiplex_PCa\';
output_path  ='C:\Patient_trends_Multiplex_PCa\';

function_params.type='tophat';
function_params.disk_radius=27;
function_params.smooth=2;


in_folder_list= dir(in_path);
for in_folder_index = [4,3]% Rosin then moments %3:length(in_folder_list)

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
                if(~contains(folder_list(folder_index).name,'across_prediction_WSI'))
                    mat_list= dir([folder_name '*.mat']);

                    group_8_and_9 = false;
                    parse_saved_patient_trend_mat(folder_name,mat_list,group_8_and_9);
                    group_8_and_9 = true;
                    parse_saved_patient_trend_mat(folder_name,mat_list,group_8_and_9);

                    close all;
                end
            end
        end
    end
end
tEnd = toc(tStart);
fprintf('Done for extracted data, time taken (hh:mm::ss) %s.\n', convert_tic_to_time(tEnd));
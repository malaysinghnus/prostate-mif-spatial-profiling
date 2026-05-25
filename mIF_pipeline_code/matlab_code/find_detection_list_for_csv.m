% Function to find all the detected phenotypes idx using various methods
% INPUT
% path_to_qptiff: Path to QPTIFF file
% OUTPUT
% index_vector_merged: Merging all detection using and() for visualization
% idx_list: idx_ultivue list using various methods
% name_list: name of methods
% file_name_list: filenames for saving
%
% Steps:
% 1)Find the list mat files saved for phenotype detections
% 2) Read the file for idx
% 3) Return the variables.
%
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [threshold_automated_list,name_list,file_name_list] = find_detection_list_for_csv (path_to_qptiff)

    list= dir([path_to_qptiff '*.mat' ]);
    counter =1;

    for idx  = 1:length(list)
        mat_name = list(idx).name;

        if(~or(contains(mat_name,'ultivue_max_entropy'), contains(mat_name,'ultivue_otsu')))
            
            if(contains(mat_name,'plot_ultivue'))
                if(or(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_strong_ultivue_data_stats.mat'),...
                    or(or(contains(mat_name,'ultivue_top_hat_27_moments_ultivue_data_stats.mat'), ...
                        contains(mat_name,'ultivue_top_hat_27_rosin_non_zero_ultivue_data_stats.mat')),or(or(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_ultivue_data_stats.mat'),...
                        contains(mat_name,'ultivue_top_hat_27_mu_3sigma_moderate_ultivue_data_stats.mat')),contains(mat_name,'ultivue_top_hat_27_moments_tri_first_non_zero_ultivue_data_stats.mat')))))
                
                mat_full_name = strcat(path_to_qptiff,filesep,mat_name);
                
                load(mat_full_name,'threshold_automated');
                threshold_automated_list{counter}.threshold_automated = threshold_automated;                
                
                if(contains(mat_name,'ultivue_top_hat_27_moments_ultivue_data_stats.mat'))
                    str_name='Blur TopHat(\sigma,r): (2.00,27) and Moments';
                    str_file_name='top_hat_27_moments';
                end
                
                if(contains(mat_name,'ultivue_top_hat_27_rosin_non_zero_ultivue_data_stats.mat'))
                    str_name='Blur TopHat(\sigma,r): (2.00,27) and Rosin Non Zero';
                    str_file_name='top_hat_27_rosin_non_zero';
                end
                
                
                if(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_ultivue_data_stats.mat'))
                    str_name='Blur TopHat(\sigma,r): (2.00,27) and \mu + 3\sigma';
                    str_file_name='top_hat_27_mu_3sigma';
                end
                
                if(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_moderate_ultivue_data_stats.mat'))
                    str_name='Blur TopHat(\sigma,r): (2.00,27) and \mu + 3\sigma Moderate';
                    str_file_name='top_hat_27_mu_3sigma_moderate';
                end
                
                if(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_strong_ultivue_data_stats.mat'))
                    str_name='Blur TopHat(\sigma,r): (2.00,27) and \mu + 3\sigma Strong';
                    str_file_name='top_hat_27_mu_3sigma_strong';
                end
                
                if(contains(mat_name,'ultivue_top_hat_27_moments_tri_first_non_zero_ultivue_data_stats.mat'))
                    str_name='Blur TopHat(\sigma,r): (2.00,27) and Moments Tri First Non Zero';
                    str_file_name='top_hat_27_moments_tri_first_non_zero';
                end
                
                name_list{counter} = str_name;
                file_name_list{counter} = str_file_name;
                fprintf('Loading %s\n',mat_name);
                fprintf('Method Name: %s\n',str_name);
                fprintf('Filename: %s\n',str_file_name);
                counter = counter+1;
                end
            end

        end
    end
    counter = counter-1;

    fprintf("Channel wise overlapping detections across following methods\n");

    for idx = 1:counter
        fprintf("%s\n",name_list{idx});
    end
    
    fprintf("\n");
%     %Now finding merged channels 2 to 5. channel 1 is dapi and placeholder
%     for channel_index =2:5
%         temp_idx_ultivue = threshold_automated_list{1}.idx_ultivue;
%         %channel channel_index
%         result_temp = true(length(temp_idx_ultivue),1);
%         for idx = 1:counter
%             X = threshold_automated_list{idx}.idx_ultivue;
%             temp  = (X==channel_index);
%             result_temp = and(result_temp,temp);
%         end
%         index_vector_merged{channel_index-1} = result_temp;
%         fprintf('Channel:%d, Merged Cell Count: %d\n',channel_index,sum(result_temp(:)));
%     end
    close all;
end

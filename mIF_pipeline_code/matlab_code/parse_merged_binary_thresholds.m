%Function to parse top cell pixel histogram data and return row vector for table.
%INPUT
% slideID: slide ID
% kit_name: name of kit
% channel_name: channel name
% nuclei_information:
% threshold_automated_list:
% name_list:
% file_name_list:

%OUTPUT
% row_WSI as defined in WSI_names vector

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function row_WSI = parse_merged_binary_thresholds(slideID, kit_name, channel_name,channel_index,nuclei_information,improved_nuclei_Measurements,threshold_automated_list,file_name_list)
% 
%     WSI_names=["Slide_ID","kit_name", "channel_name",...
%         "Metric_type",...
%         "Improved_WSI_Cell_Moments","Improved_WSI_Cell_Rosin_non_zero","Improved_WSI_Cell_Mu_3sigma","Improved_WSI_Cell_Mu_3sigma_Moderate","Improved_WSI_Cell_Mu_3sigma_Strong","Improved_WSI_Cell_Moments_Tri_First_non_zero",...
%         "Improved_WSI_Cell_Count_Moments","Improved_WSI_Cell_Count_Rosin_non_zero","Improved_WSI_Cell_Count_Mu_3sigma","Improved_WSI_Cell_Count_Mu_3sigma_Moderate","Improved_WSI_Cell_Count_Mu_3sigma_Strong","Improved_WSI_Cell_Count_Moments_Tri_First_non_zero",...
%         "Improved_WSI_Cell_Percentage_Moments","Improved_WSI_Cell_Percentage_Rosin_non_zero","Improved_WSI_Cell_Percentage_Mu_3sigma","Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate","Improved_WSI_Cell_Percentage_Mu_3sigma_Strong","Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero",...
%         "Improved_WSI_Cell_Density_Moments","Improved_WSI_Cell_Density_Rosin_non_zero","Improved_WSI_Cell_Density_Mu_3sigma","Improved_WSI_Cell_Density_Mu_3sigma_Moderate","Improved_WSI_Cell_Density_Mu_3sigma_Strong","Improved_WSI_Cell_Density_Moments_Tri_First_non_zero"];

    row_WSI{1} = slideID;
    row_WSI{2} = kit_name;
    row_WSI{3} = channel_name;
    row_WSI{4} = 'mean';

    list_temp = [improved_nuclei_Measurements{channel_index}.MeanIntensity];

    for ii = 5:28
        row_WSI{ii}=NaN;
    end

    for idx =1:length(file_name_list)
        switch lower(file_name_list{idx})
            case 'top_hat_27_moments'
                row_WSI{5} = threshold_automated_list{idx}.threshold_automated(channel_index);
                list_index = list_temp >threshold_automated_list{idx}.threshold_automated(channel_index);
                count = sum(list_index(:));
                percentage = 100*count/nuclei_information.nuclei_count;
                density = count/nuclei_information.total_tissue_area_in_mm;
                row_WSI{11} = count;
                row_WSI{17} = percentage;
                row_WSI{23} = density;

            case 'top_hat_27_rosin_non_zero'
                row_WSI{6} = threshold_automated_list{idx}.threshold_automated(channel_index);
                list_index = list_temp >threshold_automated_list{idx}.threshold_automated(channel_index);
                count = sum(list_index(:));
                percentage = 100*count/nuclei_information.nuclei_count;
                density = count/nuclei_information.total_tissue_area_in_mm;
                row_WSI{12} = count;
                row_WSI{18} = percentage;
                row_WSI{24} = density;
                
            case 'top_hat_27_mu_3sigma'
                row_WSI{7} = threshold_automated_list{idx}.threshold_automated(channel_index);
                list_index = list_temp >threshold_automated_list{idx}.threshold_automated(channel_index);
                count = sum(list_index(:));
                percentage = 100*count/nuclei_information.nuclei_count;
                density = count/nuclei_information.total_tissue_area_in_mm;
                row_WSI{13} = count;
                row_WSI{19} = percentage;
                row_WSI{25} = density;
            
            case 'top_hat_27_mu_3sigma_moderate'
                row_WSI{8} = threshold_automated_list{idx}.threshold_automated(channel_index);
                list_index = list_temp >threshold_automated_list{idx}.threshold_automated(channel_index);
                count = sum(list_index(:));
                percentage = 100*count/nuclei_information.nuclei_count;
                density = count/nuclei_information.total_tissue_area_in_mm;
                row_WSI{14} = count;
                row_WSI{20} = percentage;
                row_WSI{26} = density;


            case 'top_hat_27_mu_3sigma_strong'
                row_WSI{9} = threshold_automated_list{idx}.threshold_automated(channel_index);
                list_index = list_temp >threshold_automated_list{idx}.threshold_automated(channel_index);
                count = sum(list_index(:));
                percentage = 100*count/nuclei_information.nuclei_count;
                density = count/nuclei_information.total_tissue_area_in_mm;
                row_WSI{15} = count;
                row_WSI{21} = percentage;
                row_WSI{27} = density;

            
            case   'top_hat_27_moments_tri_first_non_zero'
                row_WSI{10} = threshold_automated_list{idx}.threshold_automated(channel_index);
                list_index = list_temp >threshold_automated_list{idx}.threshold_automated(channel_index);
                count = sum(list_index(:));
                percentage = 100*count/nuclei_information.nuclei_count;
                density = count/nuclei_information.total_tissue_area_in_mm;
                row_WSI{16} = count;
                row_WSI{22} = percentage;
                row_WSI{28} = density;
                
        end
    end
end


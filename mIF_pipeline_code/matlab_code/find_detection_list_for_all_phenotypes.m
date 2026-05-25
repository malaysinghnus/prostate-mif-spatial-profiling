% Function to find all the detected phenotypes idx using various methods
% INPUT
% path_to_qptiff: Path to QPTIFF file
% OUTPUT
% index_vector_merged: Merging all detection using and() for visualization
% idx_list: idx_inclusive list using various methods
% name_list: name of methods
% file_name_list: filenames for saving
%
% Steps:
% 1)Find the list mat files saved for phenotype detections
% 2) Read the file for idx
% 3) Return the variables.
%
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [index_vector_merged,idx_list,name_list,file_name_list]  = find_detection_list_for_all_phenotypes (path_to_qptiff,original_nuclei_Measurements,improved_nuclei_Measurements,sample_count,threshold_list,phenotype_name)

    list= dir([path_to_qptiff '*.mat' ]);
    counter =1;


    channel_data_2 = [original_nuclei_Measurements{2}.MeanIntensity];
    nuclei_count = length(channel_data_2);
    
    
    str_name='Manual GMM';
    str_file_name='manual_gmm';



    %Define idx_inclusive
    phenotype_index= compute_all_phenotype_id(original_nuclei_Measurements,threshold_list,phenotype_name);
    
    idx_list{counter}.phenotype_index = phenotype_index;
    
    threshold_automated_list{counter}.threshold_automated = threshold_list;
    
    name_list{counter} = str_name;
    file_name_list{counter} = str_file_name;
    fprintf('Method Name: %s\n',str_name);
    fprintf('Filename: %s\n',str_file_name);
    counter = counter+1;
    
    clear idx_inclusive;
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
                    %Define idx_inclusive
                    phenotype_index = compute_all_phenotype_id(improved_nuclei_Measurements,threshold_automated,phenotype_name);

                    idx_list{counter}.phenotype_index = phenotype_index;                    
                    threshold_automated_list{counter}.threshold_automated = threshold_automated;
                    clear idx_inclusive;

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
    
    %Now finding merged channels 2 to 5. channel 1 is dapi and placeholder
    for phen_iterator =1:30
        
        result_temp = true(nuclei_count,1);
        for idx = 1:counter
            temp  = idx_list{idx}.phenotype_index{phen_iterator};
            result_temp = and(result_temp,temp);            
        end


        switch phen_iterator
            case {1,2,3,4}
                list_temp = [improved_nuclei_Measurements{phen_iterator+1}.MeanIntensity];
            case {5,20}
                list_temp = [improved_nuclei_Measurements{2}.MeanIntensity];
                list_temp2 = [improved_nuclei_Measurements{3}.MeanIntensity];
                list_temp = list_temp+list_temp2;
                
            case {6,21}
                list_temp = [improved_nuclei_Measurements{2}.MeanIntensity];
                list_temp2 = [improved_nuclei_Measurements{4}.MeanIntensity];
                list_temp = list_temp+list_temp2;
                
                
            case {7,22}
                list_temp = [improved_nuclei_Measurements{2}.MeanIntensity];
                list_temp2 = [improved_nuclei_Measurements{5}.MeanIntensity];
                list_temp = list_temp+list_temp2;
                
            case {8,23}
                list_temp = [improved_nuclei_Measurements{3}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{4}.MeanIntensity];
                list_temp = list_temp+list_temp2;
                
            case {9,24}
                list_temp = [improved_nuclei_Measurements{3}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{5}.MeanIntensity];
                list_temp = list_temp+list_temp2;
                
            case {10,25}
                list_temp = [improved_nuclei_Measurements{4}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{5}.MeanIntensity];
                list_temp = list_temp+list_temp2;
            
            case {11,26}
                list_temp = [improved_nuclei_Measurements{2}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{3}.MeanIntensity];
                list_temp3 = [improved_nuclei_Measurements{4}.MeanIntensity];
                list_temp = list_temp+list_temp2+list_temp3;
            
            
            case {12,27}
                list_temp = [improved_nuclei_Measurements{2}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{3}.MeanIntensity];
                list_temp3 = [improved_nuclei_Measurements{5}.MeanIntensity];
                list_temp = list_temp+list_temp2+list_temp3;
            
            case {13,28}
                list_temp = [improved_nuclei_Measurements{3}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{4}.MeanIntensity];
                list_temp3 = [improved_nuclei_Measurements{5}.MeanIntensity];
                list_temp = list_temp+list_temp2+list_temp3;
            
            case {14,29}
                list_temp = [improved_nuclei_Measurements{2}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{4}.MeanIntensity];
                list_temp3 = [improved_nuclei_Measurements{5}.MeanIntensity];
                list_temp = list_temp+list_temp2+list_temp3;
                                
            case {15,30}
                list_temp = [improved_nuclei_Measurements{2}.MeanIntensity];                
                list_temp2 = [improved_nuclei_Measurements{3}.MeanIntensity];                
                list_temp3 = [improved_nuclei_Measurements{4}.MeanIntensity];
                list_temp4 = [improved_nuclei_Measurements{5}.MeanIntensity];
                list_temp = list_temp+list_temp2+list_temp3+list_temp4;
                
            case {16,17,18,19}
                list_temp = [improved_nuclei_Measurements{phen_iterator-14}.MeanIntensity];
            
                
        end
        
        temp_table= table((1:nuclei_count)',list_temp,'VariableNames',{'Index','Mean'});
        sorted_table = sortrows(temp_table,'Mean','descend');
        index_select_via_and = find(result_temp);
        selected_mean= temp_table.Mean(index_select_via_and);
        temp_table2= table(index_select_via_and,selected_mean,'VariableNames',{'Index','Mean'});
        sorted_table2 = sortrows(temp_table2,'Mean','descend');
        
        if(height(sorted_table2)>sample_count)
            if(height(sorted_table2)>(1001+sample_count))                
                index_select_via_value = sorted_table2.Index([1,1001:(1001+sample_count-2)]);
            else
                 index_select_via_value = sorted_table2.Index(1:sample_count);
            end
            result_temp= false(nuclei_count,1);
            result_temp(index_select_via_value) = true;

            %             index_vector_merged{channel_index-1} = result_temp4;
        else
            %Just chose the brightest cells
            index_select_via_value = sorted_table.Index(1:(sample_count-height(sorted_table2)));
            result_temp2 = false(nuclei_count,1);
            result_temp2(index_select_via_value) = true;
            result_temp = or(result_temp,result_temp2);
        end
        index_vector_merged{phen_iterator} = result_temp;

        fprintf('Phenotype ID:%d, Phenotype name: %s, Merged Cell Count: %d, Selected Merged Cell Count: %d\n',phen_iterator,phenotype_name{phen_iterator},length(index_select_via_and),sum(result_temp(:)));
    end

    close all;
end

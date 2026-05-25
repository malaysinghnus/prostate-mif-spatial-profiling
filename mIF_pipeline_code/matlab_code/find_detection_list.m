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

function [index_vector_merged,idx_list,name_list,file_name_list] = find_detection_list (path_to_qptiff,nuclei_Measurements,sample_count)

    list= dir([path_to_qptiff '*.mat' ]);
    counter =1;

    for idx  = 1:length(list)
        mat_name = list(idx).name;

        if(~or(or(contains(mat_name,'ultivue_max_entropy'), contains(mat_name,'ultivue_otsu')), contains(mat_name,'ultivue_data_stats')))

            if(contains(mat_name,'plot_ultivue'))
                %                 if(or(or(or(contains(mat_name,'ultivue.mat'),contains(mat_name,'ultivue_top_hat_27_moments.mat')),or(contains(mat_name,'ultivue_top_hat_27_moments_non_zero.mat'),...
                %                    contains(mat_name,'ultivue_top_hat_27_rosin_non_zero.mat'))),...
                %                     or(or(contains(mat_name,'ultivue_top_hat_27_mu_3sigma.mat'),contains(mat_name,'ultivue_top_hat_27_mu_3sigma_moderate.mat')),contains(mat_name,'ultivue_top_hat_27_moments_tri_first_non_zero.mat'))))

                if(or(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_strong.mat'),or(or(or(contains(mat_name,'ultivue.mat'),contains(mat_name,'ultivue_top_hat_27_moments.mat')),...
                        or(contains(mat_name,'ultivue_top_hat_27_moments_tri_first_non_zero.mat'),contains(mat_name,'ultivue_top_hat_27_rosin_non_zero.mat'))),...
                        or(contains(mat_name,'ultivue_top_hat_27_mu_3sigma.mat'),contains(mat_name,'ultivue_top_hat_27_mu_3sigma_moderate.mat')))))

                    mat_full_name = strcat(path_to_qptiff,filesep,mat_name);

                    load(mat_full_name,'idx_ultivue');
                    idx_list{counter}.idx_ultivue = idx_ultivue;

                    if(contains(mat_name,'ultivue.mat'))
                        str_name='Manual GMM';
                        str_file_name='manual_gmm';
                    end


                    if(contains(mat_name,'ultivue_top_hat_27_moments.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,27) and Moments';
                        str_file_name='top_hat_27_moments';
                    end

                    if(contains(mat_name,'ultivue_top_hat_27_moments_non_zero.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,27) and Moments Non Zero';
                        str_file_name='top_hat_27_moments_non_zero';
                    end

                    if(contains(mat_name,'ultivue_top_hat_27_rosin_non_zero.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,27) and Rosin Non Zero';
                        str_file_name='top_hat_27_rosin_non_zero';
                    end


                    if(contains(mat_name,'ultivue_top_hat_27_mu_3sigma.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,27) and \mu + 3\sigma';
                        str_file_name='top_hat_27_mu_3sigma';
                    end

                    if(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_moderate.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,27) and \mu + 3\sigma Moderate';
                        str_file_name='top_hat_27_mu_3sigma_moderate';
                    end

                    if(contains(mat_name,'ultivue_top_hat_27_mu_3sigma_strong.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,27) and \mu + 3\sigma Strong';
                        str_file_name='top_hat_27_mu_3sigma_strong';
                    end

                    if(contains(mat_name,'ultivue_top_hat_27_moments_tri_first_non_zero.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,27) and Moments Tri First Non Zero';
                        str_file_name='top_hat_27_moments_tri_first_non_zero';
                    end

                    %Don't use following cases from 20210211
                    if(contains(mat_name,'ultivue_local_adaptive_0_5_moments.mat'))
                        str_name='Adaptive Threshold (0.5) and Moments';
                        str_file_name='local_adaptive_0_5_moments';
                    end

                    if(contains(mat_name,'ultivue_local_adaptive_0_2_moments.mat'))
                        str_name='Adaptive Threshold (0.2) and Moments';
                        str_file_name='local_adaptive_0_2_moments';
                    end

                    if(contains(mat_name,'ultivue_top_hat_21_moments.mat'))
                        str_name='TopHat (r=21) and Moments';
                        str_file_name='top_hat_21_moments';
                    end

                    if(contains(mat_name,'ultivue_top_hat_31_moments.mat'))
                        str_name='TopHat (r=31) and Moments';
                        str_file_name='top_hat_31_moments';
                    end



                    if(contains(mat_name,'ultivue_top_hat_25_moments.mat'))
                        str_name='Blur TopHat(\sigma,r): (2.00,25) and Moments';
                        str_file_name='top_hat_25_moments';
                    end

                    if(contains(mat_name,'ultivue_max_entropy.mat'))
                        str_name='Max Entropy';
                        str_file_name='max_entropy';
                    end
                    if(contains(mat_name,'ultivue_otsu.mat'))
                        str_name='Otsu';
                        str_file_name='otsu';
                    end

                    if(contains(mat_name,'ultivue_moments.mat'))
                        str_name='Moments';
                        str_file_name='moments';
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


    if(contains(path_to_qptiff,'PDL1'))
        kit_name='pdl1';
        kit_name_print = 'PD-L1';
        spatial_phenotype_index_list = [16:19,23,25];
    end
    if(contains(path_to_qptiff,'PD1'))
        kit_name='pd1';
        kit_name_print = 'PD-1';
        spatial_phenotype_index_list = [16:21,23,26];
    end
    if(contains(path_to_qptiff,'Tact'))
        kit_name='tact';
        kit_name_print = 'T-act';
        spatial_phenotype_index_list = [16:23,26];
    end
    phenotype_max_index= length(spatial_phenotype_index_list)+1;
    phenotype_name = get_phenotype_name(kit_name);
    fprintf("\n");

    %Now finding merged channels 2 to 5. channel 1 is dapi and placeholder

    for channel_index =2:phenotype_max_index
        temp_idx_ultivue = idx_list{1}.idx_ultivue;
        %channel channel_index
        result_temp = true(length(temp_idx_ultivue),1);
        for idx = 1:counter
            X = idx_list{idx}.idx_ultivue;
            temp  = (X==channel_index);
            result_temp = and(result_temp,temp);
        end



        if(channel_index<=5)
            list_temp = [nuclei_Measurements{channel_index}.MeanIntensity];
        else

            switch lower(kit_name)
                case {'pdl1','pd-l1'}
                    switch channel_index
                        case 6 %23
                            %                             channel 3 and channel 4 CD68_PDL1_positive_Exclusive_Pro_Tumor_Macrophage
                            list_temp = [nuclei_Measurements{3}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp = list_temp+list_temp2;


                        case 7 %25
                            %                             channel 4 and channel 5 PDL1_panCK_positive_Exclusive_Immune_Evading_Carcinoma
                            list_temp = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{5}.MeanIntensity];
                            list_temp = list_temp+list_temp2;

                    end

                case {'pd1','pd-1'}

                    switch channel_index
                        case 6 %20
                            %                             channel 2 and channel 3 CD45RO_PD1_positive_Exclusive_Exhausted_Memory_Cell
                            list_temp = [nuclei_Measurements{2}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{3}.MeanIntensity];
                            list_temp = list_temp+list_temp2;
                        case 7 %21
                            %                             channel 2 and channel 4 CD45RO_CD3_positive_Exclusive_Memory_T_Cell
                            list_temp = [nuclei_Measurements{2}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp = list_temp+list_temp2;
                        case 8 %23
                            %                             channel 3 and channel 4 PD1_CD3_positive_Exclusive_Exhausted_T_Cell
                            list_temp = [nuclei_Measurements{3}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp = list_temp+list_temp2;
                        case 9 %26
                            %                             channel 2 and channel 3 and channel 4 CD45RO_PD1_CD3_positive_Exclusive_Exhausted_Memory_T_Cell
                            list_temp = [nuclei_Measurements{2}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{3}.MeanIntensity];
                            list_temp3 = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp = list_temp+list_temp2+list_temp3;
                    end

                case {'tact','t-act'}

                    switch channel_index
                        case 6 %20
                            %                             channel 2 and channel 3 Ki67_GranzymeB_positive_Exclusive_Activated_Cytotoxic_Lymphocyte
                            list_temp = [nuclei_Measurements{2}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{3}.MeanIntensity];
                            list_temp = list_temp+list_temp2;
                        case 7 %21
                            %                             channel 2 and channel 4 Ki67_CD3_positive_Exclusive_Activated_T_Cell
                            list_temp = [nuclei_Measurements{2}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp = list_temp+list_temp2;
                        case 8 %22
                            %                             channel 2 and channel 5 Ki67_panCK_positive_Exclusive_Proliferative_Tumor_Index
                            list_temp = [nuclei_Measurements{2}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{5}.MeanIntensity];
                            list_temp = list_temp+list_temp2;
                        case 9 %23
                            %                             channel 3 and channel 4 GranzymeB_CD3_positive_Exclusive_Cytotoxic_T_Cell
                            list_temp = [nuclei_Measurements{3}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp = list_temp+list_temp2;
                        case 10 %26
                            %                             channel 2 and channel 3 and channel 4 Ki67_GranzymeB_CD3_positive_Exclusive_Activated_Cytotoxic_T_Cell
                            list_temp = [nuclei_Measurements{2}.MeanIntensity];
                            list_temp2 = [nuclei_Measurements{3}.MeanIntensity];
                            list_temp3 = [nuclei_Measurements{4}.MeanIntensity];
                            list_temp = list_temp+list_temp2+list_temp3;
                    end
            end
        end
        temp_table= table((1:length(temp_idx_ultivue))',list_temp,'VariableNames',{'Index','Mean'});
        sorted_table = sortrows(temp_table,'Mean','descend');

        %
        index_select2 = find(result_temp);

        %         brightest_mean = temp_table.Mean(index_select);
        selected_mean= temp_table.Mean(index_select2);
        temp_table2= table(index_select2,selected_mean,'VariableNames',{'Index','Mean'});
        sorted_table2 = sortrows(temp_table2,'Mean','descend');




        if(height(sorted_table2)>sample_count)
            index_select3 = sorted_table2.Index(1:sample_count);

            result_temp= false(length(temp_idx_ultivue),1);
            result_temp(index_select3) = true;

            %             index_vector_merged{channel_index-1} = result_temp4;
        else
            %Just chose the brightest cells
            index_select = sorted_table.Index(1:(sample_count-height(sorted_table2)));
            result_temp2 = false(length(temp_idx_ultivue),1);
            result_temp2(index_select) = true;
            result_temp = or(result_temp,result_temp2);
        end
        index_vector_merged{channel_index-1} = result_temp;

        %
        %         fprintf('Channel:%d, Phenotype name: %s, Merged Cell Count: %d, Extra Cell Count: %d, Top Merged cell count:%d\n',channel_index,phenotype_name{spatial_phenotype_index_list(channel_index-1)},sum(result_temp(:)),...
        %             sum(result_temp3(:)),sum(result_temp4(:)));


        fprintf('Channel:%d, Phenotype name: %s, Merged Cell Count: %d, Selected Merged Cell Count: %d\n',channel_index,phenotype_name{spatial_phenotype_index_list(channel_index-1)},length(index_select2),sum(result_temp(:)));
    end
    close all;
end
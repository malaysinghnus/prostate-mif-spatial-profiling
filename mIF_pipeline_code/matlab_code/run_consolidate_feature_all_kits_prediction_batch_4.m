%Script to run prediction level consolidation
% All rights reserved, Malay Singh, A*STAR, BII-CVPD 2024

clear all; close all; clc;

tStart_all = tic;
MagnificationIndex =4;

area_threshold_method = 'adaptive';
[pattern_PDL1, pattern_PD1, pattern_Tact] = get_batch_4_pairs();

% %Prediction wise feature consolidation
% 22 May 2024
% Consolidating all methods and all batches.

% This set of features include spatial  information as well.
prediction_name_list{1} = 'HE_G3';
prediction_name_list{2} = 'HE_G4';
prediction_name_list{3} = 'HE_G5';
prediction_name_list{4} = 'HE_Normal';
prediction_name_list{5} = 'HE_Stroma';
prediction_name_list{6} = 'HE_Unknown';

%Step 1
% for batch_id =[4,6]
%     for prediction_index = 1:length(prediction_name_list)
%         prediction_name = prediction_name_list{prediction_index};
% %         Refactor "consolidate_qupath_feature_enhanced_spatial_all_kits_prediction" first to collect the data for batches 4 and 6 first
%         mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_adaptive'); % Rosin non zero and tophat background removal. radius = 800 pixel
%         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% 
%         mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_200_adaptive'); % Rosin non zero and tophat background removal. radius = 200 pixel
%         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% 
%         mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_400_adaptive'); % Rosin non zero and tophat background removal. radius = 400 pixel
%         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% 
%         mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_1200_adaptive'); % Rosin non zero and tophat background removal. radius = 1200 pixel
%         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% 
%         mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_1600_adaptive'); % Rosin non zero and tophat background removal. radius = 1600 pixel
%         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
%     end
% end

%Step 2
% Copy the CSV to this folder  20240522_all_methods_consolidated_prediction
% histogram_data_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240522_all_methods_consolidated_prediction\';
% parse_consolidated_data_batch_method_wise_batch_4(histogram_data_path);

%Step 3
% 
% % Copy the parsed CSVs to these folders
% % 20240522_TopHat_rosin_non_zero_prediction and so on..
% for prediction_index = [1,2,4,5] %1:length(prediction_name_list)-1 %We don't parse Unknown and G5 regions
% 
%     prediction_name = prediction_name_list{prediction_index};
%     fprintf('Processing %s\n',prediction_name);
% 
%     threshold_type = 'rosin_non_zero';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\2020522_TopHat_rosin_non_zero_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_200';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240522_TopHat_rosin_non_zero_200_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_400';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240522_TopHat_rosin_non_zero_400_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_1200';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240522_TopHat_rosin_non_zero_1200_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_1600';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240522_TopHat_rosin_non_zero_1600_prediction\',threshold_type,prediction_name);
% 
% end  

%Step 4 : 20240601 
% Do QC based phenotype generation
% 
% generate_qc_registration_statistic_plots;
% 
% %Step 5 : 20240601 
% % 2024601_TopHat_rosin_non_zero_prediction and so on..
% for prediction_index = [1,2,4,5] %1:length(prediction_name_list)-1 %We don't parse Unknown and G5 regions
% 
%     prediction_name = prediction_name_list{prediction_index};
%     fprintf('Processing %s\n',prediction_name);
% 
%     threshold_type = 'rosin_non_zero';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_200';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_200_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_400';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_400_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_1200';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_1200_prediction\',threshold_type,prediction_name);
% 
%     threshold_type = 'rosin_non_zero_1600';
%     parse_data_for_consolidated_analysis_prediction_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_1600_prediction\',threshold_type,prediction_name);
% 
% end


% %Step 6 : 20240609 
% Refer to run_HE_prediction_registration_scripts
%Consolidate all the phenotype in individual tissue predicitons into on. 
% % No Statistical analysis across predictions

% 
% threshold_type = 'rosin_non_zero';
% consolidate_prediction_phenotypes_batch_4('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_prediction\',threshold_type,prediction_name_list);
% 
% 
% threshold_type = 'rosin_non_zero_200';
% consolidate_prediction_phenotypes_batch_4('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_200_prediction\',threshold_type,prediction_name_list);
% 
% 
% threshold_type = 'rosin_non_zero_200';
% consolidate_prediction_phenotypes_batch_4('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_200_prediction\',threshold_type,prediction_name_list);
% 
% threshold_type = 'rosin_non_zero_400';
% consolidate_prediction_phenotypes_batch_4('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_400_prediction\',threshold_type,prediction_name_list);
% 
% 
% threshold_type = 'rosin_non_zero_1200';
% consolidate_prediction_phenotypes_batch_4('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_1200_prediction\',threshold_type,prediction_name_list);
% 
% threshold_type = 'rosin_non_zero_1600';
% consolidate_prediction_phenotypes_batch_4('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240601_TopHat_rosin_non_zero_1600_prediction\',threshold_type,prediction_name_list);
% 
% 

% Step 7: (may be needed)

% area_threshold_method = 'adaptive'; %0;%90000*x blocks
% kit_name='all';
% pattern=[];
% for batch_id =[1,3]
%
%     threshold_type = 'rosin_non_zero';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'moments';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'mu_3sigma_moderate';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'mu_3sigma_strong';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'mu_3sigma';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'moments_tri_first_non_zero';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'manual_gmm';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'manual_mean';
%     run_to_save_channel_thresholds(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
% end
%
% 
% 
% 
% for batch_id =1:3
%     
%      pattern=define_slide_list(batch_id,'PD1'); %All patients    
%     run_to_save_HE_registration_metrics(batch_id, pattern,MagnificationIndex);
% 
% end

tEnd = toc(tStart_all);
fprintf('\nAll done in %s\n',convert_tic_to_time(tEnd));
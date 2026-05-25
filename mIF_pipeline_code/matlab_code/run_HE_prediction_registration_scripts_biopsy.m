%Script to run various stages of HE prediction map registration and
%feature computation
%Inherited from run_HE_prediction_registration_scripts.m
% All rights reserved, Malay Singh, A*STAR, BII-CVPD 2024

clear all; close all; clc;

tStart_all = tic;
MagnificationIndex =4;

area_threshold_method = 'adaptive';
[pattern_PDL1, pattern_PD1, pattern_Tact] = get_batch_4_pairs();
 %pattern=[];  %All patients in the list

%20210512 Registration  on all images in biopsy data
%Step 1: QC

% Make QC files 
% batch_id = 4;
% run_to_save_all_kit_thumbnail_for_QC_batch_4(batch_id, pattern_Tact,'t-act',MagnificationIndex); % Read all coupled HE and mIF images for QC: Tact
% batch_id = 6;
% run_to_save_all_kit_thumbnail_for_QC_batch_4(batch_id, pattern_PDL1,'pd-l1',MagnificationIndex); % Read all coupled HE and mIF images for QC: PDL1
% run_to_save_all_kit_thumbnail_for_QC_batch_4(batch_id, pattern_PD1,'pd-1',MagnificationIndex); % Read all coupled HE and mIF images for QC: PD1

% % %Step 2: Actual Registration
% batch_id = 4;
% run_to_register_HE_map_to_kits_batch_4(batch_id, pattern_Tact,MagnificationIndex,'t-act'); % Actual registration
% batch_id = 6;
% run_to_register_HE_map_to_kits_batch_4(batch_id, pattern_PDL1,MagnificationIndex,'pd-l1'); % Actual registration
% run_to_register_HE_map_to_kits_batch_4(batch_id, pattern_PD1,MagnificationIndex,'pd-1'); % Actual registration


%Step 3: Clean the aligned prediction map
%Not needed as cleaned tif are not used in feature computation
% run_HE_image_cropping_scripts_batch_4

% Step 4: Feature computation within regions.
% Use  run_to_save_qupath_feature_enhanced_data_top_hat_prediction
% I am doing this first so that the computes start first. I can do QC later

% 20240520:
% Rerunning all so that it can do any missing cases for all rosin non zero
% with all radii

%Main run file run_HE_prediction_registration_scripts_biopsy
threshold_type = 'rosin_non_zero';

batch_id = 4;
kit_name = 'Tact';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_Tact,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

batch_id = 6;
kit_name = 'PD1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PD1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

kit_name = 'PDL1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PDL1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);


%run file run_HE_prediction_registration_scripts_biopsy_200
threshold_type = 'rosin_non_zero_200';

batch_id = 4;
kit_name = 'Tact';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_Tact,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

batch_id = 6;
kit_name = 'PDL1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PDL1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

kit_name = 'PD1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PD1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

%run file run_HE_prediction_registration_scripts_biopsy_400
threshold_type = 'rosin_non_zero_400';

batch_id = 4;
kit_name = 'Tact';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_Tact,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

batch_id = 6;
kit_name = 'PDL1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PDL1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

kit_name = 'PD1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PD1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

%run file run_HE_prediction_registration_scripts_biopsy_1200
threshold_type = 'rosin_non_zero_1200';

batch_id = 4;
kit_name = 'Tact';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_Tact,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

batch_id = 6;
kit_name = 'PDL1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PDL1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

kit_name = 'PD1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PD1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

%run file run_HE_prediction_registration_scripts_biopsy_1600
threshold_type = 'rosin_non_zero_1600';

batch_id = 4;
kit_name = 'Tact';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_Tact,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

batch_id = 6;
kit_name = 'PDL1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PDL1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

kit_name = 'PD1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PD1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);


% %Prediction wise feature consolidation
%
% % consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date);


%20210328 28 March 2021
%Consolidating all methods and all batches.
%This set of features include spatial  information as well.
% 
% prediction_name_list{1} = 'HE_G3';
% prediction_name_list{2} = 'HE_G4';
% prediction_name_list{3} = 'HE_G5';
% prediction_name_list{4} = 'HE_Normal';
% prediction_name_list{5} = 'HE_Stroma';
% prediction_name_list{6} = 'HE_Unknown';

% for batch_id =[1,3]
%     for prediction_index = 1:length(prediction_name_list)
%
%         prediction_name = prediction_name_list{prediction_index};
%
% %         mat_suffix_date = strcat('mu_3sigma_moderate_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  moderate and tophat background removal.
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% %
% %         mat_suffix_date = strcat('mu_3sigma_strong_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma  strong and tophat background removal.
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% %
% %         mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_adaptive'); % Rosin non zero and tophat background removal.
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
%
% %         mat_suffix_date = strcat(prediction_name,'_20201201_adaptive'); % Moments and tophat background removal.
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% %
% %         mat_suffix_date = strcat('mu_3sigma_',prediction_name,'_20201201_adaptive'); % Mu +3 sigma and tophat background removal.
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% %
% %         mat_suffix_date = strcat('moments_tri_first_non_zero_',prediction_name,'_20201201_adaptive'); % Moments Trilevel First Non Zero and tophat background removal.
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% %
% %         mat_suffix_date = strcat(prediction_name,'_20200820_adaptive'); % Original Mesaurements
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
% %
% %         %20220520
% %         mat_suffix_date = strcat(prediction_name,'_20220501_adaptive'); % Original Mesaurements Manual Mean
% %         consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
%
% %         %20220524
%          mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_200_adaptive'); % Rosin non zero and tophat background removal. radius = 200 pixel
%          consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
%
%          mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_400_adaptive'); % Rosin non zero and tophat background removal. radius = 400 pixel
%          consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
%
%
%          mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_1200_adaptive'); % Rosin non zero and tophat background removal. radius = 1200 pixel
%          consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
%
%
%          mat_suffix_date = strcat('rosin_non_zero_',prediction_name,'_20201201_1600_adaptive'); % Rosin non zero and tophat background removal. radius = 1600 pixel
%          consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date,prediction_name);
%
%
%
%     end
% end

% %
% histogram_data_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_all_methods_consolidated_prediction\';
% parse_consolidated_data_batch_method_wise(histogram_data_path);
%
% for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
%
%     prediction_name = prediction_name_list{prediction_index};
%
%     threshold_type = 'mu_3sigma_moderate';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_moderate_prediction\',threshold_type,prediction_name);
%
%     threshold_type = 'mu_3sigma_strong';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_strong_prediction\',threshold_type,prediction_name);
%
%     threshold_type = 'rosin_non_zero';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_rosin_non_zero_prediction\',threshold_type,prediction_name);
%
% end
%
% histogram_data_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_all_methods_consolidated_prediction\';
% % parse_consolidated_data_batch_method_wise(histogram_data_path);
%
% for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
%
%     prediction_name = prediction_name_list{prediction_index};
%     fprintf('Processing %s\n',prediction_name);
%     threshold_type = 'manual_gmm';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_Manual_GMM_prediction\',threshold_type,prediction_name);
%
%     threshold_type = 'mu_3sigma';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_mu_3sigma_prediction\',threshold_type,prediction_name);
%
%     threshold_type = 'moments_tri_first_non_zero';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_tri_first_non_zero_prediction\',threshold_type,prediction_name);
%
%     threshold_type = 'moments';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_prediction\',threshold_type,prediction_name);
%
% end
%
%
% histogram_data_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_all_methods_consolidated_prediction\';
% parse_consolidated_data_batch_method_wise(histogram_data_path);
%
% for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
%
%     prediction_name = prediction_name_list{prediction_index};
%     fprintf('Processing %s\n',prediction_name);
%
%     %     threshold_type = 'manual_mean';
%     %     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_Manual_Mean_prediction\',threshold_type,prediction_name);
%
%
%     threshold_type = 'rosin_non_zero_200';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_200_prediction\',threshold_type,prediction_name);
%
%     threshold_type = 'rosin_non_zero_400';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_400_prediction\',threshold_type,prediction_name);
%
%
%
%     threshold_type = 'rosin_non_zero_1200';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_1200_prediction\',threshold_type,prediction_name);
%
%
%     threshold_type = 'rosin_non_zero_1600';
%     parse_data_for_consolidated_analysis_prediction(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_1600_prediction\',threshold_type,prediction_name);
%
%
% end


% %Statistical analysis across predictions

% threshold_type = 'mu_3sigma_moderate';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_moderate_prediction\',threshold_type,prediction_name_list);
%
% threshold_type = 'mu_3sigma_strong';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_strong_prediction\',threshold_type,prediction_name_list);
%
% threshold_type = 'rosin_non_zero';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_rosin_non_zero_prediction\',threshold_type,prediction_name_list);

% %
% %Statistical analysis across grading within a given region% batch_list =[0,1,2,3];
% batch_list =[0];
% % batch_list =[1,2,3];


%
% for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
%
%     prediction_name = prediction_name_list{prediction_index};
% fprintf('Processing %s\n',prediction_name);
%     threshold_type = 'mu_3sigma_moderate';
%     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_moderate_prediction\',threshold_type,batch_list,prediction_name);
% %
%     threshold_type = 'mu_3sigma_strong';
%     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_strong_prediction\',threshold_type,batch_list,prediction_name);
%
%     threshold_type = 'rosin_non_zero';
%     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_rosin_non_zero_prediction\',threshold_type,batch_list,prediction_name);
% end

% %Statistical analysis across predictions
% threshold_type = 'manual_gmm';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_Manual_GMM_prediction\',threshold_type,prediction_name_list);
%
% threshold_type = 'mu_3sigma';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_mu_3sigma_prediction\',threshold_type,prediction_name_list);
%
% threshold_type = 'moments_tri_first_non_zero';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_tri_first_non_zero_prediction\',threshold_type,prediction_name_list);
%
% threshold_type = 'moments';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_prediction\',threshold_type,prediction_name_list);
% %

% % %Statistical analysis across grading within a given region% batch_list =[0,1,2,3];
%  batch_list =[0];
% % % batch_list =[1,2,3];
%
% for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
%
%     prediction_name = prediction_name_list{prediction_index};
%
%     fprintf('Processing %s\n',prediction_name);
%
%     threshold_type = 'manual_gmm';
%     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_Manual_GMM_prediction\',threshold_type,batch_list,prediction_name);
% %
% %     threshold_type = 'mu_3sigma';
% %     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_mu_3sigma_prediction\',threshold_type,batch_list,prediction_name);
% %
% %     threshold_type = 'moments_tri_first_non_zero';
% %     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_tri_first_non_zero_prediction\',threshold_type,batch_list,prediction_name);
% %
% %     threshold_type = 'moments';
% %     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_prediction\',threshold_type,batch_list,prediction_name);
% %
% end
%
% %20220520 onwards

%Manual mean
%Statistical analysis across predictions
% threshold_type = 'manual_mean';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_Manual_Mean_prediction\',threshold_type,prediction_name_list);
%
% % %Statistical analysis across grading within a given region% batch_list =[0,1,2,3];
% batch_list =[0];
% % % batch_list =[1,2,3];
%
% for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
%
%     prediction_name = prediction_name_list{prediction_index};
%
%     fprintf('Processing %s\n',prediction_name);
%
%     threshold_type = 'manual_mean';
%     run_consolidated_analysis_prediction('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_Manual_Mean_prediction\',threshold_type,batch_list,prediction_name);
%     run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_Manual_Mean_prediction\',threshold_type,batch_list,prediction_name);
% end

%20220524: top hat rosin with different radii

%Consolidation on lines 145-

%
% %Statistical analysis across predictions
% threshold_type = 'rosin_non_zero_200';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_200_prediction\',threshold_type,prediction_name_list);
%
% threshold_type = 'rosin_non_zero_400';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_400_prediction\',threshold_type,prediction_name_list);
%
%
% threshold_type = 'rosin_non_zero_1200';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_1200_prediction\',threshold_type,prediction_name_list);
%
% threshold_type = 'rosin_non_zero_1600';
% run_consolidated_analysis_across_predictions('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_1600_prediction\',threshold_type,prediction_name_list);


%
%
%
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


%Script to run various stages of HE prediction map registration and
%feature computation

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021

clear all; close all; clc;

tStart_all = tic;


%20210311 Registration  on all images
MagnificationIndex =4;

%
%  for batch_id =1:3
%
%      pattern=define_slide_list(batch_id,'PD1'); %All patients
%      run_to_register_HE_map_to_kits(batch_id, pattern,MagnificationIndex);
%
%  end

%
% 20210314 Feature computation within regions.
%
% %Getting region area stats
% for batch_id  = 1:3
%     %      batch_id = 1;
%     %      pattern=["1023_17"];
%
%     pattern=define_slide_list(batch_id,'all'); %All patients
%     run_to_save_prediction_stats(batch_id,pattern,MagnificationIndex);
% end

%parse region area stats
%
%
% %Getting region area stats
% for batch_id  = 1:3
%     %      batch_id = 1;
%     %      pattern=["1023_17"];
%
%     kit_name ='pdl1';
%     pattern=define_slide_list(batch_id,kit_name);
%     run_to_parse_prediction_stats(kit_name,batch_id,pattern,MagnificationIndex);
%
%     kit_name ='pd1';
%     pattern=define_slide_list(batch_id,kit_name);
%     run_to_parse_prediction_stats(kit_name,batch_id,pattern,MagnificationIndex);
%
%     kit_name ='tact';
%     pattern=define_slide_list(batch_id,kit_name);
%     run_to_parse_prediction_stats(kit_name,batch_id,pattern,MagnificationIndex);
%  end

% %Plotting region area stats

% output_folder_path='Z:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20210311\';
% run_to_analyse_prediction_stats(output_folder_path);
% run_to_analyse_prediction_stats_rosin(output_folder_path);

%
% %
% % % %Feature computation
% % % %
% % % area_threshold_method = 0;%90000*x blocks
% % %  area_threshold_method = 'zero'; %0;%90000*x blocks
% area_threshold_method = 'adaptive'; %0;%90000*x blocks
% %
% for batch_id =1:2
%     %     %     batch_id = 1;
%     %     %          pattern=["1023_17"];
%     kit_name = 'pdl1';
%     pattern=define_slide_list(batch_id,kit_name); %All patients
%     %     pattern = ["1023_17_S3_PD1_20x","11868_14_S3_PD1_20x","11366_18_S3_PD1_20x"];
%     %     threshold_type = 'rosin_non_zero';
%     %     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%     %
%     %     threshold_type = 'mu_3sigma_moderate';
%     %     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%     %
%     %     threshold_type = 'mu_3sigma_strong';
%     %     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'moments';
%     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'mu_3sigma';
%     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'moments_tri_first_non_zero';
%     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
%
%     threshold_type = 'manual_gmm';
%     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
% end
% %
% %
% % % %
%
% %Prediction wise feature consolidation
%
% % consolidate_qupath_feature_enhanced_spatial_all_kits_prediction(batch_id,mat_suffix_date);


%20210328 28 March 2021
%Consolidating all methods and all batches.
%This set of features include spatial  information as well.

prediction_name_list{1} = 'HE_G3';
prediction_name_list{2} = 'HE_G4';
prediction_name_list{3} = 'HE_G5';
prediction_name_list{4} = 'HE_Normal';
prediction_name_list{5} = 'HE_Stroma';
prediction_name_list{6} = 'HE_Unknown';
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



for batch_id =1:3
    
     pattern=define_slide_list(batch_id,'PD1'); %All patients    
    run_to_save_HE_registration_metrics(batch_id, pattern,MagnificationIndex);

end



tEnd = toc(tStart_all);
fprintf('\nAll done manual_gmm in %s\n',convert_tic_to_time(tEnd));


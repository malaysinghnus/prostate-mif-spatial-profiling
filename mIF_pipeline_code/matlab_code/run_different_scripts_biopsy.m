clear all; close all; clc;

tStart_all = tic;


%20240131_ biopsy
%Steps:
%Global tissue mask using MATLAB
%Qupath Segmentation
%Tophat based background removal using MATLAB
% Rosin Non Zero based detection using MATLAB
%Visualization of individual detections using MATLAB
% Collate clinical data together
% Plot the detections with updated metadata
% Image Registration using MATLAB
% Compute region wise features 
% Plot the detections with updated metadata for regions
% Metric visualization

%20240131
%code will skip the done and errornous files.  log file is in
%"Z:\Malay_workspace\B4_Biopsy\log_global_mask_20240213.txt"
index_mask =[];
% generate_global_mask_on_all_slides('Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Jan_2024_v1\', 'pd-l1',index_mask);%
% %20240211 --> Repeat for all kits.
% generate_global_mask_on_all_slides('Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Jan_2024\', 'pd-l1',index_mask);
% generate_global_mask_on_all_slides('Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S3_PD1_Jan_2024\', 'pd-1',index_mask);
% generate_global_mask_on_all_slides('Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S3_PD1_Jan_2024_v1\', 'pd-1',index_mask); % do for PD1 duplicate as well
% generate_global_mask_on_all_slides('Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S4_Tact_Jan_2024\', 't-act',index_mask);




%--------------------------------------------------------------------------------------------------------
%20240215:
%Tophat based background removal using MATLAB
% Rosin Non Zero based detection using MATLAB
%Visualization of individual detections using MATLAB

%Tact slides
%define folder path in define_all_paths_for_manual_mean() and define_threshold_and_path_for_manual_mean before running
%script run_to_save_qupath_feature_enhanced_data_top_hat()

% 
% pattern=[];
% 
% --------------------------------------------------------------------------------------------------------
% threshold_type = 'rosin_non_zero';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% 
% batch_id=6;  %Only PD1 v1 and PDL1 v1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% --------------------------------------------------------------------------------------------------------
% threshold_type ='rosin_non_zero_200';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% 
% batch_id=6;  %Only PD1 v1 and PDL1 v1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% --------------------------------------------------------------------------------------------------------
% threshold_type ='rosin_non_zero_400';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% 
% batch_id=6;  %Only PD1 v1 and PDL1 v1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% --------------------------------------------------------------------------------------------------------
% threshold_type ='rosin_non_zero_1200';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% 
% batch_id=6;  %Only PD1 v1 and PDL1 v1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% --------------------------------------------------------------------------------------------------------
% threshold_type ='rosin_non_zero_1600';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% 
% batch_id=6;  %Only PD1 v1 and PDL1 v1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);

% %--------------------------------------------------------------------------------------------------------
% To DO: 20240215 onwards
% Collate clinical data together
% Plot the detections with updated metadata
% Image Registration using MATLAB
% Compute region wise features 
% Plot the detections with updated metadata for regions
% Metric visualization



% To DO: 20240319 onwards
% Collate clinical data together (manual from excel to csv)
% Collate all the rosin features for WSI data (reuse the consolidation script)
% Collate all the WSI scatter plot for QC (script to find and copy all scatter plots)
% QC of WSI      
% Metric visualization from WSI 
% writing 

% if time permits --->

% Plot the detections with updated metadata
% Image Registration using MATLAB
% Compute region wise features 
% Plot the detections with updated metadata for regions
% Metric visualization

% Collate all the rosin features for WSI data (reuse the consolidation script)

% 
% for batch_id =[4,5,6]
% 
% %     Refactor "run_to_consolidate_qupath_feature_enhanced_spatial_all_kits" first to collect the data for batches 4,5,6 first
% 
%     mat_suffix_date = 'rosin_non_zero_20201201'; % Rosin non zero and tophat background removal.  radius = 800 pixel
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
% 
%     mat_suffix_date = 'rosin_non_zero_20201201_200'; % Rosin non zero and tophat background removal. radius = 200 pixel
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
% 
%     mat_suffix_date = 'rosin_non_zero_20201201_400'; % Rosin non zero and tophat background removal.  radius = 400 pixel
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
% 
%     mat_suffix_date = 'rosin_non_zero_20201201_1200'; % Rosin non zero and tophat background removal.  radius = 1200 pixel
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
% 
%     mat_suffix_date = 'rosin_non_zero_20201201_1600'; % Rosin non zero and tophat background removal. radius = 1600 pixel
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
% 
% end
%  

% To DO: 20240327 onwards
% Collate clinical data together (manual from excel to csv)
% Collate all the WSI scatter plot for QC (script to find and copy all scatter plots)
% QC of WSI      
    % Plot the detections with updated metadata
% Metric visualization from WSI 
% Image Registration using MATLAB
% Compute region wise features 
% Collate all the rosin features for WSI data (reuse the consolidation script)
% Collate all the prediction scatter plot for QC (script to find and copy all scatter plots)
% Plot the detections with updated metadata for regions
% Metric visualization


% To DO: 20240505 onwards
%Using run_to_prepare_batch_4_list.m and run_to_prepare_batch_4_metadata.m
% Collate clinical data together (manual from excel to csv) (done by MS)
% Collate all the WSI scatter plot for QC (script to find and copy all
% scatter plots) (done by MS and Longjie)
% QC of WSI      (done by Longjie)
    % Plot the detections with updated metadata (not needed)


% Collate all the rosin features for WSI data (reuse the consolidation script)
%Step 1

histogram_data_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240505_all_methods_consolidated\';
% parse_consolidated_data_batch_method_wise_batch_4(histogram_data_path);
% 
% %Step 2
% %Put all kit data into individual method folder

threshold_type = 'rosin_non_zero';
parse_data_for_consolidated_analysis_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240505_TopHat_rosin_non_zero\',threshold_type);

threshold_type = 'rosin_non_zero_200';
parse_data_for_consolidated_analysis_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240505_TopHat_rosin_non_zero_200\',threshold_type);

threshold_type = 'rosin_non_zero_400';
parse_data_for_consolidated_analysis_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240505_TopHat_rosin_non_zero_400\',threshold_type);

threshold_type = 'rosin_non_zero_1200';
parse_data_for_consolidated_analysis_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240505_TopHat_rosin_non_zero_1200\',threshold_type);

threshold_type = 'rosin_non_zero_1600';
parse_data_for_consolidated_analysis_batch_4(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20240505_TopHat_rosin_non_zero_1600\',threshold_type);

% Metric visualization from WSI --> will be done together with Prediction
% info.

% To DO:20240512 Onwards
% Image Registration using MATLAB
% Compute region wise features 
% Collate all the prediction scatter plot for QC (script to find and copy all scatter plots)
% Plot the detections with updated metadata for regions

% We need to edit run_HE_prediction_registration_scripts and the functions
% it calls 
% Refer: run_HE_prediction_registration_scripts_biopsy.m



% Metric visualization


tEnd = toc(tStart_all);
fprintf('All done in : %s\n',convert_tic_to_time(tEnd));

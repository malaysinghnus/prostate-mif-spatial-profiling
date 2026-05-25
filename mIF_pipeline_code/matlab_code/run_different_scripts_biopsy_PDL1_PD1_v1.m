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


pattern=[];

%--------------------------------------------------------------------------------------------------------
threshold_type = 'rosin_non_zero';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);

% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 

batch_id=6;  %Only PD1 v1 and PDL1 v1
run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
%--------------------------------------------------------------------------------------------------------
threshold_type ='rosin_non_zero_200';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);


batch_id=6;  %Only PD1 v1 and PDL1 v1
run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
%--------------------------------------------------------------------------------------------------------

threshold_type ='rosin_non_zero_400';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);


batch_id=6;  %Only PD1 v1 and PDL1 v1
run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
%--------------------------------------------------------------------------------------------------------
threshold_type ='rosin_non_zero_1200';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);


batch_id=6;  %Only PD1 v1 and PDL1 v1
run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
%--------------------------------------------------------------------------------------------------------
threshold_type ='rosin_non_zero_1600';
% batch_id=4;   %Only Tact
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% 
% batch_id=5;  %Only PD1 and PDL1
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);


batch_id=6;  %Only PD1 v1 and PDL1 v1
run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);

% %--------------------------------------------------------------------------------------------------------
% To DO: 20240215 onwards
% Collate clinical data together
% Plot the detections with updated metadata
% Image Registration using MATLAB
% Compute region wise features 
% Plot the detections with updated metadata for regions
% Metric visualization
tEnd = toc(tStart_all);
fprintf('\nAll done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));


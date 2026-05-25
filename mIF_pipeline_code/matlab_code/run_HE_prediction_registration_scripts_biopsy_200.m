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

%run file run_HE_prediction_registration_scripts_biopsy_200
threshold_type = 'rosin_non_zero_200';


batch_id = 6;
kit_name = 'PDL1';
% pattern_PDL1 =['P7873_A2_S2_PDL1'];
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PDL1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);


batch_id = 6;
kit_name = 'PD1';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_PD1,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

batch_id = 4;
kit_name = 'Tact';
run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern_Tact,threshold_type,MagnificationIndex,area_threshold_method,kit_name);

tEnd = toc(tStart_all);
fprintf('\nAll done in %s\n',convert_tic_to_time(tEnd));
clear all; close all; clc;

batch_id =3;
pattern=[];
%Manual GMM 
% run_to_save_qupath_feature_enhanced_data(batch_id,pattern);
%Top Hat =27 and sigma =2
run_to_save_qupath_feature_enhanced_data_top_hat(batch_id, pattern);

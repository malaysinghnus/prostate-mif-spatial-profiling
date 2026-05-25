%Script to run various stages of HE prediction map registration and
%feature computation

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021

clear all; close all; clc;

tStart_all = tic;

MagnificationIndex =4;

area_threshold_method = 'adaptive';
threshold_type = 'rosin_non_zero';

% pattern = ["1023_17","3703_16","14117_18","17825_18","4347_18","960_18","17982_17_A21","11868_14",...
%     "13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];

pattern = ["9427_14_A13"];
batch_id = 1;

run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
run_to_register_HE_to_kits(batch_id, pattern,MagnificationIndex,area_threshold_method);

% pattern = [ "P7775_A17","P7715_A18","P7884_A16","P8364_A12","P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8023_A16","P8886_A10"];
% pattern = ["P9595_A19","P9746_A13","P9748_A7","P9748_A14"];
% pattern = ["P9595_A19","P9748_A14 "];
% batch_id = 3;
% 
% run_detection_clean_scatter_plots_overlaid_prediction(batch_id, pattern,threshold_type,area_threshold_method);
% run_to_register_HE_to_kits(batch_id, pattern,MagnificationIndex,area_threshold_method);

tEnd = toc(tStart_all);
fprintf('\nAll done in %s\n',convert_tic_to_time(tEnd));
%Script to do plot the single phenotype data across various detection
%methods.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
clear all; close all; clc;



tStart = tic;

batch_id = 2;



%10 slides in each batch
pattern = ["1023_17_S2_PDL1","3703_16_S3_PD1","896_17_S2_PDL1","14117_18_S2_PDL1","17825_18_S4_Tact","4347_18_S2_PDL1",...
    "960_18_S2_PDL1","15298_18_S2_PDL1","17982_17_A21_S2_PDL1","11868_14_S2_PDL1","13641_16_A11_S2_PDL1","15220_15_A18_S4_Tact",...
    "20258_17_A23_S4_Tact","3275_16_A9_S3_PD1","13427_12_A20_S2_PDL1","22289_16_A28_S2_PDL1","7592_12_A10_S4_Tact","994_16_A20_S3_PD1",...
    "4371_14_A32_S2_PDL1","13116_18_A17_S4_Tact","P7715_A18_S3_PD1","P7775_A17_S2_PDL1","P7884_A16_S2_PDL1","P8364_A12_S2_PDL1",...
    "P8940_A18_S3_PD1","P9734_A17_S2_PDL1","P9501_A19_S3_PD1","P9568_A9_S4_Tact","P8886_A10_S4_Tact","P8023_A16_S2_PDL1"];

%pattern GMM
% run_to_save_qupath_feature_enhanced_data(batch_id,pattern);
% 
% 
% % Top Hat 25 and 27
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern);


run_to_plot_detection_data(batch_id,pattern);

tEnd = toc(tStart);
fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

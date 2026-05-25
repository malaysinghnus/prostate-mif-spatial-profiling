clear all; close all; clc;

tStart_all = tic;

% output_folder = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\20220821_threshold_curve_data\';
output_folder='F:\Malay_Analysis_Prostate\20220821_threshold_curve_data\';
pattern =["Tact"];
% pattern = ["1023_17","3703_16","14117_18","17825_18","4347_18","960_18","17982_17_A21","11868_14"];
% "13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];
batch_id = 1;
% 
% % run_to_save_threshold_curve(batch_id,pattern,output_folder);
% 
run_to_save_threshold_curve_blur(batch_id,pattern,output_folder);
% %
% pattern = [ "P7775_A17","P7715_A18","P7884_A16","P8364_A12","P8940_A18","P9734_A17","P9501_A19","P8023_A16" "P8886_A10","P9568_A9"];
 batch_id = 3;
%
%
% % run_to_save_threshold_curve(batch_id,pattern,output_folder);
 run_to_save_threshold_curve_blur(batch_id,pattern,output_folder);

tEnd = toc(tStart_all);
fprintf('\nAll done in  %s \n', convert_tic_to_time(tEnd));
%
% output_file = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\1023_17_S2_PDL1_20x\1023_17_S2_PDL1_20x_threshold_curve_plot.jpg';
% title_plot = 'Threshold Curves for: 1023 17 S2 PDL1';
% plot_threshold_curves(tissue_Measurements,channel_names,title_plot,output_file)
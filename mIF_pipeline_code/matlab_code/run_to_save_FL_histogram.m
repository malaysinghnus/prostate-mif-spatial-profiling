%Script to do plot for pixel histograms with all the peak information
%We also plot the consolidated histograms
%Data is Pixel Level


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;



tStart = tic;
% 
% batch_id = 3;
% 
% %10 slides in each batch
% pattern = ["1023_17","3703_16","896_17","14117_18","17825_18","4347_18",...
%     "960_18","15298_18","17982_17_A21","11868_14","13641_16_A11","15220_15_A18",...
%     "20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20",...
%     "4371_14_A32","13116_18_A17","P7715_A18","P7775_A17","P7884_A16","P8364_A12",...
%     "P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8886_A10","P8023_A16"];
% % overwrite_flag =true;
% overwrite_flag =false;
% % 
% % % % Batch 1
% % batch_id =1;
% % pattern = ["1023_17","3703_16","896_17","14117_18","17825_18","4347_18",...
% %     "960_18","15298_18","17982_17_A21","11868_14"];
% % save_plot_FL_histogram(batch_id,pattern,overwrite_flag);
% 
% % % Batch 2
% batch_id = 2;
% pattern  =["13641_16_A11","15220_15_A18",...
%     "20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20",...
%     "4371_14_A32","13116_18_A17"];
% save_plot_FL_histogram(batch_id,pattern,overwrite_flag);
% 
% % % Batch 3
% batch_id =3;
% pattern  =["P7715_A18","P7775_A17","P7884_A16","P8364_A12",...
%      "P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8886_A10","P8023_A16"];
% save_plot_FL_histogram(batch_id,pattern,overwrite_flag);

% 
% 
% %Consolidated plots
% % 
% % % Batch 1
% batch_id =1;
% pattern = ["1023_17","3703_16","896_17","14117_18","17825_18","4347_18",...
%     "960_18","15298_18","17982_17_A21","11868_14"];
% 
% save_plot_FL_histogram_consolidated(batch_id,pattern);
% 
% % % Batch 2
% batch_id =2;
% pattern  =["13641_16_A11","15220_15_A18",...
%     "20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20",...
%     "4371_14_A32","13116_18_A17"];
% save_plot_FL_histogram_consolidated(batch_id,pattern);
% % 
% % 
% % % Batch 3
%  batch_id =3;
% pattern  =["P7715_A18","P7775_A17","P7884_A16","P8364_A12",...
%      "P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8886_A10","P8023_A16"];
% save_plot_FL_histogram_consolidated(batch_id,pattern);


%Code to plot peak and histogram data
histogram_data_path  = 'G:\Malay_Analysis_Prostate\batch_1_to_3_check\histogram_data_20201207\';

parse_to_consolidate_histogram_data(histogram_data_path);

tEnd = toc(tStart);
fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

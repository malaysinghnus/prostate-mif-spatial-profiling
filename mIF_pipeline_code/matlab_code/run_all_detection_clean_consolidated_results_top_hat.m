%Script to plot consolidated  detection plots one  after the other for overnight/weekend.
%Tophat 27 sigma 2 images are processed.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;

tStart_all = tic;


%202010211 Runs  using various detection methods

% for batch_id =1:3
%     pattern=define_slide_list(batch_id,'all');
%     run_detection_clean_consolidated_results_top_hat(batch_id, pattern);
% end

%

sample_count=20;
%10 slides in each batch
batch_id = 1;



% half_block_width_list= [30,100,150, 200];
half_block_width_list= [100];
%
% half_block_width_list= [100];


%  half_block_width_list= [100];
%     half_block_width=100;
% pattern = ["1023_17_S2_PDL1"];
% %  pattern = ["1023_17","3703_16","896_17","14117_18","17825_18","4347_18","960_18","15298_18","17982_17_A21","11868_14"];
% pattern = ["1023_17","3703_16","896_17"];
 pattern = ["896_17_S3_PD1_20x","896_17_S4_Tact_20x"];
 run_detection_clean_visualize_consistent_adaptive(batch_id,pattern,sample_count,half_block_width_list);
% 
% batch_id = 2;
% %  pattern = ["13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];
% pattern = ["13641_16_A11","15220_15_A18","20258_17_A23"];
% run_detection_clean_visualize_consistent_adaptive(batch_id,pattern,sample_count,half_block_width_list);
% %
% %
% batch_id = 3;
% % pattern = [ "P7775_A17","P7715_A18","P7884_A16","P8364_A12","P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8023_A16" "P8886_A10"];
% pattern = [ "P7775_A17","P7715_A18","P7884_A16"];
% run_detection_clean_visualize_consistent_adaptive(batch_id,pattern,sample_count,half_block_width_list);
% end

tEnd = toc(tStart_all);
fprintf('\nAll done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
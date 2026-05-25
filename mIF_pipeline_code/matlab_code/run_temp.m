%Script to do plot for object  level threshold statistics  for top pixels
%Data is object Level


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;

overwrite_flag =true;

percent_list = [0.1,0.2,0.3,0.4];
%

% % Batch 1
batch_id =1;
pattern = ["1023_17","3703_16","896_17","14117_18","17825_18","4347_18",...
    "960_18","15298_18","17982_17_A21","11868_14"];

plot_object_top_pixel_metrics_from_mat(batch_id,pattern,overwrite_flag,percent_list);
%
% % Batch 2
batch_id = 2;
pattern  =["13641_16_A11","15220_15_A18",...
    "20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20",...
    "4371_14_A32","13116_18_A17"];
plot_object_top_pixel_metrics_from_mat(batch_id,pattern,overwrite_flag,percent_list);

% % Batch 3
batch_id =3;
pattern  =["P7715_A18","P7775_A17","P7884_A16","P8364_A12",...
    "P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8886_A10","P8023_A16"];
plot_object_top_pixel_metrics_from_mat(batch_id,pattern,overwrite_flag,percent_list);
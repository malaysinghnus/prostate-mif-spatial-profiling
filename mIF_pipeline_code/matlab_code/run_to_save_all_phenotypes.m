%Script read all phenotypes in MAT format and then convert them to 
% binary tiff for use by Prof. Xu
% CSV for use by SIgN
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021
%
% 1) Load only the QC controled slide ID
% 2) Load MAT from redpoll and local drive
% a) define redpoll input paths
% b)define HE prediction input path
% c) check
% c) load MAT
% 3) Define output folder for TIF and binary tif or CSV

% 4) Save binary TIF
% 5) Save scatter plot
% 6) Save combined 4x3 figure for QC in case of TIF format
%OR
% 4) Save CSV phenotype expression and detection.


clear; close all; clc;

tStart_all = tic;

for batch_id = 3:3
    
    %     %All
    %     pattern_pdl1 = define_QC_slide_list(batch_id,'PDL1');
    %     pattern_pd1 = define_QC_slide_list(batch_id,'PD1');
    %     pattern_tact = define_QC_slide_list(batch_id,'Tact');
    %     pattern_all = sort([pattern_pdl1; pattern_pd1; pattern_tact]);
    %     threshold_type = 'rosin_non_zero';
    %     save_all_phenotypes(batch_id,pattern_all,threshold_type,'All');
    %
    %     threshold_type = 'moments';
    %     save_all_phenotypes(batch_id,pattern_all,threshold_type,'All');
    %
    %
    %     %Kit wise PDL1
    %     pattern = define_QC_slide_list(batch_id,'PDL1');
    %     threshold_type = 'rosin_non_zero';
    %     save_all_phenotypes(batch_id,pattern,threshold_type,'PDL1');
    %     threshold_type = 'moments';
    %     save_all_phenotypes(batch_id,pattern,threshold_type,'PDL1');
    %
    %     %Kit wise PD1
    %     pattern = define_QC_slide_list(batch_id,'PD1');
    %     threshold_type = 'rosin_non_zero';
    %     save_all_phenotypes(batch_id,pattern,threshold_type,'PD1');
    %     threshold_type = 'moments';
    %     save_all_phenotypes(batch_id,pattern,threshold_type,'PD1');
    %
    %     %Kit wise Tact
    %     pattern = define_QC_slide_list(batch_id,'Tact');
    %     threshold_type = 'rosin_non_zero';
    %     save_all_phenotypes(batch_id,pattern,threshold_type,'Tact');
    %     threshold_type = 'moments';
    %     save_all_phenotypes(batch_id,pattern,threshold_type,'Tact');
    
    threshold_type_list{1} = 'rosin_non_zero';
    threshold_type_list{2} = 'moments';
    
    %     %All
    %     pattern_pdl1 = define_QC_slide_list(batch_id,'PDL1');
    %     pattern_pd1 = define_QC_slide_list(batch_id,'PD1');
    %     pattern_tact = define_QC_slide_list(batch_id,'Tact');
    %     pattern_all = sort([pattern_pdl1; pattern_pd1; pattern_tact]);
    %     save_all_phenotypes_to_csv(batch_id,pattern_all,threshold_type_list,'All');
    
    %
    %     %Kit wise PDL1
    pattern = define_QC_slide_list(batch_id,'PDL1');
    save_all_phenotypes_to_csv(batch_id,pattern,threshold_type_list,'PDL1');
    %     %
    %     %     %Kit wise PD1
    %     pattern = define_QC_slide_list(batch_id,'PD1');
    %     save_all_phenotypes_to_csv(batch_id,pattern,threshold_type_list,'PD1');
    %     %
    %     %     %Kit wise Tact
    %     pattern = define_QC_slide_list(batch_id,'Tact');
    %     save_all_phenotypes_to_csv(batch_id,pattern,threshold_type_list,'Tact');
    
end
tEnd = toc(tStart_all);
fprintf('\nAll PDL1 done in %s\n',convert_tic_to_time(tEnd));
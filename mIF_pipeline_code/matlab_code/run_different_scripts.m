%Script to run various scripts one after the other for overnight/weekend.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;

tStart_all = tic;


% run_to_threshold_on_patches_using_Otsu;
% run_to_threshold_on_patches_using_pixel_intensity;
% run_global_mask(folder_path, kit_name)


% generate_global_mask('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1');
% run_to_analyse_tissue_thickness ('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1');

% generate_global_mask('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd1');
% run_to_analyse_tissue_thickness ('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd-1');

% generate_global_mask('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact');
% run_to_analyse_tissue_thickness ('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact');


% run_to_generate_features ('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1');
%

% generate_global_nuclei_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1');
%
%
% generate_global_nuclei_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd1');
%
%
% generate_global_nuclei_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact');



% run_to_plot_image_statistics ('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1');
% run_to_plot_image_statistics ('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd-1');
% run_to_plot_image_statistics ('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact');
%
%
%  generate_global_nuclei_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1');
%  generate_global_nuclei_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd-1');
%  generate_global_nuclei_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact');
%  % run_to_generate_features ('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1');

% run_to_analyse_manually_cropped_images_all_kits;
% run_to_plot_image_statistics_with_scatter;
% run_to_plot_image_statistics_with_scatter
%
% temp2
% temp3


% run_to_generate_features_visualize_using_qupath_result_PDL1(true)
% run_to_generate_features_visualize_using_qupath_result_PD1(true)
% run_to_generate_features_visualize_using_qupath_result_Tact(true)
%
% %
% run_to_generate_features_visualize_using_qupath_result_PDL1(false)
% run_to_generate_features_visualize_using_qupath_result_PD1(false)
% run_to_generate_features_visualize_using_qupath_result_Tact(false)


% run_to_save_nchannel_qptiff_longjie_phenotype
% run_to_save_nchannel_qptiff_longjie
% run_to_combine_qupath_output_and_save_channel_vector
% all_index = 3:263;
% run_to_generate_features_using_qupath_segmentation(3,254);
% index_list =[57,64,89,108,151,155,180,187,218];
% run_to_generate_features_using_qupath_segmentation(index_list);
%
% %3+4 patients
% index_list_3_4 =[12:20,39:47,75:81,82:92,120:129,156:164,183:191,192:201,237:245];
% run_to_generate_quantify_qupath_segmentation(index_list_3_4);

% %4+3 patients
% index_list_4_3 =[30:38,48:56,66:74,102:110,111:119,129:146,165:173,201:209,228:236];
% run_to_generate_quantify_qupath_segmentation(index_list_4_3);


% %3+3 and 4+4 patients
% index_list_3_4_and_4_3 =unique([12:20,39:47,75:81,82:92,120:129,156:164,183:191,192:201,237:245,30:38,48:56,66:74,102:110,111:119,129:146,165:173,201:209,228:236]);
% index_3_3_and_4_4 = setdiff(all_index,index_list_3_4_and_4_3);
% run_to_generate_quantify_qupath_segmentation(index_3_3_and_4_4);





% % % index_for_DAPI = [102:110,210:218];
% % index_for_DAPI = [18];
% % run_to_save_nchannel_qptiff_DAPI_mask(index_for_DAPI)


% run_to_plot_manual_pdf_with_nuclei_measurements(3,254); %Done till 100. 2 patients each in all kits.

%
%
% index_for_check =[3,14,26]; % Later do for all images
% index_mask = setdiff(3:31,index_for_check);
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1',index_mask);
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd-1',index_mask);
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact',index_mask);

% temp2


%
%
% % index_for_check =[3,14,26]; % Later do for all images
%  index_mask = setdiff(3:31,index_for_check);
%  index_mask_PDL1 =[26];
% % index_mask_PDL1 =[3];
% % index_mask_PD1 =[6,10,12,14];
% % index_mask_PD1 =[12];
%  index_mask_PD1 =[14];
% index_mask_Tact =[4]; %The issue is in QuPath Segmentation
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1',index_mask_PDL1);
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd-1',index_mask_PD1);
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact',index_mask_Tact);
% index_mask = 3:31;
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\', 'pd-l1',index_mask);
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\', 'pd-1',index_mask);
% generate_global_mask_on_all_slides('E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\', 'tact',index_mask);
%
% tEnd = toc(tStart);
% fprintf('\nTime elapsed %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));


% %20191205 runs with updated global masks
% %3+4 patients
% to_do_index_list_3_4 =intersect([12:20,39:47,75:81,82:92,120:129,156:164,183:191,192:201,237:245],index_list);
% run_to_generate_quantify_qupath_segmentation(to_do_index_list_3_4);%updated global mask
%
% tEnd = toc(tStart);
% fprintf('\nTime elapsed %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
%
%
% %4+3 patients
% to_do_index_list_4_3 =intersect([30:38,48:56,66:74,102:110,111:119,129:146,165:173,201:209,228:236],index_list);
% run_to_generate_quantify_qupath_segmentation(to_do_index_list_4_3);%updated global mask
%
% tEnd = toc(tStart);
% fprintf('\nTime elapsed %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
%
%
%
% %3+3 and 4+4 patients
% index_list =[index_list,255,258,261];
% index_list_3_4_and_4_3 =unique([12:20,39:47,75:81,82:92,120:129,156:164,183:191,192:201,237:245,30:38,48:56,66:74,102:110,111:119,129:146,165:173,201:209,228:236]);
% to_do_index_3_3_and_4_4 = intersect(setdiff(all_index,index_list_3_4_and_4_3),index_list);
% run_to_generate_quantify_qupath_segmentation(to_do_index_3_3_and_4_4);%updated global mask
%
% tEnd = toc(tStart);
% fprintf('\nTime elapsed %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
%
%
% index_list =[57,64,89,108,151,155,180,187,218];
% index_for_DAPI = [3:11,102:110,210:218];
% to_do_index_for_quantification = intersect(index_list,index_for_DAPI);
% run_to_compute_qupath_feature_check(to_do_index_for_quantification); %updated global mask
%
% tEnd = toc(tStart);
% fprintf('\nTime elapsed %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
%
%
% to_do_index_remaining_quantification_list = setdiff(all_index,unique(union(index_list,index_for_DAPI)));
% run_to_compute_qupath_feature_check(to_do_index_remaining_quantification_list); %all remaining
%
% to_do_index_remaining_quantification_list = [155,57,64,89,102,151,180,187,212,215];
% run_to_compute_qupath_feature_check(to_do_index_remaining_quantification_list); %all remaining batch 2

%
%
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\', 'pd-l1',3:52);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\', 'pd-1',3:52);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\','tact',3:50);
%

%
%
% % Laurent PC Code 20191219
% min_index=3;
% max_index=32; %742
% num_sample_target= 10000; %10000
% % max_channel=5; %5
% run_to_plot_manual_pdf_with_nuclei_measurements(min_index,max_index,num_sample_target)%Check all the paths in PC first

% run_to_plot_manual_pdf_with_nuclei_measurements(3,32,10000,2);
%  all_index = 3:742;
% min_index=3; % max_index=742;
% max_index=4;


%  run_to_analyse_manually_cropped_images_all_kits;


% Checking IO times

% root_folder = 'D:\codes\Multiplex_Ultivue\';
% % % overwrite_mat_file=false;
%
% min_index=3;
% max_index=772; %742

% run_to_save_nuclei_measurements(min_index,max_index,root_folder,overwrite_mat_file);
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder);

% run_to_consolidate_qupath_feature_enhanced_all_kits

% index_list=3:772;
%  run_to_save_panCK_positive_mask(root_folder)


% 20200204 "3703_16" and "5369_15
%
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\', 'pd-l1',[37,45]);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\', 'pd-1',[37,45]);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\','tact',[36,43]);


%correlation analysis and t test.

%run_to_parse_all_kits_phenotypes
% run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits


% 20200218 New scans from batch 2
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\', 'pd-l1',3:1487);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\', 'pd-1',3:1487);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\','tact',3:1431);

%
% min_index=3;
% max_index= 1209; %742, 772
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder);



% %20200228
% %consolidate data
% run_to_consolidate_qupath_feature_enhanced_all_kits

% %copy the data to new folders etc.
% % %correlation analysis and t test.
% run_to_parse_all_kits_phenotypes
% run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits

%20200309 remaining batch 1 scans




% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\', 'pd-l1',3:1493);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\', 'pd-1',3:1492);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\','tact',3:1436);


% min_index=3;
% max_index= 1288; %742, 772, 1209
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder);



%20200311
%consolidate data
% run_to_consolidate_qupath_feature_enhanced_all_kits

%copy the data to new folders etc.
% % %correlation analysis and t test.
% run_to_parse_all_kits_phenotypes
% run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits


%20200423 to save Binary Tif of DAPI mask and phenotypes

%
% min_index=268;
% max_index= 1287; %742, 772, 1209
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder);
%
%


%20200515

% run_to_compute_qupath_feature_enhanced_for_annotations

%20200519
%consolidate data
% run_to_consolidate_annotation_qupath_feature_enhanced_all_kits

%%copy the data to new folders etc.
%%correlation analysis and t test.
%%across gleason grades.
% run_to_parse_all_kits_phenotypes_annotation
% run_to_analyse_qupath_cell_intensity_annotation
% run_to_analyse_qupath_feature_all_kits_annotation

%20200521
%across annotation
%copy the data to new folders etc.
% %correlation analysis and t test.
% run_to_analyse_qupath_feature_all_kits_across_annotation

%20200522
%Saving global mask in high res (max) Binary Tif
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\', 'pd-l1',3:1531);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\', 'pd-1',3:1530);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\','tact',3:1474);
%


%20200523
% run_to_save_tissue_mask_with_annotations;

%This we have to run with updated list  of patients and updated aligned
%annotations
%We have very few  number of annotations in our patients as of now 20200523
% run_to_compute_qupath_feature_enhanced_for_annotations


%20200602
%Mutual exclusive and exhaustive features'
%
% min_index=3; %3,
% max_index= 1287;%1287; %742, 772, 1209
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder);

%20200602
%consolidate data
% run_to_consolidate_qupath_feature_enhanced_all_kits_2

% %copy the data to new folders etc.
% % % % %correlation analysis and t test.
% run_to_parse_all_kits_phenotypes
% run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits



%20200602 re-run
%Mutual exclusive and exhaustive features'
%
% min_index=3; %3,
% max_index= 1287; %1287;%1287; %742, 772, 1209
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder);

% run_to_consolidate_qupath_feature_enhanced_all_kits
% run_to_consolidate_qupath_feature_enhanced_all_kits_PDF_plot

% %copy the data to new folders etc.
% % % % %correlation analysis and t test.
% run_to_parse_all_kits_phenotypes
% run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits



%20200629 : Replotting data for better understanding
%1) p-value plots
%2) Histogram plot for all 31 phenotypes alomg with overlaid PDF plots
%3) Scatter plot in the phenotypes for various group



%1) p-value plots
% run_to_clean_pvalue_table_plots

%2) Histogram plot for all 31 phenotypes along with overlaid PDF plots:
%I need to compute the histogram across all phenotypes first and then plot
% %
% min_index=3; %3,
% max_index= 1287; %1287;%1287; %742, 772, 1209
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder);
% run_to_consolidate_qupath_feature_enhanced_all_kits_PDF_plot



%3) Scatter plot in the phenotypes for various group
% run_to_analyse_qupath_feature_all_kits


%2020701
%Running enhanced feature computations with annotations
% run_to_compute_qupath_feature_enhanced_for_annotations



%20200708
%consolidate data
% run_to_consolidate_annotation_qupath_feature_enhanced_all_kits

%%copy the data to new folders etc.
%%correlation analysis and t test.
% %%across gleason grades.
% run_to_parse_all_kits_phenotypes_annotation
% run_to_analyse_qupath_cell_intensity_annotation
% run_to_analyse_qupath_feature_all_kits_annotation



% run_to_clean_pvalue_table_plots


%20200709
%across annotation
%copy the data to new folders etc.
% %correlation analysis and t test.
% run_to_analyse_qupath_feature_all_kits_across_annotation

%20200718
% run_to_analyse_manually_cropped_images_all_kits




% %20200731 batch 3 data. computed on Laurent PC using the new significance
%clause i.e. p<0.05 and both  N1 and N2 >=5
% %The features have been computed and consolidated on Laurent PC.
% % %copy the data to new folders etc.
% % % % % %correlation analysis and t test.
% run_to_parse_all_kits_phenotypes
%   run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits



%20200801 batch 1:3 data. computed on Laurent PC and my PC using the new significance
%clause i.e. p<0.05 and both  N1 and N2 >=5
% %copy the data to new folders etc.
% % % % % %correlation analysis and t test.
% run_to_parse_all_kits_phenotypes
% run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits


%20200802 batch 1:2 data. computed on  my PC using the new significance
%clause i.e. p<0.05 and both  N1 and N2 >=5
% %copy the data to new folders etc.
% % % % %correlation analysis and t test.
% run_to_parse_all_kits_phenotypes
% run_to_analyse_qupath_cell_intensity
% run_to_analyse_qupath_feature_all_kits






% tStart_1= tic;
% %20200803 batch 1:2 data. computed on  my PC using the new significance
% %clause i.e. p<0.05 and both  N1 and N2 >=5
% %%copy the data to new folders etc.
% %%correlation analysis and t test.
% % %%across gleason grades.
% run_to_parse_all_kits_phenotypes_annotation
% run_to_analyse_qupath_cell_intensity_annotation
% run_to_analyse_qupath_feature_all_kits_annotation
%
%
% tEnd_1 = toc(tStart_1);
% tStart_2= tic;
% %20200804 batch 1:2 data. computed on  my PC using the new significance
% %clause i.e. p<0.05 and both  N1 and N2 >=5
% %across annotation
% %copy the data to new folders etc.
% % %correlation analysis and t test.
% run_to_analyse_qupath_feature_all_kits_across_annotation
%
% tEnd_2 = toc(tStart_2);
%
% fprintf('\nAll across GS within region done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd_1/3600),floor(rem(tEnd_1,3600)/60), rem(tEnd_1,60));
% fprintf('\nAll across annotation done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd_2/3600),floor(rem(tEnd_2,3600)/60), rem(tEnd_2,60));


%20200820 Spatial features

% root_folder = 'D:\codes\Multiplex_Ultivue\';
% min_index=3;
% max_index=32; %1287
%  batch_id = 2;
%  pattern=[];
%  run_to_visualise_spatial_feature(batch_id,pattern);

% min_index=3;
% max_index=1287; %1287
% batch_id = 2;
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder,batch_id);

%20200922
% %code to compute spatial features
% min_index=3;
% max_index=1287; %1287
% batch_id = 2;
% run_to_compute_qupath_feature_enhanced(min_index,max_index,root_folder,batch_id);


% 20200920
%code to compute dbscan clustering spectrum


% run_detection_clean;

%20201012 Clean ultive scatter plots
% root_folder = 'D:\codes\Multiplex_Ultivue\';
% min_index=3;
% max_index=1287; %1287
% batch_id = 2;
%
%
% run_to_plot_qupath_feature_enhanced(min_index,max_index,root_folder,batch_id)
%




% test_background_removal_methods_adaptive
% test_background_removal_methods_top_hat
% test_background_removal_methods_top_hat_bot_hat
% test_background_removal_methods_sauvola
% test_background_removal_methods_adaptive



% 20201030 Background removal and save to  qptiff.
% root_folder = 'D:\codes\Multiplex_Ultivue\';
% min_index=3;
% max_index=1287; %1287
% batch_id = 2;


% % 20201030
% run_detection_clean
% run_multiplex_background_removal_top_hat
% run_multiplex_background_removal

% %20201031
% run_detection_clean_visualize_consistent_adaptive
%
% % 20201030 Background removal and save to  qptiff. batch 3
% root_folder = 'G:\Malay_Analysis_Prostate\';
% min_index=3;
% max_index= 1056; %1056
% batch_id = 3;
%
% disk_radius =31;
%
%
%
%
% function_params.type='tophat';
% function_params.disk_radius=disk_radius;
% function_params.smooth=0.5;
%
% % sensitivity=0.5;
% % function_params.type='adaptive';
% % function_params.sensitivity=sensitivity;
% % function_params.smooth=2;
% run_to_save_improved_qptiff(min_index,max_index,root_folder,batch_id,function_params);


% %20201102 updated background_removal
% run_to_analyse_manually_cropped_images_all_kits_with_top_hat
%
% run_multiplex_background_removal_top_hat
% run_detection_clean_visualize_consistent_adaptive
%
%
%
% root_folder = 'D:\codes\Multiplex_Ultivue\';
% min_index=3;
% max_index=1287; %1287
% batch_id = 2;
% disk_radius =31;
% function_params.type='tophat';
% function_params.disk_radius=disk_radius;
% function_params.smooth=0;
% run_to_save_improved_qptiff(min_index,max_index,root_folder,batch_id,function_params)







%20201106 for batch 1 and 2

% batch_id=2;
%First run after defining background removal params as follows
%  function_params.type='tophat';
% function_params.disk_radius=27;
% function_params.smooth=2;
%Script to run the background removal on representative image
%  run_multiplex_background_removal_top_hat


%Script to compare various methods using ROI
% run_detection_clean
% run_detection_clean_visualize_consistent_adaptive


% %Second  run after updating plotting code.
%
% %Cleaner ultive scatter plots using manual GMM
%
% run_to_plot_qupath_feature_enhanced(batch_id);
%
%
% %Cleaner ultive scatter plots using automated methods
%
% %First run will save all the detection measurements to mat file.
% %Once plotting codes are updated the script will just parse the stored data
% %for plot
% run_multiplex_background_removal_top_hat

% % % %

% %20201106 for batch 3
%
% batch_id=2;
% %First run after defining background removal params
% %Script to run the background removal on representative image
% run_multiplex_background_removal_top_hat
%
%
% %Script to compare various methods using ROI
% run_detection_clean_visualize_consistent_adaptive
%
%
% %Second  run after updating plotting code.
%
% %Cleaner ultive scatter plots using manual GMM
%
% run_to_plot_qupath_feature_enhanced(batch_id);
%
%
% %Cleaner ultive scatter plots using automated methods
%
% %First run will save all the detection measurements to mat file.
% %Once plotting codes are updated the script will just parse the stored data
% %for plot
% run_multiplex_background_removal_top_hat
%
% run_to_save_FL_histogram
%
% run_to_save_representative_crops

%

%20201125
% Code to do background removal using  tophat =27 and sigma =2
% Running everything on Lvl 5

%  batch_id =2;
%  pattern =[];
%     path_list_table = struct2table(path_list);
%     name_list = table2array(path_list_table(1:end,1));
%     %     pattern = ["15298","15823","384","13641","23852","18719"];
%     %         pattern=["3275"];
%     %     pattern=["3703_16","5369_15"];
%     %     pattern = ["11257_14_A13_S3_PD1", "15220_15_A18_S3_PD1", "20904_14_A12_S3_PD1", "13116_18_A17_S4_Tact", "3559_14_A29_S4_Tact"];
%     %     pattern = [ "11752_17_A12","15557_12_A15","15648_17_A14","15741_16_A12","15853_16_A6","16663_17_A18","16684_16_A15", "16779_17_A16", "17227_15_A21",...
%     %         "18600_16_A11","20258_17_A23","20635_16_A13","20823_17_A12","21447_16_C13","22289_16_A28","22882_15_A8", "23227_15_A9", "23452_16_A13",...
%     %         "24279_15_A16","26481_17_A14","2662_17_A7","311_17_A17","448_16_A20","6908_15_A19","7559_17_A14", "8676_17_A12", "9196_17_A23", "9890_15_A1","994_16_A20"];
%     %
%     %     pattern = ["14117_18","17070_18","23110_17","21688_18","4334_17","14420_17_S3_PD1", "14666_14_S4_Tact", "14666_14_S2_PDL1"];
%
%
%     pattern = ["1023_17","3703_16","P9662_C14","P9662_C14","P9758_C11","11366_18","P7775_A17","960_18","P8266_A15","P8274_A21","13921_17",...
%         "17070_18","P8460_C18","7592_12_A10","P8573_A18","P8720_A11","24797_17_A13","3815_16_A8","P8845_A15","11868_14",...
%         "14666_14","17045_08","9789_18","11257_14_A13","P8886_A10","P9595_A19","6036_16_A11","7942_12_A15"];
%
%
%     all_index = 1:length(path_list);
%     index_list =  all_index(contains(name_list(:),pattern));
%     max_index = max(index_list);

%  run_to_compute_qupath_feature_enhanced(batch_id,pattern)
% batch_id=2;
% pattern=[];
% run_to_plot_detection_data(batch_id,pattern);

%
% %20201201 Runs on level 5 workstation
% batch_id=2;
% pattern=[];
% %Manual GMM
% % run_to_save_qupath_feature_enhanced_data(batch_id,pattern);
% %Top Hat =27 and sigma =2
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id, pattern);
%
%
%
% %
%  batch_id =3;
%  pattern=[];
% % %Manual GMM
% % run_to_save_qupath_feature_enhanced_data(batch_id,pattern);
% % %Top Hat =27 and sigma =2
%  run_to_save_qupath_feature_enhanced_data_top_hat(batch_id, pattern);

% 20210104
% batch_id =1;
% mat_suffix_date='20201201';
% run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date)
%
%
%
% batch_id =3;
% run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date)
%
%Copy the data


% %
% % Run analysis using only the non-spatial features
% folder_name_batch= '20210104_batch_1_to_3';
% run_to_analyse_qupath_feature_all_kits (folder_name_batch);
%
% folder_name_batch= '20210104_batch_1_and_2';
% run_to_analyse_qupath_feature_all_kits (folder_name_batch);
%
% folder_name_batch= '20210104_batch_3';
% run_to_analyse_qupath_feature_all_kits (folder_name_batch);
%
%
% % Run analysis using only the spatial features
% folder_name_batch= '20210104_batch_1_to_3';
% run_to_analyse_qupath_feature_spatial_all_kits (folder_name_batch);
%
% folder_name_batch= '20210104_batch_1_and_2';
% run_to_analyse_qupath_feature_spatial_all_kits (folder_name_batch);
%
% folder_name_batch= '20210104_batch_3';
% run_to_analyse_qupath_feature_spatial_all_kits (folder_name_batch);
%



%
% % Run analysis using only the non-spatial features
% % Edit run_to_analyse_qupath_feature_all_kits first
%
% % here we want to plot the grading signatures
% folder_name_batch= '20210104_batch_1_to_3';
% run_to_analyse_qupath_feature_all_kits (folder_name_batch);
%
% folder_name_batch= '20210104_batch_1_and_2';
% run_to_analyse_qupath_feature_all_kits (folder_name_batch);
%
% folder_name_batch= '20210104_batch_3';
% run_to_analyse_qupath_feature_all_kits (folder_name_batch);


%20210121_narrow band
%Global tissue mask
%Qupath Segmentation
%Tophat based background removal
%Moments/GMM based detection
%Visualization of individual detections

% index_mask =[3,4,5];
%
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Aug_2020\', 'pd-l1',index_mask);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Aug_2020\', 'pd-1',index_mask);
% generate_global_mask_on_all_slides('D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Aug_2020\', 'tact',index_mask);
%

%
%
% batch_id=10; %Narrow band rescan
% pattern=[];
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern);


%20210103

% pattern=['1023_17_S2_PDL1_20x'];
% threshold_type = 'moments_non_zero';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);


%202010211 Runs  using various detection methods

% batch_id=1;
% batch_id=2;
% batch_id=3;

% pattern_all=define_slide_list(batch_id,'all');
% pattern=define_slide_list(batch_id,'PDL1');

%
% % 3 slides in each batch
% pattern = ["1023_17_S2_PDL1","14117_18_S2_PDL1","11868_14_S2_PDL1", "1023_17_S3_PD1","14117_18_S3_PD1","11868_14_S3_PD1","1023_17_S4_Tact","14117_18_S4_Tact","11868_14_S4_Tact"];
% % pattern  =["13641_16_A11_S2_PDL1","15220_15_A18_S2_PDL1","22289_16_A28_S2_PDL1","13641_16_A11_S3_PD1","13641_16_A11_S4_Tact","15220_15_A18_S4_Tact","22289_16_A28_S4_Tact","22289_16_A28_S3_PD1"];
% % pattern  =["P7715_A18_S2_PDL1","P7775_A17_S2_PDL1","P9501_A19_S2_PDL1","P7715_A18_S3_PD1","P7775_A17_S3_PD1","P7775_A17_S4_Tact","P9501_A19_S3_PD1"];
% pattern = ["1023_17"];
%
% for batch_id = 1:3
%
%     %Plot the updated scatter plot first
%     pattern=define_slide_list(batch_id,'all');
%
%     threshold_type = 'rosin_non_zero';
%     run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
%
%     threshold_type = 'mu_3sigma_moderate';
%     run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
%
%     threshold_type = 'mu_3sigma_strong';
%     run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
%
%     threshold_type = 'moments';
%     run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
%
%     threshold_type = 'mu_3sigma';
%     run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
%
%     threshold_type = 'moments_tri_first_non_zero';
%     run_detection_clean_scatter_plots(batch_id,pattern,threshold_type);
% end

% %Now process the slides
% %10 slides in each batch
% pattern = ["1023_17","3703_16","896_17","14117_18","17825_18","4347_18","960_18","15298_18","17982_17_A21","11868_14",];
% % pattern = ["13641_16_A11","15220_15_A18","20258_17_A23","3275_16_A9","13427_12_A20","22289_16_A28","7592_12_A10","994_16_A20","4371_14_A32","13116_18_A17"];
% % pattern = [ "P7775_A17","P7715_A18","P7884_A16","P8364_A12","P8940_A18","P9734_A17","P9501_A19","P9568_A9","P8023_A16" "P8886_A10"];
%

% threshold_type = 'moments';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'rosin_non_zero';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma_moderate';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma_strong';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'moments_tri_first_non_zero';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
%
%
% %do remaining
%
% for batch_id =2:3
% batch_id = 2;
% pattern=define_slide_list(batch_id,'all');
%
% threshold_type = 'moments';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'rosin_non_zero';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma_moderate';
% % run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'mu_3sigma_strong';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% threshold_type = 'moments_tri_first_non_zero';
% run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% end



%20210301 1 March 2021
%Consolidating all methods and all batches.
%This set of features include spatial  information as well.
%
% for batch_id =[1,3]
%
%     mat_suffix_date = '20200820'; % Manual GMM on the original images.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
%
%     mat_suffix_date = 'mu_3sigma_20201201'; % Mu +3 sigma and tophat background removal.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
%     mat_suffix_date = 'mu_3sigma_moderate_20201201'; % Mu +3 sigma  moderate and tophat background removal.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
%     mat_suffix_date = 'mu_3sigma_strong_20201201'; % Mu +3 sigma  strong and tophat background removal.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
%     mat_suffix_date = '20201201'; % Moments and tophat background removal.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
%     mat_suffix_date = 'moments_tri_first_non_zero_20201201'; % Moments Trilevel First Non Zero and tophat background removal.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
%     mat_suffix_date = 'rosin_non_zero_20201201'; % Rosin non zero and tophat background removal.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
% % end

% histogram_data_path ='D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210302_all_methods_consolidated\';
% parse_consolidated_data_batch_method_wise(histogram_data_path);

%
%  for batch_id =1:3
%
%      pattern=define_slide_list(batch_id,'PD1'); %All patients
%      run_to_save_all_kit_thumbnail_for_QC(batch_id, pattern);
%
%  end
%
%
% threshold_type = 'manual_gmm';
% parse_data_for_consolidated_analysis(histogram_data_path,'D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_Manual_GMM\',threshold_type);
% threshold_type = 'moments';
% parse_data_for_consolidated_analysis(histogram_data_path,'D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_moments\',threshold_type);
% threshold_type = 'moments_tri_first_non_zero';
% parse_data_for_consolidated_analysis(histogram_data_path,'D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_moments_tri_first_non_zero\',threshold_type);
% threshold_type = 'mu_3sigma';
% parse_data_for_consolidated_analysis(histogram_data_path,'D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_mu_3sigma\',threshold_type);
% threshold_type = 'mu_3sigma_moderate';
% parse_data_for_consolidated_analysis(histogram_data_path,'D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_mu_3sigma_moderate\',threshold_type);
% threshold_type = 'mu_3sigma_strong';
% parse_data_for_consolidated_analysis(histogram_data_path,'D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_mu_3sigma_strong\',threshold_type);
% threshold_type = 'rosin_non_zero';
% parse_data_for_consolidated_analysis(histogram_data_path,'D:\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_rosin_non_zero\',threshold_type);

% % batch_list =[0,1,2,3];
% batch_list =[1,2,3];
%
% threshold_type = 'rosin_non_zero';
% run_consolidated_analysis('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_rosin_non_zero\',threshold_type,batch_list);
%
% threshold_type = 'mu_3sigma_moderate';
% run_consolidated_analysis('G:\Malay_Analysis_Prostate\grading_wise_analysis\20210310_TopHat_mu_3sigma_moderate\',threshold_type,batch_list);
%
% threshold_type = 'moments';
% run_consolidated_analysis('G:\Malay_Analysis_Prostate\grading_wise_analysis\20210310_TopHat_moments\',threshold_type,batch_list);
%
% threshold_type = 'moments_tri_first_non_zero';
% run_consolidated_analysis('G:\Malay_Analysis_Prostate\grading_wise_analysis\20210310_TopHat_moments_tri_first_non_zero\',threshold_type,batch_list);
%
% threshold_type = 'mu_3sigma_strong';
% run_consolidated_analysis('G:\Malay_Analysis_Prostate\grading_wise_analysis\20210310_TopHat_mu_3sigma_strong\',threshold_type,batch_list);
%
%
% threshold_type = 'manual_gmm';
% run_consolidated_analysis('G:\Malay_Analysis_Prostate\grading_wise_analysis\20210310_Manual_GMM\',threshold_type,batch_list);
%
% threshold_type = 'mu_3sigma';
% run_consolidated_analysis('G:\Malay_Analysis_Prostate\grading_wise_analysis\20210310_TopHat_mu_3sigma\',threshold_type);

%
%
% run_to_plot_phenotype_trend_plots
% run_to_plot_phenotype_trend_plots_TTSH

%
% % batch_list =[0,1,2,3];
% % batch_list =[1,2,3];
% batch_list =[0];
% threshold_type = 'rosin_non_zero';
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_rosin_non_zero\',threshold_type,batch_list);
%
% threshold_type = 'moments';
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_moments\',threshold_type,batch_list);
%
% threshold_type = 'mu_3sigma_moderate';
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_mu_3sigma_moderate\',threshold_type,batch_list);
%
% threshold_type = 'moments_tri_first_non_zero';
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_moments_tri_first_non_zero\',threshold_type,batch_list);
%
% threshold_type = 'mu_3sigma_strong';
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_mu_3sigma_strong\',threshold_type,batch_list);
%
% threshold_type = 'manual_gmm';
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_Manual_GMM\',threshold_type,batch_list);
%
% threshold_type = 'mu_3sigma';
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210310_TopHat_mu_3sigma\',threshold_type,batch_list);


% %Manual Mean threshold runs 20220501
% % Now process the slides
% pattern=["PDL1"];
% threshold_type = 'manual_mean';
%
%
% % % %Feature computation in prediction
%  area_threshold_method = 'adaptive'; %0;%90000*x blocks
%
% for batch_id = 1% [1,3]
%     run_to_compute_qupath_feature_enhanced(batch_id,pattern,threshold_type)
% end
%
%
% MagnificationIndex=4;
% kit_name ='PDL1';
% pattern=["PDL1"];
%
% for batch_id =1% [1,3]
%     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
% end
%

%
%
% %Rosin non Zero tophat runs 20220501
% % Now process the slides
% %Fixed params
% MagnificationIndex=4;
% % % %Feature computation in prediction
% area_threshold_method = 'adaptive'; %0;%90000*x blocks
%
%
%
% % threshold_type ='rosin_non_zero_200';
% threshold_type ='rosin_non_zero_400';
% % threshold_type = 'rosin_non_zero'; %'rosin_non_zero' = 'rosin_non_zero_800';
% % threshold_type ='rosin_non_zero_1200';
% % threshold_type ='rosin_non_zero_1600';
%
%
%
% pattern=[];
% for batch_id = 1% [1,3]
%     run_to_save_qupath_feature_enhanced_data_top_hat(batch_id,pattern,threshold_type);
% end
%
%
% %
% % kit_name ='PDL1';
% % pattern=["PDL1"];
% %
% % for batch_id =1% [1,3]
% %     run_to_save_qupath_feature_enhanced_data_top_hat_prediction(batch_id,pattern,threshold_type,MagnificationIndex,area_threshold_method,kit_name);
% % end



%20220524 onwards

%Manual mean runs for WSI
%
%
% % Consolidate
% for batch_id =[1,3]
%
%     mat_suffix_date = '20220501'; % Manual Mean threshold on the original images.
%     run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
%
%  end
%
% % Parse methods wise data
% histogram_data_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_all_methods_consolidated\';
% parse_consolidated_data_batch_method_wise(histogram_data_path);
%
%
% %Parse: combine data from different batches and clean up the rows.
% threshold_type = 'manual_mean';
% parse_data_for_consolidated_analysis(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_Manual_Mean\',threshold_type);
%
% %Run t-test grading
% threshold_type = 'manual_mean';
%
% % % batch_list =[0,1,2,3];
% % batch_list =[1,2,3];
% batch_list =[0];
% run_consolidated_analysis('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_Manual_Mean\',threshold_type,batch_list);
%
% %Run t-test metastasis recurrence
% run_consolidated_analysis_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_Manual_Mean\',threshold_type,batch_list);



%20220524: top hat rosin with different radii
%Repeat steps for manual mean above.



% Consolidate
for batch_id =[1,3]

    mat_suffix_date = 'rosin_non_zero_20201201_200'; % Rosin non zero and tophat background removal. radius = 200 pixel
    run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);

    mat_suffix_date = 'rosin_non_zero_20201201_400'; % Rosin non zero and tophat background removal.  radius = 400 pixel
    run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);

    mat_suffix_date = 'rosin_non_zero_20201201_1200'; % Rosin non zero and tophat background removal.  radius = 1200 pixel
    run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);

    mat_suffix_date = 'rosin_non_zero_20201201_1600'; % Rosin non zero and tophat background removal. radius = 1600 pixel
    run_to_consolidate_qupath_feature_enhanced_spatial_all_kits(batch_id,mat_suffix_date);
end

% % Parse methods wise data


histogram_data_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_all_methods_consolidated\';
parse_consolidated_data_batch_method_wise(histogram_data_path);


% %Parse: combine data from different batches and clean up the rows.

threshold_type = 'rosin_non_zero_200';
parse_data_for_consolidated_analysis(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_200\',threshold_type);


threshold_type = 'rosin_non_zero_400';
parse_data_for_consolidated_analysis(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_400\',threshold_type);



threshold_type = 'rosin_non_zero_1200';
parse_data_for_consolidated_analysis(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_1200\',threshold_type);


threshold_type = 'rosin_non_zero_1600';
parse_data_for_consolidated_analysis(histogram_data_path,'Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20220524_TopHat_rosin_non_zero_1600\',threshold_type);


%
% %Run t-test grading
% % % batch_list =[0,1,2,3];
% % batch_list =[1,2,3];
% batch_list =[0];



% %Run t-test metastasis recurrence





tEnd = toc(tStart_all);
fprintf('\nAll done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));


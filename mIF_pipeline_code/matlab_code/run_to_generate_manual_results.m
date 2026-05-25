%Script to generate manual thresholds in 
% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2022


clear all;clc;close all

tStart = tic;
% 
% 
% %Sampling experiments:
% % %Batch 1-2, 3 kits
% 
% % %generate data
%  batch_id =1;
%  min_index=3;
% %  manual_folder_path = 'D:\codes\Multiplex_Ultivue\representative_nuclei\02_processed_gray_scale_and_mask\';
%  manual_folder_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\representative_nuclei\02_processed_gray_scale_and_mask\';
% % base_path = 'C:\manuscript_figure_package\manual_method_plots';
% % base_path = 'C:\manuscript_figure_package\manual_method_plots_k_10';
% base_path = 'C:\manuscript_figure_package\manual_method_plots_k_8';
% 
% 
% 
% num_sample_target= 10000; %10000
% num_images=8; %10;
% 
% %Code to generate all the samples and save intermediate data
% run_to_plot_manual_pdf_with_nuclei_measurements_sampled(min_index,num_sample_target,batch_id,manual_folder_path,base_path,num_images)%Check all the paths in PC first
% run_to_parse_minibatch_sampled(min_index,num_sample_target,batch_id,base_path,num_images)%Check all the paths in PC first
% % % 
% 
% 
% % %Batch 3, 3 kits
% % % To do on Laurent PC
% batch_id =3;
% min_index=3;
% 
% manual_folder_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\representative_nuclei_batch_3\02_processed_gray_scale_and_mask\';
% % base_path = 'C:\manuscript_figure_package\manual_method_plots_batch_3';
% base_path = 'C:\manuscript_figure_package\manual_method_plots_batch_3_k_10';
% 
% num_sample_target= 10000; %10000
% num_images=10;
% 
% %Code to generate all the samples and save intermediate data
% run_to_plot_manual_pdf_with_nuclei_measurements_sampled(min_index,num_sample_target,batch_id,manual_folder_path,base_path,num_images)%Check all the paths in PC first
% run_to_parse_minibatch_sampled(min_index,num_sample_target,batch_id,base_path,num_images)%Check all the paths in PC first
% % 
% %Consolidate all data for batch 1 to 3. 

batch_id =1;
% % base_path = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\manuscript_figure_package\manual_method_plots\';
% base_path = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\manuscript_figure_package\manual_method_plots_k_10\';
% base_path = 'C:\manuscript_figure_package\manual_method_plots_k_8\';
base_path = 'H:\manuscript_figure_package\manuscript_figure_package_minibatch\manual_method_plots_k_8\';

run_to_consolidate_minibatch_information(batch_id,base_path,'pd-l1');
run_to_consolidate_minibatch_information(batch_id,base_path,'pd-1');
run_to_consolidate_minibatch_information(batch_id,base_path,'t-act');


batch_id =3;
% % % base_path = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\manuscript_figure_package\manual_method_plots_batch_3\';
% % base_path = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\manuscript_figure_package\manual_method_plots_batch_3_k_10\';
% base_path = 'C:\manuscript_figure_package\manual_method_plots_batch_3_k_10\';
base_path = 'H:\manuscript_figure_package\manuscript_figure_package_minibatch\manual_method_plots_batch_3_k_10\';

run_to_consolidate_minibatch_information(batch_id,base_path,'pd-l1');
run_to_consolidate_minibatch_information(batch_id,base_path,'pd-1');
run_to_consolidate_minibatch_information(batch_id,base_path,'t-act');



tend = toc(tStart);
fprintf('Time taken : %s\n',convert_tic_to_time(tend));

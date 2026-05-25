%Script to plot all the figures in the Multiplex manuscripts
% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2022


clear all;clc;close all

tStart = tic;

%Figure 1C: Patient cohort
% 
% figplot_run_to_generate_patient_profile
% 
% %Figure 3B: Phenotype detection ranking
% figplot_run_to_generate_phenotype_method_ranking_barchart
% 
% 
% %Figure 4A-D. Violin plots 

% figplot_plot_fig4

%Figure 5A-F %barcharts 
%Data is in CSV format as well

% %Figures S2-S5


 %Save mat data to csv for python scripts etc.
 %Batch 1
% path = 'C:\manuscript_figure_package\manual_method_plots\';


% % To do on Laurent PC
%Batch 3
path = 'C:\manuscript_figure_package\manual_method_plots_batch_3\';


folder_name = strcat(path,filesep, 'S1_overlap',filesep);
if(isfolder(folder_name))
    mat_list= dir([folder_name '*mean_cell_intensity_pdf_data.mat']);
    parse_mat_to_csv_overlap(folder_name,mat_list);

end

%Sampling experiments:
% %Batch 1-2, 3 kits
% 
% % %generate data
% batch_id =1;
% min_index=3;
% 
% 
% folder_path = 'D:\codes\Multiplex_Ultivue\representative_nuclei\02_processed_gray_scale_and_mask\';
% base_path = 'C:\manuscript_figure_package\manual_method_plots';
% 
% % num_sample_target= 10000; %10000
% 
% for num_sample_target =[1000,5000,20000,500000]
%     %Code to generate all the samples and save intermediate data
%     figplot_run_to_plot_manual_pdf_with_nuclei_measurements(min_index,num_sample_target,batch_id,folder_path,base_path)%Check all the paths in PC first
%     %Save mat data to csv for python scripts etc.
%     figplot_parse_mat_to_csv(num_sample_target,base_path)
% end
% 
% 

% %Batch 3, 3 kits
% % To do on Laurent PC
% 
% batch_id =3;
% min_index=3;
% 
% folder_path ='Z:\Malay_workspace\codes\Multiplex_Ultivue\representative_nuclei_batch_3\02_processed_gray_scale_and_mask\';
% base_path = 'C:\manuscript_figure_package\manual_method_plots_batch_3';
% 
% 
% 
% for num_sample_target =[10000,1000,5000,20000,500000]
%     %Code to generate all the samples and save intermediate data
%     figplot_run_to_plot_manual_pdf_with_nuclei_measurements(min_index,num_sample_target,batch_id,folder_path,base_path)%Check all the paths in PC first
%     %Save mat data to csv for python scripts etc.
%     figplot_parse_mat_to_csv(num_sample_target,base_path)
% end
% 



tend = toc(tStart);
fprintf('Time taken : %s\n',convert_tic_to_time(tend));

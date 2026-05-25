% Script to plot the spatial features curves  for visualization

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all;close all;clc;
tStart_all =tic;

% 
% 
% tStart_parse=tic;
% folder_path = 'D:\codes\Multiplex_Ultivue\20200918_spatial_features_batch_1_3\';
% filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_1_3.csv'; %Permanent link batch 1 to 3
% 
% phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
% mat_file_list = dir([folder_path '*.mat']);
% row_index_PDL1=1;
% row_index_PD1=1;
% row_index_Tact=1;
% for index = 1:length(mat_file_list)
%     
%     mat_file_name =  strcat(folder_path, mat_file_list(index).name);
%     
%     if(isfile(mat_file_name))
%         
%         
%         slideID = extractBefore(mat_file_list(index).name,'_S');
%         Grading=find_grading(phenotype_table_slide,slideID);
%         fprintf('File %s,\nslideID %s Grading %s\n',mat_file_name, slideID,Grading);
%         
%         %         Grading_slideID = strcat(Grading,'_',slideID);
%         
%         
%         load(mat_file_name, 'qupath_feature_enhanced','nuclei_information','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list');
%         
%         
%         for spatial_phenotype_pair_index =1:nuclei_information.spatial_phenotype_pair_index_count
%             phenotype_spatial_pair_distance_metric_temp = nuclei_information.phenotype_spatial_pair_distance_metric{spatial_phenotype_pair_index};
%             
%             
%             
%             phenotype_1_name= phenotype_spatial_pair_distance_metric_temp.phenotype_1_name;
%             phenotype_2_name=phenotype_spatial_pair_distance_metric_temp.phenotype_2_name;
%             radius=phenotype_spatial_pair_distance_metric_temp.radius*(497.25/1e3); %Pixel to Micron at 20x
%             
%             
%             min_distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_min)*(497.25/1e3); %Pixel to Micron at 20x
%             mean_distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_mean)*(497.25/1e3); %Pixel to Micron at 20x
%             size_distance_data = phenotype_spatial_pair_distance_metric_temp.pair_distance_size;
%             
%             phenotype_pair_type = strcat(phenotype_2_name, '_from_',phenotype_1_name);
%             
%             
%             switch lower(nuclei_information.kit_name)
%                 case {'pd-l1','pdl1'}
%                     data_cell_PDL1{row_index_PDL1}.min_values = min_distance_data;
%                     data_cell_PDL1{row_index_PDL1}.mean_values = mean_distance_data;
%                     data_cell_PDL1{row_index_PDL1}.size_values = size_distance_data;
%                     data_cell_PDL1{row_index_PDL1}.slideID = slideID;
%                     data_cell_PDL1{row_index_PDL1}.Grading = Grading;
%                     data_cell_PDL1{row_index_PDL1}.phenotype_pair_type = phenotype_pair_type;
%                     data_cell_PDL1{row_index_PDL1}.phenotype_1_name = phenotype_1_name;
%                     data_cell_PDL1{row_index_PDL1}.phenotype_2_name = phenotype_2_name;
%                     data_cell_PDL1{row_index_PDL1}.radius = radius;
% %                     data_cell_PDL1{row_index_PDL1}.kit_name = nuclei_information.kit_name;
%                     row_index_PDL1=row_index_PDL1+1;
%                 case {'pd-1','pd1'}
%                     
%                     data_cell_PD1{row_index_PD1}.min_values = min_distance_data;
%                     data_cell_PD1{row_index_PD1}.mean_values = mean_distance_data;
%                     data_cell_PD1{row_index_PD1}.size_values = size_distance_data;
%                     data_cell_PD1{row_index_PD1}.slideID = slideID;
%                     data_cell_PD1{row_index_PD1}.Grading = Grading;
%                     data_cell_PD1{row_index_PD1}.phenotype_pair_type = phenotype_pair_type;
%                     data_cell_PD1{row_index_PD1}.phenotype_1_name = phenotype_1_name;
%                     data_cell_PD1{row_index_PD1}.phenotype_2_name = phenotype_2_name;
%                     data_cell_PD1{row_index_PD1}.radius = radius;
% %                     data_cell_PD1{row_index_PD1}.kit_name = nuclei_information.kit_name;
%                     row_index_PD1=row_index_PD1+1;
%                 case {'t-act','tact'}
%                     
%                     data_cell_Tact{row_index_Tact}.min_values = min_distance_data;
%                     data_cell_Tact{row_index_Tact}.mean_values = mean_distance_data;
%                     data_cell_Tact{row_index_Tact}.size_values = size_distance_data;
%                     data_cell_Tact{row_index_Tact}.slideID = slideID;
%                     data_cell_Tact{row_index_Tact}.Grading = Grading;
%                     data_cell_Tact{row_index_Tact}.phenotype_pair_type = phenotype_pair_type;
%                     data_cell_Tact{row_index_Tact}.phenotype_1_name = phenotype_1_name;
%                     data_cell_Tact{row_index_Tact}.phenotype_2_name = phenotype_2_name;
%                     data_cell_Tact{row_index_Tact}.radius = radius;
% %                     data_cell_Tact{row_index_Tact}.kit_name = nuclei_information.kit_name;
%                     row_index_Tact=row_index_Tact+1;
%                 otherwise
%                     fprintf('Kit:%s not defined\n',kit_name);
%             end
%         end
%         clear nuclei_information
%     end
% end
% 
% fprintf('PDL1 Rows: %d\n',length(data_cell_PDL1));
% fprintf('PD1 Rows: %d\n',length(data_cell_PD1));
% fprintf('Tact Rows: %d\n',length(data_cell_Tact));
% 
% tEnd_parse=toc(tStart_parse);
% fprintf('Time taken to parse %d hours %d minutes and %2.2f seconds \n', floor(tEnd_parse/3600),floor(rem(tEnd_parse,3600)/60), rem(tEnd_parse,60));
% 
% tStart_save =tic;
% save('C:\Users\malays\Desktop\temp_spatial.mat','data_cell_PDL1','data_cell_PD1','data_cell_Tact','-v7.3');
% tEnd_save=toc(tStart_save);
% fprintf('Time taken to save %d hours %d minutes and %2.2f seconds \n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));


clear data_cell_Tact data_cell_PDL1 data_cell_PD1
tStart_load =tic;
load('C:\Users\malays\Desktop\temp_spatial.mat','data_cell_PDL1','data_cell_PD1','data_cell_Tact');
tEnd_load=toc(tStart_load);
fprintf('Time taken to load %d hours %d minutes and %2.2f seconds \n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

tStart_plot =tic;
plot_spatial_features(data_cell_PDL1,'pd-l1','C:\Users\malays\Desktop\temp_spatial_plot_PDL1\');
plot_spatial_features(data_cell_PD1,'pd-1','C:\Users\malays\Desktop\temp_spatial_plot_PD1\');
plot_spatial_features(data_cell_Tact,'t-act','C:\Users\malays\Desktop\temp_spatial_plot_Tact\');
tEnd_plot=toc(tStart_plot);
fprintf('Time taken to plot %d hours %d minutes and %2.2f seconds \n', floor(tEnd_plot/3600),floor(rem(tEnd_plot,3600)/60), rem(tEnd_plot,60));


tEnd_all=toc(tStart_all);
fprintf('Time taken total %d hours %d minutes and %2.2f seconds \n', floor(tEnd_all/3600),floor(rem(tEnd_all,3600)/60), rem(tEnd_all,60));



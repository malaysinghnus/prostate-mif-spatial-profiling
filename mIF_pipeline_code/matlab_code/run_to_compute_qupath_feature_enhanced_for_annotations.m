%Script to align all the annotations into diffent panels.
%1. Merge all annotations
%2. Go through all the HE and 3 panels one by one to merge the annotations
%3. Save the time taken



% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


clear all; close all; clc;
%
% tStart_merging = tic;
%
%
% %Fix this script first
% run_to_merge_annotations
%
%
% tEnd_merging = toc(tStart_merging);
% fprintf('\nMerging done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd_merging/3600),floor(rem(tEnd_merging,3600)/60), rem(tEnd_merging,60));
%

tStart_all = tic;
channel_index =1;
root_folder = 'D:\codes\Multiplex_Ultivue\';
folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];



folder = 'D:\codes\Multiplex_annotation_merging\annotation_data_20200330\';
folder_list = dir(strcat(folder,'Original_Label',filesep));

qptiff_list =folder_list;

output_folder_path = 'D:\codes\Multiplex_annotation_merging\registration_data_20200506\';


% Magnification_list=[4];
MagnificationIndex = 4;
times = 2^(MagnificationIndex-1);
table_header_names=["slide_ID","Times","Magnification_Index","Annotation","Base_Time","parse_PDL1","write_PDL1","parse_PD1","write_PD1","parse_Tact","write_Tact","Total_Time"];

Time_stamp_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);

overwrite_nuclei_measurements =true;

        
for index = 1:length(qptiff_list)
    if(~contains(qptiff_list(index).name,'_S'))
        continue;
    end
    
    if(or(contains(qptiff_list(index).name,'15557'),contains(qptiff_list(index).name,'20258')))
        continue;
    end
    
    
    tStart_slide_base = tic;
    
    slideID  = extractBefore(qptiff_list(index).name,'_S');
    
    qptiff_folder_path_HE =[root_folder  'Prostate_S1_HE_Nov_2019\'];
    qptiff_folder_path_PDL1 =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];
    qptiff_folder_path_PD1 =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
    qptiff_folder_path_Tact =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
    
    path_to_qptiff_folder_HE = strcat(qptiff_folder_path_HE,slideID,'_S1_HE_20x',filesep);
    path_to_qptiff_folder_PDL1 = strcat(qptiff_folder_path_PDL1,slideID,'_S2_PDL1_20x',filesep);
    path_to_qptiff_folder_PD1 = strcat(qptiff_folder_path_PD1,slideID,'_S3_PD1_20x',filesep);
    path_to_qptiff_folder_Tact = strcat(qptiff_folder_path_Tact,slideID,'_S4_Tact_20x',filesep);
    
    path_to_qptiff_HE  = strcat(path_to_qptiff_folder_HE,slideID,'_S1_HE_20x.qptiff' );
    path_to_qptiff_PDL1  = strcat(path_to_qptiff_folder_PDL1,slideID,'_S2_PDL1_20x.qptiff' );
    path_to_qptiff_PD1  = strcat(path_to_qptiff_folder_PD1,slideID,'_S3_PD1_20x.qptiff' );
    path_to_qptiff_Tact  = strcat(path_to_qptiff_folder_Tact,slideID,'_S4_Tact_20x.qptiff' );
    
    
    
    
    infolder_from_qupath_PDL1 = strcat(folder_path,filesep,slideID,'_S2_PDL1_20x',filesep);
    infolder_from_qupath_PD1 = strcat(folder_path,filesep,slideID,'_S3_PD1_20x',filesep);
    infolder_from_qupath_Tact = strcat(folder_path,filesep,slideID,'_S4_Tact_20x',filesep);
    
    outfolder_watershed_PDL1 = strcat(out_folder_path_watershed,filesep,slideID,'_S2_PDL1_20x',filesep);
    outfolder_watershed_PD1 = strcat(out_folder_path_watershed,filesep,slideID,'_S3_PD1_20x',filesep);
    outfolder_watershed_Tact = strcat(out_folder_path_watershed,filesep,slideID,'_S4_Tact_20x',filesep);
    
    
    outfolder_tile_combined_PDL1=strcat(out_folder_path_combined,filesep,slideID,'_S2_PDL1_20x',filesep);
    outfolder_tile_combined_PD1=strcat(out_folder_path_combined,filesep,slideID,'_S3_PD1_20x',filesep);
    outfolder_tile_combined_Tact=strcat(out_folder_path_combined,filesep,slideID,'_S4_Tact_20x',filesep);
    
    fprintf('Slide ID %s index=%d/%d\n\n',slideID,index,length(qptiff_list));
    
    fprintf('In Folder :  %s  index=%d\n', folder,index);
    fprintf('HE image :  %s \n',path_to_qptiff_HE);
    fprintf('PDL1 image :  %s \n',path_to_qptiff_PDL1);
    fprintf('PD1 image :  %s \n',path_to_qptiff_PD1);
    fprintf('Tact image :  %s \n\n',path_to_qptiff_Tact);
    
    if(~isfile(path_to_qptiff_PDL1)||~isfile(path_to_qptiff_PD1)||~isfile(path_to_qptiff_Tact)||~isfile(path_to_qptiff_HE))
        %             fprintf('Not found');
        fprintf('Not found PDL1 image :  %s \n',path_to_qptiff_PDL1);
        fprintf('Not found PD1 image :  %s \n',path_to_qptiff_PD1);
        fprintf('Not found Tact image :  %s \n\n',path_to_qptiff_Tact);
        fprintf('Not found HE image :  %s \n\n',path_to_qptiff_HE);
        
    else
        
        %parse data
        
        
        tEnd_slide_base = toc(tStart_slide_base);
        
        
        
        tEnd_parse_PDL1=0;
        tEnd_write_PDL1=0;
        tEnd_parse_PD1=0;
        tEnd_write_PD1=0;
        tEnd_parse_Tact=0;
        tEnd_write_Tact=0;
        
        
        
        
        [tEnd_parse_PDL1,tEnd_write_PDL1]= compute_qupath_feature_enhanced_for_annotations('pdl1',path_to_qptiff_folder_PDL1,slideID,infolder_from_qupath_PDL1, outfolder_watershed_PDL1, outfolder_tile_combined_PDL1,overwrite_nuclei_measurements);
        
        [tEnd_parse_PD1,tEnd_write_PD1]= compute_qupath_feature_enhanced_for_annotations('pd1',path_to_qptiff_folder_PD1,slideID,infolder_from_qupath_PD1, outfolder_watershed_PD1, outfolder_tile_combined_PD1,overwrite_nuclei_measurements);
        
        [tEnd_parse_Tact,tEnd_write_Tact]= compute_qupath_feature_enhanced_for_annotations('tact',path_to_qptiff_folder_Tact,slideID,infolder_from_qupath_Tact, outfolder_watershed_Tact, outfolder_tile_combined_Tact,overwrite_nuclei_measurements);
        
        
        %Add entry to table
        row_time{1} = slideID;
        row_time{2} = times;
        row_time{3} = MagnificationIndex;
        row_time{4} = 'All annotations';
        row_time{5} = tEnd_slide_base;
        row_time{6} = tEnd_parse_PDL1;
        row_time{7} = tEnd_write_PDL1;
        row_time{8} = tEnd_parse_PD1;
        row_time{9} = tEnd_write_PD1;
        row_time{10} = tEnd_parse_Tact;
        row_time{11} = tEnd_write_Tact;
        row_time{12} = tEnd_slide_base +  tEnd_parse_PDL1 + tEnd_write_PDL1+ tEnd_parse_PD1 + tEnd_write_PD1+ tEnd_parse_Tact + tEnd_write_Tact;
        temp_table  = cell2table(row_time,'VariableNames',table_header_names);
        Time_stamp_table = [Time_stamp_table;temp_table];
        
        %Saving such that we have partial results while
        %code runs
        output_csv_file_name =strcat(output_folder_path,'Time_elapsed_',num2str(MagnificationIndex,'%d'),'_annotation_qupath_feature.csv');
        writetable(Time_stamp_table, output_csv_file_name);
        
        
        tEnd_slide_all = toc(tStart_slide_base);
        fprintf('Total Time taken  for  slide %s is  %d hours %d minutes and %2.2f seconds for slides. \n', slideID, floor(tEnd_slide_all/3600),floor(rem(tEnd_slide_all,3600)/60), rem(tEnd_slide_all,60));
        
    end
end

%Saving such that we have partial results while
%code runs
output_csv_file_name =strcat(output_folder_path,'Time_elapsed_',num2str(MagnificationIndex,'%d'),'_annotation_qupath_feature.csv');
writetable(Time_stamp_table, output_csv_file_name);

tEnd = toc(tStart_all);
fprintf('\nAll done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
%Function to do run registration HE to PDL1/PD1/Tact
%Tophat 27 sigma 2 images are processed.
%
%INPUT
%batch_id: Batch ID for the data
%pattern: slideID of slides to process
% MagnificationIndex: MagnificationIndex for registration

%OUTPUT
% Saved to location same as original  HE qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_to_register_HE_map_to_kits_batch_4(batch_id, pattern,MagnificationIndex,kit_name_in)
    
    tStart = tic;
    
    % output_folder_path='D:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
    %     output_folder_path='Z:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20210311\';
    output_folder_path='Z:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20240512\';
    
    % qptiff_folder_path_HE = 'D:\Malay_Analysis_Prostate\Prostate_S1_HE_Nov_2019\';
    %     qptiff_folder_path_HE = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S1_HE_Nov_2019\';
    qptiff_folder_path_HE = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S1_HE_Jan_2024\';
    
    
    switch kit_name_in
        case 't-act'
            temp_name = 'Tact';
        case 'pd-l1'
            temp_name = 'PDL1';
        case 'pd-1'
            temp_name = 'PD1';
    end
    
    
    times = 2^(MagnificationIndex-1);
    
    output_folder_path_mag = strcat(output_folder_path, 'By_',num2str(times,'%d'),filesep);
    
    
    fprintf('Magnification Index:%d\nTimes:%d\nFolder:%s\n\n',MagnificationIndex,times,output_folder_path_mag);
    
    if(~isfolder(output_folder_path_mag))
        mkdir(output_folder_path_mag);
        fprintf('Creating folder:\n%s\n',output_folder_path_mag);
    end
    output_csv_file_name =strcat(output_folder_path_mag,'Time_elapsed_',num2str(MagnificationIndex,'%d'),'_batch_',num2str(batch_id,'%d'),'_',temp_name,'.csv');
    
    table_header_names=["slide_ID","Times","Magnification_Index","HE_Prediction","Base_Time","Prediction_Time","Total_Time",...
        "Task","HE_path","HE_mat_path",        "kit_name", "path_to_mIF", "registration_time",...
        "initial_MI","initial_MSE",...
        "final_MI","final_MSE"];
    
    Time_stamp_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    
    min_index=3;
    
    %     [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths_for_manual_mean(batch_id);
    
    
    path_list = dir(folder_path);
    
    if(~isempty(pattern))
    
        %Selecting the patients for analysis.
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list =  all_index(contains(name_list(:),pattern));
    
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end
    
    for index= index_list
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);
    
        if(isfolder(infolder_from_qupath))
    
            tStart_iter = tic;
    
            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);
    
            fprintf('\n\nIn Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);
    
            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id);
    
    
            path_to_qptiff_PD1 = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            slide_meta_data = get_slide_meta_data_batch_4(slideID,kit_name);
    
    
    
            [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path_for_manual_mean('PDL1',root_folder,6);
            [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path_for_manual_mean('PD1',root_folder,6);
            [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path_for_manual_mean('Tact',root_folder,4);
                
                
                
            switch batch_id
                case 4
                    path_to_qptiff_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S4_Tact','_S1_HE'),filesep,strrep(slideID,'_S4_Tact','_S1_HE'),'.qptiff');
                    output_path =  strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S4_Tact','_S1_HE'),filesep,strrep(slideID,'_S4_Tact','_S1_HE'),'_Tact_kit_thumbnail_QC.jpg');
    
                    path_to_qptiff_Tact  = strcat(qptiff_folder_path_Tact,filesep,slideID,filesep,slideID,'.qptiff');
    
                    path_to_mat_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S4_Tact','_S1_HE'),filesep,strrep(slideID,'_S4_Tact','_S1_HE'),'_Tact_mask.mat');
                    path_to_mat_HE_uint8  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S4_Tact','_S1_HE'),filesep,strrep(slideID,'_S4_Tact','_S1_HE'),'_unit8.mat');
                    path_to_map_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S4_Tact','_S1_HE'),filesep,strrep(slideID,'_S4_Tact','_S1_HE'),'_map.tif');
    
                    path_to_DAPI_Tact  = strcat(qptiff_folder_path_Tact,filesep,slideID,filesep,'output',filesep,slideID,'_DAPI_mask_low_res.tif');
    
                    output_Tact  = strcat(qptiff_folder_path_Tact,filesep,slideID,filesep,'output', filesep);
                case 6
    
                    switch kit_name_in
                        case 'pd-l1'
                            path_to_qptiff_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),'.qptiff');
                            output_path =  strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),'_PDL1_kit_thumbnail_QC.jpg');
    
                            path_to_qptiff_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,slideID,filesep,slideID,'.qptiff');
    
                            path_to_mat_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),'_PDL1_mask.mat');
                            path_to_mat_HE_uint8  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),'_unit8.mat');
                            path_to_map_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),filesep,strrep(slideID,'_S2_PDL1','_S1_HE'),'_map.tif');
    
                            path_to_DAPI_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,slideID,filesep,'output',filesep,slideID,'_DAPI_mask_low_res.tif');
                            output_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,slideID,filesep,'output', filesep);

                        case 'pd-1'
                            path_to_qptiff_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'.qptiff');
                            output_path =  strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_PD1_kit_thumbnail_QC.jpg');
    
                            path_to_qptiff_PD1  = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,slideID,'.qptiff');
    
                            path_to_mat_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_PD1_mask.mat');
                            path_to_mat_HE_uint8  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_unit8.mat');
                            path_to_map_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_map.tif');
    
                            path_to_DAPI_PD1 = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,'output',filesep,path_list(index).name,'_DAPI_mask_low_res.tif');
                            output_PD1  = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,'output', filesep);
    
                    end
            end
    
            if(isfile(output_path)) %QC has been done. Now we register

                fprintf("Slide: %s\n",slideID);
                fprintf("HE:\n%s\n",path_to_qptiff_HE);
                fprintf("HE MAT:\n%s\n",path_to_mat_HE);
                fprintf("HE uint8 MAT:\n%s\n",path_to_mat_HE_uint8);
                fprintf("HE MAP:\n%s\n",path_to_map_HE);
                
                if(~isfile(path_to_qptiff_HE))
                    fprintf('Check File: %s\n',path_to_qptiff_HE);
                    continue;
                end
    
                if(~isfile(path_to_map_HE))
                    fprintf('Check File: %s\n',path_to_map_HE);
                    continue;
                end
    
                if(contains(kit_name_in, 'pd-l1'))
                    if(~isfile(path_to_qptiff_PDL1))
                        fprintf('Check File: %s\n',path_to_qptiff_PDL1);
                        continue;
                    end
    
                    if(~isfile(path_to_DAPI_PDL1))
                        fprintf('Check File: %s\n',path_to_DAPI_PDL1);
                        continue;
                    end
                    path_to_DAPI =path_to_DAPI_PDL1;
                    path_to_mIF_qptiff =path_to_qptiff_PDL1;
                    output_qptiff_path = output_PDL1;
                end
    
                if(contains(kit_name_in, 'pd-1'))
                    if(~isfile(path_to_qptiff_PD1))
                        fprintf('Check File: %s\n',path_to_qptiff_PD1);
                        continue;
                    end
    
                    if(~isfile(path_to_DAPI_PD1))
                        fprintf('Check File: %s\n',path_to_DAPI_PD1);
                        continue;
                    end
                    path_to_DAPI =path_to_DAPI_PD1;
                    path_to_mIF_qptiff =path_to_qptiff_PD1;
                    output_qptiff_path = output_PD1;
                end
    
                if(contains(kit_name_in, 't-act'))
                    if(~isfile(path_to_qptiff_Tact))
                        fprintf('Check File: %s\n',path_to_qptiff_Tact);
                        continue;
                    end
    
                    if(~isfile(path_to_DAPI_Tact))
                        fprintf('Check File: %s\n',path_to_DAPI_Tact);
                        continue;
                    end
                    path_to_DAPI =path_to_DAPI_Tact;
                    path_to_mIF_qptiff =path_to_qptiff_Tact;
                    output_qptiff_path = output_Tact;
    
                end
        
              
                fprintf("DAPI:\n%s\n",path_to_DAPI);
                fprintf("mIF QPTIFF:\n%s\n",path_to_mIF_qptiff);
                fprintf("mIF Output:\n%s\n",output_qptiff_path);
                
                tload= tic;
                load(path_to_mat_HE_uint8,'final_result_class_index');
                final_result_class_index_unit8 = final_result_class_index;
                tend = toc(tload);
                fprintf('Time taken to load  uint8 final_result_class_index map: %s\n',convert_tic_to_time(tend));
    
    
                row_time = register_HE_map_to_kits_batch_4(extractBefore(slideID,'_S'),output_folder_path_mag,path_to_qptiff_HE,path_to_mIF_qptiff,final_result_class_index_unit8,path_to_mat_HE_uint8,MagnificationIndex,path_to_mat_HE,times,output_qptiff_path,kit_name_in);
                temp_table  = cell2table(row_time,'VariableNames',table_header_names);
                Time_stamp_table = [Time_stamp_table;temp_table];
    
                %Saving such that we have partial results while code runs
                writetable(Time_stamp_table, output_csv_file_name);
    
                close all;
            end
        end
        tEnd_iter = toc(tStart_iter);
        fprintf('Time taken for one slide is %s.\n', convert_tic_to_time(tEnd_iter));
        close all;
    end
    
    
    %Saving such that we have partial results while code runs
    writetable(Time_stamp_table, output_csv_file_name);
    
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %s\n',convert_tic_to_time(tEnd));
end
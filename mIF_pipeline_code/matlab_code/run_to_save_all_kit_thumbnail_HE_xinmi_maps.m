%Function to run script to save thumbnail of HE prediction maps as per
%Xinmi paper
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process


%OUTPUT
% Saved to location same as original  HE qptiff.

% All rights reserved, Malay Singh, A*STAR, BII-CVPD 2023
function run_to_save_all_kit_thumbnail_HE_xinmi_maps(batch_id, pattern)

    tStart = tic;

    min_index=3;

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

            %             fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff_PD1,slideID);
            slide_meta_data = get_slide_meta_data(slideID,kit_name);

            qptiff_folder_path_HE = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S1_HE_Nov_2019\';
            [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path_for_manual_mean('PDL1',root_folder,batch_id);
            [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path_for_manual_mean('PD1',root_folder,batch_id);
            [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path_for_manual_mean('Tact',root_folder,batch_id);


            path_to_qptiff_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'.qptiff');
            output_path =  strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_all_kit_HE_xinmi_map.jpg');

            if(~isfile(output_path))
                
                path_to_qptiff_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),'.qptiff');
                path_to_qptiff_PD1  = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,slideID,'.qptiff');
                path_to_qptiff_Tact  = strcat(qptiff_folder_path_Tact,filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),'.qptiff');
                
                path_to_mat_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'.mat');
                path_to_mat_HE_uint8  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_unit8.mat');

                path_to_DAPI_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,'output',filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),'_DAPI_mask_low_res.tif');
                path_to_DAPI_PD1 = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,'output',filesep,path_list(index).name,'_DAPI_mask_low_res.tif');
                path_to_DAPI_Tact  = strcat(qptiff_folder_path_Tact,filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),filesep,'output',filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),'_DAPI_mask_low_res.tif');


                fprintf("Slide: %s\n",slideID);
                fprintf("HE:\n%s\n",path_to_qptiff_HE);
                fprintf("HE MAT:\n%s\n",path_to_mat_HE);
                fprintf("HE uint8 MAT:\n%s\n",path_to_mat_HE_uint8);
                fprintf("PDL1:\n%s\n",path_to_qptiff_PDL1);
                fprintf("PD1:\n%s\n",path_to_qptiff_PD1);
                fprintf("Tact:\n%s\n",path_to_qptiff_Tact);
                fprintf("PDL1:\n%s\n",path_to_DAPI_PDL1);
                fprintf("PD1:\n%s\n",path_to_DAPI_PD1);
                fprintf("Tact:\n%s\n",path_to_DAPI_Tact);

                if(~isfile(path_to_qptiff_HE))
                    fprintf('Check File: %s\n',path_to_qptiff_HE);
                    continue;
                end

                if(~isfile(path_to_mat_HE))
                    fprintf('Check File: %s\n',path_to_mat_HE);
                    continue;
                end

                if(~isfile(path_to_qptiff_PDL1))
                    fprintf('Check File: %s\n',path_to_qptiff_PDL1);
                    continue;
                end

                if(~isfile(path_to_qptiff_PD1))
                    fprintf('Check File: %s\n',path_to_qptiff_PD1);
                    continue;
                end

                if(~isfile(path_to_qptiff_Tact))
                    fprintf('Check File: %s\n',path_to_qptiff_Tact);
                    continue;
                end

                if(~isfile(path_to_DAPI_PDL1))
                    fprintf('Check File: %s\n',path_to_DAPI_PDL1);
                    continue;
                end

                if(~isfile(path_to_DAPI_PD1))
                    fprintf('Check File: %s\n',path_to_DAPI_PD1);
                    continue;
                end

                if(~isfile(path_to_DAPI_Tact))
                    fprintf('Check File: %s\n',path_to_DAPI_Tact);
                    continue;
                end

                if(~isfile(path_to_mat_HE_uint8))

                    tload= tic;
                    load(path_to_mat_HE,'final_result_class_index');
                    final_result_class_index_unit8 = uint8(final_result_class_index);
                    save(path_to_mat_HE_uint8,'final_result_class_index_unit8','-v7.3');
                    clear final_result_class_index
                    tend = toc(tload);
                    fprintf('Time taken to load final_result_class_index map and resave to unit8: %s\n',convert_tic_to_time(tend));

                else

                    tload= tic;
                    load(path_to_mat_HE_uint8,'final_result_class_index_unit8');
                    tend = toc(tload);
                    fprintf('Time taken to load  uint8 final_result_class_index map: %s\n',convert_tic_to_time(tend));

                end

                f(output_path,path_to_qptiff_HE, final_result_class_index_unit8,path_to_DAPI_PDL1,path_to_DAPI_PD1,path_to_DAPI_Tact,slide_meta_data);

            end
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
            close all;
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
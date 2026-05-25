%Function to plot nuclei intensity statistics along with manual cropped nuclei measurements.
%Uses combine_tile_to_image() and compute_qupath_feature()
%INPUT
% min_index and max_index: Range of the slides to be processed
% root_folder: folder will all the working data
% overwrite_mat_file: flag to overwrite the mat file
%OUTPUT
% Data is saved to location same as original qptiff.

% Steps:
%1) Read the Mat file
%2) Read the tiles after watershed.  Combine them to DAPI_mask for use with compute_qupath_feature()
%3) Define threshold_list and qptiff_folder_path according to input file.
%4) Use compute_qupath_feature().
%5) Save to xxx_qupath_feature.mat

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function run_to_save_nuclei_measurements(min_index,max_index,root_folder,overwrite_mat_file)
    % clear all;clc;close all
    % clc;close all;

    tStart = tic;    

    folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
    out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
    out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];

    path_list = dir(folder_path);


    %We have done for i=1 to 254. %
    for index=min_index:min(max_index,length(path_list))%134%length(path_list)
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder_from_qupath))

            tStart_iter = tic;

            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('In Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);



            if(contains(outfolder_tile_combined,'PDL1'))
                %                 threshold_list = [20,8,42,24,24]; %As per EM based calculation.
                %                 kit_index = 1:4; %As per manual observation
                %                 kit_index = 5:8;
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];

            end
            if(contains(outfolder_tile_combined,'PD1'))
                %                 threshold_list = [20,19,10,60,27]; %As per EM based calculation.
                %                 kit_index = 1:4; %As per manual observation
                %                 kit_index = 5:8;
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
            end

            if(contains(outfolder_tile_combined,'Tact'))
                %                 threshold_list = [20,29,15,45,34]; %As per EM based calculation.
                %                 kit_index = 9:12; %As per manual observation
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
            end
            %

            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
            if(or((~isfile(output_mat_file_name)), and(isfile(output_mat_file_name),overwrite_mat_file)))
                
                if( and(isfile(output_mat_file_name),overwrite_mat_file))
                        fprintf('Rewriting  nuclei measurements Mat file\n');                            
                end
                
                fprintf('Reading QPTIFF and computing   nuclei measurements..\n');
                
                DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);
                [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask);
                tStart_save = tic;
                fprintf('Saving  nuclei measurements \n');
                save(output_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','-v7.3');

                tEnd_save= toc(tStart_save);
                fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));


            else
                fprintf('Mat file %s already exists. Continuing to next QPTIFF\n',output_mat_file_name);
                load(output_mat_file_name, 'qptiff_name');
            end

            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
            clear  nuclei_Measurements;
        end
    end
    tEnd = toc(tStart);
    fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
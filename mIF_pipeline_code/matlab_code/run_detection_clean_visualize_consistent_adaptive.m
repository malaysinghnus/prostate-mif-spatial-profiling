%Function to save consolidate visualization using multiple methods
%Tophat 27 sigma 2 images are processed.
% Ultivue and spatial features are computed.
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% threshold_type_list: automated thresholding methods, the methods are as defined
% on 11 Feb 2021.

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function run_detection_clean_visualize_consistent_adaptive(batch_id,pattern,sample_count,half_block_width_list)

    for half_block_width = half_block_width_list
        if(half_block_width<30)
            error('Block width=%d. It should be at least 60.\n',2*half_block_width);
        end
    end
    function_params.type='tophat';
    function_params.disk_radius=27;
    function_params.smooth=2;


    tStart = tic;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    path_list = dir(folder_path);

    if(~isempty(pattern))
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

            fprintf('In Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);

            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);


            str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');
            original_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
            improved_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.





            if(and(isfile(original_measurement_mat_file_name), isfile(improved_measurement_mat_file_name)))

                fprintf('Loading measurements and corresponding detection MAT files\n');

                tStart_load = tic;
                fprintf('Loading Original nuclei Measurements from:\n%s\n',original_measurement_mat_file_name);
                load(original_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');
                original_nuclei_Measurements = nuclei_Measurements;
                load(improved_measurement_mat_file_name, 'nuclei_Measurements');
                improved_nuclei_Measurements = nuclei_Measurements;
                tEnd_load= toc(tStart_load);



                %                 Define the list of mat files with all idx_ultivue
                fprintf('Parsing all detections... \n\n');

%                 [index_vector_merged, idx_list,name_list,file_name_list] = find_detection_list (path_to_qptiff,improved_nuclei_Measurements,sample_count);

                phenotype_name= get_phenotype_name(kit_name);
                [index_vector_merged,idx_list,name_list,file_name_list] = find_detection_list_for_all_phenotypes (path_to_qptiff,original_nuclei_Measurements,improved_nuclei_Measurements,sample_count,threshold_list,phenotype_name);


                fprintf('\nParsed all detections... \n\n');

                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

                list_temp = [original_nuclei_Measurements{1}.MeanIntensity];
                nuclei_count  = length(list_temp);
                fprintf('#Num_nuclei:%d\n',nuclei_count);
                clear list_temp nuclei_Measurements;
                %                 DAPI_centroids = double(cat(1,nuclei_Measurements{1}.Centroid)); %

                tStart_DAPI = tic;
                fprintf('Initiating  DAPI binary mask computation...\n');
                DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);
                tEnd_DAPI = toc(tStart_DAPI);
                fprintf('Time taken to compute DAPI binary masks %d hours %d minutes and %2.2f seconds \n', floor(tEnd_DAPI/3600),floor(rem(tEnd_DAPI,3600)/60), rem(tEnd_DAPI,60));

                tStart_write = tic;
                fprintf('Initiating  regionprops for PixelIdxList ...\n');


                nuclei_Measurements_pixel_list_ID = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');

                tEnd_write = toc(tStart_write);
                fprintf('Time taken to define phenotype channels in binary masks %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));

                output_name =char(strcat('output_single_detection_all_QC'));
                %                 nuclei_information.phenotype_name = get_phenotype_name(kit_name);
%                 plot_and_compare_all_ultivue_detections(index_vector_merged,DAPI_mask,nuclei_Measurements_pixel_list_ID, idx_list,name_list,file_name_list, kit_name, path_to_qptiff,slideID,half_block_width_list,output_name);
                plot_and_compare_all_detections(index_vector_merged,DAPI_mask,nuclei_Measurements_pixel_list_ID, idx_list,name_list,file_name_list, kit_name, path_to_qptiff,slideID,half_block_width_list,output_name);




            else
                fprintf(' Nuclei Measurements file not found skipping.. \n%s\n%s\n',original_measurement_mat_file_name,improved_measurement_mat_file_name);
            end
            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
        end
    end
    tEnd = toc(tStart);
    fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
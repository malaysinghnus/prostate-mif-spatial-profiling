%Function to visualize spatial qupath features 
%INPUT
% min_index and max_index: Range of the slides to be processed
% root_folder: folder will all the working data
% batch_id: Batch ID for the data
%OUTPUT
% Features are saved to location same as original qptiff.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function run_to_visualise_spatial_feature(batch_id,pattern)
    close all;
    
    tStart = tic;
    min_index=3;
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    
    path_list = dir(folder_path);
    save_qptiff = false;
    save_binary_tif = false;

    if(~isempty(pattern))
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list =  all_index(contains(name_list(:),pattern));
        % ind = index_list >146;
        % index_list = index_list(ind);
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end

    for index=index_list %min_index:max_index %index_list%min_index:max_index %length(path_list)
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

            
            DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);
                
            measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];

            if(isfile(measurement_mat_file_name))
                tStart_load = tic;
                fprintf('Loading Nuclei Measurements from:\n%s\n',measurement_mat_file_name);


                load(measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');
                tEnd_load= toc(tStart_load);

                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

            else
                fprintf('Reading QPTIFF for Nuclei Measurements\n');

                [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask);

                tStart_save = tic;
                fprintf('Saving Nuclei Measurements\n');
                %                 output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
                save(measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','-v7.3');

                tEnd_save= toc(tStart_save);
                fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));
            end
            list_temp = [nuclei_Measurements{1}.MeanIntensity];
            nuclei_count  = length(list_temp);
            fprintf('#Num_nuclei:%d\n',nuclei_count);
            
             input_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20200820.mat']; %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of Exclusive panCK with each Ultivue Phenotypes
%             input_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20200904.mat']; %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of Exclusive panCK with each Ultivue Phenotypes
            if(isfile(input_feature_mat_file_name))
                fprintf('Reading Qupath Feature \n');
                tStart_load_qupath_feature = tic;
                load(input_feature_mat_file_name, 'qupath_feature_enhanced','nuclei_information','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list');
                tEnd_load_feature = toc(tStart_load_qupath_feature);
                fprintf('Time taken to load qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_load_feature/3600),floor(rem(tEnd_load_feature,3600)/60), rem(tEnd_load_feature,60));
            else
                fprintf('Computing qupath feature from the Nuclei Measurements\n');
                tStart_compute_qupath_feature = tic;
                [total_tissue_area_in_mm,total_tissue_area_in_pixel, qupath_feature_enhanced,nuclei_information] = compute_qupath_feature_enhanced(DAPI_mask,nuclei_Measurements, kit_name,threshold_list,save_qptiff,save_binary_tif,qptiff_name,path_to_qptiff,slideID,channel_index_list,channel_names);
                save(input_feature_mat_file_name, 'qupath_feature_enhanced','nuclei_information','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list','-v7.3');
                tEnd_compute_feature = toc(tStart_compute_qupath_feature);
                fprintf('Time taken to compute qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_compute_feature/3600),floor(rem(tEnd_compute_feature,3600)/60), rem(tEnd_compute_feature,60));
            end
            
            fprintf('Visualizing spatial qupath feature\n');
            visualise_spatial_feature(nuclei_information);
                
            
            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
            clear nuclei_Measurements DAPI_mask;
        end
    end

    tEnd = toc(tStart);
    fprintf('Qupath feature computation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
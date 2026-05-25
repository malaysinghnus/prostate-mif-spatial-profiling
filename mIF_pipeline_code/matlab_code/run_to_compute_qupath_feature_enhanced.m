%Function to compute all individual feature components from qupath segmentation calls compute_qupath_feature_enhanced()
%INPUT
% batch_id: Batch ID for the data
% pattern: slide id of patient to process
%OUTPUT
% Features are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function run_to_compute_qupath_feature_enhanced(batch_id,pattern,threshold_type)

    close all;
    
    tStart = tic;
    save_qptiff = false;
    save_binary_tif = false;

    min_index=3;
    
    switch lower(threshold_type)
        case 'manual_mean'
            [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths_for_manual_mean(batch_id);
        case 'manual_gmm'
            [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
        otherwise
            fprintf('Please input one of the following detection methods. Exiting.\n');
            fprintf('manual_gmm\n');
            fprintf('manual_mean\n');
            return;
    end

    
    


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

    for index=index_list %min_index:max_index %index_list  %min_index:max_index %index_list%min_index:max_index %length(path_list)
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
            
            %             output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20191231.mat']; %Inclusive phenotype as defined by Kit.
            %             %% 20191231 data has led to wrong column names in PD1 and Tact kits. This issue is fixed in next version of compute_qupath_feature_enhanced%%%
            %             output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20200602.mat']; %Mutually exclusive and exhaustive phenotypes

            output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20200820.mat']; %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of all Ultivue Phenotype pairs
            %We introduced manual thresholding method using mean manual
            %threshold accross minibatches on 1 May 2022.

            switch lower(threshold_type)
                case 'manual_mean'
                    %mat_suffix_date = '20220501'; % Manual using mean on the original images.
                    output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20220501.mat']; %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of all Ultivue Phenotype pairs                    

                     [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id);

                case 'manual_gmm'
                    mat_suffix_date = '20200820'; % Manual GMM on the original images.
                otherwise
                    fprintf('Please input one of the following detection methods. Exiting.\n');
                    fprintf('manual_gmm\n');
                    fprintf('manual_mean\n');
                    return;
            end

            measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
            if(~isfile(output_feature_mat_file_name))
                % %             %We don't read DAPI_mask in high res as the binary TIF have
                % %             higher I/O time when compared to time taken in combination of
                % %             watershed tiles
                % %             We can do this step in case we don't have watershed tiles. but
                % %             this case we will most likely not have Binary TIF as well.
                % %             The Binary TIF here is for record purpose only. reading
                % %             directly from it is slower when compared to tiles.
                % %             tile watershed + tile combination is 4min
                % %             tile combination is 24 sec
                % %             Read from Binary TIF is 2min 30 sec = ~3min.
                % %             computing nuclei measurement is ~15mins
                % %             loading nuclei measurement from MAT is ~2 sec
                % %             Feature computation is 20-30 sec from nuclei measurement data
                %
                %
                %             DAPI_mask_file_name = [path_to_qptiff 'output' filesep slideID '_All_Nuclei.tif'];
                %             if(isfile(DAPI_mask_file_name))
                %                 tStart_DAPI_load = tic;
                %                 DAPI_mask = imread(DAPI_mask_file_name);
                %                 tEnd_DAPI_load= toc(tStart_DAPI_load);
                %                 fprintf('Time taken to read DAPI mask from binary TIF  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_DAPI_load/3600),floor(rem(tEnd_DAPI_load,3600)/60), rem(tEnd_DAPI_load,60));
                %             else
                %                 tStart_DAPI_IO = tic;
                %                 DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);
                %                 mem = whos('DAPI_mask');
                %                 if(mem.bytes>(2^31-1))
                %                     write_big_tiff(DAPI_mask,DAPI_mask_file_name,1);
                %                 else
                %                     imwrite(DAPI_mask, DAPI_mask_file_name) ;
                %                 end
                %                 tEnd_DAPI_IO= toc(tStart_DAPI_IO);
                %                 fprintf('Time taken to compute and save DAPI mask   %d hours %d minutes and %2.2f seconds\n', floor(tEnd_DAPI_IO/3600),floor(rem(tEnd_DAPI_IO,3600)/60), rem(tEnd_DAPI_IO,60));
                %             end

                DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);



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

                fprintf('Computing qupath feature from the Nuclei Measurements\n');

                tStart_compute_qupath_feature = tic;

                switch lower(threshold_type)
                    case 'manual_mean'
                        [total_tissue_area_in_mm,total_tissue_area_in_pixel, qupath_feature_enhanced,nuclei_information] = compute_qupath_feature_enhanced_manual_mean(DAPI_mask,nuclei_Measurements, kit_name,threshold_list,save_qptiff,save_binary_tif,qptiff_name,path_to_qptiff,slideID,channel_index_list,channel_names);
                    case 'manual_gmm'
                        [total_tissue_area_in_mm,total_tissue_area_in_pixel, qupath_feature_enhanced,nuclei_information] = compute_qupath_feature_enhanced(DAPI_mask,nuclei_Measurements, kit_name,threshold_list,save_qptiff,save_binary_tif,qptiff_name,path_to_qptiff,slideID,channel_index_list,channel_names);

                    otherwise
                        fprintf('Please input one of the following detection methods. Exiting.\n');
                        fprintf('manual_gmm\n');
                        fprintf('manual_mean\n');
                        return;
                end

       

                save(output_feature_mat_file_name, 'qupath_feature_enhanced','nuclei_information','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list','-v7.3');
                tEnd_compute_qupath_feature = toc(tStart_compute_qupath_feature);
                fprintf('Time taken to compute qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_compute_qupath_feature/3600),floor(rem(tEnd_compute_qupath_feature,3600)/60), rem(tEnd_compute_qupath_feature,60));

                
            else
                fprintf('Qupath features already computed and saved to %s.\n',output_feature_mat_file_name);
                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                qptiff_name =imds.Files{1};
                clear imds;

                load(measurement_mat_file_name, 'nuclei_Measurements');
                load(output_feature_mat_file_name, 'qupath_feature_enhanced','nuclei_information','threshold_list');

                fprintf('Saving qupath feature statistics%s.\n',output_feature_mat_file_name);
                save_qupath_feature_enhanced_data(outfolder_tile_combined,root_folder,batch_id,qupath_feature_enhanced,nuclei_information,nuclei_Measurements,threshold_list,'Original QPTIFF and Manual Mean');

            end

            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
            clear nuclei_Measurements DAPI_mask;
        end
    end

    tEnd = toc(tStart);
    fprintf('Qupath feature computation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
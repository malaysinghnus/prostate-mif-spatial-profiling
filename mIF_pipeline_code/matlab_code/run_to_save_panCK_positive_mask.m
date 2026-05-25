%Function to compute all individual feature components from qupath segmentation calls compute_qupath_feature_enhanced()


%INPUT
% min_index and max_index: Range of the slides to be processed
% root_folder: folder will all the working data
%OUTPUT
% Features are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function run_to_save_panCK_positive_mask(root_folder)
    close all;

    tStart = tic;


    folder_path = [root_folder 'global_nuclei_mask_Nov_2019'];
    out_folder_path_watershed = [root_folder  'global_nuclei_mask_watershed_Nov_2019'];
    out_folder_path_combined = [root_folder 'global_nuclei_mask_combined_Nov_2019'];

    path_list = dir(folder_path);
    save_qptiff = true;

    path_list_table = struct2table(path_list);
    name_list = table2array(path_list_table(1:end,1));
%     pattern = ["15298","15823","384","13641","23852","18719"];
% pattern=["3275"];
 pattern=["3703_16","5369_15"];

    all_index = 3:length(path_list);
    index_list =  all_index(contains(name_list(:),pattern));
    max_index = max(index_list);
    
%     max_index = max(all_index);
    
    for index=index_list %  all_index %min_index:max_index %length(path_list)
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder_from_qupath))

            tStart_iter = tic;

            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('In Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,742));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);

            if(contains(outfolder_tile_combined,'PDL1'))
                threshold_list = [20,16,18,7,16]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-l1';
                qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];

            end
            if(contains(outfolder_tile_combined,'PD1'))
                threshold_list = [20,20,10,5,16]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-1';
                qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
            end

            if(contains(outfolder_tile_combined,'Tact'))
                threshold_list = [20,26,18,5,12]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 't-act';
                qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
            end

            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;


            qptiff_name =imds.Files{1};


            DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);

            input_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];

            if(isfile(input_mat_file_name))
                tStart_load = tic;
                fprintf('Loading Nuclei Measurements from:\n%s\n',input_mat_file_name);

                load(input_mat_file_name, 'nuclei_Measurements');
                tEnd_save= toc(tStart_load);
                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));

                list_temp = [nuclei_Measurements{1}.MeanIntensity];
                nuclei_count  = length(list_temp);
                fprintf('#Num_nuclei:%d\n',nuclei_count);
            else

                [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask);

                tStart_save = tic;
                fprintf('Saving Nuclei Measurements\n');
                output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
                save(output_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','-v7.3');

                tEnd_save= toc(tStart_save);
                fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));

            end



            fprintf('Saving panCK posiive mask from the Nuclei Measurements\n');

            tStart_compute_qupath_feature = tic;
            save_panCK_positive_mask_to_qptiff(DAPI_mask,nuclei_Measurements, kit_name,threshold_list,save_qptiff,qptiff_name,path_to_qptiff,slideID);

            tEnd_compute_feature = toc(tStart_compute_qupath_feature);
            fprintf('Time taken to save panCK positive mask d is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_compute_feature/3600),floor(rem(tEnd_compute_feature,3600)/60), rem(tEnd_compute_feature,60));

            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
            clear nuclei_Measurements;
        end
    end

    tEnd = toc(tStart);
    fprintf('Qupath feature based positive panCK mask computation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
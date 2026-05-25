%Function to save qupath features using various threshold methods
%Tophat 27 sigma 2 images are processed.
% Ultivue and spatial features are computed.
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% MagnificationIndex: Index to identify the magnification at which the
% predictions were aligned

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_to_save_prediction_stats(batch_id, pattern,MagnificationIndex)

    tStart = tic;

    min_index=3;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);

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

            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);


            %Find list of Predictions
            prediction_folder = [path_to_qptiff 'output' filesep];
            prediction_list = dir([prediction_folder '*_Prediction_*.tif']);

            %Loop over all predictions
            for prediction_index =1:length(prediction_list)
                prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
                prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');

                fprintf('Processing Prediction:- %s.\n',prediction_name);
                output_csv_file_name =strcat(path_to_qptiff,filesep,slideID,'_region_areas_',prediction_name,'_',num2str(MagnificationIndex,'%d'),'.csv');

                if(~isfile(output_csv_file_name))
                    tStart_load =tic;
                    prediction_mask = logical(imread(prediction_mask_file_name));
                    tEnd_load = toc(tStart_load);

                    fprintf('\nPrediction mask loaded in %s, now parsing for prediction DAPI mask and measurements\n',convert_tic_to_time(tEnd_load));
                    tStart_regionprops =tic;
                    prediction_mask_measurements = regionprops('table',prediction_mask,prediction_mask,'Area');
                    tEnd_regionprops = toc(tStart_regionprops);
                    fprintf('\nPrediction mask parsed in %s\n',convert_tic_to_time(tEnd_regionprops));
                    
                    %Saving such that we have partial results while
                    %code runs
                    writetable(prediction_mask_measurements, output_csv_file_name);
                end

            end
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
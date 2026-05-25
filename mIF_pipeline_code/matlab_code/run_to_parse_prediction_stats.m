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
function run_to_parse_prediction_stats(kit_name,batch_id, pattern,MagnificationIndex)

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


    switch lower(kit_name)

        case {'pd-l1','pdl1'}
            kit_name_print = 'PDL1';

        case {'pd-1','pd1'}
            kit_name_print = 'PD1';
        case {'t-act','tact'}
            kit_name_print = 'Tact';
    end
    table_header_names=["slide_ID","Times","Magnification_Index","HE_Prediction","Batch","Area"];

    Time_stamp_table_he_g3 = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    Time_stamp_table_he_g4 = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    Time_stamp_table_he_g5 = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    Time_stamp_table_he_stroma = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    Time_stamp_table_he_normal = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
    Time_stamp_table_he_unknown = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);


    times = 2^(MagnificationIndex-1);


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

                if(isfile(output_csv_file_name))
                    prediction_mask_measurements = readtable(output_csv_file_name,'PreserveVariableNames',true);


                    for row_index  = 1:height(prediction_mask_measurements)
                        %     table_header_names=["slide_ID","Times","Magnification_Index","HE_Prediction","Batch","Area"];

                        %Add entry to table
                        row_time{1} = slideID;
                        row_time{2} = times;
                        row_time{3} = MagnificationIndex;
                        row_time{4} = prediction_name;
                        row_time{5} = batch_id;
                        row_time{6} = table2array(prediction_mask_measurements(row_index,1));
                        temp_table  = cell2table(row_time,'VariableNames',table_header_names);

                        switch lower(prediction_name)

                            case {"he_g3"}


                                Time_stamp_table_he_g3 = [Time_stamp_table_he_g3;temp_table];

                                %Saving such that we have partial results while
                                %code runs

                                output_csv_file_name_t =strcat(qptiff_folder_path,filesep,kit_name_print,'_Prediction_area_',num2str(MagnificationIndex,'%d'),'_',prediction_name,'_batch_',num2str(batch_id,'%d'),'.csv');
                                writetable(Time_stamp_table_he_g3, output_csv_file_name_t);


                            case {"he_g4"}

                                Time_stamp_table_he_g4 = [Time_stamp_table_he_g4;temp_table];

                                %Saving such that we have partial results while
                                %code runs

                                output_csv_file_name_t =strcat(qptiff_folder_path,filesep,kit_name_print,'_Prediction_area_',num2str(MagnificationIndex,'%d'),'_',prediction_name,'_batch_',num2str(batch_id,'%d'),'.csv');
                                writetable(Time_stamp_table_he_g4, output_csv_file_name_t);


                            case {"he_g5"}

                                Time_stamp_table_he_g5 = [Time_stamp_table_he_g5;temp_table];

                                %Saving such that we have partial results while
                                %code runs

                                output_csv_file_name_t =strcat(qptiff_folder_path,filesep,kit_name_print,'_Prediction_area_',num2str(MagnificationIndex,'%d'),'_',prediction_name,'_batch_',num2str(batch_id,'%d'),'.csv');
                                writetable(Time_stamp_table_he_g5, output_csv_file_name_t);


                            case {"he_normal"}

                                Time_stamp_table_he_normal = [Time_stamp_table_he_normal;temp_table];

                                %Saving such that we have partial results while
                                %code runs

                                output_csv_file_name_t =strcat(qptiff_folder_path,filesep,kit_name_print,'_Prediction_area_',num2str(MagnificationIndex,'%d'),'_',prediction_name,'_batch_',num2str(batch_id,'%d'),'.csv');
                                writetable(Time_stamp_table_he_normal, output_csv_file_name_t);


                            case {"he_stroma"}

                                Time_stamp_table_he_stroma = [Time_stamp_table_he_stroma;temp_table];

                                %Saving such that we have partial results while
                                %code runs

                                output_csv_file_name_t =strcat(qptiff_folder_path,filesep,kit_name_print,'_Prediction_area_',num2str(MagnificationIndex,'%d'),'_',prediction_name,'_batch_',num2str(batch_id,'%d'),'.csv');
                                writetable(Time_stamp_table_he_stroma, output_csv_file_name_t);


                            case {"he_unkown"}

                                Time_stamp_table_he_unknown = [Time_stamp_table_he_unknown;temp_table];

                                %Saving such that we have partial results while
                                %code runs

                                output_csv_file_name_t =strcat(qptiff_folder_path,filesep,kit_name_print,'_Prediction_area_',num2str(MagnificationIndex,'%d'),'_',prediction_name,'_batch_',num2str(batch_id,'%d'),'.csv');
                                writetable(Time_stamp_table_he_unknown, output_csv_file_name_t);

                            otherwise
                                %DO NOTHING
                        end

                    end
                end

            end
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
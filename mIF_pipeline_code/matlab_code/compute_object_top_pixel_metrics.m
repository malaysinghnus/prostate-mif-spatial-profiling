%Function to  plot pixel threshold metrics
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% overwrite_flag: overwrite flag
% percent_list: list of percentages in term of fraction

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function compute_object_top_pixel_metrics(batch_id, pattern,overwrite_flag,percent_list)



    function_params.type='tophat';
    function_params.disk_radius=27;
    function_params.smooth=2;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);


    path_list = dir(folder_path);


    if(~isempty(pattern))
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list = all_index(contains(name_list(:),pattern));
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end

    for index=index_list
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder_from_qupath))

            tStart_DAPI = tic;

            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('In Folder : %s index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder : %s \n',outfolder_watershed);
            fprintf('Out Combined Folder : %s \n',outfolder_tile_combined);



            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);

            if(~isfolder(qptiff_folder_path))
                fprintf("Batch ID not defined. Exiting\n");
            end

            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;


            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);
            %Save to MAT
            output_mat_file_name =[path_to_qptiff slideID '_cell_top_pixel_threshold_data_improved.mat'];



            if(or( ~(isfile(output_mat_file_name)), overwrite_flag))

                str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');
                original_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
                improved_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.

                fprintf('Computing top percent pixel measurements...\n');


                %Measurements have been saved

                fprintf('Loading measurements and Now computing thresholds\n');

                if(and(isfile(original_measurement_mat_file_name), isfile(improved_measurement_mat_file_name)))


                    path_to_qptiff_improved = strcat(path_to_qptiff,filesep,'output',filesep,slideID,'_qupath_improved_tophat_27.qptiff');
                    fprintf('Reading Improved  QPTIFF with %s kit in folder:\n%s\n' , kit_name,  path_to_qptiff_improved);
                    fprintf('QPTIFF Name %s\n' , path_to_qptiff_improved);


                    VPIO = VectraPolarisIO(path_to_qptiff_improved) ;


                    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                    channel_names{1} = VPIO.Filters.Markers{1};

                    for channel_index=2:VPIO.Filters.Nchannel

                        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
                        for percent = percent_list
                            tStart_percent = tic;
                            output_percent_measurements_mat_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_measurements_improved.mat'];
                            
                            if(isfile(output_percent_measurements_mat_file_name))


                                load(output_percent_measurements_mat_file_name,'mean_cell_measurements_improved');
                                
                                
                                output_file_name_improved =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f')];
                                image_type = '_improved';
                                
%                                 output_percent_metrics_mat_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_measurements_histogram_metrics_improved.mat'];
%                                 fprintf('%s\n',strcat('Computing Histograms  and optimized thresholds for Top',32,num2str(percent*100,'%d'),'% Pixels',32, channel_names{channel_index}));
%                                 
%                                 fprintf('All Histograms have 256 bins. Mean and Median of Image: [0 255] with bin width=1\n');
%                                 
%                                 if (or(~isfile(output_percent_metrics_mat_file_name),overwrite_flag))
%                                     
%                                     
%                                     
%                                     tStart_count = tic;
%                                     
%                                     parsed_metric_improved_all = compute_top_pixel_in_cell_optimized_metrics(mean_cell_measurements_improved,percent,output_file_name_improved,image_type);
%                                     
%                                     
%                                     close all;
%                                     
%                                     
%                                     save(output_percent_metrics_mat_file_name,'parsed_metric_improved_all','-v7.3');
%                                     
%                                     tEnd_count = toc(tStart_count);
%                                     fprintf('\nTime taken for counting pixels and generating PDF is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_count));
%                                     fprintf('\nData saved to %s.mat\n\n',output_percent_metrics_mat_file_name);
%                                     
%                                 else
%                                     fprintf('\nData already saved to %s.mat\n\n',output_percent_metrics_mat_file_name);
%                                 end


% 
%                                 output_percent_metrics_mat_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_measurements_fuzzy_metrics_improved.mat'];
% 
%                                 if (or(~isfile(output_percent_metrics_mat_file_name),overwrite_flag))
% 
%                                     tStart_count = tic;
%                                     
%                                     parsed_metric_improved_all_fuzzy = compute_top_pixel_in_cell_optimized_metrics_fuzzy(mean_cell_measurements_improved,percent,output_file_name_improved,image_type);
% 
%                                     close all;
%                                     save(output_percent_metrics_mat_file_name,'parsed_metric_improved_all_fuzzy','-v7.3');
% 
%                                     tEnd_count = toc(tStart_count);
%                                     fprintf('\nTime taken for counting pixels and generating PDF is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_count));
%                                     fprintf('\nData saved to %s.mat\n\n',output_percent_metrics_mat_file_name);
% 
%                                 else
%                                     fprintf('\nData already saved to %s.mat\n\n',output_percent_metrics_mat_file_name);
%                                 end

                                output_percent_metrics_mat_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_measurements_GMM_metrics_improved.mat'];
                                if (or(~isfile(output_percent_metrics_mat_file_name),overwrite_flag))
                                    
                                    tStart_count = tic;
                                    parsed_metric_improved_all_GMM = compute_top_pixel_in_cell_optimized_metrics_GMM(mean_cell_measurements_improved,percent,output_file_name_improved,image_type);
                                    close all;
                                    
                                    
                                    save(output_percent_metrics_mat_file_name,'parsed_metric_improved_all_GMM','-v7.3');
                                    
                                    tEnd_count = toc(tStart_count);
                                    fprintf('\nTime taken for counting pixels and generating PDF is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_count));
                                    fprintf('\nData saved to %s.mat\n\n',output_percent_metrics_mat_file_name);
                                    
                                else
                                    fprintf('\nData already saved to %s.mat\n\n',output_percent_metrics_mat_file_name);
                                end
                                
                                



                                fprintf('Plotting to be done..\n');
                            else
                                fprintf('\n this file does not exist. please check %s\n',output_percent_measurements_mat_file_name);

                            end
                            close all;
                            clear legend_char channel_data channel_data_improved otsu_channel_data_cell_mask moments_channel_data_cell_mask otsu_channel_data_improved_cell_mask moments_channel_data_improved_cell_mask channel_data_cell channel_data_improved_cell

                            tStart_percent = toc(tStart_percent);
                            fprintf('Time taken for top %d percent pixel mean threshold metrics computation grayscale channel %s is %s (hh:mm:ss).\n', percent*100, channel_names{channel_index},convert_tic_to_time(tStart_percent));
                        end
                    end
                end

            end

            close all;
            fprintf("Done\n");
            tEnd_DAPI = toc(tStart_DAPI);
            fprintf('Time taken for saving %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_DAPI));
        end
    end
end
%Function to  plot pixel threshold metrics
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% overwrite_flag: overwrite flag
% percent_list: list of percentages in term of fraction

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function plot_object_top_pixel_metrics(batch_id, pattern,overwrite_flag,percent_list)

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
            output_mat_file_name =[path_to_qptiff slideID '_cell_top_pixel_threshold_data.mat'];

            str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');

            original_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
            improved_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.

            if( and(isfile(original_measurement_mat_file_name), isfile(improved_measurement_mat_file_name)))
                tStart_load = tic;
                fprintf('Loading Nuclei Measurements from:\n%s\nand\n%s\n',original_measurement_mat_file_name,improved_measurement_mat_file_name);


                load(original_measurement_mat_file_name, 'nuclei_Measurements');

                nuclei_Measurements_original = nuclei_Measurements;

                load(improved_measurement_mat_file_name, 'nuclei_Measurements');

                nuclei_Measurements_improved = nuclei_Measurements;

                tEnd_load= toc(tStart_load);

                clear nuclei_Measurements;

                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));



                if(or( ~(isfile(output_mat_file_name)), overwrite_flag))

                    DAPI_mask = watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);


                    MagnificationIndex =1;
                    fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    VPIO = VectraPolarisIO(imds.Files{1}) ;
                    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                    channel_names{1} = VPIO.Filters.Markers{1};


                    qptiff_name =imds.Files{1};
                    fprintf('QPTIFF Name %s\n' , qptiff_name);
                    
                    tmppath = VPIO.createBigTif(VPIO.ImSize) ;
                    block_patch_size = [1024 1024] ; %By LG
                    for channel_index=2:VPIO.Filters.Nchannel

                        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
                        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});

                        channel_data = VPIO.read(IDX);

                        tStart_background = tic;
                        if(contains(function_params.type,'tophat'))
                            channel_data_improved = VPIO.patch_applyfunc_image(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Top_Hat');
                        end
                        tEnd_background = toc(tStart_background);

                        fprintf('Time taken for background removal  in %s is %s (hh:mm:ss).\n', channel_names{channel_index}, convert_tic_to_time(tEnd_background));

                        mean_data_vector_original = [nuclei_Measurements_original{channel_index}.MeanIntensity];

                        mean_data_vector_improved = [nuclei_Measurements_improved{channel_index}.MeanIntensity];

                        mean_data_vector_original_gray = mean_data_vector_original/255.0;
                        mean_data_vector_improved_gray = mean_data_vector_improved/255.0;

                        histogram_original=   imhist(mean_data_vector_original_gray);
                        histogram_improved=  imhist(mean_data_vector_improved_gray);


                        moments_thres_original = compute_moments_threshold_from_histogram(histogram_original);
                        moments_thres_improved = compute_moments_threshold_from_histogram(histogram_improved);

                        otsu_thres_original = 255*otsuthresh(histogram_original);
                        otsu_thres_improved = 255*otsuthresh(histogram_improved);

                        positive_moments_original_index  = mean_data_vector_original >moments_thres_original;
                        negative_moments_original_index  = ~( positive_moments_original_index);

                        positive_otsu_original_index  = mean_data_vector_original >otsu_thres_original;
                        negative_otsu_original_index  = ~( positive_otsu_original_index);

                        positive_manual_original_index  = mean_data_vector_original >threshold_list(channel_index);
                        negative_manual_original_index  = ~( positive_manual_original_index);

                        positive_moments_improved_index  = mean_data_vector_improved >moments_thres_improved;
                        negative_moments_improved_index  = ~( positive_moments_improved_index);

                        positive_otsu_improved_index  = mean_data_vector_improved >otsu_thres_improved;
                        negative_otsu_improved_index  = ~( positive_otsu_improved_index);

                        tStart_Cell = tic;
                        fprintf('Regionprops for all two cases. Original and  improved with moments and otsu.\n');


                        original_cell_measurements = regionprops(DAPI_mask,channel_data, 'PixelValues');

                        moments_cell_measurements_original_positive = original_cell_measurements(positive_moments_original_index);
                        moments_cell_measurements_original_negative = original_cell_measurements(negative_moments_original_index);

                        otsu_cell_measurements_original_positive = original_cell_measurements(positive_otsu_original_index);
                        otsu_cell_measurements_original_negative = original_cell_measurements(negative_otsu_original_index);

                        manual_cell_measurements_original_positive = original_cell_measurements(positive_manual_original_index);
                        manual_cell_measurements_original_negative = original_cell_measurements(negative_manual_original_index);


                        improved_cell_measurements = regionprops(DAPI_mask,channel_data_improved, 'PixelValues');

                        moments_cell_measurements_improved_positive = improved_cell_measurements(positive_moments_improved_index);
                        moments_cell_measurements_improved_negative = improved_cell_measurements(negative_moments_improved_index);

                        otsu_cell_measurements_improved_positive = improved_cell_measurements(positive_otsu_improved_index);
                        otsu_cell_measurements_improved_negative = improved_cell_measurements(negative_otsu_improved_index);


                        tEnd_Cell = toc(tStart_Cell);
                        fprintf('Time taken for region prop in channel %s is %s (hh:mm:ss).\n', channel_names{channel_index},convert_tic_to_time(tEnd_Cell));



                        for percent = percent_list
                            %                             if (~isfile(strcat(output_fig_file_name,'.mat')))
                            fprintf('%s\n',strcat('Computing Histograms for Top',32,num2str(percent*100,'%d'),'% Pixels',32, channel_names{channel_index}));
                            fprintf('All Histograms have 256 bins. Mean and Median of Image: [0 255] with bin width=1; Entropy of Image: [0 8] with bin width %1.2f\n',8/255);


                            tStart_count = tic;
                            find_detection_index_flag =true;
                            parsed_metric_original_all = plot_top_pixel_in_cell(original_cell_measurements,percent,find_detection_index_flag);
                            parsed_metric_improved_all = plot_top_pixel_in_cell(improved_cell_measurements,percent,find_detection_index_flag);

                            find_detection_index_flag =false;
                            parsed_metric_moments_original_positive = plot_top_pixel_in_cell(moments_cell_measurements_original_positive,percent,find_detection_index_flag);
                            parsed_metric_moments_original_negative= plot_top_pixel_in_cell(moments_cell_measurements_original_negative,percent,find_detection_index_flag);

                            parsed_metric_moments_improved_positive = plot_top_pixel_in_cell(moments_cell_measurements_improved_positive,percent,find_detection_index_flag);
                            parsed_metric_moments_improved_negative = plot_top_pixel_in_cell(moments_cell_measurements_improved_negative,percent,find_detection_index_flag);

                            parsed_metric_otsu_original_positive = plot_top_pixel_in_cell(otsu_cell_measurements_original_positive,percent,find_detection_index_flag);
                            parsed_metric_otsu_original_negative= plot_top_pixel_in_cell(otsu_cell_measurements_original_negative,percent,find_detection_index_flag);

                            parsed_metric_otsu_improved_positive = plot_top_pixel_in_cell(otsu_cell_measurements_improved_positive,percent,find_detection_index_flag);
                            parsed_metric_otsu_improved_negative = plot_top_pixel_in_cell(otsu_cell_measurements_improved_negative,percent,find_detection_index_flag);

                            parsed_metric_manual_original_positive = plot_top_pixel_in_cell(manual_cell_measurements_original_positive,percent,find_detection_index_flag);
                            parsed_metric_manual_original_negative = plot_top_pixel_in_cell(manual_cell_measurements_original_negative,percent,find_detection_index_flag);

                            fprintf('%s\n',strcat('Computed Histograms for Top',32,num2str(percent*100,'%d'),'% Pixels',32, channel_names{channel_index},'.',32,'Now plotting...\n'));

                            close all;
                            %Code to generate histograms and PDF for count


                            output_fig_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f')];

                            save(strcat(output_fig_file_name,'.mat'),'parsed_metric_original_all','parsed_metric_improved_all',...
                                'parsed_metric_moments_original_positive','parsed_metric_moments_original_negative',...
                                'parsed_metric_moments_improved_positive','parsed_metric_moments_improved_negative',...
                                'parsed_metric_otsu_original_positive','parsed_metric_otsu_original_negative',...
                                'parsed_metric_otsu_improved_positive','parsed_metric_otsu_improved_negative',...
                                'parsed_metric_manual_original_positive','parsed_metric_manual_original_negative',...
                                'moments_thres_original', 'moments_thres_improved',...
                                'otsu_thres_original', 'otsu_thres_improved',...
                                '-v7.3');
                            tEnd_count = toc(tStart_count);
                            fprintf('Time taken for counting pixels and generating PDF is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_count));
                            fprintf('\nData saved to %s.mat\n\n',output_fig_file_name);
                            fprintf('Plotting to be done..\n');

                            %plot code goes here
                            %All plots done

                        end
                        clear legend_char channel_data channel_data_improved otsu_channel_data_cell_mask moments_channel_data_cell_mask otsu_channel_data_improved_cell_mask moments_channel_data_improved_cell_mask channel_data_cell channel_data_improved_cell
                    end
                    fprintf('Saving histogram data %s \n' ,output_mat_file_name);
                    save(output_mat_file_name,'channel_names','-v7.3');
                end
            end
            fprintf("Done\n");
            tEnd_DAPI = toc(tStart_DAPI);
            fprintf('Time taken for saving and plotting %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_DAPI));
        end
    end
end
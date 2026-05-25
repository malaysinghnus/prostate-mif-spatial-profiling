%Function to  plot pixel threshold metrics
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% overwrite_flag: overwrite flag
% percent_list: list of percentages in term of fraction

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function plot_object_top_pixel_metrics_GMM(batch_id, pattern,overwrite_flag,percent_list)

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
                %                 tStart_load = tic;
                %                 fprintf('Loading Nuclei Measurements from:\n%s\nand\n%s\n',original_measurement_mat_file_name,improved_measurement_mat_file_name);
                %
                %
                %                 load(original_measurement_mat_file_name, 'nuclei_Measurements');
                %
                %                 nuclei_Measurements_original = nuclei_Measurements;
                %
                %                 load(improved_measurement_mat_file_name, 'nuclei_Measurements');
                %
                %                 nuclei_Measurements_improved = nuclei_Measurements;
                %
                %                 tEnd_load= toc(tStart_load);
                %
                %                 clear nuclei_Measurements;
                %
                %                 fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));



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

                        tStart_Cell = tic;
                        fprintf('Regionprops for all two cases. Original and  improved with moments and otsu.\n');


                        original_cell_measurements = regionprops(DAPI_mask,channel_data, 'PixelValues');
                        improved_cell_measurements = regionprops(DAPI_mask,channel_data_improved, 'PixelValues');

                        tEnd_Cell = toc(tStart_Cell);
                        fprintf('Time taken for region prop in channel %s is %s (hh:mm:ss).\n', channel_names{channel_index},convert_tic_to_time(tEnd_Cell));


                        
                        for percent = percent_list
                            
                            output_mat_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_GMM_optimized.mat'];
                            
                            if (~isfile(output_mat_file_name))
                                fprintf('%s\n',strcat('Computing Histograms for Top',32,num2str(percent*100,'%d'),'% Pixels',32, channel_names{channel_index}));
                                %                             fprintf('All Histograms have 256 bins. Mean and Median of Image: [0 255] with bin width=1; Entropy of Image: [0 8] with bin width %1.2f\n',8/255);
                                fprintf('All Histograms have 256 bins. Mean and Median of Image: [0 255] with bin width=1\n');
                                
                                output_gmm_file_name_original =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_GMM_optimized_original'];
                                output_gmm_file_name_improved =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_GMM_optimized_improved'];
                                
                                tStart_count = tic;

%                                 output_gmm_file_name_original_non_zero =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_GMM_optimized_data_original_non_zero'];
%                                 output_gmm_file_name_improved_non_zero =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_GMM_optimized_data_original_non_zero'];
%                                 
%                                 find_detection_index_flag =true;
%                                 parsed_metric_original_all = plot_top_pixel_in_cell_GMM(original_cell_measurements,percent);
%                                 parsed_metric_improved_all = plot_top_pixel_in_cell_GMM(improved_cell_measurements,percent);
%                                 
%                                 parsed_metric_original_all = plot_top_pixel_in_cell_GMM_non_zero(original_cell_measurements,percent);
%                                 parsed_metric_improved_all = plot_top_pixel_in_cell_GMM_non_zero(improved_cell_measurements,percent);
                                % To Do:
                                % for both original and improved
                                %     1. do  all and non-zero in one go
                                %     a. GMM default and GMM moments
                                %     b. Moments and Otsu
                                %
                                %     First define a crossing/threshold in the above methods and then compute all metrics by one function
                                %     No code duplicates!!!
                                
                                
                                parsed_metric_original_all = plot_top_pixel_in_cell_GMM_optimized(original_cell_measurements,percent,output_gmm_file_name_original);
                                %                              parsed_metric_original_non_zero = plot_top_pixel_in_cell_GMM_optimized_non_zero(original_cell_measurements,percent,output_gmm_file_name_original_non_zero);
                                %
                                %
                                parsed_metric_improved_all = plot_top_pixel_in_cell_GMM_optimized(improved_cell_measurements,percent,output_gmm_file_name_improved);
                                %                             parsed_metric_improved_non_zero = plot_top_pixel_in_cell_GMM_optimized_non_zero(improved_cell_measurements,percent,output_gmm_file_name_improved_non_zero);
                                
                                
                                close all;
                                %Code to generate histograms and PDF for count
                                
                                %                             output_fig_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_GMM'];
                                %                             output_fig_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f') '_GMM_non_zero'];
                                
                                
                                save(strcat(output_mat_file_name,'.mat'),'parsed_metric_original_all','parsed_metric_improved_all','-v7.3');
                                
                                tEnd_count = toc(tStart_count);
                                fprintf('\nTime taken for counting pixels and generating PDF is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_count));
                                fprintf('\nData saved to %s.mat\n\n',output_mat_file_name);                               
                                
                            else
                                fprintf('\nData already saved to %s.mat\n\n',output_mat_file_name);
                            end
                            fprintf('Plotting to be done..\n');

                            close all;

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
    close all;
end
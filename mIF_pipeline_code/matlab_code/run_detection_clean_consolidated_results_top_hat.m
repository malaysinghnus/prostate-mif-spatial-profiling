%Function to save qupath features using various threshold methods
%Tophat 27 sigma 2 images are processed.
% Ultivue and spatial features are computed.
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_detection_clean_consolidated_results_top_hat(batch_id, pattern)

    tStart = tic;
    
    function_params.type='tophat';
    function_params.disk_radius=27;
    function_params.smooth=2;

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


    WSI_names=["Slide_ID","kit_name", "channel_name",...
        "Metric_type",...
        "Improved_WSI_Cell_Moments","Improved_WSI_Cell_Rosin_non_zero","Improved_WSI_Cell_Mu_3sigma","Improved_WSI_Cell_Mu_3sigma_Moderate","Improved_WSI_Cell_Mu_3sigma_Strong","Improved_WSI_Cell_Moments_Tri_First_non_zero",...
        "Improved_WSI_Cell_Count_Moments","Improved_WSI_Cell_Count_Rosin_non_zero","Improved_WSI_Cell_Count_Mu_3sigma","Improved_WSI_Cell_Count_Mu_3sigma_Moderate","Improved_WSI_Cell_Count_Mu_3sigma_Strong","Improved_WSI_Cell_Count_Moments_Tri_First_non_zero",...
        "Improved_WSI_Cell_Percentage_Moments","Improved_WSI_Cell_Percentage_Rosin_non_zero","Improved_WSI_Cell_Percentage_Mu_3sigma","Improved_WSI_Cell_Percentage_Mu_3sigma_Moderate","Improved_WSI_Cell_Percentage_Mu_3sigma_Strong","Improved_WSI_Cell_Percentage_Moments_Tri_First_non_zero",...
        "Improved_WSI_Cell_Density_Moments","Improved_WSI_Cell_Density_Rosin_non_zero","Improved_WSI_Cell_Density_Mu_3sigma","Improved_WSI_Cell_Density_Mu_3sigma_Moderate","Improved_WSI_Cell_Density_Mu_3sigma_Strong","Improved_WSI_Cell_Density_Moments_Tri_First_non_zero"];

    for channel_index =1:4
        WSI_phenotype_table_PDL1_mean{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_PD1_mean{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_Tact_mean{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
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
            input_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20201201.mat']; % Moments and tophat background removal.

            if(and(isfile(original_measurement_mat_file_name), isfile(improved_measurement_mat_file_name)))

                fprintf('Loading measurements and corresponding detection MAT files\n');
                
%                 Define the list of mat files with all threshold_automated information
                
                fprintf('Parsing all detections... \n\n');
                [threshold_automated_list,name_list,file_name_list]= find_detection_list_for_csv (path_to_qptiff);
                fprintf('\nParsed all detections... \n\n');

                tStart_load = tic;
                fprintf('Loading Improved nuclei Measurements from:\n%s\n',improved_measurement_mat_file_name);


%                 load(original_measurement_mat_file_name, 'nuclei_Measurements');
%                 original_nuclei_Measurements = nuclei_Measurements;

                load(improved_measurement_mat_file_name, 'nuclei_Measurements','qptiff_name','channel_names');
                improved_nuclei_Measurements = nuclei_Measurements;

                load(input_feature_mat_file_name, 'nuclei_information');

                clear nuclei_Measurements;
                tEnd_load= toc(tStart_load);

                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

                list_temp = [improved_nuclei_Measurements{1}.MeanIntensity];
                nuclei_count  = length(list_temp);
                fprintf('#Num_nuclei:%d\n',nuclei_count);
                clear list_temp nuclei_Measurements;
                for channel_index =2:5

                    row_WSI_mean = parse_merged_binary_thresholds(slideID, kit_name, channel_names{channel_index},channel_index,...
                        nuclei_information,improved_nuclei_Measurements,threshold_automated_list,file_name_list);


                    clear temp_table WSI_phenotype_table_temp
                    temp_table_mean =cell2table(row_WSI_mean,'VariableNames',WSI_names);

                    switch lower(kit_name)
                        case{'pd-l1','pdl1'}
                            WSI_phenotype_table_temp = WSI_phenotype_table_PDL1_mean{channel_index-1};
                            WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_mean];
                            WSI_phenotype_table_PDL1_mean{channel_index-1} =WSI_phenotype_table_temp;



                        case{'pd-1','pd1'}
                            WSI_phenotype_table_temp = WSI_phenotype_table_PD1_mean{channel_index-1};
                            WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_mean];
                            WSI_phenotype_table_PD1_mean{channel_index-1} =WSI_phenotype_table_temp;

                        case{'t-act','tact'}

                            WSI_phenotype_table_temp = WSI_phenotype_table_Tact_mean{channel_index-1};
                            WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_mean];
                            WSI_phenotype_table_Tact_mean{channel_index-1} =WSI_phenotype_table_temp;

                    end
                    clear temp_table WSI_phenotype_table_temp
                    tt_mean = [WSI_names', row_WSI_mean']; % To check row data
                    close all;
                    clear tt_mean tt_median tt_entropy
                end

                tEnd_iter_full = toc(tStart_iter);
                fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide\n%s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
            else
                fprintf(' Nuclei Measurements file not found skipping.. \n%s\n%s\n',original_measurement_mat_file_name,improved_measurement_mat_file_name);
            end
        end
    end

    for channel_index =1:4
        %Mean

        [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
        phenotype_name = get_phenotype_name('pdl1');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_cell_mean_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '_improved_binary_merged_mean.csv'];
        writetable(WSI_phenotype_table_PDL1_mean{channel_index}, output_csv_file_name_PDL1);

        [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
        phenotype_name = get_phenotype_name('pd1');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_cell_mean_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '_improved_binary_merged_mean.csv'];
        writetable(WSI_phenotype_table_PD1_mean{channel_index}, output_csv_file_name_PD1);

        [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
        phenotype_name = get_phenotype_name('tact');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_cell_mean_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '_improved_binary_merged_mean.csv'];
        writetable(WSI_phenotype_table_Tact_mean{channel_index}, output_csv_file_name_Tact);

    end
    tEnd = toc(tStart);
    fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));


end
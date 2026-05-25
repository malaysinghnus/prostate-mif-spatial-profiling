%Function to  plot pixel threshold metrics
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% overwrite_flag: overwrite flag
% percent_list: list of percentages in term of fraction

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function plot_object_top_pixel_metrics_from_mat(batch_id, pattern,overwrite_flag,percent_list)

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


    WSI_names=["Slide_ID","kit_name", "channel_name",...
        "Top_percentage", "Metric_type",...
        "WSI_Cell_Otsu","WSI_Cell_Moments",    ...
        "WSI_Cell_N_peaks",...
        "WSI_Cell_N_peaks_less_eq_Otsu","WSI_Cell_N_peaks_less_eq_Moments",...
        "WSI_Cell_PDF_Intersection_Otsu","WSI_Cell_PDF_Intersection_Moments",    ...
        "WSI_Cell_Percentage_signal_less_eq_Otsu","WSI_Cell_Percentage_signal_less_eq_Moments", ...
        "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments",    ...
        "Improved_WSI_Cell_N_peaks",...
        "Improved_WSI_Cell_N_peaks_less_eq_Otsu","Improved_WSI_Cell_N_peaks_less_eq_Moments",...
        "Improved_WSI_Cell_PDF_Intersection_Otsu","Improved_WSI_Cell_PDF_Intersection_Moments",    ...
        "Improved_WSI_Cell_Percentage_signal_less_eq_Otsu","Improved_WSI_Cell_Percentage_signal_less_eq_Moments", ...
        "WSI_Cell_mu_1_GMM","WSI_Cell_mu_2_GMM","WSI_Cell_s1_GMM","WSI_Cell_s2_GMM", "WSI_Cell_Intersection_GMM",...
        "Improved_WSI_Cell_mu_1_GMM","Improved_WSI_Cell_mu_2_GMM","Improved_WSI_Cell_s1_GMM","Improved_WSI_Cell_s2_GMM", "Improved_WSI_Cell_Intersection_GMM",...
        "WSI_Cell_proportion_1_GMM","WSI_Cell_proportion_2_GMM","WSI_Cell_converged_GMM","WSI_Cell_AIC","WSI_Cell_BIC",...
        "Improved_WSI_Cell_proportion_1_GMM","Improved_WSI_Cell_proportion_2_GMM","Improved_WSI_Cell_converged_GMM","Improved_WSI_Cell_AIC","Improved_WSI_Cell_BIC",...
        ];

    WSI_names_info=["Slide_ID","kit_name", "channel_name",...
        "Top_percentage", "Metric_type",...
        "WSI_Cell_Mean_Manual", "WSI_Cell_Mean_Otsu","WSI_Cell_Mean_Moments",    ...
        "WSI_Cell_mu_1_Manual","WSI_Cell_mu_2_Manual","WSI_Cell_s1_Manual","WSI_Cell_s2_Manual", "WSI_Cell_Intersection_Manual",...
        "WSI_Cell_mu_1_Otsu","WSI_Cell_mu_2_Otsu","WSI_Cell_s1_Otsu","WSI_Cell_s2_Otsu", "WSI_Cell_Intersection_Otsu",...
        "WSI_Cell_mu_1_Moments","WSI_Cell_mu_2_Moments","WSI_Cell_s1_Moments","WSI_Cell_s2_Moments", "WSI_Cell_Intersection_Moments",...
        "Improved_WSI_Cell_Mean_Otsu","Improved_WSI_Cell_Mean_Moments",    ...
        "Improved_WSI_Cell_mu_1_Otsu","Improved_WSI_Cell_mu_2_Otsu","Improved_WSI_Cell_s1_Otsu","Improved_WSI_Cell_s2_Otsu", "Improved_WSI_Cell_Intersection_Otsu",...
        "Improved_WSI_Cell_mu_1_Moments","Improved_WSI_Cell_mu_2_Moments","Improved_WSI_Cell_s1_Moments","Improved_WSI_Cell_s2_Moments", "Improved_WSI_Cell_Intersection_Moments",...
        ];



    for channel_index =1:4
        WSI_phenotype_table_PDL1_mean{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_PD1_mean{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_Tact_mean{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);


        WSI_phenotype_table_PDL1_median{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_PD1_median{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_Tact_median{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);

        WSI_phenotype_table_PDL1_entropy{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_PD1_entropy{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_Tact_entropy{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
    end



    for channel_index =1:4
        WSI_phenotype_table_PDL1_info_mean{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);
        WSI_phenotype_table_PD1_info_mean{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);
        WSI_phenotype_table_Tact_info_mean{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);

        WSI_phenotype_table_PDL1_info_median{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);
        WSI_phenotype_table_PD1_info_median{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);
        WSI_phenotype_table_Tact_info_median{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);

        WSI_phenotype_table_PDL1_info_entropy{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);
        WSI_phenotype_table_PD1_info_entropy{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);
        WSI_phenotype_table_Tact_info_entropy{channel_index} = cell2table(cell(0,length(WSI_names_info)), 'VariableNames', WSI_names_info);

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

                    fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    VPIO = VectraPolarisIO(imds.Files{1}) ;
                    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                    channel_names{1} = VPIO.Filters.Markers{1};
                    qptiff_name =imds.Files{1};
                    fprintf('QPTIFF Name %s\n' , qptiff_name);

                    for channel_index=2:VPIO.Filters.Nchannel

                        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};


                        for percent = percent_list

                            fprintf('%s\n',strcat('Loading Histograms for Top',32,num2str(percent*100,'%d'),'% Pixels',32, channel_names{channel_index}));
                            fprintf('All Histograms have 256 bins. Mean and Median of Image: [0 255] with bin width=1; Entropy of Image: [0 8] with bin width %1.2f\n',8/255);


                            tStart_count = tic;


                            output_fig_file_name =[path_to_qptiff slideID '_cell_top_pixel_' channel_names{channel_index} '_data_' num2str(percent,'%1.2f')];
                            if(isfile(strcat(output_fig_file_name,'.mat')))
                                
                                fprintf('Loading Mat file:\n%s\n',strcat(output_fig_file_name,'.mat'));
                                load(strcat(output_fig_file_name,'.mat'),'parsed_metric_original_all','parsed_metric_improved_all',...
                                    'parsed_metric_moments_original_positive','parsed_metric_moments_original_negative',...
                                    'parsed_metric_moments_improved_positive','parsed_metric_moments_improved_negative',...
                                    'parsed_metric_otsu_original_positive','parsed_metric_otsu_original_negative',...
                                    'parsed_metric_otsu_improved_positive','parsed_metric_otsu_improved_negative',...
                                    'parsed_metric_manual_original_positive','parsed_metric_manual_original_negative',...
                                    'moments_thres_original', 'moments_thres_improved',...
                                    'otsu_thres_original', 'otsu_thres_improved');
                                tEnd_count = toc(tStart_count);
                                fprintf('Time taken for loading  pixels and generating PDF data is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_count));




                                %Saving to table for CSV format.

                                row_WSI_mean = plot_cell_top_histogram_data(slideID, kit_name, channel_names{channel_index},percent,...
                                    parsed_metric_original_all,parsed_metric_improved_all,output_fig_file_name,'mean');

                                row_WSI_median = plot_cell_top_histogram_data(slideID, kit_name, channel_names{channel_index},percent,...
                                    parsed_metric_original_all,parsed_metric_improved_all,output_fig_file_name,'median');

                                row_WSI_entropy = plot_cell_top_histogram_data(slideID, kit_name, channel_names{channel_index},percent,...
                                    parsed_metric_original_all,parsed_metric_improved_all,output_fig_file_name,'entropy');

                                clear row_WSI_mean row_WSI_median row_WSI_entropy;


                                close all;


                                %Function temp code
                                row_WSI_mean_info_mean = parse_cell_top_histogram_data_via_mean(slideID, kit_name, channel_names{channel_index},percent,...
                                    output_fig_file_name,'mean',...
                                    parsed_metric_moments_original_positive,parsed_metric_moments_original_negative,...
                                    parsed_metric_moments_improved_positive,parsed_metric_moments_improved_negative,...
                                    parsed_metric_otsu_original_positive,parsed_metric_otsu_original_negative,...
                                    parsed_metric_otsu_improved_positive,parsed_metric_otsu_improved_negative,...
                                    parsed_metric_manual_original_positive,parsed_metric_manual_original_negative,...
                                    moments_thres_original, moments_thres_improved,...
                                    otsu_thres_original, otsu_thres_improved,threshold_list(channel_index));


                                row_WSI_mean_info_median = parse_cell_top_histogram_data_via_mean(slideID, kit_name, channel_names{channel_index},percent,...
                                    output_fig_file_name,'median',...
                                    parsed_metric_moments_original_positive,parsed_metric_moments_original_negative,...
                                    parsed_metric_moments_improved_positive,parsed_metric_moments_improved_negative,...
                                    parsed_metric_otsu_original_positive,parsed_metric_otsu_original_negative,...
                                    parsed_metric_otsu_improved_positive,parsed_metric_otsu_improved_negative,...
                                    parsed_metric_manual_original_positive,parsed_metric_manual_original_negative,...
                                    moments_thres_original, moments_thres_improved,...
                                    otsu_thres_original, otsu_thres_improved,threshold_list(channel_index));



                                row_WSI_mean_info_entropy = parse_cell_top_histogram_data_via_mean(slideID, kit_name, channel_names{channel_index},percent,...
                                    output_fig_file_name,'entropy',...
                                    parsed_metric_moments_original_positive,parsed_metric_moments_original_negative,...
                                    parsed_metric_moments_improved_positive,parsed_metric_moments_improved_negative,...
                                    parsed_metric_otsu_original_positive,parsed_metric_otsu_original_negative,...
                                    parsed_metric_otsu_improved_positive,parsed_metric_otsu_improved_negative,...
                                    parsed_metric_manual_original_positive,parsed_metric_manual_original_negative,...
                                    moments_thres_original, moments_thres_improved,...
                                    otsu_thres_original, otsu_thres_improved,threshold_list(channel_index));



                                clear temp_table WSI_phenotype_table_temp
                                temp_table_info_mean =cell2table(row_WSI_mean_info_mean,'VariableNames',WSI_names_info);
                                temp_table_info_median =cell2table(row_WSI_mean_info_median,'VariableNames',WSI_names_info);
                                temp_table_info_entropy =cell2table(row_WSI_mean_info_entropy,'VariableNames',WSI_names_info);

                                switch lower(kit_name)
                                    case{'pd-l1','pdl1'}
                                        WSI_phenotype_table_temp = WSI_phenotype_table_PDL1_info_mean{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_mean];
                                        WSI_phenotype_table_PDL1_info_mean{channel_index-1} =WSI_phenotype_table_temp;

                                        WSI_phenotype_table_temp = WSI_phenotype_table_PDL1_info_median{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_median];
                                        WSI_phenotype_table_PDL1_info_median{channel_index-1} =WSI_phenotype_table_temp;


                                        WSI_phenotype_table_temp = WSI_phenotype_table_PDL1_info_entropy{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_entropy];
                                        WSI_phenotype_table_PDL1_info_entropy{channel_index-1} =WSI_phenotype_table_temp;

                                    case{'pd-1','pd1'}
                                        WSI_phenotype_table_temp = WSI_phenotype_table_PD1_info_mean{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_mean];
                                        WSI_phenotype_table_PD1_info_mean{channel_index-1} =WSI_phenotype_table_temp;

                                        WSI_phenotype_table_temp = WSI_phenotype_table_PD1_info_median{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_median];
                                        WSI_phenotype_table_PD1_info_median{channel_index-1} =WSI_phenotype_table_temp;


                                        WSI_phenotype_table_temp = WSI_phenotype_table_PD1_info_entropy{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_entropy];
                                        WSI_phenotype_table_PD1_info_entropy{channel_index-1} =WSI_phenotype_table_temp;

                                    case{'t-act','tact'}

                                        WSI_phenotype_table_temp = WSI_phenotype_table_Tact_info_mean{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_mean];
                                        WSI_phenotype_table_Tact_info_mean{channel_index-1} =WSI_phenotype_table_temp;

                                        WSI_phenotype_table_temp = WSI_phenotype_table_Tact_info_median{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_median];
                                        WSI_phenotype_table_Tact_info_median{channel_index-1} =WSI_phenotype_table_temp;


                                        WSI_phenotype_table_temp = WSI_phenotype_table_Tact_info_entropy{channel_index-1};
                                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table_info_entropy];
                                        WSI_phenotype_table_Tact_info_entropy{channel_index-1} =WSI_phenotype_table_temp;
                                end
                                clear temp_table WSI_phenotype_table_temp



                            end
                            clear legend_char channel_data channel_data_improved otsu_channel_data_cell_mask moments_channel_data_cell_mask otsu_channel_data_improved_cell_mask moments_channel_data_improved_cell_mask channel_data_cell channel_data_improved_cell
                            fprintf('Plotting done..\n');

                        end
                    end
                    %                 fprintf('Saving histogram data %s \n' ,output_mat_file_name);
                    %                 save(output_mat_file_name,'channel_names','-v7.3');
                end
            end
            %
            for channel_index =1:4

                %Non-info CSV are not saved
                %                 %Mean
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('pdl1');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_cell_top_pixel_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '_mean.csv'];
                %                 writetable(WSI_phenotype_table_PDL1_mean{channel_index}, output_csv_file_name_PDL1);
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('pd1');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_cell_top_pixel_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '_mean.csv'];
                %                 writetable(WSI_phenotype_table_PD1_mean{channel_index}, output_csv_file_name_PD1);
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('tact');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_cell_top_pixel_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '_mean.csv'];
                %                 writetable(WSI_phenotype_table_Tact_mean{channel_index}, output_csv_file_name_Tact);
                %
                %
                %                 %Median
                %                 [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('pdl1');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_cell_top_pixel_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '_median.csv'];
                %                 writetable(WSI_phenotype_table_PDL1_median{channel_index}, output_csv_file_name_PDL1);
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('pd1');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_cell_top_pixel_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '_median.csv'];
                %                 writetable(WSI_phenotype_table_PD1_median{channel_index}, output_csv_file_name_PD1);
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('tact');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_cell_top_pixel_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '_median.csv'];
                %                 writetable(WSI_phenotype_table_Tact_median{channel_index}, output_csv_file_name_Tact);
                %
                %
                %
                %                 %Entropy
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('pdl1');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_cell_top_pixel_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '_entropy.csv'];
                %                 writetable(WSI_phenotype_table_PDL1_entropy{channel_index}, output_csv_file_name_PDL1);
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('pd1');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_cell_top_pixel_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '_entropy.csv'];
                %                 writetable(WSI_phenotype_table_PD1_entropy{channel_index}, output_csv_file_name_PD1);
                %
                %                 [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                %                 phenotype_name = get_phenotype_name('tact');
                %                 channel_name = extractBefore(phenotype_name{channel_index},'_');
                %                 output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_cell_top_pixel_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '_entropy.csv'];
                %                 writetable(WSI_phenotype_table_Tact_entropy{channel_index}, output_csv_file_name_Tact);



                %%% Info

                %Mean

                [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pdl1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_cell_top_pixel_data_info_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '_mean.csv'];
                writetable(WSI_phenotype_table_PDL1_info_mean{channel_index}, output_csv_file_name_PDL1);

                [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pd1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_cell_top_pixel_data_info_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '_mean.csv'];
                writetable(WSI_phenotype_table_PD1_info_mean{channel_index}, output_csv_file_name_PD1);

                [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                phenotype_name = get_phenotype_name('tact');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_cell_top_pixel_data_info_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '_mean.csv'];
                writetable(WSI_phenotype_table_Tact_info_mean{channel_index}, output_csv_file_name_Tact);


                %Median
                [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pdl1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_cell_top_pixel_data_info_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '_median.csv'];
                writetable(WSI_phenotype_table_PDL1_info_median{channel_index}, output_csv_file_name_PDL1);

                [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pd1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_cell_top_pixel_data_info_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '_median.csv'];
                writetable(WSI_phenotype_table_PD1_info_median{channel_index}, output_csv_file_name_PD1);

                [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                phenotype_name = get_phenotype_name('tact');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_cell_top_pixel_data_info_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '_median.csv'];
                writetable(WSI_phenotype_table_Tact_info_median{channel_index}, output_csv_file_name_Tact);



                %Entropy

                [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pdl1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_cell_top_pixel_data_info_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '_entropy.csv'];
                writetable(WSI_phenotype_table_PDL1_info_entropy{channel_index}, output_csv_file_name_PDL1);

                [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pd1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_cell_top_pixel_data_info_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '_entropy.csv'];
                writetable(WSI_phenotype_table_PD1_info_entropy{channel_index}, output_csv_file_name_PD1);

                [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                phenotype_name = get_phenotype_name('tact');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_cell_top_pixel_data_info_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '_entropy.csv'];
                writetable(WSI_phenotype_table_Tact_info_entropy{channel_index}, output_csv_file_name_Tact);
            end
            fprintf("Done\n");

            tEnd_DAPI = toc(tStart_DAPI);
            fprintf('Time taken for saving and plotting %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_DAPI));
        end
    end
end
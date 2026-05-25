%Function to  plot pixel threshold metrics
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% overwrite_flag: overwrite flag

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function plot_pixel_threshold_metrics(batch_id, pattern,overwrite_flag)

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
        % ind = index_list >146;
        % index_list = index_list(ind);
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end
    %

    WSI_names=["Slide_ID","kit_name", "channel_name", "WSI_Cell_Otsu", "WSI_Cell_Moments", "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments"];



    for channel_index =1:4
        WSI_phenotype_table_PDL1{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_PD1{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_Tact{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);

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
            output_mat_file_name =[path_to_qptiff slideID '_pixel_threshold_data.mat'];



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

                %                 tStart_DAPI = tic;
                %                 DAPI_cell_measurements = regionprops('table',DAPI_mask,DAPI_mask, 'Area');
                %                 DAPI_cell_Area =[DAPI_cell_measurements.Area];
                %                 tEnd_DAPI = toc(tStart_DAPI);
                %                 clear DAPI_cell_measurements
                %                 fprintf('Time taken for region prop in DAPI is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_DAPI));


                tmppath = VPIO.createBigTif(VPIO.ImSize) ;
                block_patch_size = [1024 1024] ; %By LG
                for channel_index=2:VPIO.Filters.Nchannel
                    
                    channel_names{channel_index} = VPIO.Filters.Markers{channel_index};

                    output_fig_file_name =[path_to_qptiff slideID '_pixel_threshold_' channel_names{channel_index} '_data'];

                    if (or(~isfile(output_mat_file_name),~isfile(strcat(output_fig_file_name,'.mat'))))

                        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                        

                        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});


                        channel_data = VPIO.read(IDX);

                        tStart_background = tic;
                        if(contains(function_params.type,'tophat'))
                            channel_data_improved = VPIO.patch_applyfunc_image(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Top_Hat');
                        end
                        tEnd_background = toc(tStart_background);

                        fprintf('Time taken for background removal  in %s is %s (hh:mm:ss).\n', channel_names{channel_index}, convert_tic_to_time(tEnd_background));

                        channel_data_masked = double(channel_data(DAPI_mask));
                        channel_data_improved_masked = double(channel_data_improved(DAPI_mask));


                        %Rescale channel to grayscale within [0,1]
                        %                     channel_data_gray = double(channel_data)/255.0;
                        %                     channel_data_gray_improved = double(channel_data_improved)/255.0;
                        channel_data_gray_masked = channel_data_masked/255.0;
                        channel_data_gray_improved_masked = channel_data_improved_masked/255.0;


                        %Original data inside DAPI mask
                        %                     mean_data_masked_vector =channel_data_gray_masked(:);
                        %                      masked_pixel_count = length(mean_data_masked_vector);
                        pixel_information.masked_pixel_histogram{channel_index} =imhist(channel_data_gray_masked);
                        fprintf('Original data inside DAPI mask histogram extracted\n');



                        %Improved data inside Cell Mask
                        %                     mean_data_improved_masked_vector =channel_data_gray_improved_masked(:);
                        %                     improved_masked_pixel_count = length(mean_data_improved_masked_vector);
                        pixel_information.improved_masked_pixel_histogram{channel_index} =imhist(channel_data_gray_improved_masked);

                        fprintf('Improved data inside DAPI mask histogram extracted\n');



                        % Pixel level stats.------

                        %                     %Tasks
                        %                     For  Original and Improved Cell data
                        %                     1. Histogram
                        %                     2. Moments and Otsu threshold
                        %                     3. COunt number of pixels inside the cells
                        %                     4. plot the PDF or histograms
                        %                     5. Save the parsed data


                        otsu_thres_original = 255*otsuthresh(pixel_information.masked_pixel_histogram{channel_index});
                        moments_thres_original = compute_moments_threshold_from_histogram(pixel_information.masked_pixel_histogram{channel_index});


                        otsu_thres_improved = 255*otsuthresh(pixel_information.improved_masked_pixel_histogram{channel_index});
                        moments_thres_improved = compute_moments_threshold_from_histogram(pixel_information.improved_masked_pixel_histogram{channel_index});

                        channel_data_cell  = uint8(double(channel_data).*double(DAPI_mask));
                        channel_data_improved_cell  = uint8(double(channel_data_improved).*double(DAPI_mask));

                        otsu_channel_data_cell_mask = channel_data_cell >otsu_thres_original;
                        moments_channel_data_cell_mask = channel_data_cell >moments_thres_original;



                        otsu_channel_data_improved_cell_mask = channel_data_improved_cell >otsu_thres_improved;
                        moments_channel_data_improved_cell_mask = channel_data_improved_cell >moments_thres_improved;
                            
                        tStart_Cell = tic;
                        fprintf('Regionprops for all four cases. Original and  improved with otsu and moments.\n');


                        otsu_cell_measurements = regionprops('table',DAPI_mask,otsu_channel_data_cell_mask, 'MeanIntensity');
                        moments_cell_measurements = regionprops('table',DAPI_mask,moments_channel_data_cell_mask, 'MeanIntensity');


                        otsu_improved_cell_measurements = regionprops('table',DAPI_mask,otsu_channel_data_improved_cell_mask, 'MeanIntensity');
                        moments_improved_cell_measurements = regionprops('table',DAPI_mask,moments_channel_data_improved_cell_mask, 'MeanIntensity');

                        tEnd_Cell = toc(tStart_Cell);
                        fprintf('Time taken for region prop in channel %s is %s (hh:mm:ss).\n', channel_names{channel_index},convert_tic_to_time(tEnd_Cell));


                        tStart_count = tic;

                        otsu_cell_measurements_Mean = [otsu_cell_measurements.MeanIntensity];
                        h=histogram(otsu_cell_measurements_Mean,'BinWidth',0.01,'Normalization','pdf');
                        otsu_cell_pdf =h.Values;
                        
                        moments_cell_measurements_Mean = [moments_cell_measurements.MeanIntensity];
                        h=histogram(moments_cell_measurements_Mean,'BinWidth',0.01,'Normalization','pdf');
                        moments_cell_pdf =h.Values;


                        otsu_improved_cell_measurements_Mean = [otsu_improved_cell_measurements.MeanIntensity];
                        h=histogram(otsu_improved_cell_measurements_Mean,'BinWidth',0.01,'Normalization','pdf');
                        otsu_improved_cell_pdf =h.Values;


                        moments_improved_cell_measurements_Mean = [moments_improved_cell_measurements.MeanIntensity];
                        h=histogram(moments_improved_cell_measurements_Mean,'BinWidth',0.01,'Normalization','pdf');
                        moments_improved_cell_pdf =h.Values;
                        
                        legend_char{1} = strcat('Original Otsu Pixel Thresholded at:',32,num2str(otsu_thres_original,'%d'));
                        legend_char{2} = strcat('Original Moments Pixel  Thresholded at:',32,num2str(moments_thres_original,'%d'));
                        legend_char{3} = strcat('Improved Otsu Pixel Thresholded at:',32,num2str(otsu_thres_improved,'%d'));
                        legend_char{4} = strcat('Improved Moments Pixel Thresholded at:',32,num2str(moments_thres_improved,'%d'));


                        save(strcat(output_fig_file_name,'.mat'),'otsu_cell_pdf','moments_cell_pdf','otsu_improved_cell_pdf','moments_improved_cell_pdf',...
                            'otsu_thres_original','moments_thres_original','otsu_thres_improved', 'moments_thres_improved','legend_char',...
                            '-v7.3');
                    tEnd_count = toc(tStart_count);
                    fprintf('Time taken for counting pixels and generating PDF is %s (hh:mm:ss).\n', convert_tic_to_time(tEnd_count));


                        close all;
                    else
                        
                        fprintf('Loading histogram data %s \n' ,output_mat_file_name);
                        load(output_mat_file_name,'pixel_information','channel_names');
                        
                        load(strcat(output_fig_file_name,'.mat'),'otsu_cell_pdf','moments_cell_pdf','otsu_improved_cell_pdf','moments_improved_cell_pdf',...
                            'otsu_thres_original','moments_thres_original','otsu_thres_improved', 'moments_thres_improved','legend_char');

                    end
                    %Code to generate histograms and PDF for count
                    
                    close all;
                    figure_cell_pdf =   figure(1);
                    x_index = 0.01:0.01:1;
                    
                    plot(x_index,otsu_cell_pdf,':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(x_index,moments_cell_pdf,'-k*','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(x_index,otsu_improved_cell_pdf,':bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                    plot(x_index,moments_improved_cell_pdf,'-b*','LineWidth',2,'MarkerSize',2); hold on; %Blue
                    
                    legend_char{1} = strcat('Original Otsu Pixel Thresholded at:',32,num2str(otsu_thres_original,'%d'));
                    legend_char{2} = strcat('Original Moments Pixel  Thresholded at:',32,num2str(moments_thres_original,'%d'));
                    legend_char{3} = strcat('Improved Otsu Pixel Thresholded at:',32,num2str(otsu_thres_improved,'%d'));
                    legend_char{4} = strcat('Improved Moments Pixel Thresholded at:',32,num2str(moments_thres_improved,'%d'));
                    
                    hleg=legend(legend_char,'FontSize',8);
                    title(hleg, strcat('PDF for Fraction of positive pixels inside cell',32, channel_names{channel_index}));
                    title(strcat('PDF for Fraction of positive pixels inside cell',32, channel_names{channel_index}));
                    ylabel('PDF (Normalized Histogram)','FontSize',12);
                    xlabel('Fraction of positive pixels inside cell','FontSize',12);
                    grid on;
                    
                    output_fig_file_name =[path_to_qptiff slideID '_pixel_threshold_' channel_names{channel_index} '_data'];
                    
                    print(figure_cell_pdf, '-djpeg',strcat(output_fig_file_name,'_plot.jpg'), '-r400');
                    
                    y_list = [otsu_cell_pdf(40:100),  moments_cell_pdf(40:100),otsu_improved_cell_pdf(40:100),  moments_improved_cell_pdf(40:100)];
                    y_list = y_list(:);
                    
                    xlim([0.5 1]);
                    ylim([min(y_list)  max(y_list)]);
                    print(figure_cell_pdf, '-djpeg',strcat(output_fig_file_name,'_plot_more_than_50_percent.jpg'), '-r400');
                    


                    figure_cell_pdf_non_zero =   figure(2);
                    plot(x_index(2:end),otsu_cell_pdf(2:end),':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(x_index(2:end),moments_cell_pdf(2:end),'-k*','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(x_index(2:end),otsu_improved_cell_pdf(2:end),':bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                    plot(x_index(2:end),moments_improved_cell_pdf(2:end),'-b*','LineWidth',2,'MarkerSize',2); hold on; %Blue

                    hleg=legend(legend_char,'FontSize',8);
                    title(hleg, strcat('Non Zero PDF for Fraction of positive pixels inside cell',32,channel_names{channel_index}));
                    title(strcat('Non Zero PDF for Fraction of positive pixels inside cell', 32,channel_names{channel_index}));
                    ylabel('Non Zero PDF (Normalized Histogram)','FontSize',12);
                    xlabel('Fraction of positive pixels inside cell','FontSize',12);
                    grid on;

                    print(figure_cell_pdf_non_zero, '-djpeg',strcat(output_fig_file_name,'_non_zero_plot.jpg'), '-r400');
                    xlim([0.5 1]);
                    ylim([min(y_list)  max(y_list)]);
                    print(figure_cell_pdf_non_zero, '-djpeg',strcat(output_fig_file_name,'_non_zero_plot_more_than_50_percent.jpg'), '-r400');

                    save(strcat(output_fig_file_name,'.mat'),'otsu_cell_pdf','moments_cell_pdf','otsu_improved_cell_pdf','moments_improved_cell_pdf',...
                        'otsu_thres_original','moments_thres_original','otsu_thres_improved', 'moments_thres_improved','legend_char',...
                        '-v7.3');

                    close all;






                    row_WSI{1} =slideID;
                    row_WSI{2} = kit_name;
                    row_WSI{3} = channel_names{channel_index};
                    row_WSI{4} = otsu_thres_original;
                    row_WSI{5}= moments_thres_original;
                    row_WSI{6}= otsu_thres_improved;
                    row_WSI{7}=  moments_thres_improved;
                    clear temp_table WSI_phenotype_table_temp
                    temp_table =cell2table(row_WSI,'VariableNames',WSI_names);

                    switch lower(kit_name)
                        case{'pd-l1','pdl1'}
                            WSI_phenotype_table_temp = WSI_phenotype_table_PDL1{channel_index-1};
                            WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table];
                            WSI_phenotype_table_PDL1{channel_index-1} =WSI_phenotype_table_temp;
                        case{'pd-1','pd1'}

                            WSI_phenotype_table_temp = WSI_phenotype_table_PD1{channel_index-1};
                            WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table];
                            WSI_phenotype_table_PD1{channel_index-1} =WSI_phenotype_table_temp;
                        case{'t-act','tact'}

                            WSI_phenotype_table_temp = WSI_phenotype_table_Tact{channel_index-1};
                            WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table];
                            WSI_phenotype_table_Tact{channel_index-1} =WSI_phenotype_table_temp;
                    end
                    clear temp_table WSI_phenotype_table_temp

                    tt = [WSI_names', row_WSI']; % To check row data



                    clear channel_data channel_data_improved otsu_channel_data_cell_mask moments_channel_data_cell_mask otsu_channel_data_improved_cell_mask moments_channel_data_improved_cell_mask channel_data_cell channel_data_improved_cell
                end

                fprintf('Saving histogram data %s \n' ,output_mat_file_name);
                save(output_mat_file_name,'pixel_information','channel_names','-v7.3');
            end



            %Saving CSV until now
            clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name

            for channel_index =1:4

                [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pdl1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_pixel_histogram_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_PDL1{channel_index}, output_csv_file_name_PDL1);

                [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pd1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_pixel_histogram_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_PD1{channel_index}, output_csv_file_name_PD1);

                [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                phenotype_name = get_phenotype_name('tact');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_pixel_histogram_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_Tact{channel_index}, output_csv_file_name_Tact);
            end
            clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name


            fprintf("Done\n");
            clear pixel_information

            tEnd_DAPI = toc(tStart_DAPI);
            fprintf('Time taken for saving and plotting %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_DAPI));
        end
    end


    %Saving complete CSV
    clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name

    for channel_index =1:4

        [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
        phenotype_name = get_phenotype_name('pdl1');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_pixel_histogram_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
        writetable(WSI_phenotype_table_PDL1{channel_index}, output_csv_file_name_PDL1);

        [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
        phenotype_name = get_phenotype_name('pd1');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_pixel_histogram_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
        writetable(WSI_phenotype_table_PD1{channel_index}, output_csv_file_name_PD1);

        [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
        phenotype_name = get_phenotype_name('tact');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_pixel_histogram_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
        writetable(WSI_phenotype_table_Tact{channel_index}, output_csv_file_name_Tact);
    end



end
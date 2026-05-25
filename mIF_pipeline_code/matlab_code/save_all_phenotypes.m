%Function to  read all phenotypes in MAT format and then convert them to binary
%tiff for use by Prof. Xu
%INPUT
% batch_id,pattern,threshold_type,file_suffix
%OUTPUT

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function save_all_phenotypes(batch_id,pattern,threshold_type,file_suffix)

    tStart = tic;
    table_header_names=["slide_ID","Kit","Threshold_type","HE_G3_time","HE_G4_time","HE_G5_time","HE_Normal_time","HE_Stroma_time","Parse_time","Fig_time","TIF_Write_time","Total_Time"];


    Time_stamp_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);


    nf = java.text.DecimalFormat;
    area_threshold_method ='adaptive';
    disk_radius = 27;
    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;

    str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');
    next_color = [1 1 1]; %white
    blank_color_map_appended= [];
    for idx =1:11
        blank_color_map_appended = [blank_color_map_appended;next_color];
    end



    switch threshold_type
        case 'rosin_non_zero'
            root_folder_out ='Z:\Malay_workspace\codes\Multiplex_Ultivue\IMCB_Prostate_Multiplex_Data\rosin_non_zero\';
        case 'moments'
            root_folder_out ='Z:\Malay_workspace\codes\Multiplex_Ultivue\IMCB_Prostate_Multiplex_Data\moments\';
    end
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
            root_folder_in =  'Z:\Malay_workspace\codes\Multiplex_Ultivue\';
            switch batch_id
                case {1,2}
                    qptiff_folder_path_pdl1 =[root_folder_in  'Prostate_S2_PDL1_Nov_2019\'];
                    qptiff_folder_path_pd1 =[root_folder_in 'Prostate_S3_PD1_Nov_2019\'];
                    qptiff_folder_path_tact =[root_folder_in 'Prostate_S4_Tact_Nov_2019\'];

                case 3

                    qptiff_folder_path_pdl1 =[root_folder_in  'Prostate_S2_PDL1_July_2020\'];
                    qptiff_folder_path_pd1 =[root_folder_in 'Prostate_S3_PD1_July_2020\'];
                    qptiff_folder_path_tact =[root_folder_in 'Prostate_S4_Tact_July_2020\'];
            end


            switch lower(kit_name)
                case {'pd-l1','pdl1'}
                    qptiff_folder_path=qptiff_folder_path_pdl1;
                case {'pd-1','pd1'}
                    qptiff_folder_path=qptiff_folder_path_pd1;
                case {'t-act','tact'}
                    qptiff_folder_path =qptiff_folder_path_tact;
            end



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            slideID_use = extractBefore(slideID,'_S');
            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);


            switch kit_name

                case{'pd-l1','pdl1'}
                    path_fig_out = [root_folder_out '\Prostate_S2_PDL1'];
                case{'pd-1','pd1'}
                    path_fig_out = [root_folder_out '\Prostate_S3_PD1'];
                case{'t-act','tact'}
                    path_fig_out = [root_folder_out '\Prostate_S4_Tact'];
            end
            path_fig_out = strcat(path_fig_out,filesep,slideID); %Slide specific folder
            if(~isfolder(path_fig_out))
                mkdir(path_fig_out);
            end



            path_fig_filename = [path_fig_out filesep slideID '_phenotype_prediction_QC.jpg'];

            if(~isfile(path_fig_filename))

                tStart_parse =tic;

                fprintf("Saving to:\n%s\n",path_fig_filename);



                qptiff_folder_path_HE = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S1_HE_Nov_2019\';


                %                 path_to_qptiff_HE  = strcat(qptiff_folder_path_HE,filesep,slideID_use,'_S1_HE_20x',filesep,slideID_use,'_S1_HE_20x','.qptiff');
                %                 path_to_mat_HE  = strcat(qptiff_folder_path_HE,filesep,slideID_use,'_S1_HE_20x',filesep,slideID_use,'_S1_HE_20x','.mat');
                path_to_mat_HE_uint8  = strcat(qptiff_folder_path_HE,filesep,slideID_use,'_S1_HE_20x',filesep,slideID_use,'_S1_HE_20x_unit8.mat');




                %Check all paths
                if(isfile(path_to_mat_HE_uint8))
                    fprintf('File:%s OK\n\n',path_to_mat_HE_uint8);
                end
                %
                %                 if(isfile(path_to_mat_HE))
                %                     fprintf('File:%s OK\n\n',path_to_mat_HE);
                %                 end
                %
                %                 if(isfile(path_to_qptiff_HE))
                %                     fprintf('File:%s OK\n\n',path_to_qptiff_HE);
                %                 end


                DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);

                switch  threshold_type
                    case 'manual_gmm'
                        fprintf('Reading prediction mask and WSI nuclei measurements for prediction nuclei measurements..\n');
                        WSI_measurement_mat_file_name =[path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
                        load(WSI_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');

                    otherwise
                        fprintf('Reading prediction mask and WSI nuclei measurements with background removal for prediction nuclei measurements..\n');
                        WSI_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.
                        load(WSI_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');

                end
                WSI_nuclei_Measurements = nuclei_Measurements;

                prediction_folder = [path_to_qptiff 'output' filesep];
                prediction_mask_file_name_HE_G3  = strcat(prediction_folder,slideID,'_Prediction_HE_G3.tif');
                prediction_mask_file_name_HE_G4  = strcat(prediction_folder,slideID,'_Prediction_HE_G4.tif');
                prediction_mask_file_name_HE_G5  = strcat(prediction_folder,slideID,'_Prediction_HE_G5.tif');
                prediction_mask_file_name_HE_Normal  = strcat(prediction_folder,slideID,'_Prediction_HE_Normal.tif');
                prediction_mask_file_name_HE_Stroma  = strcat(prediction_folder,slideID,'_Prediction_HE_Stroma.tif');

                [t_HE_G3,HE_G3_nuclei_count, DAPI_HE_G3_mask ]= define_prediction_DAPI_mask(DAPI_mask,WSI_nuclei_Measurements,prediction_mask_file_name_HE_G3,area_threshold_method);
                [t_HE_G4,HE_G4_nuclei_count,DAPI_HE_G4_mask]= define_prediction_DAPI_mask(DAPI_mask,WSI_nuclei_Measurements,prediction_mask_file_name_HE_G4,area_threshold_method);
                [t_HE_G5,HE_G5_nuclei_count,DAPI_HE_G5_mask]= define_prediction_DAPI_mask(DAPI_mask,WSI_nuclei_Measurements,prediction_mask_file_name_HE_G5,area_threshold_method);
                [t_HE_Normal,HE_Normal_nuclei_count,DAPI_HE_Normal_mask]= define_prediction_DAPI_mask(DAPI_mask,WSI_nuclei_Measurements,prediction_mask_file_name_HE_Normal,area_threshold_method);
                [t_HE_Stroma,HE_Stroma_nuclei_count,DAPI_HE_Stroma_mask] =  define_prediction_DAPI_mask(DAPI_mask,WSI_nuclei_Measurements,prediction_mask_file_name_HE_Stroma,area_threshold_method);

                switch  threshold_type
                    case 'manual_gmm'
                        output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_data_stats.mat'];
                        load(output_mat_data_file_name, 'threshold_list');
                        threshold_automated = threshold_list;
                        threshold_type_file_name_print='';
                    otherwise
                        threshold_type_file_name_print = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d'),'_',threshold_type),'.','_');
                        output_mat_data_file_name =[path_to_qptiff  slideID '_plot_ultivue_' threshold_type_file_name_print '_ultivue_data_stats.mat'];
                        load(output_mat_data_file_name, 'threshold_automated');
                end

                channel_data_2 = [WSI_nuclei_Measurements{2}.MeanIntensity];
                channel_data_3 = [WSI_nuclei_Measurements{3}.MeanIntensity];
                channel_data_4 = [WSI_nuclei_Measurements{4}.MeanIntensity];
                channel_data_5 = [WSI_nuclei_Measurements{5}.MeanIntensity];

                nuclei_count = length(channel_data_5);
                fprintf('Num nuclei: %d\n',nuclei_count);
                tStart_vec=tic;

                fprintf('Channel 2 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(2), threshold_list(2),cell2mat(channel_names(2)));
                fprintf('Channel 3 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(3), threshold_list(3),cell2mat(channel_names(3)));
                fprintf('Channel 4 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(4), threshold_list(4),cell2mat(channel_names(4)));
                fprintf('Channel 5 Thresholding method %s= %2.3f, Manual Threshold = %2.3f for %s.\n',threshold_type,threshold_automated(5), threshold_list(5),cell2mat(channel_names(5)));

                fprintf('Computing 4 single phenotypes for binary TIF...\n\n');

                index_vector_automated{1} = channel_data_2 >threshold_automated(2);
                index_vector_automated{2} = channel_data_3 >threshold_automated(3);
                index_vector_automated{3} = channel_data_4 >threshold_automated(4);
                index_vector_automated{4} = channel_data_5 >threshold_automated(5);

                tEnd_vec = toc(tStart_vec);
                fprintf('Time taken for feature computation using index vectors %d hours %d minutes and %2.2f seconds \n', floor(tEnd_vec/3600),floor(rem(tEnd_vec,3600)/60), rem(tEnd_vec,60));

                fprintf('\nFeature computed.\nSaving QPTIFF/Binary phenotype visualization...\n');

                fprintf('Initiating  regionprops for PixelIdxList and feature computation ...\n');
                nuclei_Measurements_pixel_list_ID = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');

                pixel_list_1 = nuclei_Measurements_pixel_list_ID(index_vector_automated{1});
                pixel_list_2 = nuclei_Measurements_pixel_list_ID(index_vector_automated{2});
                pixel_list_3 = nuclei_Measurements_pixel_list_ID(index_vector_automated{3});
                pixel_list_4 = nuclei_Measurements_pixel_list_ID(index_vector_automated{4});

                phenotype_binary_mask{1} = false(size(DAPI_mask));
                phenotype_binary_mask{2} = false(size(DAPI_mask));
                phenotype_binary_mask{3} = false(size(DAPI_mask));
                phenotype_binary_mask{4} = false(size(DAPI_mask));

                for pixel_iterator=1:length(pixel_list_1)
                    list_to_mark = pixel_list_1(pixel_iterator).PixelIdxList;
                    phenotype_binary_mask{1}(list_to_mark) = true;
                end

                for pixel_iterator=1:length(pixel_list_2)
                    list_to_mark = pixel_list_2(pixel_iterator).PixelIdxList;
                    phenotype_binary_mask{2}(list_to_mark) = true;
                end

                for pixel_iterator=1:length(pixel_list_3)
                    list_to_mark = pixel_list_3(pixel_iterator).PixelIdxList;
                    phenotype_binary_mask{3}(list_to_mark) = true;
                end

                for pixel_iterator=1:length(pixel_list_4)
                    list_to_mark = pixel_list_4(pixel_iterator).PixelIdxList;
                    phenotype_binary_mask{4}(list_to_mark) = true;
                end

                %             tEnd_region_prop = toc(tStart_write);
                %             fprintf('Time taken by compute_phenotype_with_masks() using mask to compute feature %d hours %d minutes and %2.2f seconds \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
                %
                %             %Low resolution mask image in TIF
                %             MASK_low_res = imresize(  phenotype_binary_mask{4},0.25); %panCK_positive
                %             imwrite(MASK_low_res,[path_to_qptiff filesep 'output' filesep slideID  '_qupath_panCK_positive_phenotype_low_res.tif']);

                HE_title_string = 'HE prediction map';
                tload= tic;
                if(isfile(path_to_mat_HE_uint8))
                    fprintf('Reading File:%s OK\n\n',path_to_mat_HE_uint8);
                    load(path_to_mat_HE_uint8,'final_result_class_index_unit8');
                else
                    fprintf('File:%s\n Not present \n\n',path_to_mat_HE_uint8);
                    final_result_class_index_unit8= false(size(DAPI_mask));
                    HE_title_string = 'HE prediction map not available';
                end
                
                tend = toc(tload);
                fprintf('Time taken to load/allocate  uint8 final_result_class_index map: %s\n',convert_tic_to_time(tend));

                phenotype_name = get_phenotype_name(kit_name);

                tEnd_parse = toc(tStart_parse);
                fprintf('Time taken to parse all data to save %s\n',convert_tic_to_time(tEnd_parse));

                %Save the figure to path_fig_filename
                tStart_fig=tic;
                fig = figure(1);
                subplot(3,4,1);
                imshow(DAPI_mask); title('All Nuclei');

                subplot(3,4,2);
                imagesc(final_result_class_index_unit8); title(HE_title_string);
                colorbar; colormap('jet');
                daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes

                subplot(3,4,3);
                imshow(DAPI_HE_G3_mask); title('Nuclei in G3');

                subplot(3,4,4);
                imshow(DAPI_HE_G4_mask); title('Nuclei in G4');

                subplot(3,4,5);
                imshow(DAPI_HE_G5_mask); title('Nuclei in G5');

                subplot(3,4,6);
                imshow(DAPI_HE_Normal_mask); title('Nuclei in Normal');

                subplot(3,4,7);
                imshow(DAPI_HE_Stroma_mask); title('Nuclei in Stroma');

                subplot(3,4,8);
                imshow(phenotype_binary_mask{1}); title(strcat('Nuclei in',32, strrep(phenotype_name{1},'_',' ')));

                subplot(3,4,9);
                imshow(phenotype_binary_mask{2}); title(strcat('Nuclei in',32, strrep(phenotype_name{2},'_',' ')));

                subplot(3,4,10);
                imshow(phenotype_binary_mask{3}); title(strcat('Nuclei in',32, strrep(phenotype_name{3},'_',' ')));

                subplot(3,4,11);
                imshow(phenotype_binary_mask{4}); title(strcat('Nuclei in',32, strrep(phenotype_name{4},'_',' ')));

                subplot(3,4,12);
                set(gca, 'ColorOrder', blank_color_map_appended, 'NextPlot', 'replacechildren');
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                plot(NaN,NaN); hold on;
                axis off;
                clear legend_char;
                legend_char{1} = strcat('SlideID:',32,strrep(slideID,'_',' '));
                legend_char{2} = strcat('WSI Nuclei Count:',32,char(nf.format(nuclei_count)));
                legend_char{3} = strcat('HE G3 Nuclei Count:',32,char(nf.format(HE_G3_nuclei_count)));
                legend_char{4} = strcat('HE G4 Nuclei Count:',32,char(nf.format(HE_G4_nuclei_count)));
                legend_char{5} = strcat('HE G5 Nuclei Count:',32,char(nf.format(HE_G5_nuclei_count)));
                legend_char{6} = strcat('HE Normal Nuclei Count:',32,char(nf.format(HE_Normal_nuclei_count)));
                legend_char{7} = strcat('HE Stroma Nuclei Count:',32,char(nf.format(HE_Stroma_nuclei_count)));
                legend_char{8} = strcat(strrep(phenotype_name{1},'_',' '),32,'Nuclei Count:',32,char(nf.format(length(pixel_list_1))));
                legend_char{9} = strcat(strrep(phenotype_name{2},'_',' '),32,'Nuclei Count:',32,char(nf.format(length(pixel_list_2))));
                legend_char{10} = strcat(strrep(phenotype_name{3},'_',' '),32,'Nuclei Count:',32,char(nf.format(length(pixel_list_3))));
                legend_char{11} = strcat(strrep(phenotype_name{4},'_',' '),32,'Nuclei Count:',32,char(nf.format(length(pixel_list_4))));


                legend(legend_char,'FontSize',12,'NumColumns',1);
                set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

                print(fig, '-djpeg',path_fig_filename, '-r400');
                close all;
                tEnd_fig = toc(tStart_fig);

                fprintf('DAPI and phenotype figure saved for QC. Now saving the binary TIFs\n');

                %Save DAPI masks and channel masks
                tStart_write = tic;
                switch kit_name
                    case{'pd-l1','pdl1'}
                        path_to_binary_tiff = [root_folder_out '\Prostate_S2_PDL1'];
                    case{'pd-1','pd1'}
                        path_to_binary_tiff = [root_folder_out '\Prostate_S3_PD1'];
                    case{'t-act','tact'}
                        path_to_binary_tiff = [root_folder_out '\Prostate_S4_Tact'];
                end
                path_to_binary_tiff = strcat(path_to_binary_tiff,filesep,slideID); %Slide specific folder
                if(~isfolder(path_to_binary_tiff))
                    mkdir(path_to_binary_tiff);
                end

                for phenotype_iterator = 1:4 %length(nuclei_information.phenotype_name)
                    output_tif_file_name = [path_to_binary_tiff filesep slideID '_',phenotype_name{phenotype_iterator},'.tif'];
                    %                 if(~isfile(output_tif_file_name))
                    fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);

                    updated_mask = phenotype_binary_mask{phenotype_iterator};
                    mem = whos('updated_mask');
                    if(mem.bytes>(2^31-1))
                        write_big_tiff(updated_mask,output_tif_file_name,1);
                    else
                        imwrite(updated_mask, output_tif_file_name) ;
                    end
                    clear updated_mask;
                end

                output_tif_file_name = [path_to_binary_tiff filesep slideID '_DAPI.tif'];
                fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);
                mem = whos('DAPI_mask');
                if(mem.bytes>(2^31-1))
                    write_big_tiff(DAPI_mask,output_tif_file_name,1);
                else
                    imwrite(DAPI_mask, output_tif_file_name) ;
                end
                
                output_tif_file_name = [path_to_binary_tiff filesep slideID '_DAPI_HE_G3.tif'];
                fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);
                mem = whos('DAPI_HE_G3_mask');
                if(mem.bytes>(2^31-1))
                    write_big_tiff(DAPI_HE_G3_mask,output_tif_file_name,1);
                else
                    imwrite(DAPI_HE_G3_mask, output_tif_file_name) ;
                end
                
                output_tif_file_name = [path_to_binary_tiff filesep slideID '_DAPI_HE_G4.tif'];
                fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);
                mem = whos('DAPI_HE_G4_mask');
                if(mem.bytes>(2^31-1))
                    write_big_tiff(DAPI_HE_G4_mask,output_tif_file_name,1);
                else
                    imwrite(DAPI_HE_G4_mask, output_tif_file_name) ;
                end


                output_tif_file_name = [path_to_binary_tiff filesep slideID '_DAPI_HE_G5.tif'];
                fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);
                mem = whos('DAPI_HE_G5_mask');
                if(mem.bytes>(2^31-1))
                    write_big_tiff(DAPI_HE_G5_mask,output_tif_file_name,1);
                else
                    imwrite(DAPI_HE_G5_mask, output_tif_file_name) ;
                end

                output_tif_file_name = [path_to_binary_tiff filesep slideID '_DAPI_HE_Normal.tif'];
                fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);

                mem = whos('DAPI_HE_Normal_mask');
                if(mem.bytes>(2^31-1))
                    write_big_tiff(DAPI_HE_Normal_mask,output_tif_file_name,1);
                else
                    imwrite(DAPI_HE_Normal_mask, output_tif_file_name) ;
                end

                output_tif_file_name = [path_to_binary_tiff filesep slideID '_DAPI_HE_Stroma.tif'];
                fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);

                mem = whos('DAPI_HE_Stroma_mask');
                if(mem.bytes>(2^31-1))
                    write_big_tiff(DAPI_HE_Stroma_mask,output_tif_file_name,1);
                else
                    imwrite(DAPI_HE_Stroma_mask, output_tif_file_name) ;
                end
                
                tEnd_write = toc(tStart_write);
                fprintf('Time taken to write all Binary tifs phenotype channels %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));


                row_time{1} = slideID;
                row_time{2} = file_suffix;
                row_time{3} = threshold_type;
                row_time{4} = convert_tic_to_time(t_HE_G3);
                row_time{5} = convert_tic_to_time(t_HE_G4);
                row_time{6} = convert_tic_to_time(t_HE_G5);
                row_time{7} = convert_tic_to_time(t_HE_Normal);
                row_time{8} = convert_tic_to_time(t_HE_Stroma);
                row_time{9} = convert_tic_to_time(tEnd_parse);
                row_time{10} = convert_tic_to_time(tEnd_fig);
                row_time{11} = convert_tic_to_time(tEnd_write);
                row_time{12} = convert_tic_to_time(tEnd_write+tEnd_fig+tEnd_parse);
                temp_table  = cell2table(row_time,'VariableNames',table_header_names);
                Time_stamp_table = [Time_stamp_table;temp_table];

                %Saving such that we have partial results while
                %code runs

                output_csv_file_name =strcat('Z:\Malay_workspace\codes\Multiplex_Ultivue\IMCB_Prostate_Multiplex_Data\Time_elapsed_batch_',num2str(batch_id,'%d'),'_',threshold_type,'_binary_tif_save_',file_suffix,'.csv');
                writetable(Time_stamp_table, output_csv_file_name);


            end
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
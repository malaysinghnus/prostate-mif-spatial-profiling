%Function to plot nuclei intensity statistics along with manual cropped nuclei measurements.
%Uses combine_tile_to_image() and compute_qupath_feature()
% Steps:
%1) Read the Mat file
%2) Read the tiles after watershed.  Combine them to DAPI_mask for use with compute_qupath_feature()
%3) Define threshold_list and qptiff_folder_path according to input file.
%4) Use compute_qupath_feature().
%5) Save to xxx_qupath_feature.mat

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

% clear all;clc;close all
% clc;close all;

%INPUT
% min_index and max_index: Range of the slides to be processed
%OUTPUT
% Plots are saved to location same as original qptiff.


function run_to_plot_manual_pdf_with_nuclei_measurements(min_index,max_index,num_sample_target)
    tStart = tic;

    % E:\codes\Multiplex_Ultivue\representative_nuclei\02_processed_gray_scale_and_mask\
    folder_path = 'D:\codes\Multiplex_Ultivue\representative_nuclei\02_processed_gray_scale_and_mask\';

    path_list = dir(folder_path);

    pdf_counter =1;
    for index=3:length(path_list)% PDL1, PD1, Tact
        root_infolder= strcat(path_list(index).folder,filesep,path_list(index).name);
        if(isfolder(root_infolder))
            infolder = strcat(root_infolder,filesep);
            sub_path_list = dir(infolder);
            for j=3:length(sub_path_list)
                sub_infolder = strcat(sub_path_list(j).folder,filesep,sub_path_list(j).name,filesep);
                fprintf('In Folder :  %s \n', sub_infolder);
                manual_kit_information{pdf_counter}.kit_name = extractAfter(path_list(index).name,'_');
                manual_kit_information{pdf_counter}.channel_name = extractAfter(sub_path_list(j).name,3);
                manual_kit_information{pdf_counter}.channel_index =j-1;
                manual_kit_information{pdf_counter}.pdf_intensity =compute_mean_pixel_pdf(sub_infolder);
                pdf_counter = pdf_counter+1;
            end
        end
    end

    MagnificationIndex =1;

    folder_path = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_Nov_2019\';
    out_folder_path_watershed = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_watershed_Nov_2019';
    out_folder_path_combined = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_combined_Nov_2019';

    path_list = dir(folder_path);

    merged_measurements_pd1{1} =[];
    merged_measurements_pd1{2} =[];
    merged_measurements_pd1{3} =[];
    merged_measurements_pd1{4} =[];
    merged_measurements_pd1{5} =[];

    merged_measurements_pdl1{1} =[];
    merged_measurements_pdl1{2} =[];
    merged_measurements_pdl1{3} =[];
    merged_measurements_pdl1{4} =[];
    merged_measurements_pdl1{5} =[];


    merged_measurements_tact{1} =[];
    merged_measurements_tact{2} =[];
    merged_measurements_tact{3} =[];
    merged_measurements_tact{4} =[];
    merged_measurements_tact{5} =[];

    slide_counter_pdl1=1;
    slide_counter_pd1=1;
    slide_counter_tact=1;

    %We have done for i=1 to 254. %
    for index=min_index:min(max_index,length(path_list))%134%length(path_list)
        infolder = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder))

            tStart_iter = tic;

            outfolder = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('In Folder :  %s  index=%d/%d\n', infolder,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder);
            fprintf('Out Combined Folder :  %s \n',outfolder_combined);



            if(contains(outfolder_combined,'PDL1'))
                %                 threshold_list = [20,8,42,24,24]; %As per EM based calculation.
                kit_index = 1:4; %As per manual observation
                %                 kit_index = 5:8;
                kit_name = 'pd-l1';
                qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\';

            end
            if(contains(outfolder_combined,'PD1'))
                %                 threshold_list = [20,19,10,60,27]; %As per EM based calculation.
                %                 kit_index = 1:4; %As per manual observation
                kit_index = 5:8;
                kit_name = 'pd-1';
                qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\';
            end

            if(contains(outfolder_combined,'Tact'))
                %                 threshold_list = [20,29,15,45,34]; %As per EM based calculation.
                kit_index = 9:12; %As per manual observation
                kit_name = 't-act';
                qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\';
            end
            %

            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements.mat'];

            if(~isfile(output_mat_file_name))

                tStart_watershed = tic;
                func_watershed(infolder,outfolder);

                tEnd_i = toc(tStart_watershed);
                fprintf('Watershed done for one image in  %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_i/3600),floor(rem(tEnd_i,3600)/60), rem(tEnd_i,60),infolder);

                %For logical output
                imgtype = 1; %: output image logical
                colormap = [1 1 1] ; %For logical

                tStart_iter2 = tic;
                [DAPI_mask, output_combined_file_name ] = combine_tile_to_image(outfolder,outfolder_combined,imgtype,colormap);



                %             output_combined_file_name = [out_folder_path_combined filesep path_list(i).name filesep path_list(i).name '_with_global_mask.tiff'];
                %             DAPI_mask = imread(output_combined_file_name);
                tEnd_iter = toc(tStart_iter2);
                fprintf('Tile Combination for  DAPI mask took %d hours %d minutes and %2.2f seconds for tiles in %s \n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60),outfolder_combined);


                fprintf('Reading QPTIFF with kit %s  in folder:\n%s\n' , kit_name, path_to_qptiff);

                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                VPIO = VectraPolarisIO(imds.Files{1}) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;

                qptiff_name =imds.Files{1};
                tStart_iter_r = tic;
                %                 max_channel =2; %VPIO.Filters.Nchannel

                for channel_index=1:VPIO.Filters.Nchannel

                    IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                    channel_names{channel_index} = VPIO.Filters.Markers{channel_index};

                    fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});

                    gray_channel = VPIO.read(IDX);
                    %gray_channel_gpu  = gpuArray(gray_channel);

                    tStart_region_prop = tic;
                    fprintf('Running regionsprops at channel  %d\n' ,channel_index);
                    nuclei_Measurements_temp = regionprops('table',DAPI_mask,gray_channel, 'MeanIntensity');
                    nuclei_Measurements{channel_index} =nuclei_Measurements_temp; %All nuclei measurements

                    %Sample the nuclei objects here
                    random_stream_generator = RandStream('mlfg6331_64');
                    all_mean_data = [nuclei_Measurements_temp.MeanIntensity];
                    num_samples = min(num_sample_target, length(all_mean_data));
                    nuclei_Measurements_sampled{channel_index} =datasample(random_stream_generator,nuclei_Measurements_temp,num_samples,'Replace',false); %Sampled nuclei measurements


                    fprintf('Regionsprops finished.\n');
                    tEnd_region_prop = toc(tStart_region_prop);
                    fprintf('Time taken  for region props in one channel is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
                    %                     num_nuclei = size([nuclei_Measurements{channel_index}.MeanIntensity]);

                end
                tEnd_iter_r = toc(tStart_iter_r);
                fprintf('Total Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));


                tStart_save = tic;
                fprintf('Saving Image Measurements Data\n');
                output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements.mat'];
                save(output_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','-v7.3');
                tEnd_save= toc(tStart_save);
                fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));
                fprintf('Watershed,tile combination, regionprops, and saving to MAT file done...\n');
            else
                fprintf('Reading MAT file %s  with kit %s  in folder:\n%s\n' ,output_mat_file_name, kit_name, path_to_qptiff);
                fprintf('\nNo need for watershed,tile combination and regionprops.\n' );

                load(output_mat_file_name, 'nuclei_Measurements','channel_names','kit_name');

                fprintf('Reading QPTIFF with kit %s  in folder:\n%s\n' , kit_name, path_to_qptiff);

                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                VPIO = VectraPolarisIO(imds.Files{1}) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                qptiff_name =imds.Files{1};
                
                for channel_index=1:VPIO.Filters.Nchannel

                    nuclei_Measurements_temp  = nuclei_Measurements{channel_index};
                    %Sample the nuclei objects here
                    random_stream_generator = RandStream('mlfg6331_64');
                    all_mean_data = [nuclei_Measurements_temp.MeanIntensity];
                    num_samples = min(num_sample_target, length(all_mean_data));
                    nuclei_Measurements_sampled{channel_index} =datasample(random_stream_generator,nuclei_Measurements_temp,num_samples,'Replace',false); %Sampled nuclei measurements
                end
                fprintf('Reading MAT file done...\n');
            end







            tStart_plot = tic;
            fprintf('Plotting Image Statistics.\n');

            %                     %Sample the nuclei objects here
            %                 for channel_index=1:max_channel
            %                     random_stream_generator = RandStream('mlfg6331_64');
            %                     all_mean_data = [nuclei_Measurements{channel_index}.MeanIntensity];
            %                     num_samples = min(num_sample_target, length(all_mean_data));
            %                     nuclei_Measurements{channel_index} =datasample(random_stream_generator,nuclei_Measurements{channel_index} ,num_samples,'Replace',false);
            %                 end
            %



            if(contains(outfolder_combined,'PDL1'))
                nuclei_Measurements_all_pdl1{slide_counter_pdl1} = nuclei_Measurements_sampled;
                slide_counter_pdl1 =slide_counter_pdl1+1;
                merged_measurements_pdl1=plot_manual_pdf_with_nuclei_measurements(path_to_qptiff,slideID, nuclei_Measurements_all_pdl1,channel_names,manual_kit_information, kit_index,merged_measurements_pdl1,qptiff_folder_path);
            end

            if(contains(outfolder_combined,'PD1'))
                nuclei_Measurements_all_pd1{slide_counter_pd1} = nuclei_Measurements_sampled;
                slide_counter_pd1 =slide_counter_pd1+1;
                merged_measurements_pd1=plot_manual_pdf_with_nuclei_measurements(path_to_qptiff,slideID, nuclei_Measurements_all_pd1,channel_names,manual_kit_information, kit_index,merged_measurements_pd1,qptiff_folder_path);
            end

            if(contains(outfolder_combined,'Tact'))
                nuclei_Measurements_all_tact{slide_counter_tact} = nuclei_Measurements_sampled;
                slide_counter_tact =slide_counter_tact+1;
                merged_measurements_tact=plot_manual_pdf_with_nuclei_measurements(path_to_qptiff,slideID, nuclei_Measurements_all_tact,channel_names,manual_kit_information, kit_index,merged_measurements_tact,qptiff_folder_path);
            end




            tEnd_plot= toc(tStart_plot);
            fprintf('Time taken to plot nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_plot/3600),floor(rem(tEnd_plot,3600)/60), rem(tEnd_plot,60));



            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
            clear nuclei_Measurements_temp nuclei_Measurements gray_channel nuclei_Measurements_sampled
        end
    end
    tEnd = toc(tStart);
    fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
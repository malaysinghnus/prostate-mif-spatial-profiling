%Function to plot nuclei intensity statistics.
%Uses combine_tile_to_image() and compute_qupath_feature()
% Steps:
%1) Read the Mat file
%2) Read the tiles after watershed.  Combine them to DAPI_mask for use with compute_qupath_feature()
%3) Define threshold_list and qptiff_folder_path according to input file.
%4) Use compute_qupath_feature().
%5) Save to xxx_qupath_feature.mat

%INPUT
% min_index and max_index: Range of the slides to be processed
%OUTPUT
% Plots and mat files are saved to location same as original qptiff.

%Most likely not to be used 
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

% clear all;clc;close all
% clc;close all;


function run_to_generate_features_using_qupath_segmentation(index_list)%min_index,max_index)

    tStart = tic;

    MagnificationIndex =1;

    folder_path = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask\';
    out_folder_path_watershed = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask_watershed';
    out_folder_path_combined = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask_combined';

    path_list = dir(folder_path);
    save_qptiff = true;
    %We have done for i=1 to 134. %
    max_index=263;
    for index=index_list%min_index:min(max_index,length(path_list))%length(path_list)
        infolder = strcat(path_list(index).folder,filesep,path_list(index).name);
        
        if(isfolder(infolder))
        
            if(index>11)
                save_qptiff = false;
            else
                save_qptiff = true;
            end


            tStart_iter = tic;

            outfolder = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('In Folder :  %s  index=%d/%d\n', infolder,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder);
            fprintf('Out Combined Folder :  %s \n',outfolder_combined);

            
            
            if(contains(outfolder_combined,'PDL1'))
                %                 threshold_list = [20,8,42,24,24]; %As per EM based calculation.
                %                 threshold_list = [20,7,9,12,12]; %As per manual observation
                %                 threshold_list = [20,6,13,9,16]; %As per manual observation with both PDFs
                threshold_list = [20,7,13,11,16]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-l1';
                qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\';
                
            end
            if(contains(outfolder_combined,'PD1'))
                %                 threshold_list = [20,19,10,60,27]; %As per EM based calculation.
                %                 threshold_list = [20,4,3,14,17]; %As per manual observation
                %                 threshold_list = [20,5,4,10,22]; %As per manual observation with both PDFs
                threshold_list = [20,6,4,10,20]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 'pd-1';
                qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\';
            end
            
            if(contains(outfolder_combined,'Tact'))
                %                 threshold_list = [20,29,15,45,34]; %As per EM based calculation.
                %                 threshold_list = [20,20,7,20,12]; %As per manual observation
                %                 threshold_list = [20,26,8,14,14]; %As per manual observation with both PDFs
                threshold_list = [20,25,8,10,16]; %As per manual observation with both PDFs using all images and merged pdf
                kit_name = 't-act';
                qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\';
            end
            
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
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
            
            %
            %
            %
            %              input_mat_file_name = [path_to_qptiff path_list(i).name '_nuclei_measurements.mat'];
            %
            %             tStart_read_mat = tic;
            %             fprintf('Reading  %s \n',input_mat_file_name);
            %             load(input_mat_file_name,'qptiff_name', 'channel_names', 'nuclei_Measurements'); % Load qptiff_name, channel_names, nuclei_Measurements
            %             fprintf('Loaded mat file data  i=%d \n',i);
            %             tEnd_read_mat = toc(tStart_read_mat);
            %             fprintf('Read the  mat file  %d hours %d minutes and %2.2f seconds from %s \n', floor(tEnd_read_mat/3600),floor(rem(tEnd_read_mat,3600)/60), rem(tEnd_read_mat,60),input_mat_file_name);
            %
            
            
            
            
            fprintf('Reading QPTIFF with kit %s  in folder:\n%s\n' , kit_name, path_to_qptiff);
            
            imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
            VPIO = VectraPolarisIO(imds.Files{1}) ;
            VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
            
            %             output_mat_file_name = [path_to_qptiff path_list(i).name '_nuclei_measurements.mat'];
            qptiff_name =imds.Files{1};
            tStart_iter_r = tic;
            
            
            for channel_index=1:VPIO.Filters.Nchannel
                
                IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
                
                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
                
                gray_channel = VPIO.read(IDX);
                %gray_channel_gpu  = gpuArray(gray_channel);
                
                tStart_region_prop = tic;
                fprintf('Running regionsprops at channel  %d\n' ,channel_index);
                nuclei_Measurements{channel_index} = regionprops(DAPI_mask,gray_channel, 'MeanIntensity');
                fprintf('Regionsprops finished.\n');
                tEnd_region_prop = toc(tStart_region_prop);
                fprintf('Time taken  for region props in one channel is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
            end
            tEnd_iter_r = toc(tStart_iter_r);
            fprintf('Total Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
            
            
            tStart_compute_qupath_feature = tic;
            [total_tissue_area_in_mm,total_tissue_area_in_pixel, qupath_feature] = compute_qupath_feature(DAPI_mask,nuclei_Measurements, kit_name,threshold_list,save_qptiff,qptiff_name,path_to_qptiff,slideID);
            %             output_mat_file_name = [path_to_qptiff slideID
            %             '_qupath_feature.mat']; %20191011 data
            %             output_mat_file_name = [path_to_qptiff slideID '_qupath_feature_updated.mat']; %20191027 data
            output_mat_file_name = [path_to_qptiff slideID '_qupath_feature_updated_20191118.mat']; %20191118 data
            save(output_mat_file_name, 'qupath_feature','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','-v7.3');
            tEnd_compute_feature = toc(tStart_compute_qupath_feature);
            fprintf('Time taken to compute qupath feature is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_compute_feature/3600),floor(rem(tEnd_compute_feature,3600)/60), rem(tEnd_compute_feature,60));
            
            
            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);

        end
    end

    tEnd = toc(tStart);
    fprintf('Qupath feature computation done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
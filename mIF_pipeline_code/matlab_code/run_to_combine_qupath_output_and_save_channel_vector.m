%Script to use QuPath nuclei/cell segmentation
%Description/Steps:
% 1) Read QPTIFF
% 2) Read the corresponding QuPath Segmentation saved in tile format.
% 3) Use func_watershed() to process each tile and save to new folder.
% 4) Use combine_tile_to_image() to combine all tile into one high resolution image
% 5) Use regionprops to extact nuclei measurement.
% 6) Use
%     a) plot_nuclei_measurements(),
%     b) plot_nuclei_measurements_scatter(),
%     c) plot_nuclei_measurements_scatter_threshold()
%     to plot image statistics.
% 7) Save the nuclei measurements to mat file.
% The nuclei measurements are huge.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all;clc;close all

tStart = tic;



folder_path = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask\';
out_folder_path_watershed = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask_watershed';
out_folder_path_combined = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask_combined';

path_list = dir(folder_path);
MagnificationIndex =1;

%We have done for i=1 to 134. %
for i=3:10%length(path_list)
    
    
    infolder = strcat(path_list(i).folder,filesep,path_list(i).name);
    if(isfolder(infolder))
        
        tStart_iter = tic;
        
        outfolder = strcat(out_folder_path_watershed,filesep,path_list(i).name);
        outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(i).name);
        
        
        fprintf('In Folder :  %s \n', infolder);
        fprintf('Out Watershed Folder :  %s \n',outfolder);
        fprintf('Out Combined Folder :  %s \n',outfolder_combined);
        
        %         func_watershed(infolder,outfolder);
        %
        %         tEnd_i = toc(tStart_iter);
        %         fprintf('Watershed done for one image in  %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_i/3600),floor(rem(tEnd_i,3600)/60), rem(tEnd_i,60),infolder);
        %
        
        % imgtype==1 : output image logical
        % imgtype==2 : output image uint8
        
        %         %For logical output
        %         imgtype = 1; %: output image logical
        %         colormap = [1 1 1] ; %For logical
        %
        
        %         %For uint8 output
        %         imgtype = 2; %: output image uint8
        %         colormap = [1 1 1] ; %For logical
        
        
        tStart_iter2 = tic;
        %         [DAPI_mask, output_combined_file_name ] = combine_tile_to_image(outfolder,outfolder_combined,imgtype,colormap);
        output_combined_file_name = [out_folder_path_combined filesep path_list(i).name filesep path_list(i).name '_with_global_mask.tiff'];
        DAPI_mask = imread(output_combined_file_name);
        
        
        
        tEnd_iter = toc(tStart_iter2);
        fprintf('Loaded the DAPI mask %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60),outfolder_combined);
        
        
        tStart_read_gray = tic;
        %         load(output_combined_file_name);
        %         DAPI_mask = image;
        %         DAPI_mask_gpu = gpuArray(DAPI_mask); %Not enough memory
        
        
        %READ other channels
        %1) Find kit name
        %2) Find channel names
        %3) Access individual channels
        %4) region prop
        %5) Save to mat
        
        
        if(contains(outfolder_combined,'PDL1'))
            threshold_list = [20,8,42,24,24]; %As per EM based calculation.
            kit_name = 'pd-l1';
            qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\';
            
        end
        if(contains(outfolder_combined,'PD1'))
            threshold_list = [20,19,10,60,27]; %As per EM based calculation.
            kit_name = 'pd-1';
            qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\';
        end
        
        if(contains(outfolder_combined,'Tact'))
            threshold_list = [20,29,15,45,34]; %As per EM based calculation.
            kit_name = 't-act';
            qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\';
        end
        
        
        path_to_qptiff = strcat(qptiff_folder_path, path_list(i).name,filesep);
        slideID = path_list(i).name;
        
        
        
        fprintf('Reading QPTIFF with kit %s  in folder:\n%s\n' , kit_name, path_to_qptiff);
        
        imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
        VPIO = VectraPolarisIO(imds.Files{1}) ;
        VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
        
        output_mat_file_name = [path_to_qptiff path_list(i).name '_nuclei_measurements.mat'];
        qptiff_name =imds.Files{1};
        tStart_iter_r = tic;
        
        %DAPI channel
        channel_index =1;
        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
        channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
        
        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
        
        gray_channel = VPIO.read(IDX);
        %gray_channel_gpu  = gpuArray(gray_channel);
        tStart_region_prop = tic;
        fprintf('Running regionsprops at channel  %d\n' ,channel_index);
        nuclei_Measurements{channel_index} = regionprops(DAPI_mask,gray_channel,'MaxIntensity', 'MeanIntensity','MinIntensity','Area','Centroid');
        fprintf('Regionsprops finished.\n');
        tEnd_region_prop = toc(tStart_region_prop);
        fprintf('Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
        
        for channel_index=2:VPIO.Filters.Nchannel
            
            IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
            channel_names{channel_index} = VPIO.Filters.Markers{channel_index};
            
            fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
            
            gray_channel = VPIO.read(IDX);
            %gray_channel_gpu  = gpuArray(gray_channel);
            
            tStart_region_prop = tic;
            fprintf('Running regionsprops at channel  %d\n' ,channel_index);
            nuclei_Measurements{channel_index} = regionprops(DAPI_mask,gray_channel,'MaxIntensity', 'MeanIntensity','MinIntensity');
            fprintf('Regionsprops finished.\n');
            tEnd_region_prop = toc(tStart_region_prop);
            fprintf('Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));
        end
        tEnd_iter_r = toc(tStart_iter_r);
        fprintf('Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
        
        tStart_plot = tic;
        fprintf('Plotting Image Statistics.\n');
        plot_nuclei_measurements(path_to_qptiff,path_list(i).name, nuclei_Measurements,channel_names);        
        plot_nuclei_measurements_scatter(path_to_qptiff,path_list(i).name, nuclei_Measurements,channel_names);
        plot_nuclei_measurements_threshold(path_to_qptiff,path_list(i).name, nuclei_Measurements,channel_names);
        tEnd_plot= toc(tStart_plot);
        fprintf('Time taken to plot nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_plot/3600),floor(rem(tEnd_plot,3600)/60), rem(tEnd_plot,60));
        
        
        tStart_write = tic;
        fprintf('Saving to mat file.\n');
        save(output_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','-v7.3');
        tEnd_write= toc(tStart_write);
        fprintf('Time taken to save measurements  %d hours %d minutes and %2.2f seconds to %s \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60),output_mat_file_name);
                
        tEnd_read_gray= toc(tStart_read_gray);
        fprintf('Grayscale channels were read and saved for one image in %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_read_gray/3600),floor(rem(tEnd_read_gray,3600)/60), rem(tEnd_read_gray,60),qptiff_name);
        
        tEnd_iter_full = toc(tStart_iter);
        fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
        
    end
end

tEnd = toc(tStart);
fprintf('Watershed and combination done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
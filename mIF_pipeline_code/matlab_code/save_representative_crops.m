% Function to save FL histogram data
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
%OUTPUT
% Plots and mat files are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function save_representative_crops(batch_id,pattern)

    tStart_func = tic;
    sample_count  =5;

    half_block_width = 512;
    
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    
    
    path_list = dir(folder_path);

     if(~isempty(pattern))
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list =  all_index(contains(name_list(:),pattern));
        % ind = index_list >146;
        % index_list = index_list(ind);
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end



    for index=index_list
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

            output_folder =  [path_to_qptiff filesep 'output' filesep];


            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);
            measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];

            DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);



            if(isfile(measurement_mat_file_name))
                tStart_load = tic;
                fprintf('Loading Nuclei Measurements from:\n%s\n',measurement_mat_file_name);


                load(measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');
                tEnd_load= toc(tStart_load);

                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

            else
                fprintf('Reading QPTIFF for Nuclei Measurements\n');

                [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask);

                tStart_save = tic;
                fprintf('Saving Nuclei Measurements\n');
                %                 output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
                save(measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','-v7.3');

                tEnd_save= toc(tStart_save);
                fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));
            end
            list_temp = [nuclei_Measurements{1}.MeanIntensity];
            nuclei_count  = length(list_temp);
            fprintf('#Num_nuclei:%d\n',nuclei_count);
            
            %We use centroid information from nuclei_Measurements to sample
            %
            nuclei_Measurements_pixel_list_ID = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');

            random_stream_generator = RandStream('mlfg6331_64');
            if(length(nuclei_Measurements_pixel_list_ID)>sample_count)
                sampled_nuclei_Measurements =datasample(random_stream_generator,nuclei_Measurements_pixel_list_ID ,sample_count,'Replace',false);
            else
                sampled_nuclei_Measurements =nuclei_Measurements_pixel_list_ID;
            end
            %
            [Ly,Lx]=size(DAPI_mask);
            sampled_binary = false([Ly,Lx]);


            for pixel_iterator=1:length(sampled_nuclei_Measurements)
                list_to_mark = sampled_nuclei_Measurements(pixel_iterator).PixelIdxList;
                sampled_binary(list_to_mark) = true;
            end





            nuclei_Measurements_centroid = regionprops(sampled_binary,sampled_binary,'Centroid');
            centroid_count_size = length(nuclei_Measurements_centroid);
            centroid_count = centroid_count_size(1);
            centroids = double(cat(1,nuclei_Measurements_centroid.Centroid)); %


            % Go through individual channel and save information
            MagnificationIndex =1;
            fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
            imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
            VPIO = VectraPolarisIO(imds.Files{1}) ;
            VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;

            for channel_index = 2:5
                IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                channel_name = VPIO.Filters.Markers{channel_index};

                [channel_color,color_name]= get_channel_color(channel_index);

                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s, Color: %d %d %d, %s \n' ,IDX, channel_index,channel_name,channel_color(1),channel_color(2),channel_color(3),color_name);

                gray_channel = VPIO.read(IDX);




                for block_index = 1:centroid_count  %length(centroids)

                    i_y =int64(centroids(block_index,2));
                    j_x = int64(centroids(block_index,1));

                    x_min = max(1,j_x-half_block_width);
                    x_max = min(Lx,j_x+half_block_width);
                    y_min = max(1,i_y-half_block_width);
                    y_max = min(Ly,i_y+half_block_width);


                    gray_block = gray_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
                    
                    figure(1);
                    subplot(2,1,1);
                    imshow(imadjust(gray_block)); title(strcat('Channel:',32,channel_name)); %colorbar ; colormap('jet');
                    subplot(2,1,2);
                    imshow(imadjust(gray_block)); title(strcat('Channel:',32,channel_name,' Mapped')); colorbar ; colormap('jet');
                    
                    close all;
                    
                    output_tif_gray_file_name =strcat(output_folder,slideID,'_',channel_name,'_block_',num2str(block_index,'%d'),'_representative_gray.tif');
                    imwrite(gray_block, output_tif_gray_file_name);
                    
                    close all;

                    clear gray_block;

                end
                clear gray_channel;
                
            end
            clear sampled_binary DAPI_mask centroids

            
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_iter));
        end
    end
    %
    %     %Saving data
    %     switch batch_id
    %         case {1,2}
    %
    %             qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_Nov_2019\'];
    %             output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PDL1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
    %             save(output_consolidated_mat_file_name,'consolidated_data_PDL1','-v7.3');
    %             plot_consolidated_histograms(batch_id,consolidated_data_PDL1,'PDL1',qptiff_folder_path);
    %
    %             qptiff_folder_path =[root_folder  'Prostate_S3_PD1_Nov_2019\'];
    %             output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PD1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
    %             save(output_consolidated_mat_file_name,'consolidated_data_PD1','-v7.3');
    %             plot_consolidated_histograms(batch_id,consolidated_data_PD1,'PD1',qptiff_folder_path);
    %
    %             qptiff_folder_path =[root_folder  'Prostate_S4_Tact_Nov_2019\'];
    %             output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_Tact_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
    %             save(output_consolidated_mat_file_name,'consolidated_data_Tact','-v7.3');
    %             plot_consolidated_histograms(batch_id,consolidated_data_Tact,'Tact',qptiff_folder_path);
    %
    %         case 3
    %
    %             qptiff_folder_path =[root_folder  'Prostate_S2_PDL1_July_2020\'];
    %             output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PDL1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
    %             save(output_consolidated_mat_file_name,'consolidated_data_PDL1','-v7.3');
    %             plot_consolidated_histograms(batch_id,consolidated_data_PDL1,'PDL1',qptiff_folder_path);
    %
    %             qptiff_folder_path =[root_folder  'Prostate_S3_PD1_July_2020\'];
    %             output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_PD1_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
    %             save(output_consolidated_mat_file_name,'consolidated_data_PD1','-v7.3');
    %             plot_consolidated_histograms(batch_id,consolidated_data_PD1,'PD1',qptiff_folder_path);
    %
    %             qptiff_folder_path =[root_folder  'Prostate_S4_Tact_July_2020\'];
    %             output_consolidated_mat_file_name = [qptiff_folder_path 'Consolidated_Tact_histogram_data_batch_' num2str(batch_id,'%d') '.mat'];
    %             save(output_consolidated_mat_file_name,'consolidated_data_Tact','-v7.3');
    %             plot_consolidated_histograms(batch_id,consolidated_data_Tact,'Tact',qptiff_folder_path);
    %
    %
    %     end



    close all;


    tEnd_func = toc(tStart_func);
    fprintf('Time taken for saving and plotting everything is: %s (hh:mm:ss).\n',convert_tic_to_time(tEnd_func));
end

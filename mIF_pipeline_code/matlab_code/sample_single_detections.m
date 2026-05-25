% Function to sample ROI around single channel phenotype detections
% INPUT
% channel_index: FL channel Index
% nuclei_Measurements_pixel_list_ID: pixelIDList for marking nuclei
% binary_channel: binary mask indicating phenotype cells
% kit_name: Name of Kit
% phen_name: Phenotype name 
% path_to_qptiff: Path to QPTIFF file
% slideID: Slide ID
% sample_count:  Number of ROI to be sampled inside WSI
% half_block_width: half width of block
% output_name: Name of QC folder
% 
% OUTPUT
% Plot and images are saved according to path_to_qptiff

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function     sample_single_detections(channel_index,  nuclei_Measurements_pixel_list_ID, binary_channel,  kit_name, phen_name,path_to_qptiff,slideID,sample_count,half_block_width,output_name)

    output_folder = strcat(path_to_qptiff,filesep,output_name,filesep);
    MagnificationIndex =1;
    fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
    VPIO = VectraPolarisIO(imds.Files{1}) ;
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;


    qptiff_name =imds.Files{1};

    fprintf('QPTIFF Name  %s\n' , qptiff_name);

    tStart_iter_r = tic;


    %     DAPI
    IDX_dapi = VPIO.Indexes.Channels{1}(MagnificationIndex);

    [channel_color_dapi,dapi_color_name] = get_channel_color(1);

    fprintf('Reading QPTIFF at index: %d for channel id: 1 name: %s Color: %d %d %d, %s \n' ,IDX_dapi, 'DAPI',channel_color_dapi(1),channel_color_dapi(2),channel_color_dapi(3),dapi_color_name);

    dapi_channel = VPIO.read(IDX_dapi);


    %Given Channel


    %     channel_index=channel_index_list(spatial_phenotype_index);

    IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
    channel_name = VPIO.Filters.Markers{channel_index};

    [channel_color,color_name]= get_channel_color(channel_index);

    fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s phenotype_name: %s, Color: %d %d %d, %s \n' ,IDX, channel_index,channel_name,phen_name,channel_color(1),channel_color(2),channel_color(3),color_name);

    gray_channel = VPIO.read(IDX);


    tStart_region_prop = tic;
    fprintf('Running regionsprops at channel  %d\n' ,channel_index);


    %     nuclei_Measurements_pixel_list_ID = regionprops(binary_channel,binary_channel,'PixelIdxList');
    random_stream_generator = RandStream('mlfg6331_64');

    sampled_nuclei_Measurements =datasample(random_stream_generator,nuclei_Measurements_pixel_list_ID ,sample_count,'Replace',false);
    %         sampled_nuclei_Measurements = nuclei_Measurements_pixel_list_ID(sampled_index_vector);

    sampled_binary = false(size(binary_channel));
%     sampled_binary_blocked=sampled_binary;
    fprintf('Regionsprops finished.\n');
    tEnd_region_prop = toc(tStart_region_prop);
    fprintf('Time taken  for region props in one channel is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));



    for pixel_iterator=1:length(sampled_nuclei_Measurements)
        list_to_mark = sampled_nuclei_Measurements(pixel_iterator).PixelIdxList;
        sampled_binary(list_to_mark) = true;
    end


    [Ly,Lx]=size(sampled_binary);


    nuclei_Measurements_centroid = regionprops(sampled_binary,sampled_binary,'Centroid');
    centroids = double(cat(1,nuclei_Measurements_centroid.Centroid)); %
    fprintf('Saving to:\n %s\n',output_folder);
    if(~isfolder(output_folder))
        mkdir(output_folder);
    end
    close all;
    for index_c = 1:length(centroids)
        
        i_y =int64(centroids(index_c,2));
        j_x = int64(centroids(index_c,1));
        
        x_min = max(1,j_x-half_block_width);
        x_max = min(Lx,j_x+half_block_width);
        y_min = max(1,i_y-half_block_width);
        y_max = min(Ly,i_y+half_block_width);
        
        dapi_block = dapi_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
        gray_block = gray_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
        binary_block = binary_channel(y_min:y_max,x_min:x_max); %This is cropping in a way
%         
%         close all;
%         figure(); imshow(dapi_block); title('DAPI Block');
%         figure(); imshow(gray_block); title('Gray Block');
%         figure(); imshow(binary_block); title('Binary Block');
%         figure(); imshowpair(gray_block,binary_block); title('Binary Block Overlayed');
%         save('data_temp_block.mat','channel_color_dapi','channel_color','dapi_block','gray_block','binary_block','-v7.3');


            save_single_detections (output_folder, slideID,channel_name, phen_name,channel_color_dapi,channel_color,dapi_block,gray_block,binary_block,index_c)

%             
%             for i_y_index = y_min:1:y_max
%                 for j_x_index = x_min:1:x_max
%                     sampled_binary_blocked(i_y_index,j_x_index)=1;
%                 end
%             end

    end
%     close all;
% %     figure();
% %     subplot(3,2,1);
%         figure(); imshow(binary_channel); title('Binary Mask');
% %     subplot(3,2,2);
%         figure();imshow(sampled_binary); title('Sampled Binary Mask');
% %     subplot(3,2,3);
%         figure();imshow(sampled_binary_blocked); title('Sampled Binary Mask with blocks 1000x1000');
% %     subplot(3,2,4);
%         figure();imshow(dapi_channel); title('DAPI grayscale');
% %     subplot(3,2,5);
%         figure();imshow(gray_channel); title('Given channel grayscale');
%     
% %     subplot(3,2,6);
%         figure();imshow(imadjust(gray_channel)); title('Given channel grayscale adjusted');
%     
    
%     close all;

    %Use gray_channel and binary mask to save crops
    
%     sampled_binary_blocked= and(sampled_binary_blocked,sampled_binary);
    
    
    
    %First define the binary mask to crop out



    tEnd_iter_r = toc(tStart_iter_r);
    fprintf('Total Time taken  for region props in one image is %d hours %d minutes and %2.2f seconds for slides. \n', floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
    clear  gray_channel dapi_channel

end

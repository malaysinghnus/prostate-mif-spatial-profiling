%Function to save single channel detection for visulization
% INPUT
% output_folder: Output folder
% slideID: Slide ID
% channel_name: Name of Channel
% phen_name: Phenotype Name
% channel_color_dapi: DAPI color (Blue)
% channel_color: FL channel color
% dapi_block: DAPI Block
% gray_block: FL channel Block in Gray
% binary_block: Binary cell detection block
% block_index: Block Index
% OUTPUT
% Data is saved according to output_folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function save_single_detections (output_folder, slideID,channel_name, phen_name,channel_color_dapi,channel_color,dapi_block,gray_block,binary_block,block_index)

    close all;
    
    % channel_name,32,'for',32,phen_name
    % figure(); imshow(dapi_block); title('DAPI Block');
    % figure(); imshow(gray_block); title('Gray Block');
    % figure(); imshow(binary_block); title('Binary Block');
    % figure(); imshowpair(gray_block,binary_block); title('Binary Block Overlayed');

    %     fprintf('Generating RGB image\n');

    % channel_color = 255*(channel_color); % grayscale to uint8
    % channel_color_dapi = 255*(channel_color_dapi); % grayscale to uint8


    no_annotation_region_color = 0; %255,0

    channel_color_image_red = no_annotation_region_color*ones(size(gray_block));
    channel_color_image_green = no_annotation_region_color*ones(size(gray_block));
    channel_color_image_blue = no_annotation_region_color*ones(size(gray_block));

    index= gray_block>0;


    channel_color_image_red(index)=channel_color(1)*gray_block(index);
    channel_color_image_green(index)=channel_color(2)*gray_block(index);
    channel_color_image_blue(index)=channel_color(3)*gray_block(index);
    %     channel_color_image = cat(3, uint8(channel_color_image_red), uint8(channel_color_image_green), uint8(channel_color_image_blue));

    dapi_color_image_red = no_annotation_region_color*ones(size(dapi_block));
    dapi_color_image_green = no_annotation_region_color*ones(size(dapi_block));
    dapi_color_image_blue = no_annotation_region_color*ones(size(dapi_block));

    index= dapi_block>0;

    dapi_color_image_red(index)=channel_color_dapi(1)*dapi_block(index);
    dapi_color_image_green(index)=channel_color_dapi(2)*dapi_block(index);
    dapi_color_image_blue(index)=channel_color_dapi(3)*dapi_block(index);
    %     dapi_color_image = cat(3, uint8(dapi_color_image_red), uint8(dapi_color_image_green), uint8(dapi_color_image_blue));


    % merged_color_image = cat(3,  uint8(gray_block), uint8(zeros(size(dapi_block))), uint8(dapi_block));
    % gray_block2 = gray_block;
    % gray_block2(~binary_block)=0;
    % merged_color_image2 = cat(3,  uint8(gray_block2), uint8(zeros(size(dapi_block))), uint8(dapi_block));

    merged_dapi_gray_red  = channel_color_image_red +  dapi_color_image_red;
    merged_dapi_gray_blue  = channel_color_image_blue +  dapi_color_image_blue;
    merged_dapi_gray_green  = channel_color_image_green +  dapi_color_image_green;
    merged_color_image_RGB = cat(3,  uint8(merged_dapi_gray_red), uint8(merged_dapi_gray_green), uint8(merged_dapi_gray_blue));


    %      figure(); imshowpair(dapi_block,gray_block); title('DAPI and gray Overlayed');
    %  figure(); imshowpair(dapi_block,gray_block,'blend'); title('DAPI and gray Overlayed Blended');
    %      figure(); imshow(channel_color_image); title('Color channel Image');
    %      figure(); imshow(dapi_color_image); title('DAPI channel Image');
    % figure(); imshow(merged_color_image); title('Merged RGB channel Image');
    % figure(); imshow(merged_color_image2); title('Merged RGB channel Image 2');
    %      figure(); imshow(merged_color_image3); title('Merged RGB channel Image 3');

    output_plot_name= strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_blended_plot.jpg');
    output_tif_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_RGB.tif');
    output_tif_binary_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_binary.tif');

    imwrite(merged_color_image_RGB, output_tif_file_name) ;
    imwrite(binary_block, output_tif_binary_file_name);


    figure_blend =figure();
    imshowpair(merged_color_image_RGB,binary_block,'blend') ;
    title(strrep(strcat('Blended DAPI and',32,channel_name,32,'for',32,phen_name),'_',' '));
    print(figure_blend, '-djpeg',output_plot_name, '-r400');

    close all;

end

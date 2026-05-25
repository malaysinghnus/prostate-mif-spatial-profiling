%Function to save single channel detection pairs for visulization
% INPUT
% output_folder: Output folder
% slideID: Slide ID
% channel_name: Name of Channel
% phen_name: Phenotype Name
% channel_color_dapi: DAPI color (Blue)
% channel_color: FL channel color
% dapi_block: DAPI Block
% gray_block: FL channel Block in Gray
% binary_manual_block: Binary cell detection block manual
% binary_automated_block: Binary cell detection block automated
% block_index: Block Index
% threshold_type: Type of thresholding method
% OUTPUT
% Data is saved according to output_folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function save_single_detections_pair (output_folder, slideID,channel_name, phen_name,channel_color_dapi,channel_color,dapi_block,gray_block,binary_manual_block,binary_automated_block,block_index,threshold_type)

    close all;
    
    
    
    switch lower(threshold_type)
        case 'moments'
            threshold_type_print = 'Moments';
        case 'max_entropy'
            threshold_type_print = 'Max Entropy';
        case 'otsu'
            threshold_type_print = 'Otsu';
    end


    no_annotation_region_color = 0; %255,0

    channel_color_image_red = no_annotation_region_color*ones(size(gray_block));
    channel_color_image_green = no_annotation_region_color*ones(size(gray_block));
    channel_color_image_blue = no_annotation_region_color*ones(size(gray_block));

    index= gray_block>0;


    channel_color_image_red(index)=channel_color(1)*gray_block(index);
    channel_color_image_green(index)=channel_color(2)*gray_block(index);
    channel_color_image_blue(index)=channel_color(3)*gray_block(index);
    
    dapi_color_image_red = no_annotation_region_color*ones(size(dapi_block));
    dapi_color_image_green = no_annotation_region_color*ones(size(dapi_block));
    dapi_color_image_blue = no_annotation_region_color*ones(size(dapi_block));

    index= dapi_block>0;

    dapi_color_image_red(index)=channel_color_dapi(1)*dapi_block(index);
    dapi_color_image_green(index)=channel_color_dapi(2)*dapi_block(index);
    dapi_color_image_blue(index)=channel_color_dapi(3)*dapi_block(index);
    

    
    merged_dapi_gray_red  = channel_color_image_red +  dapi_color_image_red;
    merged_dapi_gray_blue  = channel_color_image_blue +  dapi_color_image_blue;
    merged_dapi_gray_green  = channel_color_image_green +  dapi_color_image_green;
    merged_color_image_RGB = cat(3,  uint8(merged_dapi_gray_red), uint8(merged_dapi_gray_green), uint8(merged_dapi_gray_blue));

    output_plot_name= strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_blended_plot.jpg');
    output_plot_automated_name= strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_blended_plot_',threshold_type,'.jpg');
    output_tif_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_RGB.tif');
    output_tif_binary_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_binary.tif');
    output_tif_binary_automated_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_binary_',threshold_type,'.tif');
    
    
    imwrite(merged_color_image_RGB, output_tif_file_name) ;
    imwrite(binary_manual_block, output_tif_binary_file_name);
    imwrite(binary_automated_block, output_tif_binary_automated_file_name); 



    figure_blend =figure(1);
    imshowpair(merged_color_image_RGB,binary_manual_block,'blend') ;
    title(strrep(strcat('Manual GMM: Blended DAPI and',32,channel_name,32,'for',32,phen_name),'_',' '),'FontSize',11);
    print(figure_blend, '-djpeg',output_plot_name, '-r400');
    
    figure_blend_automated =figure(2);
    imshowpair(merged_color_image_RGB,binary_automated_block,'blend') ;
    title(strrep(strcat(threshold_type_print,':',32,'Blended DAPI and',32,channel_name,32,'for',32,phen_name),'_',' '),'FontSize',11);
    print(figure_blend_automated, '-djpeg',output_plot_automated_name, '-r400');
    
    
    
    close all;

end

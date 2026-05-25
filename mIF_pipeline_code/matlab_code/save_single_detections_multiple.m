%Function to save single channel detection pairs for visulization
% INPUT
% output_folder: Output folder
% slideID: Slide ID
% channel_name: Name of Channel
% phen_name: Phenotype Name
% channel_color_dapi: DAPI color (Blue)
% channel_color: FL channel color
% dapi_block: DAPI Block grayscale
% dapi_binary: Nuclei segmentation.
% gray_block_list: FL channel Block in Gray List
% binary_block_list: Binary cell detection block list
% name_list: Name list
% file_name_list: file name list
% block_index: Block Index
% OUTPUT
% Data is saved according to output_folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function save_single_detections_multiple (output_folder, slideID,channel_name, phen_name,channel_color_dapi,channel_color,dapi_block,dapi_binary,gray_block_list,binary_block_list,name_list,file_name_list,block_index)

    close all;

    threshold_type_print = name_list;

    output_tif_binary_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_binary_all.tif');
    imwrite(dapi_binary, output_tif_binary_file_name);


    for idx =1:length(name_list)



        gray_block = gray_block_list{idx};
        binary_block =binary_block_list{idx};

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


        %RGB image
        merged_dapi_gray_red  = channel_color_image_red +  dapi_color_image_red;
        merged_dapi_gray_blue  = channel_color_image_blue +  dapi_color_image_blue;
        merged_dapi_gray_green  = channel_color_image_green +  dapi_color_image_green;
        merged_color_image_RGB = cat(3,  uint8(merged_dapi_gray_red), uint8(merged_dapi_gray_green), uint8(merged_dapi_gray_blue));
        
        output_tif_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_',file_name_list{idx},'_gray.tif');
        imwrite(gray_block, output_tif_file_name) ;

        if(contains(file_name_list{idx},{'local_adaptive_0_5_moments','local_adaptive_0_2_moments', 'manual_gmm','top_hat_31_moments','top_hat_21_moments'}))
            output_tif_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_',file_name_list{idx},'_RGB.tif');
            imwrite(merged_color_image_RGB, output_tif_file_name) ;

            if(contains(file_name_list{idx}, 'manual_gmm'))
                output_plot_name= strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_blended_all.jpg');
                figure_blend_DAPI =figure(length(name_list)+1);
                imshowpair(merged_color_image_RGB,dapi_binary,'blend') ;
                title(strrep(strcat('All DAPI and',32,channel_name,32,'for',32,phen_name),'_',' '),'FontSize',11);
                print(figure_blend_DAPI, '-djpeg',output_plot_name, '-r400');
            end

        end



        output_plot_name= strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_blended_plot_',file_name_list{idx},'.jpg');
        output_tif_binary_file_name =strcat(output_folder,slideID,'_',channel_name,'_',phen_name,'_block_',num2str(block_index,'%d'),'_binary_',file_name_list{idx},'.tif');
        imwrite(binary_block, output_tif_binary_file_name);

        figure_blend_automated =figure(idx);
        imshowpair(merged_color_image_RGB,binary_block,'blend') ;
        title({string(threshold_type_print{idx});strrep(strcat('Blended DAPI and',32,channel_name,32,'for',32,phen_name),'_',' ')},'FontSize',11);
        print(figure_blend_automated, '-djpeg',output_plot_name, '-r400');

        %         close all;


    end

    close all;

end

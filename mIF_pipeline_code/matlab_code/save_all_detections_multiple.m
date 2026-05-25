%Function to save single channel detection pairs for visulization
% INPUT
% output_folder: Output folder
% slideID: Slide ID
% channel_name: Name of Channel
% phen_name: Phenotype Name
% channel_color_dapi: DAPI color (Blue)
% channel_color: FL channel color
% dapi_gray: DAPI Block grayscale
% dapi_binary: Nuclei segmentation.
% gray_block_list: FL channel Block in Gray List
% binary_block_list: Binary cell detection block list
% name_list: Name list
% file_name_list: file name list
% block_index: Block Index
% OUTPUT
% Data is saved according to output_folder

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function save_all_detections_multiple (output_folder, slideID, phen_name,dapi_gray,dapi_binary,gray_block_list_1,gray_block_list_2,gray_block_list_3,gray_block_list_4,binary_block_list,name_list,file_name_list,merged_channel_list,block_index,i_y,j_x)

    close all;

    threshold_type_print = name_list;
    size_block = size(dapi_gray);

    if(size_block(1)<60)
        error('Block width=%d. It should be at least 60.\n',size_block(1));
    end


    poscellmaskcolor = [1 1 1];
    negcellmaskcolor = [0.3 0.3 0.3];

    output_tif_binary_file_name =strcat(output_folder,slideID,'_',phen_name,'_block_',num2str(block_index,'%d'),'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_binary_all','_',num2str(size_block(1),'%d'),'.tif');
    %     output_tif_binary_file_name =strcat(output_folder,slideID,'_',phen_name,'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_binary_all','_',num2str(size_block(1),'%d'),'.tif');
    imwrite(dapi_binary, output_tif_binary_file_name);



    [DAPI_channel_color,DAPI_color_name]= get_channel_color(1);
    [channel_color_2,color_name_2]= get_channel_color(2);
    [channel_color_3,color_name_3]= get_channel_color(3);
    [channel_color_4,color_name_4]= get_channel_color(4);
    [channel_color_5,color_name_5]= get_channel_color(5);

    DAPI_channel_color = uint8(DAPI_channel_color);
    channel_color_2 = uint8(channel_color_2);
    channel_color_3 = uint8(channel_color_3);
    channel_color_4 = uint8(channel_color_4);
    channel_color_5 = uint8(channel_color_5);

    for idx =1:length(name_list)



        %         gray_block = gray_block_list{idx};
        binary_block =binary_block_list{idx};
        poscellboundary = xor(binary_block,imerode(binary_block,strel('disk',2)));

        negcellmask = xor(dapi_binary,binary_block);
        negcellboundary = xor(negcellmask,imerode(negcellmask,strel('square',3)));


        gray_block_1  = uint8(gray_block_list_1{idx});
        gray_block_2  = uint8(gray_block_list_2{idx});
        gray_block_3  = uint8(gray_block_list_3{idx});
        gray_block_4  = uint8(gray_block_list_4{idx});



        no_annotation_region_color = 0; %255,0

        %DAPI
        index= dapi_gray>0;
        dapi_color_image_red = uint8(no_annotation_region_color*ones(size_block));
        dapi_color_image_green = uint8(no_annotation_region_color*ones(size_block));
        dapi_color_image_blue = uint8(no_annotation_region_color*ones(size_block));
        dapi_color_image_red(index)=uint8(DAPI_channel_color(1)*dapi_gray(index));
        dapi_color_image_green(index)=uint8(DAPI_channel_color(2)*dapi_gray(index));
        dapi_color_image_blue(index)=uint8(DAPI_channel_color(3)*dapi_gray(index));


        %CD8
        index= gray_block_1>0;
        channel_color_image_red_1 =uint8( no_annotation_region_color*ones(size_block));
        channel_color_image_green_1 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_blue_1 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_red_1(index)=uint8(channel_color_2(1)*gray_block_1(index));
        channel_color_image_green_1(index)=uint8(channel_color_2(2)*gray_block_1(index));
        channel_color_image_blue_1(index)=uint8(channel_color_2(3)*gray_block_1(index));



        %CD68
        index= gray_block_2>0;
        channel_color_image_red_2 =  uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_green_2 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_blue_2 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_red_2(index)=uint8(channel_color_3(1)*gray_block_2(index));
        channel_color_image_green_2(index)=uint8(channel_color_3(2)*gray_block_2(index));
        channel_color_image_blue_2(index)=uint8(channel_color_3(3)*gray_block_2(index));



        %PDL1
        index= gray_block_3>0;
        channel_color_image_red_3 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_green_3 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_blue_3 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_red_3(index)=uint8(channel_color_4(1)*gray_block_3(index));
        channel_color_image_green_3(index)=uint8(channel_color_4(2)*gray_block_3(index));
        channel_color_image_blue_3(index)=uint8(channel_color_4(3)*gray_block_3(index));



        %panCK
        index= gray_block_4>0;
        channel_color_image_red_4 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_green_4 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_blue_4 = uint8(no_annotation_region_color*ones(size_block));
        channel_color_image_red_4(index)=uint8(channel_color_5(1)*gray_block_4(index));
        channel_color_image_green_4(index)=uint8(channel_color_5(2)*gray_block_4(index));
        channel_color_image_blue_4(index)=uint8(channel_color_5(3)*gray_block_4(index));

        %RGB image

        merged_dapi_gray_red  =  dapi_color_image_red;
        merged_dapi_gray_blue  = dapi_color_image_blue;
        merged_dapi_gray_green  =dapi_color_image_green;

        for ch_index = 1:length(merged_channel_list)

            switch merged_channel_list(ch_index)
                case 2
                    merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_1;
                    merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_1;
                    merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_1;

                case 3
                    merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_2;
                    merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_2;
                    merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_2;

                case 4
                    merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_3;
                    merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_3;
                    merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_3;

                case 5
                    merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_4;
                    merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_4;
                    merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_4;
            end
        end




        merged_color_image_RGB = cat(3,  uint8(merged_dapi_gray_red), uint8(merged_dapi_gray_green), uint8(merged_dapi_gray_blue));


        figure(1555);
        subplot(3,2,1);
        imshow(imadjust(dapi_gray)); title('DAPI ');

        subplot(3,2,2);
        imshow(imadjust(gray_block_1)); title('Gray 2');

        subplot(3,2,3);
        imshow(imadjust(gray_block_2)); title('Gray 3');

        subplot(3,2,4);
        imshow(imadjust(gray_block_3));title('Gray 4');

        subplot(3,2,5);
        imshow(imadjust(gray_block_4)); title('Gray 5');

        subplot(3,2,6);
        imshow(merged_color_image_RGB); title('RGB DAPI and 2');

        close all;

        if(contains(file_name_list{idx},{'local_adaptive_0_5_moments','local_adaptive_0_2_moments', 'manual_gmm','top_hat_31_moments','top_hat_21_moments'}))
            output_tif_file_name =strcat(output_folder,slideID,'_',phen_name,'_block_',num2str(block_index,'%d'),'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'_RGB.tif');
            %             output_tif_file_name =strcat(output_folder,slideID,'_',phen_name,'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'_RGB.tif');
            imwrite(merged_color_image_RGB, output_tif_file_name);
            if(contains(file_name_list{idx}, 'manual_gmm'))
                output_plot_name= strcat(output_folder,slideID,'_',phen_name,'_block_',num2str(block_index,'%d'),'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_blended_all_',num2str(size_block(1),'%d'),'.jpg');
                %                 output_plot_name= strcat(output_folder,slideID,'_',phen_name,'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_blended_all_',num2str(size_block(1),'%d'),'.jpg');
                figure_blend_DAPI =figure(length(name_list)+1);
                imshowpair(merged_color_image_RGB,dapi_binary,'blend') ;
                title(strrep(strcat('All channels for',32,phen_name),'_',' '),'FontSize',6);
                print(figure_blend_DAPI, '-djpeg',output_plot_name, '-r400');
            end

        end


        boundoverlay = imoverlay(merged_color_image_RGB,poscellboundary,poscellmaskcolor);
        boundoverlay = imoverlay(boundoverlay,negcellboundary,negcellmaskcolor);
        % Adding Scale Bar

        %         switch size_block(1)
        %
        %             case 300
        %                 boundoverlay(280:282,15:55,:) = 255;
        %                 boundoverlay = insertText(boundoverlay,[35,290],'20um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',7);
        %             case 400
        %                 boundoverlay(380:382,15:55,:) = 255;
        %                 boundoverlay = insertText(boundoverlay,[35,390],'20um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',8);
        %
        %             otherwise %200
        %                 boundoverlay(180:182,15:55,:) = 255;
        %                 boundoverlay = insertText(boundoverlay,[35,190],'20um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',6);
        %         end

        if (size_block(1) >60)
            boundoverlay(((size_block(1)-20): (size_block(1)-18)),15:55,:) = 255;
            boundoverlay = insertText(boundoverlay,[35, (size_block(1)-10)],'20um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',6);
        end
        output_boundary_plot_name= strcat(output_folder,slideID,'_',phen_name,'_block_',num2str(block_index,'%d'),'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_blended_boundary_plot_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'.jpg');
        output_tif_binary_file_name =strcat(output_folder,slideID,'_',phen_name,'_block_',num2str(block_index,'%d'),'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_binary_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'.tif');
        output_tif_binary_boundary_file_name =strcat(output_folder,slideID,'_',phen_name,'_block_',num2str(block_index,'%d'),'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_binary_boundary_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'.tif');

        %         output_boundary_plot_name= strcat(output_folder,slideID,'_',phen_name,'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_blended_boundary_plot_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'.jpg');
        %         output_tif_binary_file_name =strcat(output_folder,slideID,'_',phen_name,'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_binary_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'.tif');
        %         output_tif_binary_boundary_file_name =strcat(output_folder,slideID,'_',phen_name,'_X_',num2str(j_x,'%d'),'_Y_',num2str(i_y,'%d'),'_binary_boundary_',file_name_list{idx},'_',num2str(size_block(1),'%d'),'.tif');

% %          imwrite(binary_block, output_tif_binary_file_name);
        imwrite(boundoverlay, output_tif_binary_boundary_file_name);


        figure3=figure(100+idx);
        imshow(boundoverlay) ;
        if (size_block(1) >60)
            title({string(threshold_type_print{idx});strrep(strcat('Overlay channels for',32,phen_name),'_',' ')},'FontSize',6);
        else
            title({string(threshold_type_print{idx});strrep(strcat('Overlay channels for',32,phen_name),'_',' ')},'FontSize',3);
        end
% %          print(figure3, '-djpeg',output_boundary_plot_name, '-r400');

        close all;

    end

    close all;

end

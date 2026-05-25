%Function to save thumbnail of  QPTIFF images for a given patient for QC
%Tophat 27 sigma 2 images are processed.%
% %INPUT
% output_path: output plot file
% path_to_qptiff_HE: HE QPTIFF path
% final_result_class_index_uint8: HE prediction map
% path_to_DAPI_PDL1: path to PDL1 DAPI Mask
% path_to_DAPI_PD1: path to PD1 DAPI Mask
% path_to_DAPI_Tact: path to Tact DAPI Mask
% slide_meta_data: Slide Meta Data

%OUTPUT
% Saved to output_path

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function plot_all_kit_thumbnail_for_QC(output_path,path_to_qptiff_HE, final_result_class_index_uint8,path_to_DAPI_PDL1,path_to_DAPI_PD1,path_to_DAPI_Tact,slide_meta_data)

    close all;
    tStart = tic;
    next_color = [1 1 1]; %white
    blank_color_map_appended= [];
    for idx =1:7
        blank_color_map_appended = [blank_color_map_appended;next_color];
    end

    set(gca, 'ColorOrder', blank_color_map_appended, 'NextPlot', 'replacechildren');

    MagnificationIndex =4;
    channel_index =1;
    kit_name = 'H&E';
    VPIO_HE = VectraPolarisIO(path_to_qptiff_HE) ;
    VPIO_HE.Filters.Markers = VPIO_HE.filter2marker(kit_name,VPIO_HE.Filters.Name) ;
    channel_index_list = 1:VPIO_HE.Filters.Nchannel;
    fprintf('HE QPTIFF Name  %s\n' , path_to_qptiff_HE);
    IDX = VPIO_HE.Indexes.Channels{channel_index}(MagnificationIndex);
    channel_names{channel_index} = VPIO_HE.Filters.Markers{channel_index};
    fprintf('\nReading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
    HE_image = VPIO_HE.read(IDX);
    
    HE_dim = size(HE_image,[1:2]);


%     index_resize_gray = final_result_class_index_uint8>0;
%     final_result_class_index_uint8(index_resize_gray) =  final_result_class_index_uint8(index_resize_gray)+128;

    index_resize = imresize(final_result_class_index_uint8,HE_dim);

    PDL1_image = imread(path_to_DAPI_PDL1);
    PD1_image = imread(path_to_DAPI_PD1);
    Tact_image = imread(path_to_DAPI_Tact);

    close all;
    
%     fig1 = figure(1);
%     imagesc(imadjust(final_result_class_index_uint8)); title('Original Index');
%     colorbar; colormap('jet');
%     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
% 
%     fig2 = figure(2);
%     imagesc(imadjust(index_resize)); title('Resized Index');
%     colorbar; colormap('jet');
%     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes


    fig = figure(3);
    subplot(2,3,1);

    imshow(HE_image); title(strcat(slide_meta_data.slideID,32,'HE '));
    subplot(2,3,2);
    imagesc(index_resize); title(strcat(slide_meta_data.slideID,32,'HE prediction map'));
    colorbar; colormap('jet');
    daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
    subplot(2,3,3);
    imshow(PDL1_image); title('PDL1 DAPI Mask');
    
    subplot(2,3,4);
    imshow(PD1_image); title('PD1 DAPI Mask');

    subplot(2,3,5);
    imshow(Tact_image); title('Tact DAPI Mask');
    
    subplot(2,3,6);
    set(gca, 'ColorOrder', blank_color_map_appended, 'NextPlot', 'replacechildren');
    plot(NaN,NaN); hold on;
    plot(NaN,NaN); hold on;
    plot(NaN,NaN); hold on;
    plot(NaN,NaN); hold on;
    plot(NaN,NaN); hold on;
    plot(NaN,NaN); hold on;
    axis off;
    clear legend_char;
    legend_char{1} = strcat('SlideID:',32,char(slide_meta_data.slideID));
    legend_char{2} = strcat('Pathology ID:',32,char(slide_meta_data.Pathology_ID) );
    legend_char{3} = strcat('Grading:',32,char(slide_meta_data.Grading ));
    legend_char{4} = strcat('Local Recurrence:',32,char(slide_meta_data.Local_Recurrence  ));
    legend_char{5} = strcat('Metastasis:',32,char(slide_meta_data.Metastasis ));

    legend_char{6} = strcat('Batch ID:',32,num2str(slide_meta_data.batch_id,'%d' ) );
    legend(legend_char,'FontSize',16,'NumColumns',1);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    
    print(fig, '-djpeg',output_path, '-r400');
    close all;   
    
    tEnd = toc(tStart);
    fprintf('QC Thumbnail Time taken : %s\n',convert_tic_to_time(tEnd));
end
%Function to defined the prediction DAPI mask and prediction nuclei
%measurements
%Tophat 27 sigma 2 images are processed.
% Ultivue and spatial features are computed.
%INPUT
%nuclei_Measurements:
%prediction_mask:
%OUTPUT
%prediction_DAPI_mask:
%prediction_nuclei_Measurements

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [parse_time,total_tissue_area_in_pixel,total_tissue_area_in_mm, prediction_nuclei_Measurements,chosen_threshold_value,chosen_method,chosen_area_mm] = define_prediction_DAPI_mask_with_measurements(DAPI_mask, WSI_nuclei_Measurements,prediction_mask_in,area_threshold_method)

% Old way but we need to do region props in all channels again.
%         erosion_structuring_element = strel('disk',1);
%         annotation_image_eroded = imerode(prediction_mask,erosion_structuring_element);
%
%         prediction_DAPI_mask = and(DAPI_mask,annotation_image_eroded);
%         pixel_count_DAPI_annotation = sum(prediction_DAPI_mask(:));


%     prediction_nuclei_Measurements=nuclei_Measurements;
%     prediction_DAPI_mask = DAPI_mask;

    tStart_parse =tic;
    
   [chosen_threshold_value,chosen_method,chosen_area_mm, prediction_mask] = clean_prediction_mask(prediction_mask_in,area_threshold_method);
        %     const_thres = 15*300*300 ;
        %     prediction_data = regionprops('table',prediction_mask_in,prediction_mask_in,'Area');    
        %     area_all  = [prediction_data.Area];    
        %     chosen_threshold_value =0;
        %     
        %     switch lower(area_threshold_method)
        %         case 'zero'
        %             chosen_threshold_value =0;
        %             chosen_method='zero';
        %         case 'adaptive'
        %             
        %             max_area = max(area_all(:));
        %             imhist_2_non_zero = imhist(area_all/max_area);
        %             rosin = max_area*compute_threshold_from_histogram(imhist_2_non_zero,'rosin')/255;
        %             sort_data= sort(area_all,'descend');
        %             index = ceil(0.1*length(area_all));
        %             top_10_percent = sort_data(index);
        %             
        %             chosen_threshold_value = const_thres;
        %             if(const_thres>max_area)
        %                 chosen_threshold_value = const_thres;
        %                 chosen_method='Const';
        %             else
        %                 if(rosin>max_area)
        %                     chosen_threshold_value = max(top_10_percent,const_thres);
        %                     if(chosen_threshold_value==const_thres)
        %                         chosen_method='Const';
        %                     else
        %                         chosen_method='Top_10_percent';
        %                     end
        %                 else
        %                     chosen_threshold_value = max(rosin,const_thres);
        %                     if(chosen_threshold_value==const_thres)
        %                         chosen_method='Const';
        %                     else
        %                         chosen_method='Rosin';
        %                     end
        %                 end
        %             end
        %             
        %     end
        %     
        %     chosen_threshold_value = ceil(chosen_threshold_value);
        %     
        %     area_chosen = area_all(area_all>chosen_threshold_value);
        %     chosen_area_mm  =  (sum(area_chosen(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.
        % 
        %     
        %     
        %     %First filter
        %     prediction_mask_filtered = bwareaopen(prediction_mask_in,chosen_threshold_value);
        % 
        %     %Second Erode
        %     erosion_structuring_element = strel('disk',1);
        %     prediction_mask = imerode(prediction_mask_filtered,erosion_structuring_element);


    %     prediction_mask_pixel_list = regionprops(prediction_mask,prediction_mask,'PixelIdxList');
    all_pos_index = find(prediction_mask);

    %     close all;
    %     fig=figure(1);
    %
    %     subplot (1,2,1);
    %     imshow(prediction_mask_in); title(strcat('Input prediction mask, area:',num2str(sum(prediction_mask_in(:)),'%d')));
    %
    %     subplot (1,2,2);
    %     imshow(prediction_mask); title(strcat('Cleaned prediction, area:',num2str(sum(prediction_mask(:)),'%d')));
    %
    %     close all;
    %

    %     [Ly,Lx]=size(DAPI_mask);
    %     prediction_DAPI_mask = false(size(DAPI_mask));



    %     nuclei_Measurements_centroid = regionprops(DAPI_mask,DAPI_mask,'Centroid');
    centroids = double(cat(1,WSI_nuclei_Measurements{1}.Centroid)); %

    %     nuclei_Measurements_centroid = nuclei_Measurements{1}.Centroid;

    centroid_count_size = length(centroids);
    centroid_count = centroid_count_size(1);
    %     centroids = double(cat(1,nuclei_Measurements_centroid.Centroid)); %



    i_y_vec = ceil(centroids(:,2));
    j_x_vec = ceil(centroids(:,1));

    centroid_ind_ceil = sub2ind(size(DAPI_mask),i_y_vec,j_x_vec);

    %
    %     i_y_vec = int64(centroids(:,2));
    %     j_x_vec = int64(centroids(:,1));
    %
    %
    %     centroid_ind_int64 = sub2ind(size(DAPI_mask),i_y_vec,j_x_vec);
    %
    %
    %
    %
    %     tStart_parse3 =tic;
    %     row_index = false(centroid_count,1);
    %     prediction_nuclei_counter = 1;
    %
    %
    %     for block_index = 1:centroid_count  %length(centroids)
    %
    %         i_y =int64(centroids(block_index,2));
    %         j_x = int64(centroids(block_index,1));
    %
    %         if(and(and(j_x<=Lx,j_x>=1 ),and(i_y<=Ly,i_y>=1 ))) %Centroid is within image
    %             if(prediction_mask(i_y,j_x)>0)
    %                 row_index(block_index)=true;
    %                 %                 prediction_nuclei_Measurements{1}.Centroid(prediction_nuclei_counter) = nuclei_Measurements{1}.Centroid(block_index);
    %                 %                 prediction_nuclei_Measurements{1}.MeanIntensity(prediction_nuclei_counter) =  nuclei_Measurements{1}.MeanIntensity(block_index);
    %                 %                 prediction_nuclei_Measurements{1}.Area(prediction_nuclei_counter) =  nuclei_Measurements{1}.Area(block_index);
    %                 %                 prediction_nuclei_Measurements{2}.MeanIntensity(prediction_nuclei_counter) =  nuclei_Measurements{2}.MeanIntensity(block_index);
    %                 %                 prediction_nuclei_Measurements{3}.MeanIntensity(prediction_nuclei_counter) =  nuclei_Measurements{3}.MeanIntensity(block_index);
    %                 %                 prediction_nuclei_Measurements{4}.MeanIntensity(prediction_nuclei_counter) =  nuclei_Measurements{4}.MeanIntensity(block_index);
    %                 %                 prediction_nuclei_Measurements{5}.MeanIntensity(prediction_nuclei_counter) =  nuclei_Measurements{5}.MeanIntensity(block_index);
    %                 prediction_nuclei_counter = prediction_nuclei_counter+1;
    %             end
    %         end
    %     end
    %
    %     prediction_nuclei_counter = prediction_nuclei_counter-1;
    %
    %     parse_time = toc(tStart_parse3);
    %     fprintf('\nPrediction parsing done in %s 2d for: row_index via original method \n',convert_tic_to_time(parse_time));
    %


    %     tStart_parse1 =tic;
    %     row_index2 = false(centroid_count,1);
    %     for ind = 1:centroid_count
    %         c = centroid_ind(ind);
    %         if(~row_index2(ind))
    %             t = ismember(c,all_pos_index);
    %             if(sum(t(:))>0)
    %                 row_index2(ind) =true;
    %                  break;
    %             end
    %         end
    %     end
    %     parse_time = toc(tStart_parse1);
    %     fprintf('\nPrediction parsing done in %s for loop: row_index2 loop via ismemeber in all pos index\n',convert_tic_to_time(parse_time));

    tStart_parse2 =tic;
    row_index_ceil = false(centroid_count,1);
    [row_index_ceil,loc] = ismember(centroid_ind_ceil,all_pos_index);
    parse_time2 = toc(tStart_parse2);
%     fprintf('\nPrediction parsing done in %s vector one func: row_index3 via ismemeber in all pos index ceil  \n',convert_tic_to_time(parse_time2));

    %
    %
    %     tStart_parse2 =tic;
    %     row_index_int64 = false(centroid_count,1);
    %     [row_index_int64,loc] = ismember(centroid_ind_int64,all_pos_index);
    %     parse_time = toc(tStart_parse2);
    %     fprintf('\nPrediction parsing done in %s vector one func: row_index3 via ismemeber in all pos index int64 \n',convert_tic_to_time(parse_time));
    %
    %     fprintf('Count:%d, Row count1:%d, Row count ceil:%d, Row count int64:%d\n',prediction_nuclei_counter,sum( row_index(:)),sum( row_index_ceil(:)),sum( row_index_int64(:))) ;
    %
    % %
    %
    %
    %     tStart_parse4 =tic;
    %     row_index4 = false(centroid_count,1);
    %     for ind = 1:centroid_count
    %         c = centroid_ind(ind);
    %         if(~row_index4(ind))
    %             for region_index = 1:length(prediction_mask_pixel_list)
    %                 temp_index =  prediction_mask_pixel_list(region_index).PixelIdxList;
    %                 t = ismember(c,temp_index);
    %                 if(sum(t(:))>0)
    %                     row_index4(ind) =true;
    %                     break;
    %                 end
    %             end
    %         end
    %     end
    %     parse_time = toc(tStart_parse4);
    %     fprintf('\nPrediction parsing done in %s 2d for loop: row_index4\n',convert_tic_to_time(parse_time));


    %     fprintf('\nCount:%d, Row count1:%d, Row count2:%d\n',prediction_nuclei_counter,sum( row_index(:)),sum( row_index_ceil(:))) ;
%     fprintf('\nCount:%d \n',sum( row_index_ceil(:))) ;



    %     t1 = isequal(row_index,row_index2)
    %     t2 = isequal(row_index,row_index3)
    %     t3= isequal(row_index,row_index4)



    %     tStart_regioprops =tic;
    %     nuclei_Measurements_pixel_list_ID_DAPI = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');
    %     parse_time = toc(tStart_regioprops);
    %     fprintf('\n Prediction regionprop  done in %s  \n',convert_tic_to_time(parse_time));
    %

    %Using table format of th regionprops in WSI_nuclei_measurements

    for channel_index = 1:5
        table_temp = WSI_nuclei_Measurements{channel_index};
        prediction_nuclei_Measurements{channel_index} = table_temp(row_index_ceil,:);
    end

    %     fprintf('Count:%d, Row count:%d\n',prediction_nuclei_counter,sum( row_index_ceil(:))) ;


    %     tStart_regioprops2 =tic;
    %     nuclei_Measurements_pixel_list_ID = nuclei_Measurements_pixel_list_ID_DAPI(row_index);
    %
    %     if(~isempty(nuclei_Measurements_pixel_list_ID))
    %         for pixel_iterator=1:length(nuclei_Measurements_pixel_list_ID)
    %             list_to_mark = nuclei_Measurements_pixel_list_ID(pixel_iterator).PixelIdxList;
    %             prediction_DAPI_mask(list_to_mark) = true;
    %         end
    %     else
    %         prediction_nuclei_Measurements =[];
    %     end
    %
    %     parse_time = toc(tStart_regioprops2);
    %     fprintf('\n Marking  regionprop parsing done in %s  FOR LOOP \n',convert_tic_to_time(parse_time));

    %     tStart_regioprops3 =tic;
    %     prediction_DAPI_mask = false(size(DAPI_mask));
    %     prediction_DAPI_mask(all_pos_index) = true;
    %     parse_time = toc(tStart_regioprops3);
    %     fprintf('\n Marking  regionprop parsing done in %s vector one go \n',convert_tic_to_time(parse_time));
    % %
    %     tStart_area =tic;
    %
    %      dilation_structuring_element = strel('disk',1);
    %     prediction_DAPI_mask_dilated = imdilate(prediction_DAPI_mask,dilation_structuring_element);
    %     total_tissue_area_in_pixel = sum(prediction_DAPI_mask_dilated(:));
    %     total_tissue_area_in_mm  =  (total_tissue_area_in_pixel * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.
    %     parse_time = toc(tStart_area);
    %     fprintf('\n Marking  area slow v parsing done in %s vector one go \n',convert_tic_to_time(parse_time));
    %

    %     tStart_area2 =tic;
    dilation_structuring_element = strel('disk',1);
    DAPI_mask_dilated = imdilate(DAPI_mask,dilation_structuring_element);
    DAPI_mask_dilated_masked = and(DAPI_mask_dilated,prediction_mask);
    total_tissue_area_in_pixel = sum(DAPI_mask_dilated_masked(:));
    total_tissue_area_in_mm  =  (total_tissue_area_in_pixel * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.

    %     parse_time = toc(tStart_area2);
    %     fprintf('\n Marking  area fast approx parsing done in %s vector one go \n',convert_tic_to_time(parse_time));
    %

    %
    % close all;
    %
    %     fig3=figure(2);
    %
    %     subplot (1,3,1);
    %     imshow(prediction_mask_in); title(strcat('Input prediction mask, area:',num2str(sum(prediction_mask_in(:)),'%d')));
    %
    %     subplot (1,3,2);
    %     imshow(prediction_mask); title(strcat('Cleaned prediction, area:',num2str(sum(prediction_mask(:)),'%d')));
    %
    %     subplot (1,3,3);
    %     imshow(prediction_DAPI_mask); title(strcat('Prediction DAPI mask,  area:',num2str(sum(prediction_DAPI_mask(:)),'%d')));
    %
    %     close all;

    parse_time = toc(tStart_parse);
    fprintf('\nPrediction parsing done in %s\n',convert_tic_to_time(parse_time));
end
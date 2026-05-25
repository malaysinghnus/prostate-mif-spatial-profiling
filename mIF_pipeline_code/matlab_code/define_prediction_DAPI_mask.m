%Function to defined the prediction DAPI mask
%INPUT
%nuclei_Measurements:
%prediction_mask:
%OUTPUT
%prediction_DAPI_mask:
%prediction_nuclei_Measurements

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function [t_all, prediction_nuclei_count, prediction_DAPI_mask ]= define_prediction_DAPI_mask(DAPI_mask,WSI_nuclei_Measurements,prediction_mask_file_name,area_threshold_method)

    prediction_DAPI_mask = false(size(DAPI_mask));
    prediction_nuclei_count =0;
    t_all=0;
    nf = java.text.DecimalFormat;
    if(isfile(prediction_mask_file_name))

        fprintf('\nPrediction mask :\n%s\nReading...\n',prediction_mask_file_name);

        tStart_load =tic;
        prediction_mask_in = logical(imread(prediction_mask_file_name));
        tEnd_load = toc(tStart_load);

        fprintf('Prediction mask loaded in %s, now parsing for prediction DAPI mask and measurements\n',convert_tic_to_time(tEnd_load));

        const_thres = 15*300*300 ;
        prediction_data = regionprops('table',prediction_mask_in,prediction_mask_in,'Area');
        area_all  = [prediction_data.Area];
        chosen_threshold_value =0;

        switch lower(area_threshold_method)
            case 'zero'
                chosen_threshold_value =0;
                chosen_method='zero';
            case 'adaptive'

                max_area = max(area_all(:));
                imhist_2_non_zero = imhist(area_all/max_area);
                rosin = max_area*compute_threshold_from_histogram(imhist_2_non_zero,'rosin')/255;
                sort_data= sort(area_all,'descend');
                index = ceil(0.1*length(area_all));
                top_10_percent = sort_data(index);

                chosen_threshold_value = const_thres;
                if(const_thres>max_area)
                    chosen_threshold_value = const_thres;
                    chosen_method='Const';
                else
                    if(rosin>max_area)
                        chosen_threshold_value = max(top_10_percent,const_thres);
                        if(chosen_threshold_value==const_thres)
                            chosen_method='Const';
                        else
                            chosen_method='Top_10_percent';
                        end
                    else
                        chosen_threshold_value = max(rosin,const_thres);
                        if(chosen_threshold_value==const_thres)
                            chosen_method='Const';
                        else
                            chosen_method='Rosin';
                        end
                    end
                end

        end

        chosen_threshold_value = ceil(chosen_threshold_value);

        area_chosen = area_all(area_all>chosen_threshold_value);
        chosen_area_mm  =  (sum(area_chosen(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.
        %First filter
        prediction_mask_filtered = bwareaopen(prediction_mask_in,chosen_threshold_value);
        %Second Erode
        erosion_structuring_element = strel('disk',1);
        prediction_mask = imerode(prediction_mask_filtered,erosion_structuring_element);

        all_pos_index = find(prediction_mask);
        %         all_neg_index = find(~prediction_mask);

        centroids = double(cat(1,WSI_nuclei_Measurements{1}.Centroid));
        centroid_count_size = length(centroids);
        centroid_count = centroid_count_size(1);

        i_y_vec = ceil(centroids(:,2));
        j_x_vec = ceil(centroids(:,1));

        centroid_ind_ceil = sub2ind(size(DAPI_mask),i_y_vec,j_x_vec);


        %         tStart_parse2 =tic;
        row_index_ceil = false(centroid_count,1);
        [row_index_ceil,loc] = ismember(centroid_ind_ceil,all_pos_index);
        prediction_nuclei_count =sum(row_index_ceil(:));
        %         parse_time2 = toc(tStart_parse2);
        %         fprintf('\n row_index_ceil defined done in %s  \n',convert_tic_to_time(parse_time2));

        %         tStart_regioprops =tic;
        nuclei_Measurements_pixel_list_ID_DAPI = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');
        %         parse_time = toc(tStart_regioprops);
        %         fprintf('\n Prediction regionprop  done in %s  \n',convert_tic_to_time(parse_time));

        %         tStart_regioprops2 =tic;
        nuclei_Measurements_pixel_list_ID = nuclei_Measurements_pixel_list_ID_DAPI(row_index_ceil);

        if(~isempty(nuclei_Measurements_pixel_list_ID))
            for pixel_iterator=1:length(nuclei_Measurements_pixel_list_ID)
                list_to_mark = nuclei_Measurements_pixel_list_ID(pixel_iterator).PixelIdxList;
                prediction_DAPI_mask(list_to_mark) = true;
            end
        end

        %         parse_time = toc(tStart_regioprops2);
        %         fprintf('\n Marking  regionprop parsing done in %s  FOR LOOP \n',convert_tic_to_time(parse_time));
        %
        %         % This One Go way is incorrect
        %         tStart_regioprops3 =tic;
        %         prediction_DAPI_mask2 = DAPI_mask;
        %         prediction_DAPI_mask2(all_neg_index) = false;
        %         parse_time = toc(tStart_regioprops3);
        %         fprintf('\n Marking  regionprop parsing done in %s vector one go \n',convert_tic_to_time(parse_time));
        %
        %         prediction_DAPI_mask_diff =and(prediction_DAPI_mask,~prediction_DAPI_mask2);
        %         close all;
        %
        %
        %         DAPI_mask_data = regionprops('table',DAPI_mask,DAPI_mask,'Area');
        %         prediction_DAPI_mask_data = regionprops('table',prediction_DAPI_mask,prediction_DAPI_mask,'Area');
        %         prediction_DAPI_mask2_data = regionprops('table',prediction_DAPI_mask2,prediction_DAPI_mask2,'Area');
        %         nuclei_count = height(DAPI_mask_data);
        %         prediction_nuclei_count = height(prediction_DAPI_mask_data);
        %         prediction_nuclei_count2 = height(prediction_DAPI_mask2_data);
        %
        %         fig=figure(1);
        %
        %         subplot (2,3,1);
        %         imshow(prediction_mask_in); title(strcat('Input prediction mask, area:',num2str(sum(prediction_mask_in(:)),'%d')));
        %
        %         subplot (2,3,2);
        %         imshow(prediction_mask); title(strcat('Cleaned prediction, area:',num2str(sum(prediction_mask(:)),'%d')));
        %
        %         subplot (2,3,3);
        %         imshow(DAPI_mask); title({strcat('DAPI mask',32,num2str(sum(DAPI_mask(:)),'%d'));strcat('Nuclei count:',32,num2str(nuclei_count,'%d'),32,'WSI Nuclei count:',32,num2str(centroid_count,'%d'))});
        %
        %         subplot (2,3,4);
        %         imshow(prediction_DAPI_mask); title(strcat('prediction DAPI mask For loop',32,num2str(sum(prediction_DAPI_mask(:)),'%d'),32,'Nuclei count:',32,num2str(prediction_nuclei_count,'%d')));
        %
        %         subplot (2,3,5);
        %         imshow(prediction_DAPI_mask2); title(strcat('prediction DAPI mask One go',32,num2str(sum(prediction_DAPI_mask2(:)),'%d'),32,'Nuclei count:',32,num2str(prediction_nuclei_count2,'%d')));
        %
        %         subplot (2,3,6);
        %         imshow(prediction_DAPI_mask_diff); title(strcat('prediction DAPI mask For loop and One go diff',32,num2str(sum(prediction_DAPI_mask_diff(:)),'%d')));
        %
        %         close all;

        fprintf('Regions  thresholded using %s method at %d (pixels) for region area of %1.2f mm^2, #Nuclei: %s. \n\n',chosen_method,chosen_threshold_value,chosen_area_mm,char(nf.format(prediction_nuclei_count)));
        t_all = toc(tStart_load);
        fprintf('\nPrediction DAPI mask defined in:%s\n',convert_tic_to_time(t_all));
    else
        fprintf('Prediction mask empty:\n%s\nSkipping...\n',prediction_mask_file_name);

    end
end

function [chosen_threshold_value,chosen_method,chosen_area_mm, prediction_mask] = clean_prediction_mask(prediction_mask_in,area_threshold_method)
% prediction_mask = clean_prediction_mask(prediction_mask_in,area_threshold_method)
    %Duplicate code!!!
    %From define_prediction_DAPI_mask_with_measurements()
    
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


%     close all;
%     hf1=figure(1);
%     
%     subplot(1,2,1);
%     imshow(prediction_mask_in) ;
%     title('Original Prediction mask');
%     
%     subplot(1,2,2);
%     
%     imshow(prediction_mask) ;
%     title('Cleaned Prediction mask');
%     %         Enlarge figure to full screen.
%     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
% 
%     close all;

end

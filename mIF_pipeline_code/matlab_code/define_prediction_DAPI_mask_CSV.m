%Function to defined the prediction DAPI mask
%INPUT
%nuclei_Measurements:
%prediction_mask:
%OUTPUT
%prediction_DAPI_mask:
%prediction_nuclei_Measurements

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function [t_all,prediction_nuclei_count, prediction_DAPI_index,prediction_area_mm ] = define_prediction_DAPI_mask_CSV(DAPI_mask,prediction_mask_file_name,area_threshold_method,measurement_mat_file_name,centroid_y_vec,centroid_x_vec,centroid_count)

    prediction_DAPI_mask = false(size(DAPI_mask));
    prediction_nuclei_count =0;
    prediction_area_mm =0;
    
    
    
    t_all=0;
    nf = java.text.DecimalFormat;

    tStart_load =tic;
    
%     centroids = double(cat(1,WSI_nuclei_Measurements{1}.Centroid));
%     centroid_count_size = length(centroids);
%     centroid_count = centroid_count_size(1);
%     
%     
    
    prediction_DAPI_index = false(centroid_count,1);
    
    
    if(isfile(measurement_mat_file_name))
        fprintf('Loading prediction Nuclei Measurements from:\n%s\n',measurement_mat_file_name);
        load(measurement_mat_file_name, 'prediction_nuclei_Measurements','total_tissue_area_in_mm');
        prediction_area_mm=      total_tissue_area_in_mm;
    end
    
      
        
        
    if(isfile(prediction_mask_file_name))

        fprintf('\nPrediction mask :\n%s\nReading...\n',prediction_mask_file_name);
        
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
% 
%         centroids = double(cat(1,WSI_nuclei_Measurements{1}.Centroid));
%         centroid_count_size = length(centroids);
%         centroid_count = centroid_count_size(1);
% 
%         centroid_y_vec = ceil(centroids(:,2));
%         centroid_x_vec = ceil(centroids(:,1));

        centroid_ind_ceil = sub2ind(size(DAPI_mask),centroid_y_vec,centroid_x_vec);
%         prediction_DAPI_index = false(centroid_count,1);
        [prediction_DAPI_index,loc] = ismember(centroid_ind_ceil,all_pos_index);
        prediction_nuclei_count =sum(prediction_DAPI_index(:));
   
        fprintf('Regions  thresholded using %s method at %d (pixels) for region area of %1.2f mm^2, #Nuclei: %s. \n\n',chosen_method,chosen_threshold_value,chosen_area_mm,char(nf.format(prediction_nuclei_count)));
        t_all = toc(tStart_load);
        fprintf('\nPrediction DAPI mask defined in:%s\n',convert_tic_to_time(t_all));
    else
        fprintf('Prediction mask empty:\n%s\nSkipping...\n',prediction_mask_file_name);

    end
end

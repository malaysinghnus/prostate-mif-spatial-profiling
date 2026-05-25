% function [pos_x, pos_y,w,h,color] = define_center_bounding_box(prediction_mask,Lx,Ly,prediction_name,measurement_mat_file_name)
function [pos_x, pos_y,w,h,color] = define_center_bounding_box(Lx,Ly,prediction_name,measurement_mat_file_name)

    tStart_load = tic;
    fprintf('Loading prediction Nuclei Measurements from:\n%s\n',measurement_mat_file_name);
    load(measurement_mat_file_name, 'prediction_nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','total_tissue_area_in_pixel','total_tissue_area_in_mm',...
        'chosen_threshold_value','chosen_method','chosen_area_mm');
    tEnd_load= toc(tStart_load);
    %                         parse_time =0; %already done.
    %

    pos_x = int64(0.5*Lx-1000);
    pos_y = int64(0.5*Ly-1000);
    w = 3000;
    h = 3000;

    switch lower(prediction_name)
        case {"he_g3"}
            color = hsv2rgb([0.3 1 1]);
        case {"he_g4"}
            color = hsv2rgb([0.15 1 1]);
        case {"he_g5"}
            color = hsv2rgb([1 1 1]);
        case {"he_normal"}
            color = hsv2rgb([0.7 1 1]);
        case {"he_stroma"}
            color = hsv2rgb([0.5 1 1]);
        case {"he_unkown"}
            color =  [0.7, 0.7, 0.7];
        otherwise
            color =[1,1,1];
    end
    %
    %
    %         prediction_data = regionprops('table',prediction_mask,prediction_mask,'Area','Centroid');
    %          Area_vec  = [prediction_data.Area];
    %
    %     centroids = double(cat(1,prediction_data{1}.Centroid)); %
    %
    %     [max_area,block_index] = max(Area_vec);
    %
    %
    %     Pos_x and %pos_y is lower left corner of rectangle
    %     pos_y =int64(centroids(block_index,2))-h/2;
    %     pos_x = int64(centroids(block_index,1))-w/2;

    list_temp1 = [prediction_nuclei_Measurements{1}.MeanIntensity];
    list_temp2 = [prediction_nuclei_Measurements{2}.MeanIntensity];
    list_temp3 = [prediction_nuclei_Measurements{3}.MeanIntensity];
    list_temp4 = [prediction_nuclei_Measurements{4}.MeanIntensity];
    list_temp5 = [prediction_nuclei_Measurements{5}.MeanIntensity];
    Intensity_vec = list_temp1+ list_temp2+list_temp3+list_temp4+list_temp5;

    table_header_names=["block_index","mean_of_mean"];

    block_index_v = 1:length(Intensity_vec);
    block_index_v = block_index_v';
    %        mean_of_mean =Intensity_vec;

    consolidated_statistics_table = table(block_index_v,Intensity_vec, 'VariableNames', table_header_names);
    consolidated_statistics_table =sortrows(consolidated_statistics_table,"mean_of_mean",'descend');

    if(height(consolidated_statistics_table)>10)
        block_index = consolidated_statistics_table.block_index(10);
    else
        block_index = consolidated_statistics_table.block_index(1);
    end


    centroids = double(cat(1,prediction_nuclei_Measurements{1}.Centroid)); %
    %      [max_intensity,block_index] = max(Intensity_vec);

    %     [max_area,block_index] = max(Area_vec);
    %
    %
    %     Pos_x and %pos_y is lower left corner of rectangle
    pos_y =int64(centroids(block_index,2))-h/2;
    pos_x = int64(centroids(block_index,1))-w/2;
    %     close all;
          
end

% Function to parse feature for feature consolidation 
% Converts all the mat data in CSV row format for statistical analysis  for individual patient
% INPUT
% nuclei_information: Nuclei informatin for this QPTIFF file
% qupath_feature_enhanced: Qupath feature
% qptiff_name: Name of QPTIFF
% kit_name: Name of Kit
% slideID: slide ID
% OUTPUT
% row_data: parsed Row data with density and spatial information based
% features

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function    row_data = parse_feature(nuclei_information,qupath_feature_enhanced,qptiff_name,kit_name,slideID)
    
    %Define mean, median, PDF based metric
    row_data{1} = slideID;
    row_data{2} = qptiff_name;
    row_data{3}= kit_name;
    row_data{4}= nuclei_information.nuclei_count;
    row_data{5}= nuclei_information.total_tissue_area_in_pixel;
    row_data{6}= nuclei_information.total_tissue_area_in_mm;
    counter =7;
    for channel_index= nuclei_information.channel_index_list
        row_data{counter} = nuclei_information.mean_vector_mean{channel_index} ;
        row_data{counter+1} = nuclei_information.mean_vector_std{channel_index} ;
        row_data{counter+2} = nuclei_information.mean_vector_std_err{channel_index} ;
        row_data{counter+3} = nuclei_information.mean_vector_min{channel_index};
        row_data{counter+4} = nuclei_information.mean_vector_max{channel_index};
        row_data{counter+5} = nuclei_information.mean_vector_median{channel_index};
        row_data{counter+6} = nuclei_information.mean_vector_mode{channel_index};
        counter =counter+7;

    end

    for j= 1:length(qupath_feature_enhanced)
        row_data{counter}= qupath_feature_enhanced(j);
        counter = counter+1;
    end


    %Mean metric
    for channel_index= nuclei_information.channel_index_list
        for phenotype_iterator= 1:length(nuclei_information.phenotype_name)
            if(qupath_feature_enhanced(phenotype_iterator)>0)
                row_data{counter}= nuclei_information.phenotype{phenotype_iterator}.mean_vector_mean{channel_index};
            else
                row_data{counter}= NaN;
            end
            counter = counter+1;
        end
    end

    %Median metric
    for channel_index= nuclei_information.channel_index_list
        for phenotype_iterator= 1:length(nuclei_information.phenotype_name)
            if(qupath_feature_enhanced(phenotype_iterator)>0)
                row_data{counter}= nuclei_information.phenotype{phenotype_iterator}.mean_vector_median{channel_index};
            else
                row_data{counter}= NaN;
            end
            counter = counter+1;
        end
    end

    %Mode metric
    for channel_index= nuclei_information.channel_index_list
        for phenotype_iterator= 1:length(nuclei_information.phenotype_name)
            if(qupath_feature_enhanced(phenotype_iterator)>0)
                row_data{counter}= nuclei_information.phenotype{phenotype_iterator}.mean_vector_mode{channel_index};
            else
                row_data{counter}= NaN;
            end
            counter = counter+1;
        end
    end


    %Spatial features
    phenotype_pair_type_stored_list = [];
    for spatial_phenotype_pair_index =1:nuclei_information.spatial_phenotype_pair_index_count
        phenotype_spatial_pair_distance_metric_temp = nuclei_information.phenotype_spatial_pair_distance_metric{spatial_phenotype_pair_index};
        phenotype_1_name= phenotype_spatial_pair_distance_metric_temp.phenotype_1_name;
        phenotype_2_name=phenotype_spatial_pair_distance_metric_temp.phenotype_2_name;
        phenotype_pair_type_stored = string(strcat(phenotype_2_name, '_from_',phenotype_1_name));
        phenotype_pair_type_stored_list=[phenotype_pair_type_stored_list;phenotype_pair_type_stored];
    end

    num_val = counter -1 + (18* factorial(nuclei_information.spatial_phenotype_count)/factorial(nuclei_information.spatial_phenotype_count-2));
    NaN_count=0;
    %Initialize NaN into row_data
    for counter_i = counter:num_val
        row_data{counter_i}= NaN;
    end



    if(nuclei_information.spatial_phenotype_pair_index_count>0)
        radius_pixel  = nuclei_information.phenotype_spatial_pair_distance_metric{1}.radius;
        radius_micron = radius_pixel*(497.25/1e3); %Pixel to Micron at 20x
        radius_mm = radius_pixel*(497.25/1e6); %Pixel to mm at 20x

        local_area_in_mm  =  (3.14*radius_mm*radius_mm);
        local_area_in_pixel  =  (3.14*radius_pixel*radius_pixel);
        local_area_in_micron  =  (3.14*radius_micron*radius_micron);

        for spatial_phenotype_index_i =1:nuclei_information.spatial_phenotype_count
            phenotype_i_name = nuclei_information.phenotype_name{nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i)};
            phenotype_i_centroid_count = qupath_feature_enhanced(nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_i));
            if(phenotype_i_centroid_count>0)
                for spatial_phenotype_index_j =1:nuclei_information.spatial_phenotype_count
                    if(spatial_phenotype_index_j~=spatial_phenotype_index_i)
                        phenotype_j_centroid_count = qupath_feature_enhanced(nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_j));
                        phenotype_j_name = nuclei_information.phenotype_name{nuclei_information.spatial_phenotype_index_list(spatial_phenotype_index_j)};
                        if(phenotype_j_centroid_count>0)
                            phenotype_pair_type = strcat(phenotype_j_name, '_from_',phenotype_i_name);
                            spatial_pair_index = find(phenotype_pair_type_stored_list == phenotype_pair_type);
                            if(~isempty(spatial_pair_index))
                                %compute value and store into the
                                %row_counter
                                phenotype_spatial_pair_distance_metric_temp = nuclei_information.phenotype_spatial_pair_distance_metric{spatial_pair_index};
                                min_distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_min)*(497.25/1e3); %Pixel to Micron at 20x
                                mean_distance_data = (phenotype_spatial_pair_distance_metric_temp.pair_distance_mean)*(497.25/1e3); %Pixel to Micron at 20x
                                median_distance_data= phenotype_spatial_pair_distance_metric_temp.pair_distance_median *(497.25/1e3); %Pixel to Micron at 20x
                                mode_distance_data= phenotype_spatial_pair_distance_metric_temp.pair_distance_mode*(497.25/1e3); %Pixel to Micron at 20x
                                neighbour_count_distance_data = phenotype_spatial_pair_distance_metric_temp.pair_distance_size;
                                neighbour_density_distance_data = neighbour_count_distance_data/local_area_in_mm; 

                                if(~isempty(min_distance_data))

                                    row_data{counter}= mean(min_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mean(mean_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mean(median_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mean(mode_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mean(neighbour_count_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mean(neighbour_density_distance_data);
                                    counter = counter+1;
                                    
                                    row_data{counter}= median(min_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= median(mean_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= median(median_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= median(mode_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= median(neighbour_count_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= median(neighbour_density_distance_data);
                                    counter = counter+1;
                                    
                                    row_data{counter}= mode(min_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mode(mean_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mode(median_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mode(mode_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mode(neighbour_count_distance_data);
                                    counter = counter+1;
                                    row_data{counter}= mode(neighbour_density_distance_data);
                                    counter = counter+1;
                                else
                                    counter = counter+18;
                                    NaN_count = NaN_count+18;
                                end
                            else
                                counter = counter+18;
                                NaN_count = NaN_count+18;
                            end
                        else
                            counter = counter+ 18;
                        NaN_count = NaN_count+18;
                        end
                    end
                end
            else
                counter = counter + (nuclei_information.spatial_phenotype_count-1)*18;
                NaN_count = NaN_count+(nuclei_information.spatial_phenotype_count-1)*18;
            end
        end
        %Saved all the spatial information
        fprintf('Saved the row_data pointer at %d, total %d. NaN count %d\n\n',counter,num_val, NaN_count);
        close all;
    end
end


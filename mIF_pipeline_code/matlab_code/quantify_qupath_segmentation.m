%Function to quantify qupath segmentation
%INPUT:
% DAPI_mask: DAPI mask indication all segmented nuclei.
% nuclei_Measurements: Nuclei measurements using regionprops
% kit_name: Name of kit
% slideID: Slide ID
% channel_index_list: Index of channels to quantify
% channel_names: Name of channels 
% path_to_qptiff: Path to input QPTIFF
%OUTPUT
%nuclei_information: all information is collated into this struct variable.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function nuclei_information= quantify_qupath_segmentation(DAPI_mask,nuclei_Measurements, kit_name, slideID,channel_index_list,channel_names,path_to_qptiff)
        
    nuclei_information.channel_names =channel_names;
    nuclei_information.kit_name =kit_name;
    nuclei_information.path_to_qptiff = path_to_qptiff;
    nuclei_information.channel_index_list = channel_index_list;
    nuclei_information.slideID = slideID;

    dilation_structuring_element = strel('disk',1);

    DAPI_mask_dilated = imdilate(DAPI_mask,dilation_structuring_element);
    nuclei_information.total_tissue_area_in_pixel = sum(DAPI_mask_dilated(:));
    nuclei_information.total_tissue_area_in_mm  =  (nuclei_information.total_tissue_area_in_pixel * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.

    for channel_index= channel_index_list
        mean_data_vector = [nuclei_Measurements{channel_index}.MeanIntensity];
        nuclei_information.nuclei_count = length(mean_data_vector);

        nuclei_information.mean_vector_mean{channel_index} = mean(mean_data_vector);
        nuclei_information.mean_vector_std{channel_index} =  std(mean_data_vector);
        nuclei_information.mean_vector_std_err{channel_index} = nuclei_information.mean_vector_std{channel_index}/sqrt(nuclei_information.nuclei_count);

    end
end

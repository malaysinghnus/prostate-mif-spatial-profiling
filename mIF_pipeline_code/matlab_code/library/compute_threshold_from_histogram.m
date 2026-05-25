%Function to compute threshold for image from histogram
%INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in [0,1].
% threshold_type: thresholding method
%OUTPUT
% threshold:Pixel intensity in range [0,255]. Default value is using Otsu.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function threshold = compute_threshold_from_histogram(histogram_data,threshold_type)

    if(contains(lower(threshold_type),'otsu'))

        [threshold,em] =  otsuthresh(histogram_data);
        threshold = 255*threshold;


    else
        switch lower(threshold_type)
            case 'moments'
                threshold = compute_moments_threshold_from_histogram(histogram_data);

            case 'max_entropy'
                threshold = compute_max_entropy_threshold_from_histogram(histogram_data);

            case 'mean'
                threshold = compute_mean_threshold_from_histogram(histogram_data);

            case 'min_error'
                threshold = compute_min_error_threshold_from_histogram(histogram_data);

            case 'huang'
                threshold = compute_Huang_threshold_from_histogram(histogram_data);

            case 'min'
                threshold = compute_min_threshold_from_histogram(histogram_data);
                
            case 'rosin'
                threshold = compute_rosin_threshold_from_histogram(histogram_data);

%                 
%             case 'intermode'
%                 threshold = compute_Intermode_threshold_from_histogram(histogram_data);
% 
%             case 'isodata'
%                 threshold = compute_IsoData_threshold_from_histogram(histogram_data);
% 
%             case 'li'
%                 threshold = compute_Li_threshold_from_histogram(histogram_data);
% 
%             case 'percentile'
%                 threshold = compute_percentile_threshold_from_histogram(histogram_data);
% 
%             case 'renyi'
%                 threshold = compute_Renyi_threshold_from_histogram(histogram_data);
% 
%             case 'shanbag'
%                 threshold = compute_Shanbag_threshold_from_histogram(histogram_data);
% 
%             case 'triangle'
%                 threshold = compute_Triangle_threshold_from_histogram(histogram_data);
% 
%             case 'yen'
%                 threshold = compute_Yen_threshold_from_histogram(histogram_data);


            otherwise
                [threshold,em] =  otsuthresh(histogram_data);
                threshold = 255*threshold;

        end


    end

end

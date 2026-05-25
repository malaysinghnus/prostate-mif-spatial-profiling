%Function to compute Rosin Threshold for image from histogram data
%INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in [0,1].
%OUTPUT
% threshold:Pixel intensity in range [0,255]. 


%
% Implementation of Rosin Thresholding.
% Compute the Rosin threshold for an image
% Takes histogram of an image filtered by any edge detector as as input
% and return the index which corresponds to the threshold in histogram
%
% REF: "Unimodal thresholding" by Paul L. Rosin (2001)
% via https://www.mathworks.com/matlabcentral/fileexchange/45443-rosin-thresholding
%
function threshold = compute_rosin_threshold_from_histogram(histogram_data)

    % find best threshold

    [peak_max, pos_peak] = max(histogram_data);
    p_max_peak = [pos_peak, peak_max];

    % find last non-empty bin
    index_nonZero = find(histogram_data>0);
    last_nonZeroBin = index_nonZero(end);
    p_nonzeroBin = [last_nonZeroBin, histogram_data(last_nonZeroBin)];
    threshold = -1;
    max_dist = -1;
    for x_i = pos_peak:last_nonZeroBin
        y_i = histogram_data(x_i);
        a = p_max_peak - p_nonzeroBin;
        b = [x_i,y_i] - p_nonzeroBin;
        cross_ab = a(1)*b(2)-b(1)*a(2);
        d = norm(cross_ab)/norm(a);
        
        if(d>max_dist)
            threshold = x_i;
            max_dist = d;
        end
    end    
    %MATLAB index goes from 1 to 256 for 256 length histogram. We need to update the value such that the threshold is within [0 255]
    threshold = threshold-1;     
end
% Function to compute Mean threshold
% INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in [0,1].
% OUTPUT
% threshold:Pixel intensity in range [0,255].
% Implements
%  C. A. Glasbey, "An analysis of histogram-based thresholding algorithms,"
%  CVGIP: Graphical Models and Image Processing, vol. 55, pp. 532-537, 1993.
% Adapted to MATLAB from ImageJ code on
% https:%imagej.nih.gov/ij/developer/source/ij/process/AutoThresholder.java.html
%
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function threshold = compute_mean_threshold_from_histogram(histogram_data)
    % // The threshold is the mean of the greyscale data
    threshold = -1;
    tot=sum(histogram_data(:));
    
% mean_x  = mean(histogram_data);
    
    x=0;
    for i=1:length(histogram_data)
        x = x +  (i-1)*histogram_data(i);
    end
    threshold =floor(x/tot)-1;
    
% %     clear mean_x;

end


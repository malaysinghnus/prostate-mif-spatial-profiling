%Function to compute Moments-preserving Threshold
%INPUT
%img: Input grayscale image. 
%OUTPUT
%threshold:Pixel intensity in range [0,255]. 
% Uses compute_moments_threshold_from_histogram()

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function threshold = compute_moments_threshold(img)

   histogram_data =imhist(img);
   threshold = compute_moments_threshold_from_histogram(histogram_data);
    
end
% Function to compute Min threshold
% INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in (0,1).
% OUTPUT
% threshold:Pixel intensity in range (0,255).
% Implements
% Annals of the New York Academy of Sciences, vol. 128, pp. 1035-1053, 1966.
% ported to ImageJ plugin by G.Landini from Antti Niemisto's Matlab code (GPL)
% Original Matlab code Copyright (C) 2004 Antti Niemisto
% See http:www.cs.tut.fi/~ant/histthresh/ for an excellent slide presentation
% and the original Matlab code.
%
% Assumes a bimodal histogram. The histogram needs is smoothed (using a
% running average of size 3, iteratively) until there are only two local maxima.
% Threshold t is such that yt-1 > yt <= yt+1.
% Images with histograms having extremely unequal peaks or a broad and
% flat valleys are unsuitable for this method.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
%
function threshold = compute_min_threshold_from_histogram(histogram_data)
    iter =0;
    threshold = -1;
    iHisto = histogram_data;
    tHisto = zeros(length(histogram_data),1) ;

    while (~bimodalTest(iHisto) )
        %              //smooth with a 3 point running mean filter
        for i=2:length(histogram_data)-1
            tHisto(i)= (iHisto(i-1) + iHisto(i) +iHisto(i+1))/3;
        end
        tHisto(1) = (iHisto(1)+iHisto(2))/3; %//0 outside
        tHisto(length(histogram_data)) = (iHisto(length(histogram_data)-1)+iHisto(length(histogram_data)))/3; %//0 outside
        iHisto = tHisto ;

        iter = iter+1;
        if (iter>10000)
            threshold = -1;
            fprintf("Minimum: threshold not found after 10000 iterations.");
            return;
        end
    end
    %         // The threshold is the minimum between the two peaks.
    for i=2:length(histogram_data)-1
        if (iHisto(i-1) > iHisto(i) && iHisto(i+1) >= iHisto(i))
            threshold = i-1;
            break;
        end
    end

end
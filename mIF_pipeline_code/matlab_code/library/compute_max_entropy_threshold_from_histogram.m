% Function to compute Kapur-Sahoo-Wong (Maximum Entropy) threshold
% INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in [0,1].
% OUTPUT
% threshold:Pixel intensity in range [0,255].
%
% Implements Kapur-Sahoo-Wong (Maximum Entropy) thresholding method
% Kapur J.N., Sahoo P.K., and Wong A.K.C. (1985) "A New Method for
% Gray-Level Picture Thresholding Using the Entropy of the Histogram"
% Graphical Models and Image Processing, 29(3): 273-285
% M. Emre Celebi
% 06.15.2007
% Ported to ImageJ plugin by G.Landini from E Celebi's fourier_0.8 routines
% Adapted to MATLAB from ImageJ code on
% https://imagej.nih.gov/ij/developer/source/ij/process/AutoThresholder.java.html
% %
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function threshold = compute_max_entropy_threshold_from_histogram(histogram_data)

    threshold=-1;
    P1 = zeros(length(histogram_data),1);
    P2 = zeros(length(histogram_data),1);

    histo = histogram_data/sum(histogram_data(:));
    P1(1)=histo(1);
    P2(1)=1.0-P1(1);
    for ih = 2:length(histo)
        P1(ih)= P1(ih-1) + histo(ih);
        P2(ih)= 1.0 - P1(ih);
    end

    %         /* Determine the first non-zero bin */
    first_bin=1;
    for ih = 1:length(histo) %(ih = 0; ih < 256; ih++ ) {
        if ( ~(abs(P1(ih))<2.220446049250313E-16))
            first_bin = ih;
            break;
        end
    end

    %         /* Determine the last non-zero bin */
    last_bin=256;
    for ih=256:-1:first_bin %(ih = 255; ih >= first_bin; ih-- ) {
        if ( ~(abs(P2(ih))<2.220446049250313E-16))
            last_bin = ih;
            break;
        end
    end

    %         // Calculate the total entropy each gray-level
    %         // and find the threshold that maximizes it
    max_ent =  realmin('double');

    for it = first_bin:last_bin
        %             /* Entropy of the background pixels */
        ent_back = 0.0;
        for  ih = 1: it
            if ( histogram_data(ih) ~=0 )
                ent_back = ent_back-  ( histo(ih) / P1(it) ) * log ( histo(ih) / P1(it) );
            end
        end

        %             /* Entropy of the object pixels */
        ent_obj = 0.0;
        for  ih = it+1:length(histo)
            if (histogram_data(ih)~=0)
                ent_obj = ent_obj - ( histo(ih) / P2(it) ) *log ( histo(ih) / P2(it) );
            end
        end

        tot_ent = ent_back + ent_obj;
        if ( max_ent < tot_ent )
            max_ent = tot_ent;
            threshold = it-1;
        end
    end
end

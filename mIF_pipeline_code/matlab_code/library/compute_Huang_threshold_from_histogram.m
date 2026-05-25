% Function to compute Huang threshold
% INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in (0,1).
% OUTPUT
% threshold:Pixel intensity in range (0,255).
% Implements
% // Implements Huang's fuzzy thresholding method
%         Uses Shannon's entropy function (one can also use Yager's entropy function)
%         Huang L.-K. and Wang M.-J.J. (1995) "Image Thresholding by Minimizing
%         the Measures of Fuzziness" Pattern Recognition, 28(1): 41-51
%         M. Emre Celebi  06.15.2007
%         Ported to ImageJ plugin by G. Landini from E Celebi's fourier_0.8 routines
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
%
function threshold = compute_Huang_threshold_from_histogram(histogram_data)

    threshold=-1;

    %         /* Determine the first non-zero bin */
    first_bin=1;
    for ih = 1:length(histogram_data)
        if ( histogram_data(ih) ~= 0 )
            first_bin = ih;
            break;
        end
    end

    %         /* Determine the last non-zero bin */
    last_bin=length(histogram_data);
    for ih = length(histogram_data):-1:first_bin
        if ( histogram_data(ih) ~= 0 ) 
            last_bin = ih;
            break;
        end
    end

    term = 1.0 /  ( last_bin - first_bin );
    mu_0 = zeros(length(histogram_data),1);
    sum_pix =  0;
    num_pix =0;
    for ih = first_bin:length(histogram_data)
        sum_pix = sum_pix + (ih-1) * histogram_data(ih);
        num_pix  = num_pix + histogram_data(ih);
        %             /* NUM_PIX cannot be zero ! */
        mu_0(ih) = sum_pix / num_pix;
    end

    mu_1 = zeros(length(histogram_data),1);
    sum_pix = 0;
    num_pix = 0;
    for ih = last_bin:-1:2
        sum_pix = sum_pix+ (ih-1) * histogram_data(ih);
        num_pix = num_pix + histogram_data(ih);
        %             /* NUM_PIX cannot be zero ! */
        mu_1(ih - 1) = sum_pix /  num_pix;
    end

    %         /* Determine the threshold that minimizes the fuzzy entropy */
    threshold = -1;
    min_ent = realmax('double');
    for it=1:length(histogram_data)
        ent = 0.0;
        for ih = 1:it
            %                 /* Equation (4) in Ref. 1 */
            mu_x = 1.0 / ( 1.0 + term * abs ( (ih-1) - mu_0(it) ) );
            if ( ~((mu_x  < 1e-06 ) || ( mu_x > 0.999999)))
                %                     /* Equation (6) & (8) in Ref. 1 */
                ent  = ent + histogram_data(ih) * ( -mu_x * log ( mu_x ) - ( 1.0 - mu_x ) * log ( 1.0 - mu_x ) );
            end
        end

        for ih = it+1:length(histogram_data)
            %                 /* Equation (4) in Ref. 1 */
            mu_x = 1.0 / ( 1.0 + term * abs ( (ih-1) - mu_1(it) ) );
            if ( ~((mu_x  < 1e-06 ) || ( mu_x > 0.999999)))
                %                     /* Equation (6) & (8) in Ref. 1 */
                ent = ent+ histogram_data(ih) * ( -mu_x * log ( mu_x ) - ( 1.0 - mu_x ) * log ( 1.0 - mu_x ) );
            end
        end
%         /* No need to divide by NUM_ROWS * NUM_COLS * LOG(2) ! */
        if ( ent < min_ent )
            min_ent = ent;
            threshold = it-1;
        end
    end

end
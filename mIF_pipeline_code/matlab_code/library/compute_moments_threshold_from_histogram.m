%Function to compute Moments-preserving Threshold for image from histogram data
%INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in [0,1].
%OUTPUT
% threshold:Pixel intensity in range [0,255]. 
% Adapted to MATLAB from ImageJ code on 
% https://imagej.nih.gov/ij/developer/source/ij/process/AutoThresholder.java.html
% W. Tsai, "Moment-preserving thresholding: a new approach," Computer Vision, Graphics, and Image Processing, vol. 29, pp. 377-393, 1985.
% Ported to ImageJ plugin by G.Landini from the the open source project FOURIER 0.8  by  M. Emre Celebi , Department of Computer Science,  Louisiana State University in Shreveport, Shreveport, LA 71115, USA
% http://sourceforge.net/projects/fourier-ipal
% http://www.lsus.edu/faculty/~ecelebi/fourier.htm

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function threshold = compute_moments_threshold_from_histogram(histogram_data)

    threshold= -1;
    m0=1.0;
    m1=0.0;
    m2 =0.0;
    m3 =0.0;

    histo = histogram_data/sum(histogram_data(:));

    for i=1:256
        di = i-1;
        m1 = m1 + di * histo(i);
        m2 = m2 + di * di * histo(i);
        m3 = m3 + di * di * di * histo(i);
    end

    cd = m0 * m2 - m1 * m1;
    c0 = ( -m2 * m2 + m1 * m3 ) / cd;
    c1 = ( m0 * -m3 + m2 * m1 ) / cd;
    z0 = 0.5 * ( -c1 - sqrt ( c1 * c1 - 4.0 * c0 ) );
    z1 = 0.5 * ( -c1 + sqrt ( c1 * c1 - 4.0 * c0 ) );
    p0 = ( z1 - m1 ) / ( z1 - z0 );
    
    sum_hist =0;
    for i=1:256
        sum_hist = sum_hist + histo(i);
        if (sum_hist>p0)
            threshold = (i-1);
            return
        end
    end
    
end
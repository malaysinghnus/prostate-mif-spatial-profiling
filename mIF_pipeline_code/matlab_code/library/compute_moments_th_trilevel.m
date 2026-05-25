%Function to compute 3 level Moments-preserving Threshold for image from histogram data
%INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in [0,1].
%OUTPUT
% threshold_1:First threshold Pixel intensity in range [0,255]. 
% threshold_2:Second threshold Pixel intensity in range [0,255]. 

% The code manages the 8 bit and 16 bit integer image histogram.

%Implemented as per equations put in the following paper
% W. Tsai, "Moment-preserving thresholding: a new approach," Computer Vision, Graphics, and Image Processing, vol. 29, pp. 377-393, 1985.


% All rights reserved, Longjie Li, A*STAR, IMCB-CMPL 2020

function [threshold_1,threshold_2] = compute_moments_th_trilevel(histogram_data)
    % input histogram_data must be histogram data of either 8 or 16 bit image
    % tri-level classification, 6 unknowns, 6 moments needed

    histo = histogram_data/sum(histogram_data(:));

    px_int = 0:length(histo)-1;

    if isrow(histo)
        histo = histo';
    end


    m0 = 1;
    m1 = px_int*histo;
    m2 = px_int.^2*histo;
    m3 = px_int.^3*histo;
    m4 = px_int.^4*histo;
    m5 = px_int.^5*histo;



    cd = det([m0,m1,m2;m1,m2,m3;m2,m3,m4]);
    c0 = det([-m3,m1,m2;-m4,m2,m3;-m5,m3,m4])/cd;
    c1 = det([m0,-m3,m2;m1,-m4,m3;m2,-m5,m4])/cd;
    c2 = det([m0,m1,-m3;m1,m2,-m4;m2,m3,-m5])/cd;

    CC = c0/2-c1*c2/6+c2^3/27;
    DD = c1/3-c2^2/9;

    AA3 = CC-sqrt(CC^2+DD^3);
    BB3 = CC+sqrt(CC^2+DD^3);
    if isreal(AA3) % seems AA3 and BB3 have to be complex
        AA = nthroot(AA3,3);
        BB = nthroot(BB3,3);
    else
        AA = nthroot(abs(AA3),3)*exp(angle(AA3)/3*1i);
        BB = nthroot(abs(BB3),3)*exp(angle(BB3)/3*1i);
    end


    z0 = -c2/3-AA-BB;
    z1 = -c2/3-AA*exp(2/3*pi*1i)-BB*exp(-2/3*pi*1i);
    z2 = -c2/3-AA*exp(-2/3*pi*1i)-BB*exp(2/3*pi*1i);

    pd = det([1,1,1;z0,z1,z2;z0^2,z1^2,z2^2]);
    p0 = det([m0,1,1;m1,z1,z2;m2,z1^2,z2^2])/pd;
    p1 = det([1,m0,1;z0,m1,z2;z0^2,m2,z2^2])/pd;



    threshold_1 = -1;
    threshold_2 = -1;

    sum_hist = 0;
    for i = 1:length(histo)
        sum_hist = sum_hist + histo(i);
        if sum_hist > p0
            threshold_1 = i-1;
            break
        end
    end

    sum_hist = 0;
    for i = 1:length(histo)
        sum_hist = sum_hist + histo(i);
        if sum_hist > p0+p1
            threshold_2 = i-1;
            break
        end
    end
end

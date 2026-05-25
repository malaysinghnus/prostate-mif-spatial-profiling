% Function to compute Min Error threshold
% INPUT
% histogram_data: Histogram of image with 256 bins. 'histogram_data' is computed using
% imhist(img) on grayscale image img. img has values in [0,1].
% OUTPUT
% threshold:Pixel intensity in range [0,255].

% Implements
% Kittler and J. Illingworth, "Minimum error thresholding," Pattern Recognition, vol. 19, pp. 41-47, 1986.
% C. A. Glasbey, "An analysis of histogram-based thresholding algorithms," CVGIP: Graphical Models and Image Processing, vol. 55, pp. 532-537, 1993.
% Ported to ImageJ plugin by G.Landini from Antti Niemisto's Matlab code (GPL)
% Original Matlab code Copyright (C) 2004 Antti Niemisto
% See http:%www.cs.tut.fi/~ant/histthresh/ for an excellent slide presentation
% and the original Matlab code.
% Adapted to MATLAB from ImageJ code on
% https:%imagej.nih.gov/ij/developer/source/ij/process/AutoThresholder.java.html
% % 
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function threshold = compute_min_error_threshold_from_histogram(histogram_data)


	int threshold = Mean(histogram_data); //Initial estimate for the threshold is found with the MEAN algorithm.
        int Tprev =-2;
        double mu, nu, p, q, sigma2, tau2, w0, w1, w2, sqterm, temp;
        //int counter=1;
        while (threshold!=Tprev){
            //Calculate some statistics.
            mu = min_error_B(histogram_data, threshold)/min_error_A(histogram_data, threshold);
            nu = (min_error_B(histogram_data, histogram_data.length - 1)-min_error_B(histogram_data, threshold))/(min_error_A(histogram_data, histogram_data.length - 1)-min_error_A(histogram_data, threshold));
            p = min_error_A(histogram_data, threshold)/min_error_A(histogram_data, histogram_data.length - 1);
            q = (min_error_A(histogram_data, histogram_data.length - 1)-min_error_A(histogram_data, threshold)) / min_error_A(histogram_data, histogram_data.length - 1);
            sigma2 = min_error_C(histogram_data, threshold)/min_error_A(histogram_data, threshold)-(mu*mu);
            tau2 = (min_error_C(histogram_data, histogram_data.length - 1)-min_error_C(histogram_data, threshold)) / (min_error_A(histogram_data, histogram_data.length - 1)-min_error_A(histogram_data, threshold)) - (nu*nu);

            //The terms of the quadratic equation to be solved.
            w0 = 1.0/sigma2-1.0/tau2;
            w1 = mu/sigma2-nu/tau2;
            w2 = (mu*mu)/sigma2 - (nu*nu)/tau2 + Math.log10((sigma2*(q*q))/(tau2*(p*p)));

            //If the next threshold would be imaginary, return with the current one.
            sqterm = (w1*w1)-w0*w2;
            if (sqterm < 0) {
                IJ.log("MinError(I): not converging.");
                return threshold;
            }

            //The updated threshold is the integer part of the solution of the quadratic equation.
            Tprev = threshold;
            temp = (w1+Math.sqrt(sqterm))/w0;

            if (Double.isNaN(temp))
                threshold = Tprev;
            else
                threshold =(int) Math.floor(temp);
        }
end


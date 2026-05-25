%Function to compute  threshold metrics  for a given set of mean cell
%measurements
%Data is Object Level
%INPUT
% mean_cell_measurements: cell measurements
% parsed_metric_info: all metrics are saved here in this struct
%OUTPUT
% otsu_data: metric mu, sigma, intersection, fraction according to Otsu
% moments_data: metric mu, sigma, intersection, fraction according to Moments
% moments_GMM_data: metric mu, sigma, intersection, fraction according to moments GMM
% default_GMM_data: metric mu, sigma, intersection, fraction according to default GMM

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function mean_cell_measurements = compute_top_pixel_in_cell_measurements(cell_measurements,percent)

   

    mean_cell_measurements = zeros(length(cell_measurements),1);


    parfor index =1:length(cell_measurements)
        all_pixels =  cell_measurements(index);
        b = sort(all_pixels.PixelValues,'descend');
        b_index = 1:(percent*length(b));
        top_b = b(b_index);
        if(~isempty(top_b))
            mean_cell_measurements(index) = mean(top_b);
        end
    end
    
end
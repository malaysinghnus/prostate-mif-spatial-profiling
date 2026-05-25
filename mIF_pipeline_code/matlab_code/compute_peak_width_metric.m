%Function to compute peak width stats
%INPUT
% lk_original: location of peaks in histogram_original

%OUTPUT
% min_width_original: min width
% max_width_original: max width
% mean_width_original: mean width

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [min_width_original, max_width_original,mean_width_original,std_width_original] =  compute_peak_width_metric(peak_locations)


    if(~isempty(peak_locations))

        list = [0,peak_locations];
        width = zeros(length(list)-1,1);

        for index  = 1:length(list)-1
            width(index) = list(index+1)- list(index);

        end
        min_width_original = min(width(:));
        max_width_original = max(width(:));
        mean_width_original = mean(width(:));
        std_width_original = std(width(:));

    else
        min_width_original = 0;
        max_width_original = 0;
        mean_width_original = 0;
        std_width_original = 0;

    end
end

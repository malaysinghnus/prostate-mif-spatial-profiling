%Function  to categorise the p-value matrix for visualization
%INPUT
% p_value_data: p-value matrix

%OUTPUT
% cdata_grouped: grouped matrix
% colorbar_ticks: color bar ticks
% colorbar_tick_labels: color bar labels
% colorbar_map: colorbar map

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2021

function [cdata_grouped,colorbar_ticks,colorbar_tick_labels, colorbar_map] = categorise_pvalues (p_value_data)

    cdata_grouped = zeros(size(p_value_data));

    ns = isnan(p_value_data);
    one_star = and(p_value_data<0.05,p_value_data>0.01);
    two_star = and(p_value_data<0.01,p_value_data>0.001);
    three_star = and(p_value_data<0.001,p_value_data>0.0001);
    four_star = (p_value_data<0.0001);

    cdata_grouped(ns) = 0;
    cdata_grouped(one_star) = 5;
    cdata_grouped(two_star) = 10;
    cdata_grouped(three_star) = 15;
    cdata_grouped(four_star) = 20;

    %     colorbar_map = [0 0 0; 0 0 1; 0 1 0; 0 1 1; 1 0 0]; %Black, blue,green, cyan, red
    %     colorbar_map= [0 0 0; jet(4)]; %Black, and then jet
    
    colorbar_map= [1 1 1; jet(4)];  %White, and then jet
    colorbar_ticks = [2.5,6.5,9.5,14,18];
    colorbar_tick_labels= {'ns','*,p<0.05','**,p<0.01','***,p<0.001','****,p<0.0001'};

    if(sum(ns(:))==0)
        colorbar_tick_labels{1} = 'Not_assigned';
    end

    if(sum(one_star(:))==0)
        colorbar_tick_labels{2} = 'Not_assigned';
    end

    if(sum(two_star(:))==0)
        colorbar_tick_labels{3} = 'Not_assigned';
    end

    if(sum(three_star(:))==0)
        colorbar_tick_labels{4} = 'Not_assigned';
    end

    if(sum(four_star(:))==0)
        colorbar_tick_labels{5} = 'Not_assigned';
    end

    colorbar_ticks_updated=[];
    %check for phenotypes with no detection. update the colormap and
    %legend accordingly.
    legend_index=1;
    clear color_map_updated legend_char_updated 
    for legend_index_full =1:5
        if(~contains(colorbar_tick_labels{legend_index_full},'Not_assigned'))
            colorbar_tick_labels_updated{legend_index} = char(colorbar_tick_labels{legend_index_full});
            color_map_updated(legend_index,:) = colorbar_map(legend_index_full,:);
            colorbar_ticks_updated =[colorbar_ticks_updated, colorbar_ticks(legend_index_full)];
            legend_index = legend_index+1;
        end
    end
    colorbar_tick_labels = colorbar_tick_labels_updated;
    colorbar_ticks = colorbar_ticks_updated;
    colorbar_map=color_map_updated;
    clear color_map_updated legend_char_updated legend_index
    
end
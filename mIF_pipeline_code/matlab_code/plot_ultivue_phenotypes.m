%Function to plot Ultivue phenotype detection for individual slides.
% INPUT:
% output_fig_file_name: output file name
% slideID: slide ID
% DAPI_centroids: Nuclei centroid
% idx_ultivue: Ultivue groupings
% ultivue_color_map: Colors for gscatter
% nuclei_count: Total Nuclei count
% kit_name_print: Display name of Kit
% legend_char: Legend for plot
% inclusive_legend_char: Extra information to be addeded to the plot
% threshold_type: Thresholding Method

%OUTPUT:
%Plot is saved to output_fig_file_name

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function plot_ultivue_phenotypes(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header,Ly,Lx)

    close all;
    className_threshold_header = class(threshold_type_header);
    slideID_print= extractBefore(slideID,'_20x');
    slideID_print= strrep(slideID_print,'_',' ');
    nf = java.text.DecimalFormat;

    str_count = char(nf.format(nuclei_count));
    marker_size=30;

    DAPI_centroids_appended =DAPI_centroids;
    idx_ultivue_appended = idx_ultivue;
    ultivue_color_map_appended=ultivue_color_map;

    next_index = max(unique(idx_ultivue));
    next_centroid = [NaN,NaN]; %NaN
    next_color = [1 1 1]; %white
    for index = 1:length(inclusive_legend_char)+1

        DAPI_centroids_appended = [DAPI_centroids_appended;next_centroid ];
        idx_ultivue_appended = [idx_ultivue_appended;next_index+index];
        ultivue_color_map_appended = [ultivue_color_map_appended;next_color];

    end


    fig_ultivue = figure(1);
    ax = axes();
    % Create the plot
    %     h_scatter=gscatter(DAPI_centroids(:,1),DAPI_centroids(:,2),idx_ultivue,ultivue_color_map);
    %     h_scatter=gscatter(DAPI_centroids(:,1),DAPI_centroids(:,2),idx_ultivue,ultivue_color_map,'.',2); %Smaller marker size in plot to reducing clubbing together in low res.
    h_scatter=gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended,'.',2); %Smaller marker size in plot to reducing clubbing together in low res.
    hold on;
    set(gca,'YDir','reverse');
% set(gca,'color',[0 0 0]);
    switch className_threshold_header
        case 'char'
            threshold_type_header_updated={strcat(slideID_print,32, '#Nuclei:',str_count);threshold_type_header};
        case 'cell'
            threshold_type_header_updated{1} = strcat(slideID_print,32, '#Nuclei:',str_count);
            for index = 1:length(threshold_type_header)
                threshold_type_header_updated{index+1} = threshold_type_header{index};
            end
    end

    title(threshold_type_header_updated);

    daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes

    legend_char_use = legend_char;
    legend_char_use{length(legend_char)+1} = ' '; %Empty Line
    for index = 1:length(inclusive_legend_char)
        legend_char_use{length(legend_char)+index+1} = inclusive_legend_char{index};
    end



    legend(legend_char_use,'Location','eastoutside','FontSize',10,'NumColumns',1);

    % copy the objects
    hCopy = copyobj(h_scatter, ax);


    % replace coordinates with NaN
    set(hCopy,'XData', NaN', 'YData', NaN)
    %Set Marker Size
    for legend_idx = 1:length(legend_char)
        hCopy(legend_idx).MarkerSize = marker_size;
    end
    legend(hCopy) % Create legend using copied objects

    hleg = legend(hCopy);

    switch className_threshold_header
        case 'char'
            
            threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
            threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header);

        case 'cell'
            threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
            threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header{1});
            for index = 2:length(threshold_type_header)
                threshold_type_header_legend{index+1} = threshold_type_header{index};
            end
    end
    title(hleg, threshold_type_header_legend);


    %         Enlarge figure to full screen.
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    %     figure('Windowstate','maximised');


    %     axis on;
    %     print(fig_ultivue, '-djpeg',output_fig_file_name, '-r400');

    %Add scale bar and print


    xlim([-(0.01*Lx) Lx]);
    ylim([-(0.01*Ly) Ly]);
    scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm');
    axis off;
    output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar.jpg');
    print(fig_ultivue, '-djpeg',output_fig_file_name_scale_bar, '-r400');
    close all;

%     %With Jet colormap
%     marker_size=30;
%     ultivue_color_map_jet= [  0 0 0;   jet(length(unique(idx_ultivue))-1)]; %Black and Jet
%
%     fig_ultivue = figure(2);
%     ax = axes();
%     % Create the plot
%     h_scatter=gscatter(DAPI_centroids(:,1),DAPI_centroids(:,2),idx_ultivue,ultivue_color_map_jet);
%     set(gca,'YDir','reverse');
%     title({strcat(slideID_print,',',32, '#Nuclei:',num2str(nuclei_count,'%d'));strcat(kit_name_print,32,'Phenotypes')});
%     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
%     legend(legend_char,'Location','eastoutside','FontSize',10,'NumColumns',1);
%
%     % copy the objects
%     hCopy = copyobj(h_scatter, ax);
%     % replace coordinates with NaN
%     set(hCopy,'XData', NaN', 'YData', NaN)
%     %Set Marker Size
%     for legend_idx = 1:length(legend_char)
%         hCopy(legend_idx).MarkerSize = marker_size;
%     end
%     legend(hCopy) % Create legend using copied objects
%     %         Enlarge figure to full screen.
%     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
%
%     output_fig_file_name = sttrep(output_fig_file_name,'.jpg','_jet.jpg');
%     print(fig_ultivue, '-djpeg',output_fig_file_name, '-r400');
%     close all;
end

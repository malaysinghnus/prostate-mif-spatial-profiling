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


function plot_ultivue_phenotypes_without_legend(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header,Ly,Lx)

    close all;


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
%     
%     close all;
%     figure(1);
%     ax = axes();
%     % Create the plot
%     gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended,'.',1); %Smaller marker size in plot to reducing clubbing together in low res.
%     hold on;
%     set(gca,'YDir','reverse');
%     
%     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
%     
%     %Add scale bar and extract
%     
%     
%     xlim([-(0.01*Lx) Lx]);
%     ylim([-(0.01*Ly) Ly]);
%     scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm');
%     set(gca,'xticklabel',[]);
%     set(gca,'xtick',[]);
%     set(gca,'yticklabel',[]);
%     set(gca,'ytick',[]);
%     legend(gca,'off');
%     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
%     axis on;
%     output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_without_legend.jpg');
%     F = getframe(gca);
%     imwrite(F.cdata, output_fig_file_name_scale_bar);
%     
%     close all;

% 
% 
%     close all;
%     ultivue_color_map_appended(1,:) = [0 0 1];
%     figure(2);
%     ax = axes();
%     % Create the plot
%     gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended,'.',1); %Smaller marker size in plot to reducing clubbing together in low res.
%     hold on;
%     set(gca,'YDir','reverse');
%     set(gca,'color',[0 0 0]);
%     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
% 
%     %Add scale bar and extract
%     xlim([-(0.01*Lx) Lx]);
%     ylim([-(0.01*Ly) Ly]);
%     scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm','Colour',[1 1 1]);
%     set(gca,'xticklabel',[]);
%     set(gca,'xtick',[]);
%     set(gca,'yticklabel',[]);
%     set(gca,'ytick',[]);
%     legend(gca,'off');
%     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
%     axis on;
%     output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_without_legend_blue.jpg');
%     F = getframe(gca);
%     imwrite(F.cdata, output_fig_file_name_scale_bar);
%     close all;




    close all;
    ultivue_color_map_appended(1,:) = [0.3 0.3 0.3];
    figure(2);
    ax = axes();
    % Create the plot
    gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended,'.',1); %Smaller marker size in plot to reducing clubbing together in low res.
    hold on;
    set(gca,'YDir','reverse');
    daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes

    %Add scale bar and extract
    xlim([-(0.01*Lx) Lx]);
    ylim([-(0.01*Ly) Ly]);
    scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm');
    set(gca,'xticklabel',[]);
    set(gca,'xtick',[]);
    set(gca,'yticklabel',[]);
    set(gca,'ytick',[]);
    legend(gca,'off');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    axis on;
    output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_without_legend_gray.jpg');
    F = getframe(gca);
    imwrite(F.cdata, output_fig_file_name_scale_bar);
    close all;

end

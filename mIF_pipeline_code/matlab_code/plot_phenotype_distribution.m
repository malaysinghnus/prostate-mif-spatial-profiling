%Function to plot phenotype distribution
%INPUT
% f_ch_2:Channel 2 data
% f_ch_3:Channel 3 data
% f_ch_4:Channel 4 data
% f_ch_5:Channel 5 data
% channel_names: Name of channels
% file_prefix: output file prefix
% phenotype_name: name of phenotype
% slideID: slide ID
% x_index: X index for plot
% y_label: Y axis label
% x_label: X axis label
%OUTPUT
%Plot are saved to disk according to file_prefix


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function     plot_phenotype_distribution(f_ch_2,f_ch_3,f_ch_4,f_ch_5,channel_names,file_prefix,phenotype_name,slideID,x_index,y_label,x_label)

%     switch lower(kit_name)
% 
%         case {'pd-l1','pdl1'}
%             kit_name_print='PDL1';
%         case {'pd-1','pd1'}
%             kit_name_print='PD1';
%         case {'t-act','tact'}
%             kit_name_print='Tact';
%         otherwise
%             fprintf('Kit:%s not defined\n',kit_name);
%             return
%     end

    temp = [f_ch_2,f_ch_3,f_ch_4,f_ch_5];
    temp = temp(:);
    y_min = 0.9*min(temp);
    y_max = 1.1*max(temp);


    fig_line_plot = figure(1);


    plot(x_index,f_ch_2,'-go','LineWidth',2,'MarkerSize',1); hold on; %Green
    plot(x_index,f_ch_3,'-y+','LineWidth',2,'MarkerSize',1); %Yellow
    plot(x_index,f_ch_4,'-r*','LineWidth',2,'MarkerSize',1); %Red
    plot(x_index,f_ch_5,'-cx','LineWidth',2,'MarkerSize',1); %Cyan

    title({strcat(strrep(strrep(slideID,'_','-'),'-20x',''),':-','Mean Cell Intensities'); strrep(phenotype_name,'_',' ')});
    ylabel(y_label);
    xlabel(x_label);
    legend(channel_names)
    grid on;


    axes_lim=[0 255 double(y_min) double(y_max)];
    axis(axes_lim);


    plot_file_name = [file_prefix phenotype_name];

    %     output_fig_name = strcat(plot_file_name,'.fig');
    output_jpg_name = strcat(plot_file_name,'.jpg');
    %     saveas(fig_line_plot, output_fig_name);
    print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');
    %     fprintf('Saving the pvalue table to \n%s\n%s\n',output_fig_name,output_jpg_name);

    fprintf('Saving the plot to \n%s\n',output_jpg_name);

    axes_lim=[0 50 double(y_min) double(y_max)];
    axis(axes_lim);

    %     output_fig_name = strcat(plot_file_name,'_zoom_50.fig');
    output_jpg_name = strcat(plot_file_name,'_zoom_50.jpg');
    %     saveas(fig_line_plot, output_fig_name);
    print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');

    fprintf('Saving the plot to \n%s\n',output_jpg_name);

    close all;
end
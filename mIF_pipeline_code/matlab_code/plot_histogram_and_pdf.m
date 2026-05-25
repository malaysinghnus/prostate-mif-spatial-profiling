%Function to plot histogram and pdf for input data
%INPUT
% y_data: Input data
% label_x: X axis label
% title_plot: Title of plot
% output_fig_file_prefix: Prefix for output file name
% binwidth: Bin widht for histogram
%OUTPUT
%Plot are saved to disk according to output_fig_file_prefix

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_histogram_and_pdf(y_data,label_x,title_plot,output_fig_file_prefix,binwidth)

    if(~isempty(y_data))
        max_val  = 1.1*max(y_data);
        
        fig_line_plot = figure(1);
        histogram(y_data,'BinWidth',binwidth,'BinLimits',[0 max_val]);
        title(title_plot);
        ylabel('Count');
        xlabel(label_x);

        %     grid on;
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.        
        
        %     output_fig_name = strcat(output_fig_file_prefix,'_hist.fig');
        output_jpg_name = strcat(output_fig_file_prefix,'_hist.jpg');
        %     saveas(fig_line_plot, output_fig_name);
        print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');
        % close all;

        fig_pdf_plot = figure(2);
        x_index = 0:max_val;
        [f_temp,x_index] = ksdensity(y_data,x_index);
        plot(x_index,f_temp,'-ko','LineWidth',1,'MarkerSize',1); hold on; %Black
        title(title_plot);
        ylabel('PDF');
        xlabel(label_x);


        grid on;
        set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

        %     output_fig_name = strcat(output_fig_file_prefix,'_pdf.fig');
        output_jpg_name = strcat(output_fig_file_prefix,'_pdf.jpg');
        %     saveas(fig_pdf_plot, output_fig_name);
        print(fig_pdf_plot, '-djpeg',output_jpg_name, '-r400');
        close all;
    end
end

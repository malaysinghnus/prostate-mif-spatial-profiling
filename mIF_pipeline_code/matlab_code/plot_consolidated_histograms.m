%Function to plot FL histogram data
%INPUT
%batch_id: Batch ID for the data
% consolidated_data_kit: data
% kit_name: name of kit
% output_folder_path: output path
%OUTPUT
% Plots and mat files are saved to output_folder_path

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function plot_consolidated_histograms(batch_id,consolidated_data_kit,kit_name,output_folder_path)

    image_count =length(consolidated_data_kit);
    fprintf("Batch ID: %d, kit: %s, image count:%d.\nOutput:%s \n",batch_id, kit_name,image_count,output_folder_path);

    channel_names = consolidated_data_kit{1}.channel_names;

    for channel_index=2:length(channel_names)
        % plot_pixel_histogram_and_pdf(kit_name,consolidated_data_kit, output_folder_path,channel_names,batch_id,channel_index,image_count);

        %Original Data
        output_plot_file_name =[output_folder_path filesep 'Consolidated_data_' channel_names{channel_index} '_batch_' num2str(batch_id,'%d')];

        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.pixel_histogram{channel_index}] );
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Count');
        xlabel('Pixel Intensity');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050_no_legend.jpg'), '-r400' );


        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030_no_legend.jpg'), '-r400' );
        close all; clear legend_char cumulative_X;



        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.pixel_histogram{channel_index}] );
            X = X/sum(X(:));
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Normalised Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Normalised Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Normalised Count');
        xlabel('Pixel Intensity');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050_no_legend.jpg'), '-r400' );

        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030_no_legend.jpg'), '-r400' );


        close all; clear legend_char cumulative_X;




        %Improved Data
        output_plot_file_name =[output_folder_path filesep 'Consolidated_data_improved_' channel_names{channel_index} '_batch_' num2str(batch_id,'%d')];

        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.improved_pixel_histogram{channel_index}] );
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.improved_pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.improved_pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Improved, Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Count');
        xlabel('Pixel Intensity');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050_no_legend.jpg'), '-r400' );


        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030_no_legend.jpg'), '-r400' );
        close all; clear legend_char cumulative_X;



        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.improved_pixel_histogram{channel_index}] );
            X = X/sum(X(:));
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.improved_pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.improved_pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Normalised Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Improved, Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Normalised Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Normalised Count');
        xlabel('Pixel Intensity');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050_no_legend.jpg'), '-r400' );

        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030_no_legend.jpg'), '-r400' );


        close all; clear legend_char cumulative_X;




        %Original Data inside DAPI mask
        output_plot_file_name =[output_folder_path filesep 'Consolidated_data_masked_' channel_names{channel_index} '_batch_' num2str(batch_id,'%d')];

        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.masked_pixel_histogram{channel_index}] );
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.masked_pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.masked_pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.masked_pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.masked_pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Inside Cell Mask, Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Count');
        xlabel('Pixel Intensity (Inside Cell Mask)');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050_no_legend.jpg'), '-r400' );


        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030_no_legend.jpg'), '-r400' );
        close all; clear legend_char cumulative_X;



        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.masked_pixel_histogram{channel_index}] );
            X = X/sum(X(:));
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.masked_pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.masked_pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.masked_pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.masked_pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Normalised Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Inside Cell Mask, Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Normalised Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Normalised Count');
        xlabel('Pixel Intensity (Inside Cell Mask)');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050_no_legend.jpg'), '-r400' );

        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030_no_legend.jpg'), '-r400' );


        close all; clear legend_char cumulative_X;





        %Improved Data inside DAPI mask
        output_plot_file_name =[output_folder_path filesep 'Consolidated_data_improved_masked_' channel_names{channel_index} '_batch_' num2str(batch_id,'%d')];

        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.improved_masked_pixel_histogram{channel_index}] );
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.improved_masked_pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.improved_masked_pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_masked_pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_masked_pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Inside Cell Mask Improved, Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Count');
        xlabel('Pixel Intensity (Inside Cell Mask)');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_050_no_legend.jpg'), '-r400' );


        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_histogram_zoomed_030_no_legend.jpg'), '-r400' );
        close all; clear legend_char cumulative_X;



        fig_histogram=figure(channel_index);
        y_max =0;
        y_max2 =0;
        cumulative_X = zeros(256,1);

        for index = 1:image_count
            x_index = 0:255;
            X = double([ consolidated_data_kit{index}.pixel_information.improved_masked_pixel_histogram{channel_index}] );
            X = X/sum(X(:));
            cumulative_X =cumulative_X + X;

            plot(x_index,X,'LineWidth',1,'MarkerSize',0.5); hold on;

            name = strrep(extractBefore(consolidated_data_kit{index}.slideID,'_S'),'_',' ');
            legend_char{index} = strcat(name,',',32,'[',num2str(255* consolidated_data_kit{index}.pixel_information.improved_masked_pixel_min{channel_index},'%d'), ',', ...
                num2str(255*consolidated_data_kit{index}.pixel_information.improved_masked_pixel_max{channel_index},'%d') ,']',...
                ',',32,'Mean:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_masked_pixel_mean{channel_index},'%1.2f'),...
                ',',32,'Median:', 32, num2str(255*consolidated_data_kit{index}.pixel_information.improved_masked_pixel_median{channel_index},'%1.2f'));

            temp = [y_max; X];
            temp = temp(:);
            y_max = max(temp);

            temp2 = [y_max2; X(2:end)];
            temp2 = temp(:);
            y_max2 = max(temp2);
        end
        cumulative_avg_X = cumulative_X/image_count;
        legend_char{image_count+1}='Average Normalised Histogram';

        plot(x_index,cumulative_avg_X,'-ko','LineWidth',2,'MarkerSize',2);

        title({strcat('Inside Cell Mask Improved, Batch ID:',num2str(batch_id,'%d'),',',32,kit_name,':',32,strrep(channel_names{channel_index},'_',' '));strcat('Individual Normalised Histograms, #Images:',num2str(image_count,'%d'))});
        ylabel('Normalised Count');
        xlabel('Pixel Intensity (Inside Cell Mask)');
        grid on;
        hleg=legend (legend_char,'FontSize',7);
        title(hleg, strcat('Batch ',32,num2str(batch_id,'%d'),':',32,'Slide ID, Range, Mean, Median'),'FontSize',6);
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_no_legend.jpg'), '-r400' );

        axes_lim=[0 150 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_150_no_legend.jpg'), '-r400' );

        axes_lim=[0 100 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_100_no_legend.jpg'), '-r400' );

        axes_lim=[0 50 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_050_no_legend.jpg'), '-r400' );

        axes_lim=[0 30 0 1.01*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        set(hleg,'visible','on');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030.jpg'), '-r400' );
        set(hleg,'visible','off');
        print(fig_histogram, '-djpeg',strcat(output_plot_file_name, '_normalised_histogram_zoomed_030_no_legend.jpg'), '-r400' );


        close all; clear legend_char cumulative_X;


    end
end

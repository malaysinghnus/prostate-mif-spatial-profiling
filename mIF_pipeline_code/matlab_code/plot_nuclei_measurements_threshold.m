%Function to plot nuclei intensity statistics:area, and mean intensities in various channels. Also the same plots with thresholds according to top fraction data and mean cell intensity
% Steps:
% 1) Load the Max, Mean, and Min intensity, Area data.
% 2) Compute PDF using ksdensity() function
% 3) Plot the PDFs.
% 4) Save the PDF


%INPUT
% path: Path to save the plots
% slideID: Used to define the filename of plots.
% nuclei_Measurements: Grayscale image nuclei measurements using regionprops
% channel_names: Name of channels according to the kit.
%OUTPUT
% Plots are saved to locaiton "path"
%Plots for area, and mean intensities in various channels. We also plot
%according to thresholded mean intnsities and removing various percentages
%of the lowest mean intensity nuclei.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function plot_nuclei_measurements_threshold(path,slideID, nuclei_Measurements,channel_names)

    slideID=strrep(slideID,'_','-');

    for fraction = [1,0.90,0.80,0.70,0.60,0.50,0.40,0.30,0.20,0.15,0.10,0.08,0.06,0.04,0.03,0.02,0.01,0.005]

        close all;
        fig_area=figure();    %Area

        Area = [nuclei_Measurements{1}.Area];
        x_index = min(Area):max(Area);
        [pdf_Area x_index ] = ksdensity(Area,x_index);


        subplot(3,2,1);
        plot(x_index,pdf_Area,':k+','LineWidth',2,'MarkerSize',2); hold on;
        title(strcat('Area ',32,slideID),'FontSize',6);
        ylabel('PDF');
        xlabel('Area');
        grid on;
        x_min = x_index(1)-1;
        x_max = max(x_index)*1.1;
        y_min = 0.9*min(pdf_Area);
        y_max = 1.1*max(pdf_Area);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);


        channel_index_to_use = [1,2,3,4,5];

        for i=1:5
            %         x_index = 0:256;
            all_mean_data = [nuclei_Measurements{channel_index_to_use(i)}.MeanIntensity];

            X = double(sort(all_mean_data(:),'descend'));
            mean_data_index = 1:length(X);
            mean_data_index = mean_data_index<fraction*length(X);
            %             x_lim_min = x_lim_min-1;
            thresholded_mean_data = X(mean_data_index);
            x_lim_min = min(thresholded_mean_data)-1;
            x_lim_max = max(thresholded_mean_data)+1;
            x_index = x_lim_min:x_lim_max;

            %[pdf_Mean x_index ] = ksdensity([nuclei_Measurements{channel_index_to_use(i)}.MeanIntensity],x_index);

            [pdf_Mean x_index ] = ksdensity(thresholded_mean_data,x_index);

            subplot(3,2,i+1); %Mean in channel_index_to_use(i)

            plot(x_index,pdf_Mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
            title({strcat('Top ', 32, num2str(100*fraction,'%2.1f'),32, '% Mean Pixel Intensities');strcat(channel_names{channel_index_to_use(i)},',',32,'Range:[',num2str(x_lim_min+1,'%2.2f'),',', num2str(x_lim_max-1,'%2.2f'),']')});
            ylabel('PDF');
            xlabel('Mean Pixel Intensity');
            grid on;
            x_min = x_lim_min;
            x_max = x_lim_max*1.1;
            y_min = 0.9*min(pdf_Mean);
            y_max = 1.1*max(pdf_Mean);
            axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
            axis(axes_lim);

        end

        print(fig_area, '-djpeg',strcat(path,slideID,'_top_',num2str(100*fraction,'%2.1f'),'_percent_mean_intensity_pdf.jpg'), '-r400' );

        close all;
    end



    for threshold = [5,10,20,30,40,50,60,70,80,90,100,110,120,130,140,150,170]
        close all;
        fig_area=figure();    %Area
        Area = [nuclei_Measurements{1}.Area];
        x_index = min(Area):max(Area);
        [pdf_Area x_index ] = ksdensity(Area,x_index);

        subplot(3,2,1);
        plot(x_index,pdf_Area,':k+','LineWidth',2,'MarkerSize',2); hold on;
        title(strcat('Area ',32,slideID),'FontSize',6);
        ylabel('PDF');
        xlabel('Area');
        grid on;
        x_min = x_index(1)-1;
        x_max = max(x_index)*1.1;
        y_min = 0.9*min(pdf_Area);
        y_max = 1.1*max(pdf_Area);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);
        channel_index_to_use = [1,2,3,4,5];

        for i=1:5
            all_mean_data = [nuclei_Measurements{channel_index_to_use(i)}.MeanIntensity];
            X = all_mean_data(:);
            mean_data_index = X>threshold;

            thresholded_mean_data = X(mean_data_index);
            if(~isempty(thresholded_mean_data))
                x_lim_min = min(thresholded_mean_data)-1;
                x_lim_max = max(thresholded_mean_data)+1;
                x_index = x_lim_min:x_lim_max;

                [pdf_Mean x_index ] = ksdensity(thresholded_mean_data,x_index);

                subplot(3,2,i+1); %Mean in channel_index_to_use(i)

                plot(x_index,pdf_Mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
                title({'Mean Intensity';strcat(slideID,':',32,channel_names{channel_index_to_use(i)})},'FontSize',6);
                title({strcat('Threshold: ', 32, num2str(threshold,'%d'), ', Mean Pixel Intensities');strcat(channel_names{channel_index_to_use(i)},',',32,'Range:[',num2str(x_lim_min+1,'%2.2f'),',', num2str(x_lim_max-1,'%2.2f'),']')});
                ylabel('PDF');
                xlabel('Mean Pixel Intensity');
                grid on;
                x_min = 0;
                x_max = 256;
                y_min = 0.9*min(pdf_Mean);
                y_max = 1.1*max(pdf_Mean);
                axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
                axis(axes_lim);
            end
        end
        print(fig_area, '-djpeg',strcat(path,slideID,'_threshold_',pad(num2str(threshold,'%d'),3,'left','0'),'_mean_intensity_area_pdf.jpg'), '-r400' );
        close all;
    end
end
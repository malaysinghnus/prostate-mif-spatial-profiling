%Function to plot nuclei intensity statistics: area, min, max, mean intensities
% Steps:
% 1) Load the Max, Mean, and Min intensity, area data.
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
%Plots for area, min, max, mean intensities

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function        plot_nuclei_measurements(path,slideID, nuclei_Measurements,channel_names)

    close all;
    slideID=strrep(slideID,'_','-');

    fig_area=figure();    %Area
    Area = [nuclei_Measurements{1}.Area];
    x_index = min(Area):max(Area);
    [pdf_Area x_index ] = ksdensity(Area,x_index);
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
    print(fig_area, '-djpeg',strcat(path,slideID,'_Area_pdf.jpg'), '-r400' );
    close all;


    x_index = 0:256;
    for i=1:5
        MaxIntensities = [ nuclei_Measurements{i}.MaxIntensity];
        MeanIntensities = [nuclei_Measurements{i}.MeanIntensity];
        MinIntensities = [nuclei_Measurements{i}.MinIntensity];

        fig_histogram=figure();

        subplot(3,1,1); %Max

        [pdf_Max x_index ] = ksdensity(MaxIntensities,x_index);
        plot(x_index,pdf_Max,':k+','LineWidth',2,'MarkerSize',2); hold on;
        ylabel('PDF');
        xlabel('Max Pixel Intensity');
        title({'Max Intensity';strcat(slideID,':',32,channel_names{i})},'FontSize',6);
        grid on;
        x_min = x_index(1)-1;
        x_max = max(x_index)*1.1;
        y_min = 0.9*min(pdf_Max);
        y_max = 1.1*max(pdf_Max);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);

        subplot(3,1,2); %Min

        [pdf_Min x_index ] = ksdensity(MinIntensities,x_index);
        plot(x_index,pdf_Min,':k+','LineWidth',2,'MarkerSize',2); hold on;
        title({'Min Intensity';strcat(slideID,':',32,channel_names{i})},'FontSize',6);
        ylabel('PDF');
        xlabel('Min Pixel Intensity');
        grid on;
        y_min = 0.9*min(pdf_Min);
        y_max = 1.1*max(pdf_Min);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);

        subplot(3,1,3); %Mean

        [pdf_Mean x_index ] = ksdensity(MeanIntensities,x_index);
        plot(x_index,pdf_Mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
        title({'Mean Intensity';strcat(slideID,':',32,channel_names{i})},'FontSize',6);
        ylabel('PDF');
        xlabel('Mean Pixel Intensity');
        grid on;
        y_min = 0.9*min(pdf_Mean);
        y_max = 1.1*max(pdf_Mean);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);

        print(fig_histogram, '-djpeg',strcat(path,slideID,'_',strrep(channel_names{i},'/','_') ,'_max_mean_min_pdf.jpg'), '-r400' );
        close all;

    end
end
%Function to plot nuclei intensity statistics: area, and mean intensities in various channels and scatter plot for PDL1 double +ve phenotypes.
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
%Plots for area, and mean intensities in various channels. We also do
%scatter plot for PDL1 double +ve phenotypes.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function        plot_nuclei_measurements_scatter(path,slideID, nuclei_Measurements,channel_names)

    close all;
    slideID=strrep(slideID,'_','-');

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
        x_index = 0:256;
        [pdf_Mean x_index ] = ksdensity([nuclei_Measurements{channel_index_to_use(i)}.MeanIntensity],x_index);

        subplot(3,2,i+1); %Mean in channel_index_to_use(i)

        plot(x_index,pdf_Mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
        title({'Mean Intensity';strcat(slideID,':',32,channel_names{channel_index_to_use(i)})},'FontSize',6);
        ylabel('PDF');
        xlabel('Mean Pixel Intensity');
        grid on;
        x_min = x_index(1)-1;
        x_max = max(x_index)*1.1;
        y_min = 0.9*min(pdf_Mean);
        y_max = 1.1*max(pdf_Mean);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);

    end


    print(fig_area, '-djpeg',strcat(path,slideID,'_mean_area_pdf.jpg'), '-r400' );
    close all;

    %Scatterplots

    close all;

    fig_scatter=figure();

    %     subplot(1,2,1);

    scatter([nuclei_Measurements{channel_index_to_use(3)}.MeanIntensity] ,[nuclei_Measurements{channel_index_to_use(4)}.MeanIntensity]); hold on;
    title({'Mean Intensity';strcat(slideID,':',32,channel_names{channel_index_to_use(3)},32, 'vs',32,channel_names{channel_index_to_use(4)})},'FontSize',6);

    xlabel(strcat('Mean Pixel Intensity:',32,channel_names{channel_index_to_use(3)}));
    ylabel(strcat('Mean Pixel Intensity:',32,channel_names{channel_index_to_use(4)}));
    grid on;
    x_min = -0.5;
    x_max = 256;
    y_min = -0.5;
    y_max = 256;
    axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
    axis(axes_lim);


    print(fig_scatter, '-djpeg',strcat(path,slideID,'_mean_scatter',strrep(channel_names{channel_index_to_use(3)},'/','_'),'_',strrep(channel_names{channel_index_to_use(4)},'/','_'),'.jpg'), '-r400' );
    close all;

    fig_scatter=figure();
    %     subplot(1,2,2);

    scatter([nuclei_Measurements{channel_index_to_use(5)}.MeanIntensity] ,[nuclei_Measurements{channel_index_to_use(4)}.MeanIntensity]); hold on;
    title({'Mean Intensity';strcat(slideID,':',32,channel_names{channel_index_to_use(5)},32, 'vs',32,channel_names{channel_index_to_use(4)})},'FontSize',6);

    xlabel(strcat('Mean Pixel Intensity:',32,channel_names{channel_index_to_use(5)}));
    ylabel(strcat('Mean Pixel Intensity:',32,channel_names{channel_index_to_use(4)}));
    grid on;
    x_min = -0.5;
    x_max = 256;
    y_min = -0.5;
    y_max = 256;
    axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
    axis(axes_lim);
    %     print(fig_scatter, '-djpeg',strcat(path,slideID,'_mean_scatter.jpg'), '-r400' );
    print(fig_scatter, '-djpeg',strcat(path,slideID,'_mean_scatter',strrep(channel_names{channel_index_to_use(5)},'/','_'),'_',strrep(channel_names{channel_index_to_use(4)},'/','_'),'.jpg'), '-r400' );
    close all;


end
% Function to compare PDF fro mean cell intensities for QC
% INPUT
% channel_data: All channel mean cell intesities
% automated_threshold: Automated threshold value
% manual_threshold: Manual threshold value
% threshold_type: Type of automated thresholding
% kit_name: Name of Kit
% phen_name: Phenotype name
% path_to_qptiff: Path to QPTIFF file
% slideID: Slide ID
% output_name: Name of QC folder
%
% OUTPUT
% Plot and images are saved according to path_to_qptiff

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function  compare_PDF_for_cell_intensities(  channel_data,automated_threshold, manual_threshold,threshold_type,kit_name_print, phen_name,path_to_qptiff,slideID,output_name)



    if(isempty(channel_data))
        return
    end
    output_folder = strcat(path_to_qptiff,filesep,output_name,filesep);

    switch lower(threshold_type)
        case 'moments'
            threshold_type_print = 'Moments';
        case 'max_entropy'
            threshold_type_print = 'Max Entropy';
        case 'otsu'
            threshold_type_print = 'Otsu';
    end



    index_channel_data_automated = channel_data>automated_threshold;
    channel_data_automated = channel_data(index_channel_data_automated);

    index_channel_data_manual = channel_data>manual_threshold;
    channel_data_manual = channel_data(index_channel_data_manual);



    fprintf('Saving to:\n %s\n',output_folder);
    if(~isfolder(output_folder))
        mkdir(output_folder);
    end
    close all;
    
    %Data Parsed. Now plotting.
    fig_line_plot = figure(1);
    
    x_index = 0:255;
    [f_temp_all,x_index] = ksdensity(channel_data,x_index);
    plot(x_index,f_temp_all,'-ko','LineWidth',2,'MarkerSize',1); hold on; %Black
    legend_char{1}=strcat('All:',32,'[',num2str(min(channel_data(:)),'%2.2f'),',',num2str(max(channel_data(:)),'%2.2f'),'], Mean:',32,num2str(mean(channel_data(:)),'%2.2f'));
    legend_index =2;
    temp = f_temp_all;
    if(~isempty(channel_data_manual))
        x_index = 0:255;        
        [f_temp_manual,x_index] = ksdensity(channel_data_manual,x_index);
        plot(x_index,f_temp_manual,'-b*','LineWidth',2,'MarkerSize',1); %Blue
        legend_char{legend_index}=strcat('Manual GMM:',32,'[',num2str(min(channel_data_manual(:)),'%2.2f'),',',num2str(max(channel_data_manual(:)),'%2.2f'),'], Mean:',32,num2str(mean(channel_data_manual(:)),'%2.2f'));
        legend_index = legend_index+1;
        temp=[temp,f_temp_manual];
    end   
    
    if(~isempty(channel_data_automated))
        x_index = 0:255;
        [f_temp_automated,x_index] = ksdensity(channel_data_automated,x_index);
        plot(x_index,f_temp_automated,'-r+','LineWidth',2,'MarkerSize',1); %Red
        legend_char{legend_index}=strcat(threshold_type_print,':',32,'[',num2str(min(channel_data_automated(:)),'%2.2f'),',',num2str(max(channel_data_automated(:)),'%2.2f'),'], Mean:',32,num2str(mean(channel_data_automated(:)),'%2.2f'));
        legend_index = legend_index+1;
        temp=[temp,f_temp_automated];
    end
    



    
    temp = temp(:);
    y_min = 0.9*min(temp);
    y_max = 1.1*max(temp);







    title({strcat(kit_name_print,':',32,strrep(strrep(slideID,'_','-'),'-20x',''),':-','Mean Cell Intensities'); strrep(phen_name,'_',' ')});
    ylabel('PDF');
    xlabel('Mean Cell Intensities');
    legend(legend_char);
    grid on;


    axes_lim=[0 255 double(y_min) double(y_max)];
    axis(axes_lim);


    plot_file_name = [output_folder 'Mean_intensity_comparison_' phen_name];


    output_jpg_name = strcat(plot_file_name,'.jpg');
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.



    print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');
    fprintf('Saving the plot to \n%s\n',output_jpg_name);

    axes_lim=[0 50 double(y_min) double(y_max)];
    axis(axes_lim);


    output_jpg_name = strcat(plot_file_name,'_zoom_50.jpg');
    print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');


    axes_lim=[0 100 double(y_min) double(y_max)];
    axis(axes_lim);


    output_jpg_name = strcat(plot_file_name,'_zoom_100.jpg');
    print(fig_line_plot, '-djpeg',output_jpg_name, '-r400');
    fprintf('Saving the plot to \n%s\n',output_jpg_name);


    close all;

end
%Function to compute PDF of top fraction percentage of pixels in cropped images
%INPUT
%kit_name: Name of kit to defined the phenotype.
%channel_name: Name of channels  according the kit
%path: Path to all the images in the given channel.
%fraction: fraction to sample.
%path_to_save: path to save the plots.
% is_mean: flag to check if we need to take mean
% do_background_removal: flag to do background remvoal
%
%OUTPUT
%pixel_list:  sampled pixels.

% Steps:
% 1) Load the multiplex image. Access the channel according channel_id.
% 2) Save the grayscale image
% 3) repeat 1 and 2 for all image.
% 4) Sample the top fraction of pixels
% 5) Return sampled images


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function pixel_list =compute_top_pixel_pdf(kit_name,channel_name,path,fraction, path_to_save,is_mean,do_background_removal,disk_radius)

%     kit_name=strrep(kit_name,'_','-');
    kit_name=extractAfter(kit_name,'_');
    channel_name_title=strrep(channel_name,'_',':->');


    fprintf('Kit :  %s.\n', kit_name);
    fprintf('Channel :  %s.\n', channel_name);
    fprintf('Percentage :  %d.\n', 100*fraction);
    fprintf('Path to save :  %s.\n', path_to_save);

    file_list = dir(path);

    pixel_list=[];
    for i=3:length(file_list)
        full_image_name= char(strcat(path,filesep,file_list(i).name));

        if(contains(full_image_name,'gray.tif'))
            image_gray=  imread(full_image_name);
            if(do_background_removal)
                function_params.type='tophat';
                function_params.disk_radius=disk_radius;
%                 function_params.smooth=0.5;
                function_params.smooth=0;
                image_gray = remove_background(image_gray,function_params);
                
            end
            full_mask_name= char(strcat(path,filesep,file_list(i+1).name));

            fprintf('Gray: %s, Mask: %s \n',file_list(i).name,file_list(i+1).name);

            image_bw=  logical(imread(full_mask_name));
            image_gray_masked = image_gray(image_bw);
            X = double(sort(image_gray_masked(:)));
            if(is_mean)
                pixel_list = [pixel_list;mean(X)];
            else
                index = 1:length(X);
                index = index>(1-fraction)*length(X);
                sampled_image = X(index);
                pixel_list = [pixel_list;sampled_image];
            end
        end
    end

    
    
    %PDF plots
    fig_pdf=figure();
    x_lim_min = min(pixel_list)-1;
    x_lim_max = max(pixel_list)+1;
    %x_index = x_lim_min:x_lim_max;
    x_index = 0:256;
    [pdf_intensity x_index ] = ksdensity(pixel_list,x_index);

    plot(x_index,pdf_intensity,'-bo','LineWidth',2,'MarkerSize',2); hold on;
    ylabel('PDF');
    
    if(is_mean)
        title({strcat('Mean Cell Intensities ');strcat(kit_name,32, ' Kit:- ',channel_name_title,',',32,'Range:[',num2str(x_lim_min+1,'%2.2f'),',', num2str(x_lim_max-1,'%2.2f'),']')});
        xlabel('Mean Cell Intensities');
    else
        title({strcat('Top ', 32, num2str(100*fraction,'%d'),32, '% Pixel Intensities');strcat(kit_name,32, ' Kit:- ',channel_name_title,',',32,'Range:[',num2str(x_lim_min+1,'%d'),',', num2str(x_lim_max-1,'%d'),']')});
        xlabel('Pixel Intensities');
    end
    grid on;
    %     x_min = x_lim_min;
    %     x_max = x_lim_max*1.1;
    if(~is_mean)
        x_min = 0;
        x_max = 256;
        y_min = 0.9*min(pdf_intensity);
        y_max = 1.1*max(pdf_intensity);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);

        x_ticks_list = [x_lim_min+1:20:x_lim_max];
        xticks(x_ticks_list);

    end



    if(is_mean)
        print(fig_pdf, '-djpeg',strcat(path_to_save,kit_name,'_',channel_name,'_mean_cell_intensity_pdf.jpg'), '-r400' );        
        save(strcat(path_to_save,kit_name,'_',channel_name,'_mean_cell_intensity_pdf_data.mat'), 'x_index','pdf_intensity', 'x_lim_min', 'x_lim_max', 'pixel_list','kit_name','channel_name','-v7.3' );
    else
        print(fig_pdf, '-djpeg',strcat(path_to_save,kit_name,'_',channel_name,'_top_',num2str(100*fraction,'%d'),'_percent_intensity_pdf.jpg'), '-r400' );
        save(strcat(path_to_save,kit_name,'_',channel_name,'_top_',num2str(100*fraction,'%d'),'_percent_intensity_pdf_data.mat'), 'x_index','pdf_intensity', 'x_lim_min', 'x_lim_max', 'pixel_list','kit_name','channel_name','-v7.3' );
    end
    
    close all;
    %Histogram plots
    
    fig_histogram=figure();

    x_lim_min = min(pixel_list)-1;
    x_lim_max = max(pixel_list)+1;
    %x_index = x_lim_min:x_lim_max;
    %h=histogram(pixel_list,'BinLimits',[x_lim_min,x_lim_max],'BinWidth',1);
    h=histogram(pixel_list,'BinLimits',[0,256],'BinWidth',1);
    ylabel('Count');
    
    if(is_mean)
        title({strcat('Mean Cell Intensities ');strcat(kit_name,32, ' Kit:- ',channel_name_title,',',32,'Range:[',num2str(x_lim_min+1,'%2.2f'),',', num2str(x_lim_max-1,'%2.2f'),']')});
        xlabel('Mean Cell Intensities');
    else
        title({strcat('Top ', 32, num2str(100*fraction,'%d'),32, '% Pixel Intensities');strcat(kit_name,32, ' Kit:- ',channel_name_title,',',32,'Range:[',num2str(x_lim_min+1,'%d'),',', num2str(x_lim_max-1,'%d'),']')});
        xlabel('Pixel Intensities');
    end

    grid on;
    
    if(~is_mean)
        x_min = 0;
        x_max = 256;
        y_min = 0.9*min(h.Values);
        y_max = 1.1*max(h.Values);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);
        x_ticks_list = [x_lim_min+1:20:x_lim_max];
        xticks(x_ticks_list);
    end
    
    if(is_mean)
        print(fig_histogram, '-djpeg',strcat(path_to_save,kit_name,'_',channel_name,'_mean_cell_intensity_histogram.jpg'), '-r400' );
        save(strcat(path_to_save,kit_name,'_',channel_name,'_mean_cell_intensity_histogram_data.mat'), 'h', 'x_lim_min', 'x_lim_max', 'pixel_list','kit_name','channel_name','-v7.3');
    else
        print(fig_histogram, '-djpeg',strcat(path_to_save,kit_name,'_',channel_name,'_top_',num2str(100*fraction,'%d'),'_percent_intensity_histogram.jpg'), '-r400' );
        save(strcat(path_to_save,kit_name,'_',channel_name,'_top_',num2str(100*fraction,'%d'),'_percent_intensity_histogram_data.mat'), 'h', 'x_lim_min', 'x_lim_max', 'pixel_list','kit_name','channel_name','-v7.3');
    end
    close all;
end
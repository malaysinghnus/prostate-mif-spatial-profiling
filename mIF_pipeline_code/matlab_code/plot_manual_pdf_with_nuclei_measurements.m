%Function to plot nuclei intensity statistics:area, and mean intensities in various channels. Also the same plots with thresholds according to top fraction data and mean cell intensity
% Steps:
% 1) Load the Max, Mean, and Min intensity, Area data.
% 2) Compute PDF using ksdensity() function
% 3) Plot the PDFs.
% 4) Save the PDF to jpg and mat files


%INPUT
% path_to_save: Path to save the plots individual images wise plots
% slideID: Used to define the filename of plots.
% nuclei_Measurements_all: Grayscale image nuclei measurements using regionprops
% channel_names: Name of channels according to the kit.
% manual_kit_information: Pdf informatiin for all the kits
% kit_index: index to use in manual_kit_information for the given kit
% merged_measurements: merged measurement from previous images
% qptiff_folder_path: path to save the plots and mat file for  manual and
% image plots
%OUTPUT
% Plots are saved to locaiton "path_to_save" and "qptiff_folder_path"
% merged_measurements: merged measurement from previous set of images

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function merged_measurements= plot_manual_pdf_with_nuclei_measurements(path_to_save,slideID, nuclei_Measurements_all,channel_names,manual_kit_information, kit_index, merged_measurements,qptiff_folder_path)
      

    slideID=strrep(slideID,'_','-');

    
    %  sampled_mean_index =  sort(datasample(s,1:length(all_mean_data),int16(0.5*length(all_mean_data)),'Replace',false));
    %  sampled_mean_data = all_mean_data(sampled_mean_index);
    
    %     sampled_mean_index =  sort(datasample(random_stream_generator,1:length(all_mean_data),int16(0.25*length(all_mean_data)),'Replace',false)); % This sequence remains the same for all channels.
    %     sampled_mean_index =  sort(datasample(random_stream_generator,1:length(all_mean_data),10000,'Replace',false)); % This sequence remains the same for all channels.



    
    nuclei_Measurements = nuclei_Measurements_all{length(nuclei_Measurements_all)};
% 
%     for channel_index=1:max_channel
%         random_stream_generator = RandStream('mlfg6331_64');
%         all_mean_data = [nuclei_Measurements{channel_index}.MeanIntensity];
%         num_samples = min(10000, length(all_mean_data));
%         nuclei_Measurements{channel_index} =datasample(random_stream_generator,nuclei_Measurements{channel_index} ,num_samples,'Replace',false);
%     end
    
    
%     nuclei_Measurements_all{length(nuclei_Measurements_all)} = nuclei_Measurements; % Just put the  num_samples nuclei for long term
        
    
   all_mean_data = [nuclei_Measurements{1}.MeanIntensity];
   merged_measurements{1} = [merged_measurements{1},all_mean_data];
    
    for channel_index=1:4
        close all;
        fig_pdf = figure();

        x_index = 0:255;
        pdf_manual =manual_kit_information{kit_index(channel_index)}.pdf_intensity;
        pdf_manual =pdf_manual(:);


        all_mean_data = [nuclei_Measurements{channel_index+1}.MeanIntensity];
        merged_measurements{channel_index+1} = [merged_measurements{channel_index+1},all_mean_data];
%         merged_measurements{i+1} = [merged_measurements{i+1},all_mean_data(sampled_mean_index)];

        X = double(all_mean_data(:));
        [pdf_all x_index ] = ksdensity(X,x_index);
        pdf_all = pdf_all(:);


        [~,peak_all] = max(pdf_all);
        [~,peak_manual] = max(pdf_manual);

        interval_range = sort([peak_all peak_manual]);

        if(peak_all>peak_manual)
            interval_range = [0 255];
        end


        equalPDF = fnzeros(spline(x_index,pdf_all-pdf_manual),interval_range);

        equalPDF = equalPDF(:);
        if(isempty(equalPDF))
            interval_range = [0 255];
            equalPDF = fnzeros(spline(x_index,pdf_all-pdf_manual),interval_range);
            equalPDF = equalPDF(:);
        end
        
        if(isempty(equalPDF))
            equalPDF_point = uint8(255);
        else
            equalPDF_point = uint8(equalPDF(1));
        end
        temp = [pdf_manual,pdf_all];
        temp = temp(:);
        y_min = 0.9*min(temp);
        y_max = 1.1*max(temp);

        plot(x_index,pdf_all,':k+','LineWidth',2,'MarkerSize',2); hold on;
        plot(x_index,pdf_manual,'-bo','LineWidth',2,'MarkerSize',2);
        title({strcat('Mean Cell Intensities');strcat(channel_names{channel_index+1},',',32,'Range:[',num2str(min(X),'%2.2f'),',', num2str(max(X),'%2.2f'),'], crossing at',32, num2str(equalPDF_point,'%d'))});
        ylabel('PDF');
        xlabel('Mean Cell Intensity'); 
        legend({'All Cells';'Positive Cells'})
        grid on;

        axes_lim=[0 255 double(y_min) double(y_max)];
        axis(axes_lim);
        print(fig_pdf, '-djpeg',strcat(path_to_save,slideID,'_',strrep(channel_names{channel_index+1},filesep,'-'),'_mean_cell_intensity_pdf_with_manual_crop.jpg'), '-r400' );

        axes_lim=[0 1.1*interval_range(2) double(y_min) double(y_max)]; %To see the crossing
        axis(axes_lim);
        print(fig_pdf, '-djpeg',strcat(path_to_save,slideID,'_',strrep(channel_names{channel_index+1},filesep,'-'),'_mean_cell_intensity_pdf_with_manual_crop_zoomed.jpg'), '-r400' );
       
        save(strcat(path_to_save,slideID,'_',strrep(channel_names{channel_index+1},filesep,'-'),'_mean_cell_intensity_pdf_with_manual_crop_data.mat'),...
            'y_min', 'y_max','pdf_manual','x_index',  'axes_lim',...
            '-v7.3' );
        close all;
    end

    %Now plot the pdf's together
    %Case 1 Merged PDF using all images and manually cropped nuclei
    for channel_index = 2:5

        x_index = 0:255;
        pdf_manual =manual_kit_information{kit_index(channel_index-1)}.pdf_intensity;
        pdf_manual =pdf_manual(:);

        X = double( merged_measurements{channel_index} );
        X = X(:); 
        [pdf_all x_index ] = ksdensity(X,x_index);
        pdf_all = pdf_all(:);

        [~,peak_all] = max(pdf_all);
        [~,peak_manual] = max(pdf_manual);

        interval_range = sort([peak_all peak_manual]);

        if(peak_all>peak_manual)
            interval_range = 0:255;
        end

%         equalPDF = fnzeros(spline(x_index,pdf_all-pdf_manual),interval_range);
%         equalPDF = equalPDF(:);
%         equalPDF_point = uint8(equalPDF(1));

        temp = [pdf_manual,pdf_all];
        temp = temp(:);
        y_min = 0.9*min(temp);
        y_max = 1.1*max(temp);

        fig_pdf=figure(channel_index);
        plot(x_index,pdf_all,':k+','LineWidth',2,'MarkerSize',2); hold on;
        plot(x_index,pdf_manual,'-bo','LineWidth',2,'MarkerSize',2);

        title({strcat('All Merged Mean Cell Intensities   #Images:',num2str(length(nuclei_Measurements_all),'%d'));strcat(channel_names{channel_index},',',32,'Range:[',num2str(min(X),'%2.2f'),',', num2str(max(X),'%2.2f'),']')});
        ylabel('PDF');
        xlabel('Mean Cell Intensity');
        legend({'All Cells';'Positive Cells'})
        grid on;

        axes_lim=[0 1.1*interval_range(2) double(y_min) double(y_max)]; %To see the crossing
        axis(axes_lim);
        print(fig_pdf, '-djpeg',strcat(qptiff_folder_path,strrep(channel_names{channel_index},filesep,'-'),'_all_merged_mean_cell_intensity_pdf_with_manual_crop_',num2str(length(nuclei_Measurements_all),'%d'), '_image_zoomed.jpg'), '-r400' );

        axes_lim=[0 255 double(y_min) double(y_max)];
        axis(axes_lim);
        print(fig_pdf, '-djpeg',strcat(qptiff_folder_path,strrep(channel_names{channel_index},filesep,'-'),'_all_merged_mean_cell_intensity_pdf_with_manual_crop_',num2str(length(nuclei_Measurements_all),'%d'), '_image.jpg'), '-r400' );
        save(strcat(qptiff_folder_path,strrep(channel_names{channel_index},filesep,'-'),'_all_merged_mean_cell_intensity_pdf_with_manual_crop_',num2str(length(nuclei_Measurements_all),'%d'), '_image_data.mat'),...
            'y_min', 'y_max','pdf_manual','x_index','channel_index','interval_range', 'axes_lim', ...
            '-v7.3' );
        close all;
    end

    %Case 2 All individual PDFs using all images and manually cropped nuclei

    for channel_index = 2:5

        fig_pdf=figure(channel_index);
        %         y_min =1;
        y_max =0;
        for index = 1:length(nuclei_Measurements_all)

            nuclei_Measurements =nuclei_Measurements_all{index};

            x_index = 0:255;

            X = double([ nuclei_Measurements{channel_index}.MeanIntensity] );
            X = X(:);

            [pdf_all x_index ] = ksdensity(X,x_index);
            pdf_all = pdf_all(:);

            plot(x_index,pdf_all,'LineWidth',1,'MarkerSize',1); hold on;
            %             temp = [y_min, pdf_all];
            %             temp = temp(:);
            %             y_min = min(temp);
            %
            temp = [y_max; pdf_all];
            temp = temp(:);
            y_max = max(temp);
            pdf_all_list{index} = pdf_all;
        end

        pdf_manual =manual_kit_information{kit_index(channel_index-1)}.pdf_intensity;
        pdf_manual =pdf_manual(:);

        plot(x_index,pdf_manual,'-bo','LineWidth',2,'MarkerSize',2);
        title({strcat('All Individual Mean Cell Intensities.  #Images:',num2str(length(nuclei_Measurements_all),'%d') );channel_names{channel_index}});
        ylabel('PDF');
        xlabel('Mean Cell Intensity');
        grid on;
        print(fig_pdf, '-djpeg',strcat(qptiff_folder_path,strrep(channel_names{channel_index},filesep,'-'),'_all_individual_mean_cell_intensity_pdf_with_manual_crop_',num2str(length(nuclei_Measurements_all),'%d'), '_image.jpg'), '-r400' );


        axes_lim=[0 100 0 1.1*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        print(fig_pdf, '-djpeg',strcat(qptiff_folder_path,strrep(channel_names{channel_index},filesep,'-'),'_all_individual_mean_cell_intensity_pdf_with_manual_crop_',num2str(length(nuclei_Measurements_all),'%d'), '_image_zoomed.jpg'), '-r400' );

        axes_lim=[0 50 0 1.1*double(y_max)]; %To see all the pdfs in detail
        axis(axes_lim);
        print(fig_pdf, '-djpeg',strcat(qptiff_folder_path,strrep(channel_names{channel_index},filesep,'-'),'_all_individual_mean_cell_intensity_pdf_with_manual_crop_',num2str(length(nuclei_Measurements_all),'%d'), '_image_zoomed_50.jpg'), '-r400' );

        save(strcat(qptiff_folder_path,strrep(channel_names{channel_index},filesep,'-'),'_all_individual_mean_cell_intensity_pdf_with_manual_crop_',num2str(length(nuclei_Measurements_all),'%d'), '_image_data.mat'),...
            'y_max','pdf_manual','x_index','channel_index','pdf_all_list','axes_lim', ...
            '-v7.3' );
        close all;
    end
    
end
%Script to compute PDF for top X% pixels in manually cropped data
% It uses compute_top_pixel_pdf();
% This script generates input folder names and pass it to compute_top_pixel_pdf()
% It also saves the sampled pixels to mat files.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
% clear all;clc;
clc;close all;

tStart = tic;


folder_path_list = ["D:\codes\Multiplex_Ultivue\representative_nuclei_batch_3_top_hat_21\02_processed_gray_scale_and_mask\";...
    "D:\codes\Multiplex_Ultivue\representative_nuclei_top_hat_21\02_processed_gray_scale_and_mask\";...
    "D:\codes\Multiplex_Ultivue\representative_nuclei_batch_3_top_hat_31\02_processed_gray_scale_and_mask\";...
    "D:\codes\Multiplex_Ultivue\representative_nuclei_top_hat_31\02_processed_gray_scale_and_mask\"];
for  f_i=1:length(folder_path_list)
    folder_path = char(folder_path_list(f_i));
    path_list = dir(folder_path);
    
    if(contains(folder_path,'_21'))
        disk_radius = 21;
    end
    if(contains(folder_path,'_31'))
        disk_radius = 31;
    end
    
    fraction=1;
    for i=3:length(path_list)% PDL1, PD1, Tact
        root_infolder= strcat(path_list(i).folder,filesep,path_list(i).name);
        if(isfolder(root_infolder))
            infolder = strcat(root_infolder,filesep);
            sub_path_list = dir(infolder);
            for j=3:length(sub_path_list)
                sub_infolder = strcat(sub_path_list(j).folder,filesep,sub_path_list(j).name,filesep);
                fprintf('In Folder :  %s \n', sub_infolder);
                %                 output_mat_file_name = [folder_path path_list(i).name '_' extractAfter(sub_path_list(j).name,3) '_top_' num2str(100*fraction,'%d'),'_percent.mat'];
                reduced_image= compute_top_pixel_pdf(path_list(i).name,extractAfter(sub_path_list(j).name,3),sub_infolder,fraction,folder_path, true,true,disk_radius);
                %                 save(output_mat_file_name, 'reduced_image','-v7.3');
            end
        end
    end
    
    
    for fraction = [1,0.4,0.3,0.2,0.1,0.05,0.03,0.02,0.01]
        for i=3:length(path_list)% PD1, PDL1, Tact
            root_infolder= strcat(path_list(i).folder,filesep,path_list(i).name);
            if(isfolder(root_infolder))
                infolder = strcat(root_infolder,filesep);
                sub_path_list = dir(infolder);
                for j=3:length(sub_path_list)
                    sub_infolder = strcat(sub_path_list(j).folder,filesep,sub_path_list(j).name,filesep);
                    fprintf('In Folder :  %s \n', sub_infolder);
                    %                  output_mat_file_name = [folder_path path_list(i).name '_' extractAfter(sub_path_list(j).name,3) '_top_' num2str(100*fraction,'%d'),'_percent.mat'];
                    reduced_image= compute_top_pixel_pdf(path_list(i).name,extractAfter(sub_path_list(j).name,3),sub_infolder,fraction,folder_path, false,true,disk_radius);
                    %                  save(output_mat_file_name, 'reduced_image','-v7.3');
                end
            end
        end
    end
    
    % Code for plotting the channels together
    close all;
    
    mat_file_list_CD3 = dir([folder_path '*CD3_mean*pdf*.mat']);
    
    for index =1:length(mat_file_list_CD3)
        
        in_mat_file_list = strcat(folder_path,filesep, mat_file_list_CD3(index).name);
        load(in_mat_file_list, 'x_index','pdf_intensity', 'x_lim_min', 'x_lim_max', 'pixel_list','kit_name','channel_name');
        CD3_x_index{index} = x_index;
        CD3_pdf_intensity{index} = pdf_intensity;
        CD3_x_lim_min{index} = x_lim_min;
        CD3_x_lim_max{index} = x_lim_max;
        CD3_pixel_list{index} = pixel_list;
        CD3_kit_name{index} = kit_name;
        CD3_channel_name{index} = channel_name;
    end
    
    mat_file_list_panCK = dir([folder_path '*panCK*_mean*pdf*.mat']);
    
    for index =1:length(mat_file_list_panCK)
        
        in_mat_file_list = strcat(folder_path,filesep, mat_file_list_panCK(index).name);
        load(in_mat_file_list, 'x_index','pdf_intensity', 'x_lim_min', 'x_lim_max', 'pixel_list','kit_name','channel_name');
        panCK_SOX10_x_index{index} = x_index;
        panCK_SOX10_pdf_intensity{index} = pdf_intensity;
        panCK_SOX10_x_lim_min{index} = x_lim_min;
        panCK_SOX10_x_lim_max{index} = x_lim_max;
        panCK_SOX10_pixel_list{index} = pixel_list;
        panCK_SOX10_kit_name{index} = kit_name;
        panCK_SOX10_channel_name{index} = channel_name;
    end
    
    
    
    
    figure_CD3= figure(1);
    y_vec= [CD3_pdf_intensity{1},CD3_pdf_intensity{2}];
    y_min = 0.9*min(y_vec(:));
    y_max = 1.1*max(y_vec(:));
    plot(CD3_x_index{1},CD3_pdf_intensity{1},'-bo','LineWidth',2,'MarkerSize',2); hold on;
    plot(CD3_x_index{2},CD3_pdf_intensity{2},':k+','LineWidth',2,'MarkerSize',2);
    grid on;
    legend(CD3_kit_name);
    xlabel('Mean Cell Intensities');
    ylabel('PDF');
    title('CD3 Mean Cell Intensities Across PD1 and Tact Kits');
    axes_lim=[0 256 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_CD3, '-djpeg',strcat(folder_path,'Combined_CD3_PD1_Tact_mean_cell_intensity_pdf.jpg'), '-r400' );
    
    axes_lim=[0 150 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_CD3, '-djpeg',strcat(folder_path,'Combined_CD3_PD1_Tact_mean_cell_intensity_pdf_zoomed_150.jpg'), '-r400' );
    
    axes_lim=[0 100 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_CD3, '-djpeg',strcat(folder_path,'Combined_CD3_PD1_Tact_mean_cell_intensity_pdf_zoomed_100.jpg'), '-r400' );
    
    axes_lim=[0 50 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_CD3, '-djpeg',strcat(folder_path,'Combined_CD3_PD1_Tact_mean_cell_intensity_pdf_zoomed_050.jpg'), '-r400' );
    
    
    
    
    
    figure_panCK_SOX10= figure(2);
    
    y_vec= [panCK_SOX10_pdf_intensity{1},panCK_SOX10_pdf_intensity{2},panCK_SOX10_pdf_intensity{3}];
    y_min = 0.9*min(y_vec(:));
    y_max = 1.1*max(y_vec(:));
    
    plot(panCK_SOX10_x_index{1},panCK_SOX10_pdf_intensity{1},'-bo','LineWidth',2,'MarkerSize',2); hold on;
    plot(panCK_SOX10_x_index{2},panCK_SOX10_pdf_intensity{2},':k+','LineWidth',2,'MarkerSize',2);
    plot(panCK_SOX10_x_index{3},panCK_SOX10_pdf_intensity{3},':r*','LineWidth',2,'MarkerSize',2);
    grid on;
    legend(panCK_SOX10_kit_name);
    xlabel('Mean Cell Intensities');
    ylabel('PDF');
    title('panCK-SOX10 Mean Cell Intensities Across PDL1, PD1, and Tact Kits');
    
    axes_lim=[0 256 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_panCK_SOX10, '-djpeg',strcat(folder_path,'Combined_panCK_SOX10_PDL1_PD1_Tact_mean_cell_intensity_pdf.jpg'), '-r400' );
    
    axes_lim=[0 150 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_panCK_SOX10, '-djpeg',strcat(folder_path,'Combined_panCK_SOX10_PDL1_PD1_Tact_mean_cell_intensity_pdf_zoomed_150.jpg'), '-r400' );
    
    axes_lim=[0 100 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_panCK_SOX10, '-djpeg',strcat(folder_path,'Combined_panCK_SOX10_PDL1_PD1_Tact_mean_cell_intensity_pdf_zoomed_100.jpg'), '-r400' );
    
    axes_lim=[0 50 double(y_min) double(y_max)];
    axis(axes_lim);
    print(figure_panCK_SOX10, '-djpeg',strcat(folder_path,'Combined_panCK_SOX10_PDL1_PD1_Tact_mean_cell_intensity_pdf_zoomed_050.jpg'), '-r400' );
    
    close all;
    
end


tEnd = toc(tStart);
fprintf('Done in %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));


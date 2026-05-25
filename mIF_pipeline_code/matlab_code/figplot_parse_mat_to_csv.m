%Script to parse all mats and save to CSV in manual plots
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function figplot_parse_mat_to_csv(num_sample_target,base_path)

    tStart_all=tic;       

%     base_path = 'C:\manuscript_figure_package\manual_method_plots';
    path_to_save_PDL1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),filesep,'PDL1\');
    path_to_save_PD1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),filesep,'PD1\');
    path_to_save_Tact = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),filesep,'Tact\');    
    
    folder_name = path_to_save_PDL1; %strcat(path,filesep, 'PDL1',filesep);
    if(isfolder(folder_name))
        mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*_image_data.mat']);
        parse_mat_to_csv_manual_crop(folder_name,mat_list);
    
    end
    
    folder_name = path_to_save_PD1; %strcat(path,filesep, 'PD1',filesep);
    if(isfolder(folder_name))
        mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*_image_data.mat']);
        parse_mat_to_csv_manual_crop(folder_name,mat_list);
    end
    
    folder_name = path_to_save_Tact;  %strcat(path,filesep, 'Tact',filesep);
    if(isfolder(folder_name))
        mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*_image_data.mat']);
        parse_mat_to_csv_manual_crop(folder_name,mat_list);
    end
    
    tEnd_all = toc(tStart_all);
    fprintf('Done. time taken (hh:mm::ss) %s.\n',convert_tic_to_time(tEnd_all));

end
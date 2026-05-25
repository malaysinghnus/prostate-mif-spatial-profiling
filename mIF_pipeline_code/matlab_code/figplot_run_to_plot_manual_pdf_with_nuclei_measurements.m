%Function to plot nuclei intensity statistics along with manual cropped nuclei measurements.

% Steps:
%1) Read the Mat file
%2) Read the tiles after watershed. Combine them to DAPI_mask for use with compute_qupath_feature()
%3) Define threshold_list and qptiff_folder_path according to input file.

% All rights reserved, Malay Singh, A*STAR, BII, CVPD 2022

% clear all;clc;close all
% clc;close all;

%INPUT
% min_index and max_index: Range of the slides to be processed
%OUTPUT
% Plots are saved to location same as original qptiff.
function figplot_run_to_plot_manual_pdf_with_nuclei_measurements(min_index,num_sample_target,batch_id,manual_folder_path,base_path)
    tStart = tic;
    
    % E:\codes\Multiplex_Ultivue\representative_nuclei\02_processed_gray_scale_and_mask\


    path_to_save_PDL1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),filesep,'PDL1\');
    path_to_save_PD1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),filesep,'PD1\');
    path_to_save_Tact = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),filesep,'Tact\');

    
    if(~isfolder(path_to_save_PDL1))
        mkdir(path_to_save_PDL1);    
    end


    if(~isfolder(path_to_save_PD1))
        mkdir(path_to_save_PD1);
    end
    
    if(~isfolder(path_to_save_Tact))
        mkdir(path_to_save_Tact);
    end
    
    
    manual_path_list = dir(manual_folder_path);
    
    pdf_counter =1;
    for index=3:length(manual_path_list)% PDL1, PD1, Tact
        root_infolder= strcat(manual_path_list(index).folder,filesep,manual_path_list(index).name);
        if(isfolder(root_infolder))
            infolder = strcat(root_infolder,filesep);
            sub_path_list = dir(infolder);
            for j=3:length(sub_path_list)
                sub_infolder = strcat(sub_path_list(j).folder,filesep,sub_path_list(j).name,filesep);
                fprintf('In Folder : %s \n', sub_infolder);
                manual_kit_information{pdf_counter}.kit_name = extractAfter(manual_path_list(index).name,'_');
                manual_kit_information{pdf_counter}.channel_name = extractAfter(sub_path_list(j).name,3);
                manual_kit_information{pdf_counter}.channel_index =j-1;
                manual_kit_information{pdf_counter}.pdf_intensity =compute_mean_pixel_pdf(sub_infolder);
                pdf_counter = pdf_counter+1;
            end
        end
    end
    
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
%     
%     folder_path = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_Nov_2019\';
%     out_folder_path_watershed = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_watershed_Nov_2019';
%     out_folder_path_combined = 'D:\codes\Multiplex_Ultivue\global_nuclei_mask_combined_Nov_2019';
    
    path_list = dir(folder_path);
    
    merged_measurements_pd1{1} =[];
    merged_measurements_pd1{2} =[];
    merged_measurements_pd1{3} =[];
    merged_measurements_pd1{4} =[];
    merged_measurements_pd1{5} =[];
    
    merged_measurements_pdl1{1} =[];
    merged_measurements_pdl1{2} =[];
    merged_measurements_pdl1{3} =[];
    merged_measurements_pdl1{4} =[];
    merged_measurements_pdl1{5} =[];
    
    
    merged_measurements_tact{1} =[];
    merged_measurements_tact{2} =[];
    merged_measurements_tact{3} =[];
    merged_measurements_tact{4} =[];
    merged_measurements_tact{5} =[];
    
    slide_counter_pdl1=1;
    slide_counter_pd1=1;
    slide_counter_tact=1;
    
    for index=min_index:min(max_index,length(path_list))
        infolder = strcat(path_list(index).folder,filesep,path_list(index).name);
    
        if(isfolder(infolder))
    
            tStart_iter = tic;
    
            outfolder = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);
    
            fprintf('In Folder : %s index=%d/%d\n', infolder,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder : %s \n',outfolder);
            fprintf('Out Combined Folder : %s \n',outfolder_combined);
   
            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_combined,root_folder,batch_id);
    
            if(contains(outfolder_combined,'PDL1'))
    
                kit_index = 1:4;
%                 kit_name = 'pd-l1';
%                 qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S2_PDL1_Nov_2019\';
    
            end
            if(contains(outfolder_combined,'PD1'))
                kit_index = 5:8;
%                 kit_name = 'pd-1';
%                 qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S3_PD1_Nov_2019\';
            end
    
            if(contains(outfolder_combined,'Tact'))
                kit_index = 9:12;
%                 kit_name = 't-act';
%                 qptiff_folder_path ='D:\codes\Multiplex_Ultivue\Prostate_S4_Tact_Nov_2019\';
            end
    
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
    
            if(isfile(output_mat_file_name))
    
                fprintf('Reading MAT file %s with kit %s in folder:\n%s\n' ,output_mat_file_name, kit_name, path_to_qptiff);
    
                load(output_mat_file_name, 'nuclei_Measurements','channel_names','kit_name');
    
                fprintf('Reading MAT with kit %s in folder:\n%s\n' , kit_name, path_to_qptiff);
    
                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                VPIO = VectraPolarisIO(imds.Files{1}) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                qptiff_name =imds.Files{1};
    
                for channel_index=1:VPIO.Filters.Nchannel
                    nuclei_Measurements_temp = nuclei_Measurements{channel_index};
                    %Sample the nuclei objects here
                    random_stream_generator = RandStream('mlfg6331_64');
                    all_mean_data = [nuclei_Measurements_temp.MeanIntensity];
                    num_samples = min(num_sample_target, length(all_mean_data));
                    nuclei_Measurements_sampled{channel_index} =datasample(random_stream_generator,nuclei_Measurements_temp,num_samples,'Replace',false); %Sampled nuclei measurements
                end
                fprintf('Reading MAT file done...\n');
    
    
                tStart_plot = tic;
                fprintf('Plotting Image Statistics.\n');  
    
    
    
                if(contains(outfolder_combined,'PDL1'))
                    nuclei_Measurements_all_pdl1{slide_counter_pdl1} = nuclei_Measurements_sampled;
                    slide_counter_pdl1 =slide_counter_pdl1+1;
                    % merged_measurements_pdl1=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_qptiff,slideID, nuclei_Measurements_all_pdl1,channel_names,manual_kit_information, kit_index,merged_measurements_pdl1,qptiff_folder_path);
                    merged_measurements_pdl1=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_save_PDL1,slideID, nuclei_Measurements_all_pdl1,channel_names,manual_kit_information, kit_index,merged_measurements_pdl1,path_to_save_PDL1);
                    save(strcat(path_to_save_PDL1,'Sampled_measurements_PDL1_',num2str(num_sample_target),'.mat'),...
                        'merged_measurements_pdl1' );
    
    
                end
    
                if(contains(outfolder_combined,'PD1'))
                    nuclei_Measurements_all_pd1{slide_counter_pd1} = nuclei_Measurements_sampled;
                    slide_counter_pd1 =slide_counter_pd1+1;
                    % merged_measurements_pd1=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_qptiff,slideID, nuclei_Measurements_all_pd1,channel_names,manual_kit_information, kit_index,merged_measurements_pd1,qptiff_folder_path);
                    merged_measurements_pd1=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_save_PD1,slideID, nuclei_Measurements_all_pd1,channel_names,manual_kit_information, kit_index,merged_measurements_pd1,path_to_save_PD1);
                    save(strcat(path_to_save_PD1,'Sampled_measurements_PD1_',num2str(num_sample_target),'.mat'),...
                        'merged_measurements_pd1' );    
                end
    
                if(contains(outfolder_combined,'Tact'))
                    nuclei_Measurements_all_tact{slide_counter_tact} = nuclei_Measurements_sampled;
                    slide_counter_tact =slide_counter_tact+1;
                    % merged_measurements_tact=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_qptiff,slideID, nuclei_Measurements_all_tact,channel_names,manual_kit_information, kit_index,merged_measurements_tact,qptiff_folder_path);
                    merged_measurements_tact=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_save_Tact,slideID, nuclei_Measurements_all_tact,channel_names,manual_kit_information, kit_index,merged_measurements_tact,path_to_save_Tact);    
                    save(strcat(path_to_save_Tact,'Sampled_measurements_Tact_',num2str(num_sample_target),'.mat'),...
                        'merged_measurements_tact');
    
                end
       
    
                tEnd_plot= toc(tStart_plot);
                %fprintf('Time taken to plot nuclei measurements %d hours %d minutes and %2.2f seconds\n', floor(tEnd_plot/3600),floor(rem(tEnd_plot,3600)/60), rem(tEnd_plot,60));
                fprintf('Time taken to plot nuclei measurements :- %s\n',convert_tic_to_time(tEnd_plot));
    
    
    
                tEnd_iter_full = toc(tStart_iter);
                % fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
                fprintf('Time taken for one image is : %s for slide %s \n\n',convert_tic_to_time(tEnd_iter_full),slideID);
                clear nuclei_Measurements_temp nuclei_Measurements gray_channel nuclei_Measurements_sampled
            end
        end
    end
    tEnd = toc(tStart);
    
    % fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
    fprintf('Time taken for for all image :- %s\n\n',convert_tic_to_time(tEnd));
end
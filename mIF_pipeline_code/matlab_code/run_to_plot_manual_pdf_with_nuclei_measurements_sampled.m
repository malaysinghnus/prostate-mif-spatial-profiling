%Function to plot nuclei intensity statistics along with manual cropped nuclei measurements.

% Steps:
%1) Read the Mat file
%2) Read the tiles after watershed. Combine them to DAPI_mask for use with compute_qupath_feature()
%3) Define threshold_list and qptiff_folder_path according to input file.

% All rights reserved, Malay Singh, A*STAR, BII, CVPD 2022

%INPUT
% min_index and max_index: Range of the slides to be processed
%OUTPUT
function run_to_plot_manual_pdf_with_nuclei_measurements_sampled(min_index,num_sample_target,batch_id,manual_folder_path,base_path,num_images)
    tStart = tic;    
    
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
    
    path_list = dir(folder_path);
    
    
    
    clear sample_list
    valid_list_PDL1 = [];
    valid_list_PD1 = [];
    valid_list_Tact = [];
    
    
    %Get list of images
    
    for index=min_index:min(max_index,length(path_list))
        infolder = strcat(path_list(index).folder,filesep,path_list(index).name);
        if(isfolder(infolder))
%             outfolder = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);
            
            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_combined,root_folder,batch_id);
            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            output_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat'];
    
            if(isfile(output_mat_file_name))
                if(contains(outfolder_combined,'PDL1'))
                    valid_list_PDL1 = [valid_list_PDL1,index];
                end
                if(contains(outfolder_combined,'PD1'))
                    valid_list_PD1 = [valid_list_PD1,index];
                end
                if(contains(outfolder_combined,'Tact'))
                    valid_list_Tact = [valid_list_Tact,index];
                end
            end
        end
    end

    sample_list = generate_minibatches(batch_id,valid_list_PDL1,valid_list_PD1,valid_list_Tact,num_images );
    
    %Run for each minibatch
    for sample_index = 1:length(sample_list)
     
    
        path_to_save_PDL1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),'_minibatch_',num2str(sample_index,'%d'),filesep,'PDL1\');
        path_to_save_PD1 = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),'_minibatch_',num2str(sample_index,'%d'),filesep,'PD1\');
        path_to_save_Tact = strcat(base_path,filesep,'n_',num2str(num_sample_target,'%d'),'_minibatch_',num2str(sample_index,'%d'),filesep,'Tact\');
    
    
        if(~isfolder(path_to_save_PDL1))
            mkdir(path_to_save_PDL1);
        end
        if(~isfolder(path_to_save_PD1))
            mkdir(path_to_save_PD1);
        end
    
        if(~isfolder(path_to_save_Tact))
            mkdir(path_to_save_Tact);
        end
    
        index_list = sample_list{sample_index};
    
        slide_counter_pdl1=1;
        slide_counter_pd1=1;
        slide_counter_tact=1;
        
        clear nuclei_Measurements_all_pdl1 nuclei_Measurements_all_pd1 nuclei_Measurements_all_tact
    
    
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
    
    
        for index=index_list  %min_index:min(max_index,length(path_list))
    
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
                end
                if(contains(outfolder_combined,'PD1'))
                    kit_index = 5:8;
                end
    
                if(contains(outfolder_combined,'Tact'))
                    kit_index = 9:12;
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
                        merged_measurements_pdl1=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_save_PDL1,slideID, nuclei_Measurements_all_pdl1,channel_names,manual_kit_information, kit_index,merged_measurements_pdl1,path_to_save_PDL1);
                        save(strcat(path_to_save_PDL1,'Sampled_measurements_PDL1_',num2str(num_sample_target),'.mat'),...
                            'merged_measurements_pdl1' );   
                    end
    
                    if(contains(outfolder_combined,'PD1'))
                        nuclei_Measurements_all_pd1{slide_counter_pd1} = nuclei_Measurements_sampled;
                        slide_counter_pd1 =slide_counter_pd1+1;
                        merged_measurements_pd1=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_save_PD1,slideID, nuclei_Measurements_all_pd1,channel_names,manual_kit_information, kit_index,merged_measurements_pd1,path_to_save_PD1);
                        save(strcat(path_to_save_PD1,'Sampled_measurements_PD1_',num2str(num_sample_target),'.mat'),...
                            'merged_measurements_pd1' );
                    end
    
                    if(contains(outfolder_combined,'Tact'))
                        nuclei_Measurements_all_tact{slide_counter_tact} = nuclei_Measurements_sampled;
                        slide_counter_tact =slide_counter_tact+1;
                        merged_measurements_tact=figplot_plot_manual_pdf_with_nuclei_measurements(path_to_save_Tact,slideID, nuclei_Measurements_all_tact,channel_names,manual_kit_information, kit_index,merged_measurements_tact,path_to_save_Tact);
                        save(strcat(path_to_save_Tact,'Sampled_measurements_Tact_',num2str(num_sample_target),'.mat'),...
                            'merged_measurements_tact');
    
                    end
    
                    tEnd_plot= toc(tStart_plot);
    
                    fprintf('Time taken to plot nuclei measurements :- %s\n',convert_tic_to_time(tEnd_plot));
    
    
                    tEnd_iter_full = toc(tStart_iter);
                    fprintf('Time taken for one image is : %s for slide %s \n\n',convert_tic_to_time(tEnd_iter_full),slideID);
                    clear nuclei_Measurements_temp nuclei_Measurements gray_channel nuclei_Measurements_sampled
                end
            end
        end
        tEnd = toc(tStart);
    
        %parse mat to csv
        folder_name = path_to_save_PDL1;
        if(isfolder(folder_name))
            mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*_image_data.mat']);
            parse_mat_to_csv_manual_crop(folder_name,mat_list);
    
        end

        folder_name = path_to_save_PD1;
        if(isfolder(folder_name))
            mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*_image_data.mat']);
            parse_mat_to_csv_manual_crop(folder_name,mat_list);
        end
    
        folder_name = path_to_save_Tact;
        if(isfolder(folder_name))
            mat_list= dir([folder_name '*all_merged_mean_cell_intensity_pdf_with_manual_crop_*_image_data.mat']);
            parse_mat_to_csv_manual_crop(folder_name,mat_list);
        end
    end
    fprintf('Time taken for for all image :- %s\n\n',convert_tic_to_time(tEnd));
end
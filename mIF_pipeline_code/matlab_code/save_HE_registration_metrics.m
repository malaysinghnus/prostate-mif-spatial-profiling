%Function to save thumbnail of  QPTIFF images for a given patient for QC
%Tophat 27 sigma 2 images are processed.%
% %INPUT
% slideID: slide ID
% output_path: output plot file
% path_to_qptiff_HE: HE QPTIFF path
% path_to_qptiff_PDL1: PDL1 QPTIFF path
% path_to_qptiff_PD1: PD1 QPTIFF path
% path_to_qptiff_Tact: Tact QPTIFF path
% final_result_class_index_uint8: HE prediction map
% MagnificationIndex: Magnification Index for regustration

%OUTPUT
% row_index: Registration metatdata for consolidation

function row_time = save_HE_registration_metrics(slideID,output_folder_path_mag,path_to_qptiff_HE,path_to_qptiff_PDL1,path_to_qptiff_PD1,path_to_qptiff_Tact,final_result_class_index_uint8,MagnificationIndex,mat_file_name,times,output_PDL1, output_PD1, output_Tact)

    close all;
    tStart = tic;
    channel_index=1;

    fprintf('Slide ID: %s\n\n',slideID);
    fprintf('HE image:  %s \n',path_to_qptiff_HE);
    fprintf('PDL1 image:  %s \n',path_to_qptiff_PDL1);
    fprintf('PD1 image:  %s \n',path_to_qptiff_PD1);
    fprintf('Tact image:  %s \n\n',path_to_qptiff_Tact);

    if(~isfile(path_to_qptiff_PDL1)||~isfile(path_to_qptiff_PD1)||~isfile(path_to_qptiff_Tact)||~isfile(path_to_qptiff_HE))
        %             fprintf('Not found');
        fprintf('Not found PDL1 image:  %s \n',path_to_qptiff_PDL1);
        fprintf('Not found PD1 image:  %s \n',path_to_qptiff_PD1);
        fprintf('Not found Tact image:  %s \n\n',path_to_qptiff_Tact);
        fprintf('Not found HE image:  %s \n\n',path_to_qptiff_HE);

    else

        tStart_iter_r = tic;


        if(~isfile(mat_file_name))

            kit_name = 'H&E';
            VPIO_HE = VectraPolarisIO(path_to_qptiff_HE) ;
            VPIO_HE.Filters.Markers = VPIO_HE.filter2marker(kit_name,VPIO_HE.Filters.Name) ;
            channel_index_list = 1:VPIO_HE.Filters.Nchannel;
            fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_HE);
            IDX = VPIO_HE.Indexes.Channels{channel_index}(MagnificationIndex);
            channel_names{channel_index} = VPIO_HE.Filters.Markers{channel_index};
            fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
            HE_image = VPIO_HE.read(IDX);
            

            fprintf('Computing global mask\n');
            MASK_HE = generate_global_mask(HE_image,kit_name);

            tEnd_iter_r = toc(tStart_iter_r);
            fprintf('Total Time taken  for  generating global mask for %s is %d hours %d minutes and %2.2f seconds for slides. \n', path_to_qptiff_HE, floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
            tStart_iter_r = tic;

            kit_name = 'pd1';
            VPIO_PD1 = VectraPolarisIO(path_to_qptiff_PD1) ;
            VPIO_PD1.Filters.Markers = VPIO_PD1.filter2marker(kit_name,VPIO_PD1.Filters.Name) ;
            channel_index_list = 1:VPIO_PD1.Filters.Nchannel;
            fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_PD1);
            IDX = VPIO_PD1.Indexes.Channels{channel_index}(MagnificationIndex);
            channel_names{channel_index} = VPIO_PD1.Filters.Markers{channel_index};
            fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
            PD1_image = VPIO_PD1.read(IDX);
            fprintf('Computing global mask\n');
            MASK_PD1 = generate_global_mask(PD1_image,kit_name);

            tEnd_iter_r = toc(tStart_iter_r);
            fprintf('Total Time taken  for  generating global mask for %s is %d hours %d minutes and %2.2f seconds for slides. \n', path_to_qptiff_PD1, floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
            tStart_iter_r = tic;

            kit_name = 'pdl1';
            VPIO_PDL1 = VectraPolarisIO(path_to_qptiff_PDL1) ;
            VPIO_PDL1.Filters.Markers = VPIO_PDL1.filter2marker(kit_name,VPIO_PDL1.Filters.Name) ;
            channel_index_list = 1:VPIO_PDL1.Filters.Nchannel;
            fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_PDL1);
            IDX = VPIO_PDL1.Indexes.Channels{channel_index}(MagnificationIndex);
            channel_names{channel_index} = VPIO_PDL1.Filters.Markers{channel_index};
            fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
            PDL1_image = VPIO_PDL1.read(IDX);
            fprintf('Computing global mask\n');
            MASK_PDL1 = generate_global_mask(PDL1_image,kit_name);

            tEnd_iter_r = toc(tStart_iter_r);
            fprintf('Total Time taken  for  generating global mask for %s is %d hours %d minutes and %2.2f seconds for slides. \n', path_to_qptiff_PDL1, floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));
            tStart_iter_r = tic;

            kit_name = 'Tact';
            VPIO_Tact = VectraPolarisIO(path_to_qptiff_Tact) ;
            VPIO_Tact.Filters.Markers = VPIO_Tact.filter2marker(kit_name,VPIO_Tact.Filters.Name) ;
            channel_index_list = 1:VPIO_Tact.Filters.Nchannel;
            fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_Tact);
            IDX = VPIO_Tact.Indexes.Channels{channel_index}(MagnificationIndex);
            channel_names{channel_index} = VPIO_Tact.Filters.Markers{channel_index};
            fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});
            Tact_image = VPIO_Tact.read(IDX);
            fprintf('Computing global mask\n');

            MASK_Tact = generate_global_mask(Tact_image,kit_name);
            save(mat_file_name,'MASK_Tact','MASK_PD1','MASK_PDL1','MASK_HE','PDL1_image','PD1_image','HE_image','Tact_image','-v7.3');

            tEnd_iter_r = toc(tStart_iter_r);
            fprintf('Total Time taken  for  generating global mask for %s is %d hours %d minutes and %2.2f seconds for slides. \n', path_to_qptiff_Tact, floor(tEnd_iter_r/3600),floor(rem(tEnd_iter_r,3600)/60), rem(tEnd_iter_r,60));

        else
            load(mat_file_name,'MASK_Tact','MASK_PD1','MASK_PDL1','MASK_HE','PDL1_image','PD1_image','HE_image','Tact_image');

        end

        HE_image_gray = rgb2gray(HE_image);
        im = imcomplement(HE_image_gray);
        imask = and(MASK_HE,imbinarize(im));
        HE_image_otsu = HE_image_gray.*uint8(imask);

        % Governed by Magnification
        output_folder_path_mag_slide = strcat(output_folder_path_mag, filesep,slideID,filesep);
        if(~isfolder(output_folder_path_mag_slide))
            mkdir(output_folder_path_mag_slide);
            fprintf('Creating folder:\n%s\n',output_folder_path_mag_slide);
        end
        %
        mask_folder = strcat(output_folder_path_mag_slide,filesep,'Masks',filesep);
        if(~isfolder(mask_folder))
            mkdir(mask_folder);
        end

        path =strcat(output_folder_path_mag_slide,'01_',slideID,'_S1_HE_20x_low_res.tif');
        if(~isfile(path))
            imwrite(HE_image_gray.*uint8(MASK_HE),path);
        end

        path = strcat(output_folder_path_mag_slide,'01_',slideID,'_S1_HE_20x_low_res_otsu.tif');
        if(~isfile(path))
            imwrite(HE_image_otsu,path);
        end

        path =strcat(output_folder_path_mag_slide, '02_',slideID,'_S2_PDL1_20x_low_res.tif');
        if(~isfile(path))
            imwrite(imadjust(PDL1_image.*uint8(MASK_PDL1)),path);
        end

        path = strcat(output_folder_path_mag_slide,'03_',slideID,'_S3_PD1_20x_low_res.tif');
        if(~isfile(path))

            imwrite(imadjust(PD1_image.*uint8(MASK_PD1)),path);
        end

        path =strcat(output_folder_path_mag_slide,'04_',slideID,'_S4_Tact_20x_low_res.tif');
        if(~isfile(path))
            imwrite(imadjust(Tact_image.*uint8(MASK_Tact)),path);
        end

        path =strcat(mask_folder,'01_',slideID,'_S1_HE_20x_low_res_mask.tif');
        if(~isfile(path))
            imwrite(MASK_HE,path);
        end

        path =strcat(mask_folder,'01_',slideID,'_S1_HE_20x_low_res_otsu_mask.tif');
        if(~isfile(path))
            imwrite(imask,path);
        end

        path=strcat(mask_folder,'02_',slideID,'_S2_PDL1_20x_low_res_mask.tif');
        if(~isfile(path))
            imwrite(MASK_PDL1,path);
        end

        path =strcat(mask_folder,'03_',slideID,'_S3_PD1_20x_low_res_mask.tif');
        if(~isfile(path))
            imwrite(MASK_PD1,path);
        end

        path =strcat(mask_folder,'04_',slideID,'_S4_Tact_20x_low_res_mask.tif');
        if(~isfile(path))
            imwrite(MASK_Tact,path);
        end

        tEnd_slide_base = toc(tStart);

        %Now do registration
        %list of tif annotation files (Corrected)

        tStart_reg = tic;

        resized_size=size(HE_image_otsu);

        for prediction_index = 0:6
            %             Index 1 – Stroma
            %             Index 2 – Normal
            %             Index 3,4,5 – G3, G4, G5
            %             Index 6 – Unknown
            %             Index 0 - Background
            switch   prediction_index
                case 0
                    className  = 'HE_all';
                case 1
                    className  = 'HE_Stroma';
                case 2
                    className  = 'HE_Normal';
                case 3
                    className  = 'HE_G3';
                case 4
                    className  = 'HE_G4';
                case 5
                    className  = 'HE_G5';
                case 6
                    className  = 'HE_Unknown';
            end

            annotation_name = strcat('_Prediction_',className);

            resized_tif_name =strcat(output_folder_path_mag_slide,'05_',slideID,annotation_name,'_low_res.tif');
            if(~isfile(resized_tif_name))
                if(prediction_index==0)
                    mask = final_result_class_index_uint8>0;
                else
                    mask = final_result_class_index_uint8==prediction_index;
                end
                if(sum(mask(:))>0)
                    resized_mask = imresize(mask,resized_size);

                    [d1,d2]= size(final_result_class_index_uint8);
                    [d3,d4]= size(resized_mask);

                    fprintf('%s Mask dim %d x %d, Resized mask dim %d x %d\n',className,d1,d2,d3,d4);
                    fprintf('Saving resized mask to:\n %s\n',resized_tif_name);
                    imwrite(resized_mask,resized_tif_name);
                else
                    fprintf('No prediction for: %s, Skipping..\n',className);
                end
            end

        end
        fprintf('All resized mask saved.\nNow Registration for all predictions...\n');
        [tic_reg, initial_MI_reg,initial_MSE_reg, final_MI_reg,final_MSE_reg]=  save_HE_registration_metric_single_case(output_folder_path_mag_slide,slideID,output_PDL1, output_PD1, output_Tact,  path_to_qptiff_PDL1,path_to_qptiff_PD1,path_to_qptiff_Tact);

        tEnd_reg = toc(tStart_reg);


        %Add entry to table
        row_time{1} = slideID;
        row_time{2} = times;
        row_time{3} = MagnificationIndex;
        row_time{4} = 'Prediction_HE_all';
        row_time{5} = convert_tic_to_time(tEnd_slide_base);
        row_time{6} = convert_tic_to_time(tEnd_reg);
        row_time{7} = convert_tic_to_time(tEnd_slide_base+ tEnd_reg);

        row_time{8} = convert_tic_to_time(tic_reg(3)); %PDL1
        row_time{9} = convert_tic_to_time(tic_reg(2)); %PD1
        row_time{10} = convert_tic_to_time(tic_reg(1)); %Tact

        row_time{11} = double(initial_MI_reg(3)); %PDL1
        row_time{12} = double(initial_MI_reg(2)); %PD1
        row_time{13} = double(initial_MI_reg(1)); %Tact
        row_time{14} = double(initial_MSE_reg(3)); %PDL1
        row_time{15} = double(initial_MSE_reg(2)); %PD1
        row_time{16} = double(initial_MSE_reg(1)); %Tact

        row_time{17} = double(final_MI_reg(3)); %PDL1
        row_time{18} = double(final_MI_reg(2)); %PD1
        row_time{19} =double( final_MI_reg(1)); %Tact
        row_time{20} = double(final_MSE_reg(3)); %PDL1
        row_time{21} = double(final_MSE_reg(2)); %PD1
        row_time{22} = double(final_MSE_reg(1)); %Tact

    end
    tEnd = toc(tStart);
    fprintf('HE registration and visualization time taken : %s\n',convert_tic_to_time(tEnd));
end
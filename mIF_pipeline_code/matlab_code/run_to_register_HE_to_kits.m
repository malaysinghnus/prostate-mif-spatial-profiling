%Function to do run registration HE to PDL1/PD1/Tact
%Tophat 27 sigma 2 images are processed.
%
%INPUT
%batch_id: Batch ID for the data
%pattern: slideID of slides to process
% MagnificationIndex: MagnificationIndex for registration

%OUTPUT
% Saved to location same as original  HE qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_to_register_HE_to_kits(batch_id, pattern,MagnificationIndex, area_threshold_method)
    
    tStart = tic;
    
    % output_folder_path='D:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
    output_folder_path='Z:\Malay_workspace\codes\Multiplex_Ultivue\HE_prediction_merging_data_20210311\';
    
    
    % qptiff_folder_path_HE = 'D:\Malay_Analysis_Prostate\Prostate_S1_HE_Nov_2019\';
    qptiff_folder_path_HE = 'Z:\Malay_workspace\codes\Multiplex_Ultivue\Prostate_S1_HE_Nov_2019\';
    
    
    
    times = 2^(MagnificationIndex-1);
    
    output_folder_path_mag = strcat(output_folder_path, 'By_',num2str(times,'%d'),filesep);
    
    
    channel_index=1;
    fprintf('Magnification Index:%d\nTimes:%d\nFolder:%s\n\n',MagnificationIndex,times,output_folder_path_mag);
    
    if(~isfolder(output_folder_path_mag))
        mkdir(output_folder_path_mag);
        fprintf('Creating folder:\n%s\n',output_folder_path_mag);
    end
    
     
    min_index=3;
    
%     [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);
    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths_for_manual_mean(batch_id);
    
    path_list = dir(folder_path);
    
    if(~isempty(pattern))
    
        %Selecting the patients for analysis.
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list =  all_index(contains(name_list(:),pattern));
    
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end
    
    for index= index_list
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);
    
        if(isfolder(infolder_from_qupath))
    
            tStart_iter = tic;
    
            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);
    
            fprintf('\n\nIn Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);
    
%             [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);
            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path_for_manual_mean(outfolder_tile_combined,root_folder,batch_id);
    
    
            path_to_qptiff_PD1 = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;
            %             slideID = extractBefore(slideID,'_S');
    
            %             fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff_PD1,slideID);
            slide_meta_data = get_slide_meta_data(slideID,kit_name);
    
    
%             [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
%             [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
%             [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
%     

            [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path_for_manual_mean('PDL1',root_folder,batch_id);
            [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path_for_manual_mean('PD1',root_folder,batch_id);
            [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path_for_manual_mean('Tact',root_folder,batch_id);
    

            
    
            path_to_qptiff_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'.qptiff');
            output_path =  strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_all_kit_thumbnail_QC.jpg');
    
            mat_file_name = strcat(output_folder_path_mag, filesep,extractBefore(slideID,'_S'),'_mask.mat');
    
    
    
            if(isfile(output_path)) %Means the images have been matched
    
                path_to_qptiff_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),'.qptiff');
                path_to_qptiff_PD1  = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,slideID,'.qptiff');
                path_to_qptiff_Tact  = strcat(qptiff_folder_path_Tact,filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),'.qptiff');
    
    
                output_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,'output', filesep);
                output_PD1  = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,'output', filesep);
                output_Tact  = strcat(qptiff_folder_path_Tact,filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),filesep,'output', filesep);
    
    
                path_to_mat_HE  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'.mat');
                path_to_mat_HE_uint8  = strcat(qptiff_folder_path_HE,filesep,strrep(slideID,'_S3_PD1','_S1_HE'),filesep,strrep(slideID,'_S3_PD1','_S1_HE'),'_unit8.mat');
    
                path_to_DAPI_PDL1  = strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,'output',filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),'_DAPI_mask_low_res.tif');
                path_to_DAPI_PD1 = strcat(qptiff_folder_path_PD1,filesep,slideID,filesep,'output',filesep,path_list(index).name,'_DAPI_mask_low_res.tif');
                path_to_DAPI_Tact  = strcat(qptiff_folder_path_Tact,filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),filesep,'output',filesep,strrep(slideID,'_S3_PD1','_S4_Tact'),'_DAPI_mask_low_res.tif');
    
             
                mat_out_name =[output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'Alignment_PDL1_Transformation.mat'];
    
                fprintf("Slide: %s\n",slideID);
                fprintf("QPTIFF HE:\n%s\n",path_to_qptiff_HE);
                fprintf("Alignment Mat\n%s\n",mat_out_name);
                %                 fprintf("HE MAT:\n%s\n",path_to_mat_HE);
                %                 fprintf("HE uint8 MAT:\n%s\n",path_to_mat_HE_uint8);
                fprintf("QPTIFF PDL1:\n%s\n",path_to_qptiff_PDL1);
                %                 fprintf("QPTIFF PD1:\n%s\n",path_to_qptiff_PD1);
                %                 fprintf("QPTIFF Tact:\n%s\n",path_to_qptiff_Tact);
                %                 fprintf("PDL1:\n%s\n",path_to_DAPI_PDL1);
                %                 fprintf("PD1:\n%s\n",path_to_DAPI_PD1);
                %                 fprintf("Tact:\n%s\n",path_to_DAPI_Tact);
    
                if(~isfile(path_to_qptiff_HE))
                    fprintf('Check File: %s\n',path_to_qptiff_HE);
                    continue;
                end
    
    
                if(~isfile(mat_out_name))
                    fprintf('Check File: %s\n',mat_out_name);
                    continue;
                end
    
    
    
    
                if(isfile(mat_out_name))
    
                    load(mat_out_name,'Transformation');
    
    
                end
                fprintf('Registration Transformation Matrix:  \n' );
                Transformation.T
    
                % super low resolution image alignment.
                %By Laurent
                ResizeCoef = 0.2 ;
    
    
                Transformation_full_res = Transformation;
                Transformation_full_res.T(3,1) = Transformation_full_res.T(3,1)*times/ResizeCoef;
                Transformation_full_res.T(3,2) = Transformation_full_res.T(3,2)*times/ResizeCoef;   
       
                fprintf('Registration Transformation Matrix at full resolution:  \n' );
                Transformation_full_res.T
    
                save([output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'Alignment_PDL1_Transformation_full_res.mat'],'Transformation_full_res','-v7.3');
       
    
                kit_name = 'H&E';
                VPIO_HE = VectraPolarisIO(path_to_qptiff_HE) ;
                VPIO_HE.Filters.Markers = VPIO_HE.filter2marker(kit_name,VPIO_HE.Filters.Name) ;
                channel_index_list = 1:VPIO_HE.Filters.Nchannel;
                fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_HE);
    
                HE_IDX_low_res = VPIO_HE.Indexes.Channels{channel_index}(MagnificationIndex);
                HE_IDX_full_res = VPIO_HE.Indexes.Channels{channel_index}(1);
    
                channel_names{channel_index} = VPIO_HE.Filters.Markers{channel_index};
                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,HE_IDX_low_res, channel_index,channel_names{channel_index});
                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,HE_IDX_full_res, channel_index,channel_names{channel_index});
    
    
                kit_name = 'pdl1';
                VPIO_PDL1 = VectraPolarisIO(path_to_qptiff_PDL1) ;
                VPIO_PDL1.Filters.Markers = VPIO_PDL1.filter2marker(kit_name,VPIO_PDL1.Filters.Name) ;
                channel_index_list = 1:VPIO_PDL1.Filters.Nchannel;
                fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_PDL1);
                PDL1_IDX_low_res = VPIO_PDL1.Indexes.Channels{channel_index}(MagnificationIndex);
                PDL1_IDX_full_res = VPIO_PDL1.Indexes.Channels{channel_index}(1);
                channel_names{channel_index} = VPIO_PDL1.Filters.Markers{channel_index};
                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,PDL1_IDX_low_res, channel_index,channel_names{channel_index});
                fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,PDL1_IDX_full_res, channel_index,channel_names{channel_index});
    
                target_WSI_prediction_size= [VPIO_PDL1.ImSize(1:2)];
                Ly = target_WSI_prediction_size(1);
                Lx = target_WSI_prediction_size(2);    
    
                tStart_read = tic;    
                PDL1_image_low_res = VPIO_PDL1.read(PDL1_IDX_low_res);
                PDL1_image_full_res = VPIO_PDL1.read(PDL1_IDX_full_res);
    
                tEnd = toc(tStart_read);
                fprintf('Time taken to read PDL1 is %s\n',convert_tic_to_time(tEnd));
    
                tStart_read = tic;
    
                HE_image_full_res = VPIO_HE.read(HE_IDX_full_res);
                HE_image_low_res = VPIO_HE.read(HE_IDX_low_res);
    
    
                tEnd = toc(tStart_read);
                fprintf('Time taken to read HE is %s\n',convert_tic_to_time(tEnd));
    
                [d1,d2]= size(PDL1_image_low_res);
                [d3,d4]= size(PDL1_image_full_res);
                fprintf('% PDL1  dims Low Res  %d x %d, Full Res dim %d x %d\n',d1,d2,d3,d4);
    
    
                [d1,d2]= size(HE_image_low_res);
                [d3,d4]= size(HE_image_full_res);
    
                fprintf('HE  dims Low Res  %d x %d, Full Res dim %d x %d\n',d1,d2,d3,d4);
    
                %Case 1: low res
    
    
                tStart_warp = tic;
    
                % resize both
                thumbref = imresize(PDL1_image_low_res,ResizeCoef,'nearest') ;
                thumbmov = imresize(HE_image_low_res,ResizeCoef,'nearest') ;
    
    
                fixedRef = imref2d(size(thumbref));
                movingRef = imref2d(size(thumbmov));  
    
    
                thumbaligned = imwarp(thumbmov, movingRef, Transformation, 'OutputView', fixedRef, 'SmoothEdges', true);
    
    
                % resize back  the aligned mask
                HE_image_low_res_Aligned = imresize(thumbaligned,(1./ResizeCoef),'nearest') ;
    
    
                [d1,d2]= size(HE_image_low_res_Aligned);
                fprintf('HE_image_low_res_Aligned  dims Low Res  %d x %d \n',d1,d2);
    
                tEnd = toc(tStart_warp);
                fprintf('Time taken to warp HE image at low resolution is %s\n',convert_tic_to_time(tEnd));
    
    
                %Case 2: full res       
                tStart_warp = tic;    
    
                fixedRef = imref2d(size(PDL1_image_full_res));
                movingRef = imref2d(size(HE_image_full_res));
    
    
    
                HE_image_full_res_Aligned = imwarp(HE_image_full_res, movingRef, Transformation_full_res, 'OutputView', fixedRef, 'SmoothEdges', true);
    
    
                [d1,d2]= size(HE_image_full_res_Aligned);
                fprintf('HE_image_full_res_Aligned  dims Low Res  %d x %d \n',d1,d2);
    
    
    
                %                 HE_image_full_res_Aligned_save = imresize(HE_image_full_res_Aligned,size(HE_image_low_res_Aligned),'nearest') ;
                HE_image_full_res_Aligned_save = imresize(HE_image_full_res_Aligned,1/times,'nearest') ;
    
                [d1,d2]= size(HE_image_full_res_Aligned_save);
                fprintf('HE_image_full_res_Aligned_save  dims Low Res  %d x %d \n',d1,d2);
    
                tEnd = toc(tStart_warp);
                fprintf('Time taken to warp HE image at high resolution is %s\n',convert_tic_to_time(tEnd));
    
                close all;
    
                tStart_fig = tic;
    
                hf = figure() ;
                hf.Color = [0 0 0] ;
                subplot(2,2,1);
                imshow(HE_image_low_res) ;
                title({strrep(strrep(slideID,'_S3_PD1','_S2_PDL1'),'_','-');'HE'},'Color','w','FontSize',7)
                axis equal;
                axis off;
    
                subplot(2,2,2);
    
                imshow(HE_image_low_res_Aligned) ;
                title({strrep(strrep(slideID,'_S3_PD1','_S2_PDL1'),'_','-');'HE' ;'Aligned at Low Res' },'Color','w','FontSize',7)
                axis equal;
                axis off;
    
                subplot(2,2,3);
    
                imshow(HE_image_full_res_Aligned_save) ;
                title({strrep(strrep(slideID,'_S3_PD1','_S2_PDL1'),'_','-');'HE' ;'Aligned at Full Res' },'Color','w','FontSize',7)
                axis equal;
                axis off;
    
    
                subplot(2,2,4);
    
                imshow(histeq(PDL1_image_low_res)) ;
                title({strrep(strrep(slideID,'_S3_PD1','_S2_PDL1'),'_','-');'PD-L1' ;'PD-L1 Reference image' },'Color','w','FontSize',7)
                axis equal;
                axis off;
    
    
                saveas(hf,[output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'HE_image_alignment_overview.tif']);
                close all;
                tEnd = toc(tStart_fig);
                fprintf('Time taken to save figures is %s\n',convert_tic_to_time(tEnd));
    
    
                tStart_tif = tic;
    
                out_tif_name  =[output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'HE_low_res.tif'];
                imwrite(HE_image_low_res,out_tif_name);
                out_tif_name  =[output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'HE_low_res_aligned.tif'];
                imwrite(HE_image_low_res_Aligned,out_tif_name);
                out_tif_name  =[output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'HE_full_res_aligned.tif'];
                imwrite(HE_image_full_res_Aligned_save,out_tif_name);
    
                tEnd = toc(tStart_tif);
                fprintf('Time taken to save tifs is %s\n',convert_tic_to_time(tEnd));
    
                tStart_cropping = tic;
    
                fprintf('Cropping aligned H&E image:- \n');
    
                fprintf('PDL1 Image: Lx=%d, Ly=%d\n',Lx,Ly);
    
                prediction_folder = [qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep, 'output' filesep];
                prediction_list = dir([prediction_folder '*_Prediction_*.tif']);
    
    
                %Loop over all Predictions
                for prediction_index =1:length(prediction_list)
                    if(contains(prediction_list(prediction_index).name,'cleaned'))
                        continue;
                    end
    
                    %         %Initialize grid xlim([-(0.01*Lx) Lx]); ylim([-(0.01*Ly)
                    %         Ly]);
                    prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
                    prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');

           
    
                    fprintf('Processing Prediction:- %s in file.\n%s\n',prediction_name,prediction_mask_file_name);
    
                    input_mat_file_name_scale_bar = strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),'_',prediction_name,'_box_data.mat');
                    output_tif_file_name = strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),'_',prediction_name,'_RGB.tif');
                    %                     output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg',strcat('_scalebar_',prediction_name,'_without_legend_zoom_RGB.tif'));
    
                    output_fig_file_name_scale_bar=strcat(qptiff_folder_path_PDL1,filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),filesep,strrep(slideID,'_S3_PD1','_S2_PDL1'),'_plot_ultivue_top_hat_27_rosin_non_zero_scalebar_',prediction_name,'_without_legend_zoom_RGB.tif');
    
                    prediction_mask_file_name_out = strrep(prediction_mask_file_name,'.tif','_cleaned.tif');
                    if(~isfile(prediction_mask_file_name_out))
                        %Read prediction mask    
                        prediction_mask_in = imread(prediction_mask_file_name);
    
                        %Clean prediction mask    
%                         prediction_mask = clean_prediction_mask(prediction_mask_in,area_threshold_method);
    
                        [chosen_threshold_value,chosen_method,chosen_area_mm, prediction_mask] = clean_prediction_mask(prediction_mask_in,area_threshold_method);
    
                        fprintf('Regions of %s thresholded using %s method at %d (pixels) for region area of %1.2f mm^2 \n\n',prediction_name,chosen_method,chosen_threshold_value,chosen_area_mm);
    
                        mem = whos('prediction_mask');
                        if(mem.bytes>(2^31-1))
                            write_big_tiff(prediction_mask,prediction_mask_file_name_out,1);
                        else
                            imwrite(prediction_mask, prediction_mask_file_name_out) ;
                        end
    
                    else
                        %Read cleaned prediction mask
                        fprintf('Reading cleaned prediction mask \n\n');    
                        prediction_mask = imread(prediction_mask_file_name_out);
                    end
    
    
                    if(~ isfile(output_fig_file_name_scale_bar))
                        fprintf('Check File: %s\n',output_fig_file_name_scale_bar);
                        continue;
                    end
    
                    if(~isfile(input_mat_file_name_scale_bar))
                        fprintf('Check File: %s\n',input_mat_file_name_scale_bar);
                        continue;

                    else
    
                        load(input_mat_file_name_scale_bar,'box_data');
                        fprintf('Box data %s x=%d y=%d w=%d h=%d \n',prediction_name,box_data.pos_x, box_data.pos_y, box_data.w,box_data.h);
    
                        x_min = max(box_data.pos_x -1,0);
                        x_max =  min(box_data.pos_x +box_data.w-2,Lx);
                        y_min =  max(box_data.pos_y -1,0);
                        y_max =  min(box_data.pos_y+box_data.h-2, Ly);
                        fprintf('Cropping region data is:  x_min=%d x_max=%d y_min=%d y_max=%d \n',x_min,x_max,y_min,y_max);
    
                        %[ box_data.pos_x box_data.pos_y box_data.w box_data.h]
                        HE_image_full_res_crop = imcrop(HE_image_full_res_Aligned, [x_min y_min box_data.w-1 box_data.h-1]);
    
                        mask_block = prediction_mask(y_min:y_max,x_min:x_max); %This is cropping in a way
    
                        ROI_color =[0.5 0.5 0.5]; %Grayish boundary
                        ROIboundary = xor(mask_block,imerode(mask_block,strel('disk',5))); % ROI boundary
                        ROIboundary = imdilate(ROIboundary,strel('disk',5));
    
                        size_block = [box_data.w box_data.h];
                        merged_color_image_RGB_scalebar =  HE_image_full_res_crop;
                        
                        mask_block_red = uint8(mask_block*255);
                        mask_block_green = uint8(mask_block*255);
                        mask_block_blue = uint8(mask_block*255);

                        if (size_block(1) >300)
                            merged_color_image_RGB_scalebar(((size_block(1)-20): (size_block(1)-15)),45:245,:) = 0; %black scale bar
                            merged_color_image_RGB_scalebar = insertText(merged_color_image_RGB_scalebar,[135, (size_block(1)-40)],'100um','AnchorPoint','center','boxopacity',0,'textcolor','black','FontSize',30);


                            mask_block_red(((size_block(1)-20): (size_block(1)-15)),45:245,:) = 0; %blue scale bar
                            mask_block_green(((size_block(1)-20): (size_block(1)-15)),45:245,:) = 0; %blue scale bar
                            mask_block_blue(((size_block(1)-20): (size_block(1)-15)),45:245,:) = 255; %blue scale bar

                            mask_block_bar=cat(3, uint8(mask_block_red), uint8(mask_block_green), uint8(mask_block_blue));
                            mask_block_bar = insertText(mask_block_bar,[135, (size_block(1)-40)],'100um','AnchorPoint','center','boxopacity',0,'textcolor','blue','FontSize',30);
                        end
                        
                        HE_image_full_res_crop = merged_color_image_RGB_scalebar;
                        
                        imwrite(merged_color_image_RGB_scalebar,output_tif_file_name);

                        merged_color_image_RGB_scalebar = imoverlay(merged_color_image_RGB_scalebar,ROIboundary,ROI_color);
%                         merged_color_image_RGB_scalebar = imoverlay(merged_color_image_RGB_scalebar,mask_block,ROI_color);
    
                        tif_out = strrep(output_tif_file_name,'.tif','_overlaid.tif');
                        imwrite(merged_color_image_RGB_scalebar,tif_out);

%                         figure(); imshow(mask_block);
%                         figure(); imshow(mask_block_bar);
                        tif_out = strrep(output_fig_file_name_scale_bar,'.tif','_mask.tif');
                        imwrite(mask_block_bar,tif_out);
    
                        if(isfile(output_fig_file_name_scale_bar))
                            PDL1_crop = imread(output_fig_file_name_scale_bar);

                            %                         [d1,d2]= size(PDL1_crop);
                            %                         fprintf('PDL1_crop  dims Low Res  %d x %d \n',d1,d2);
                            %                         [d1,d2]= size(ROIboundary);
                            %                         fprintf('ROIboundary  dims Low Res  %d x %d \n',d1,d2);
    
                            PDL1_crop_overlaid = imoverlay(PDL1_crop,ROIboundary,ROI_color);
                            %                         PDL1_crop_overlaid = imoverlay(PDL1_crop,mask_block,ROI_color);
    
    
                            tif_out = strrep(output_fig_file_name_scale_bar,'.tif','_overlaid.tif');
                            imwrite(PDL1_crop_overlaid,tif_out);    
    
                            close all;
                            hf1=figure(1);    
                            subplot(1,2,1);
                            imshow(merged_color_image_RGB_scalebar) ;
                            title(strrep(strcat(extractBefore(slideID,'_S'),':',32,'H&E:->',prediction_name,32,'Overlaid'),'_',' '));
                            subplot(1,2,2);
                            imshow(PDL1_crop_overlaid) ;
                            title(strrep(strcat(extractBefore(slideID,'_S'),':',32,'PD-L1:->',prediction_name,32,'Overlaid'),'_',' '));
                            %         Enlarge figure to full screen.
                            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                            saveas(hf1,[output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'HE_image_alignment_overview_' prediction_name '_overlaid.tif']);
                            close all;    
    
                            hf1=figure(1);    
                            subplot(1,2,1);
                            imshow(HE_image_full_res_crop) ;
                            title(strrep(strcat(extractBefore(slideID,'_S'),':',32,'H&E:->',prediction_name),'_',' '));    
                            subplot(1,2,2);    
                            imshow(PDL1_crop);
                            title(strrep(strcat(extractBefore(slideID,'_S'),':',32,'PD-L1:->',prediction_name),'_',' '));
                            %         Enlarge figure to full screen.
                            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                            saveas(hf1,[output_folder_path_mag filesep extractBefore(slideID,'_S') filesep 'Alignment_Results'  filesep 'HE_image_alignment_overview_' prediction_name '.tif']);    
                            close all;
                        end                           
    
                        clear box_data HE_image_full_res_cropHE_image_full_res_crop;
                    end
                end
                tEnd = toc(tStart_cropping);
                fprintf('Time taken to crop and save boxed tifs is %s\n',convert_tic_to_time(tEnd));   
                    close all;
            end
            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
            close all;
        end
    end  
    
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %s\n',convert_tic_to_time(tEnd));
end
%
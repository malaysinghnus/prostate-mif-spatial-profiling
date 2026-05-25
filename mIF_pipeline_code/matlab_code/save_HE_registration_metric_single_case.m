%Function to register HE to 3 kits and save all visualizations
% %INPUT
% P_input: low res masks folder
% output_path: output plot file
% path_to_qptiff_HE: HE QPTIFF path
% path_to_qptiff_PDL1: PDL1 QPTIFF path
% path_to_qptiff_PD1: PD1 QPTIFF path
% path_to_qptiff_Tact: Tact QPTIFF path
% final_result_class_index_uint8: HE prediction map
% MagnificationIndex: Magnification Index for regustration

%OUTPUT
% [tic_reg, initial_MI_reg,initial_MSE_reg, final_MI_reg,final_MSE_reg]:
% Registration metatdata for consolidation into CSV

% Prediction HE_HE2MF_Alignment is a function for the MASK ALIGNEMENT of  HE ANNOTATION at Low resolution  TO MF IMAGES.
% LAURENT GOLE MARCH 2020. All Rights Reserved.

%Edits by Malay SINGH March 2021 for HE Prediction Results.

function [tic_reg, initial_MI_reg,initial_MSE_reg, final_MI_reg,final_MSE_reg]=  save_HE_registration_metric_single_case(P_input,slideID,output_PDL1, output_PD1, output_Tact, path_to_qptiff_PDL1,path_to_qptiff_PD1,path_to_qptiff_Tact)

    % result output path
    P_output = [P_input filesep 'Alignment_Results'] ;
    if ~exist(P_output,'dir')
        mkdir(P_output)
    end

    % Loop over key here to have all masks alignments.
    KEY{1} = '_Tact_' ;
    KEY{2} = '_PD1_' ;
    KEY{3} = '_PDL1_' ;

    source_HE_mask_name = strcat(P_input,filesep,'Masks',filesep,'01_',slideID,'_S1_HE_20x_low_res_mask.tif');
    tic_reg  = zeros(3,1);
    initial_MI_reg  = zeros(3,1);
    initial_MSE_reg  = zeros(3,1);
    final_MI_reg  = zeros(3,1);
    final_MSE_reg  = zeros(3,1);


    % super low resolution image alignment.
    ResizeCoef = 0.2 ;


    Path_Annot_list = dir([P_input '*_Prediction_HE_*.tif']);

    for index = 1:numel(KEY)

        tStart_iter =tic;
        clear Transformation;




        switch lower(KEY{index}(2:end-1))
            case {'pdl1','pd-l1'}
                kit_name_print ='PDL1';
                destination_mask_name = strcat(P_input,filesep,'Masks',filesep,'02_',slideID,'_S2_PDL1_20x_low_res_mask.tif');
                destination_prefix = strcat(output_PDL1,filesep,slideID,'_S2_PDL1_20x');

                kit_name ='pdl1';
                VPIO = VectraPolarisIO(path_to_qptiff_PDL1) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_PDL1);
                target_WSI_prediction_size= [VPIO.ImSize(1:2)];


            case {'pd1','pd-1'}
                kit_name_print ='PD1';
                destination_mask_name = strcat(P_input,filesep,'Masks',filesep,'03_',slideID,'_S3_PD1_20x_low_res_mask.tif');
                destination_prefix = strcat(output_PD1,filesep,slideID,'_S3_PD1_20x');
                kit_name ='pd1';
                VPIO = VectraPolarisIO(path_to_qptiff_PD1) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_PD1);
                target_WSI_prediction_size= [VPIO.ImSize(1:2)];

            case {'tact','t-act'}
                kit_name_print ='Tact';
                destination_mask_name = strcat(P_input,filesep,'Masks',filesep,'04_',slideID,'_S4_Tact_20x_low_res_mask.tif');
                destination_prefix = strcat(output_Tact,filesep,slideID,'_S4_Tact_20x');
                kit_name ='tact';
                VPIO = VectraPolarisIO(path_to_qptiff_Tact) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                fprintf('QPTIFF Name:  %s\n' , path_to_qptiff_Tact);
                target_WSI_prediction_size= [VPIO.ImSize(1:2)];
        end



        imds = imageDatastore(P_input);
        % find index of each image based on name tag.
        % always take the HE as the moving Image, since that is the one that has the
        % annotation:
        idx_HE = (contains(imds.Files,'_HE_20x_low_res_otsu'));
        %seems decent with Otsu Threshold so keep it that way.
        idx_KEY = (contains(imds.Files,KEY{index}));
        %         idx_Annot = (contains(imds.Files,'_Annotation_'));
        %         idx_Annot = (contains(imds.Files,anotation_name));

        % PATH FOR THE IMAGES:
        Path_HE = imds.Files{idx_HE} ;
        Path_KEY = imds.Files{idx_KEY} ;


        % read ref image . % REF IMAGE IS one of the 3 Multiplex IMAGE
        image_Ref = imread(Path_KEY) ;
        % read moving image . WE WANT TO ALIGN THE ANNOTATION MASK ON TOP OF MULTIPLEX IMAGE
        image_Mov = imread(Path_HE) ;


        % resize both
        thumbref = imresize(image_Ref,ResizeCoef,'nearest') ;
        thumbmov = imresize(image_Mov,ResizeCoef,'nearest') ;


        % align using multimodal intensity rigid transformation.
        mat_out_name =[P_output filesep 'Alignment_' KEY{index}(2:end-1) '_Transformation.mat'];
        if(isfile(mat_out_name))

            load(mat_out_name,'Transformation');

        else

            [Transformation] = registerImages_rigid_multimodal(thumbmov,thumbref) ;
            save(mat_out_name,'Transformation','-v7.3');

        end

        fixedRef = imref2d(size(thumbref));
        movingRef = imref2d(size(thumbmov));

        thumbaligned = imwarp(thumbmov, movingRef, Transformation, 'OutputView', fixedRef, 'SmoothEdges', true);

        initial_MSE_reg(index) = compute_image_mean_square_error(thumbref,imresize(thumbmov,size(thumbref)));
        final_MSE_reg(index)   = compute_image_mean_square_error(thumbref,thumbaligned);

        initial_MI_reg(index)  = compute_mutual_information(thumbref,imresize(thumbmov,size(thumbref)));
        final_MI_reg(index)    = compute_mutual_information(thumbref,thumbaligned);
%         prediction_index =1;

%         for annot_index = 1:length(Path_Annot_list)
% 
%             className  = extractBefore(extractAfter(Path_Annot_list(annot_index).name,'Prediction_'),'_low_res.tif');
%             annotation_name = strcat('_Prediction_',className);
% 
% 
%             fprintf('Kit: %s, Prediction: %s\n',kit_name_print,className);
% 
%             % read the Prediction mask image  to be transformed !
%             Prediction_Binary = imread(strcat(P_input,filesep,Path_Annot_list(annot_index).name)) ;
% 
%             thumbmask = imresize(Prediction_Binary,ResizeCoef,'nearest') ;
%             % apply tForm to mask image :
%             thumbmask_aligned = imwarp(thumbmask, movingRef, Transformation, 'OutputView', fixedRef, 'SmoothEdges', true);
% 
%             % visualise
%             hf = figure(index) ;
%             hf.Color = [0 0 0] ;
%             subplot(2,2,1);
%             imshowpair(thumbref,thumbmov,'falsecolor') ;
%             title({['Raw H&E and ' KEY{index}(2:end-1)];['MSE: ' num2str(initial_MSE_reg(index),'%1.2f')];['MI:' num2str(initial_MI_reg(index),'%1.2f')]},'Color','w');
%             axis equal
%             axis off
% 
%             subplot(2,2,2);
%             imshowpair(thumbref,thumbaligned,'falsecolor') ; title({['Aligned H&E and ' KEY{index}(2:end-1)];['MSE: ' num2str(final_MSE_reg(index),'%1.2f')];['MI:' num2str(final_MI_reg(index),'%1.2f')]},'Color','w');
%             axis equal
%             axis off
% 
%             subplot(2,2,3);
%             imshowpair(thumbref,thumbmask,'falsecolor') ; title(['Raw input Prediction  ' strrep(className,'_',' ')  ' & ' KEY{index}(2:end-1)] ,'Color','w');
%             axis equal
%             axis off
% 
%             subplot(2,2,4);
%             imshowpair(thumbref,thumbmask_aligned,'falsecolor') ; title(['Aligned prediction ' strrep(className,'_',' ')  ' on ' KEY{index}(2:end-1)],'Color','w');
%             axis equal
%             axis off
%             sgtitle(['\color{magenta}H&E  \color{white}and \color{green}' KEY{index}(2:end-1)]);
% 
%             % resize back  the aligned mask
%             Prediction_Aligned = imresize(thumbmask_aligned,(1./ResizeCoef),'nearest') ;
% 
%             % save stuff
%             imwrite(255.*uint8(Prediction_Aligned),[P_output filesep 'Aligned_Mask_' KEY{index}(2:end-1)  annotation_name ' .tif']) ;
%             saveas(hf,[P_output filesep 'Alignment_overview_' KEY{index}(2:end-1) annotation_name ' .png']);
% 
%             if(~contains(annotation_name,'HE_all'))
% 
%                 prediction_name_list{prediction_index} = annotation_name;
%                 prediction_binary_mask_resized{prediction_index}= imresize(Prediction_Binary,ResizeCoef,'nearest') ;
%                 prediction_binary_mask_aligned_resized{prediction_index}= imresize(Prediction_Aligned,ResizeCoef,'nearest') ;
% 
%                 prediction_index = prediction_index+1;                
%                 output_tif_file_name = strcat(destination_prefix,annotation_name,'.tif');
%                 if(~isfile(output_tif_file_name))
%                     tStart_bin=tic;
%                     updated_prediction_mask = logical(imresize(logical(Prediction_Aligned),target_WSI_prediction_size));
%                     mem = whos('updated_prediction_mask');
%                     if(mem.bytes>(2^31-1))
%                         write_big_tiff(updated_prediction_mask,output_tif_file_name,1);
%                     else
%                         imwrite(updated_prediction_mask, output_tif_file_name) ;
%                     end
%                     
%                     clear updated_prediction_mask;
%                     tEnd_bin = toc(tStart_bin);
%                     fprintf('Saving aligned mask in  %s to %s\n', convert_tic_to_time(tEnd_bin),output_tif_file_name);
%                 end
%                 
%             end
%         end
%         close all;
% 
%         %Visualization and High res tif
%         %Creating the visualization
%         % super low resolution image alignment.
% 
%         %         % read ref image . % REF IMAGE IS one of the 3 Multiplex IMAGE
%         %         image_Ref = imread(destination_image_name) ;
%         %         % read moving image . WE WANT TO ALIGN THE ANNOTATION MASK ON TOP OFMULTIPLEX IMAGE
%         %         image_Mov = imread(source_HE_image_name) ;
% 
%         % read ref image . % REF IMAGE IS one of the 3 Multiplex IMAGE
%         image_Ref_mask = imread(destination_mask_name) ;
%         % read moving image . WE WANT TO ALIGN THE ANNOTATION MASK ON TOP OFMULTIPLEX IMAGE
%         image_Mov_mask = imread(source_HE_mask_name) ;
% 
%         % resize source and destination
%         %         thumbref = imresize(image_Ref,ResizeCoef,'nearest') ;
%         %         thumbmov = imresize(image_Mov,ResizeCoef,'nearest') ;
% 
%         thumbref_mask = imresize(image_Ref_mask,ResizeCoef,'nearest') ;
%         thumbmov_mask = imresize(image_Mov_mask,ResizeCoef,'nearest') ;
% 
%         %         load(mat_transformation_name,'Transformation');
%         %
%         %         fixedRef = imref2d(size(thumbref));
%         %         movingRef = imref2d(size(thumbmov));
% 
%         %         thumbaligned = imwarp(thumbmov, movingRef, Transformation, 'OutputView', fixedRef, 'SmoothEdges', true);
% 
%         %Processing data for visualization
% 
%         annotation_color_image= generate_prediction_image (prediction_binary_mask_resized,prediction_name_list,thumbmov_mask);
% 
%         annotation_color_image_aligned= generate_prediction_image (prediction_binary_mask_aligned_resized,prediction_name_list,thumbref_mask);
% 
%         thumbref_masked_color  = generate_masked_image(thumbref,thumbref_mask,1.1);
%         thumbmov_masked_color  = generate_masked_image(thumbmov,thumbmov_mask,0.9);
% 
%         % visualise
%         close all;
% 
%         hf = figure() ;
%         hf.Color = [0 0 0] ;
% 
%         subplot(1,3,1);
%         imshowpair(thumbmov_masked_color,annotation_color_image,'blend') ; title({strrep(slideID,'_','-');'Prediction HE' ;'& H&E DAPI' },'Color','w','FontSize',7)
%         axis equal;
%         axis off;
% 
%         subplot(1,3,2);
%         imshowpair(thumbref_masked_color,imresize(annotation_color_image,size(thumbref)),'blend') ; title({'Prediction HE';['& ' kit_name_print ' DAPI'];['MSE: ' num2str(initial_MSE_reg(index),'%1.2f')];['MI:' num2str(initial_MI_reg(index),'%1.2f')]} ,'Color','w','FontSize',7)
%         axis equal;
%         axis off;
% 
%         subplot(1,3,3);
%         imshowpair(thumbref_masked_color,annotation_color_image_aligned,'blend') ; title({'Aligned';'Prediction HE';[' & ' kit_name_print ' DAPI'];['MSE: ' num2str(final_MSE_reg(index),'%1.2f')];['MI:' num2str(final_MI_reg(index),'%1.2f')]},'Color','w','FontSize',7)
%         axis equal;
%         axis off;
% 
%         saveas(hf,[P_output filesep 'Alignment_overview_check_'  slideID '_' kit_name_print '_20x_Prediction_HE_all.tif']);
%         close all;

        tEnd_iter = toc(tStart_iter);
        fprintf('Time taken for registration, saving mask, visualization etc for  %s is %d hours %d minutes and %2.2f seconds for slides. \n', KEY{index}(2:end-1), floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        tic_reg(index)  =tEnd_iter;
    end
    close all;
end
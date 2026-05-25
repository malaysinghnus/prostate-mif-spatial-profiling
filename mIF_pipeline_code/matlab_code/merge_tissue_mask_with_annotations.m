%Function to write annotation wise tissue mask
%INPUT
% kit_name: Name of kit to defined the phenotype.
% path_to_qptiff: Full path to folder containing QPTIFF file
% slideID: Slide ID for this QPTIFF file

%OUTPUT
%Files are saved according to slide ID and path_to_qptiff
% tEnd_parse: time taken to parse annotation and nuclei measurement
% information
% tEnd_write: time take to compute all features and save features for
% individual annotation

% Steps:
% 1) Identify the annotations
% 2) Define Tissue_mask according to given annotation
% 3) Save all the information to corresponding mat files

% This function is useful in visualization  and plots

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [tEnd_parse,tEnd_write]= merge_tissue_mask_with_annotations(kit_name,path_to_qptiff,slideID)

    tStart_parse = tic;
    switch kit_name
        case {'pd1','pd-1'}
            slideID_use=strcat(slideID,'_S3_PD1_20x');
            path_to_binary_tiff = 'F:\OneDrive\IMCB_Prostate_Multiplex_Data\Prostate_S3_PD1';
        case {'pdl1','pd-l1'}
            slideID_use=strcat(slideID,'_S2_PDL1_20x');
            path_to_binary_tiff = 'F:\OneDrive\IMCB_Prostate_Multiplex_Data\Prostate_S2_PDL1';
        case {'tact','t-act'}
            slideID_use=strcat(slideID,'_S4_Tact_20x');
            path_to_binary_tiff = 'F:\OneDrive\IMCB_Prostate_Multiplex_Data\Prostate_S4_Tact';
    end

    input_mask_tif_file_name = [path_to_qptiff filesep 'output' filesep slideID_use '_global_tissue_mask.tif'];

    %Find list of Annotations
    annotation_folder = [path_to_qptiff 'output' filesep];
    annotation_list = dir([annotation_folder '*_Annotation_*.tif']);
    tEnd_parse = toc(tStart_parse);


    tStart_write = tic;
    tissue_image_mask = imread(input_mask_tif_file_name);
    %     tissue_image = uint8(tissue_image_mask);

    %Loop over all annotations
    for annotation_index =1:length(annotation_list)

        annotation_image_file_name  = strcat(annotation_folder,annotation_list(annotation_index).name);
        annotation_name = extractBefore(extractAfter(annotation_list(annotation_index).name,'_Annotation_'),'.tif');

        fprintf('Annotation:\n%s\n',annotation_name);
        if(contains(annotation_name,{'Gleason','Normal'}))
            fprintf('Reading annotation...\n');

            annotation_image = logical(imread(annotation_image_file_name));

            erosion_structuring_element = strel('disk',1);
            annotation_image_eroded = imerode(annotation_image,erosion_structuring_element);

            output_tif_file_name = [path_to_binary_tiff filesep slideID_use filesep annotation_list(annotation_index).name];

            fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);
            mem = whos('annotation_image_eroded');
            if(mem.bytes>(2^31-1))
                write_big_tiff(annotation_image_eroded,output_tif_file_name,1);
            else
                imwrite(annotation_image_eroded, output_tif_file_name) ;
            end
            %
            %             if(contains(annotation_name,'Normal'))
            %                 tissue_image_N(annotation_image_eroded)=2;
            %             end
            %             if(contains(annotation_name,'Gleason_grade_3'))
            %                 tissue_image_N(annotation_image_eroded)=3;
            %             end
            %
            %             if(contains(annotation_name,'Gleason_grade_4'))
            %                 tissue_image_N(annotation_image_eroded)=4;
            %             end
            %             if(contains(annotation_name,'Gleason_grade_5'))
            %                 tissue_image_N(annotation_image_eroded)=5;
            %             end
        end
    end


    output_tif_file_name = [path_to_binary_tiff filesep slideID_use filesep slideID_use '_global_tissue_mask.tif'];

    fprintf('Writing to Binary TIF:\n %s\n',output_tif_file_name);
    mem = whos('tissue_image_mask');
    if(mem.bytes>(2^31-1))
        write_big_tiff(tissue_image_mask,output_tif_file_name,1);
    else
        imwrite(tissue_image_mask, output_tif_file_name) ;
    end

    %     if(write_flag)
    %         path_to_binary_tiff = strcat(path_to_binary_tiff,filesep,slideID_use); %Slide specific folder
    %         if(~isfolder(path_to_binary_tiff))
    %             mkdir(path_to_binary_tiff);
    %         end
    %
    %
    %         output_tif_file_name = [path_to_binary_tiff filesep slideID_use '_global_tissue_with_annotations.tif'];
    %
    %         fprintf('Writing to  TIF:\n %s\n',output_tif_file_name);
    %         mem = whos('tissue_image');
    %         if(mem.bytes>(2^31-1))
    %             write_big_tiff(tissue_image_N,output_tif_file_name,1);
    %         else
    %             imwrite(tissue_image_N, output_tif_file_name) ;
    %         end
    %     end
    %     clear tissue_image;
    tEnd_write = toc(tStart_write);
end
%Function to compute the qupath feature enhanced in annotated regions

%INPUT
% kit_name: Name of kit to defined the phenotype.
% path_to_qptiff: Full path to folder containing QPTIFF file
% slideID: Slide ID for this QPTIFF file
% infolder_from_qupath: Folder where all qupath output is saved
% outfolder_watershed: Folder where all watershed output is to be saved
% outfolder_tile_combined: Folder where combined tiled images is to be saved
% overwrite_nuclei_measurements: Boolean flag indicating if nuclei  measurements are to b overwritten or not. 

%OUTPUT
%All the measurements and features are saved according to path_to_qptiff to
%the disk
% tEnd_parse: time taken to parse annotation and nuclei measurement
% information
% tEnd_write: time take to compute all features and save features for
% individual annotation

% Uses compute_qupath_feature_enhanced()

% Steps:
% 1) Identify the annotations
% 2) Define DAPI_mask according to given annotation
% 3) Use compute_qupath_feature_enhanced() to get all features and values
% in the given anotation 
% 4) Save all the information to corresponding mat files

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function [tEnd_parse,tEnd_write]= compute_qupath_feature_enhanced_for_annotations(kit_name,path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined,overwrite_nuclei_measurements)

    tStart_parse = tic;
    switch kit_name
        case {'pd1','pd-1'}
            slideID_use=strcat(slideID,'_S3_PD1_20x');
            %             threshold_list = [20,6,4,10,20]; %As per manual observation with both PDFs using all images and merged pdf
            threshold_list = [20,20,10,5,16]; %As per manual observation with both PDFs using all images and merged pdf
        case {'pdl1','pd-l1'}
            slideID_use=strcat(slideID,'_S2_PDL1_20x');
            %             threshold_list = [20,7,13,11,16]; %As per manual observation with both PDFs using all images and merged pdf
            threshold_list = [20,16,18,7,16]; %As per manual observation with both PDFs using all images and merged pdf
        case {'tact','t-act'}
            slideID_use=strcat(slideID,'_S4_Tact_20x');
            %             threshold_list = [20,25,8,10,16]; %As per manual observation with both PDFs using all images and merged pdf
            threshold_list = [20,26,18,5,12]; %As per manual observation with both PDFs using all images and merged pdf
    end



    %Find list of Annotations
    annotation_folder = [path_to_qptiff 'output' filesep];
    annotation_list = dir([annotation_folder '*_Annotation_*.tif']);
    tEnd_parse = toc(tStart_parse);


    tStart_write = tic;

    save_qptiff=false;
    save_binary_tif=false;

    %Define  DAPI_mask
    DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID_use,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);

    %Loop over all annotations
    for annotation_index =1:length(annotation_list)
        annotation_image_file_name  = strcat(annotation_folder,annotation_list(annotation_index).name);
        annotation_name = extractBefore(extractAfter(annotation_list(annotation_index).name,'_Annotation_'),'.tif');

        fprintf('Processing Annotation:- %s.\n',annotation_name);

        annotation_image = logical(imread(annotation_image_file_name));

        erosion_structuring_element = strel('disk',1);
        annotation_image_eroded = imerode(annotation_image,erosion_structuring_element);

        DAPI_mask_annotation = and(DAPI_mask,annotation_image_eroded);
        pixel_count_DAPI_annotation = sum(DAPI_mask_annotation(:));

        mat_file_name = [path_to_qptiff slideID_use '_' annotation_name '_nuclei_measurements_20191231.mat'];

        if(pixel_count_DAPI_annotation>0) 
        
            if(isfile(mat_file_name) && ~overwrite_nuclei_measurements)
                tStart_load = tic;
                fprintf('Loading Nuclei Measurements from:\n%s\n',mat_file_name);
                load(mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');
                tEnd_load= toc(tStart_load);

                if(~isfile(qptiff_name)) % When we have run the measureements generation code at some other computer
                    %To sanity check the qptiff_name
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                    qptiff_name =imds.Files{1};
                    clear imds;
                end
                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));

            else
                if(isfile(mat_file_name))
                    fprintf('Overwriting Nuclei Measurements\n');
                end
                fprintf('Reading QPTIFF for Nuclei Measurements\n');

                [nuclei_Measurements,channel_names,qptiff_name,channel_index_list] = read_qptiff_compute_nuclei_measurements(path_to_qptiff,kit_name,DAPI_mask_annotation);

                tStart_save = tic;
                fprintf('Saving Nuclei Measurements\n');
                save(mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list','annotation_name','-v7.3');

                tEnd_save= toc(tStart_save);
                fprintf('Time taken to save nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_save/3600),floor(rem(tEnd_save,3600)/60), rem(tEnd_save,60));
            end
            list_temp = [nuclei_Measurements{1}.MeanIntensity];
            nuclei_count  = length(list_temp);
            fprintf('#Num_nuclei:%d\n',nuclei_count);

            fprintf('Computing qupath feature from the Nuclei Measurements\n');

            tStart_compute_qupath_feature = tic;

            [total_tissue_area_in_mm,total_tissue_area_in_pixel, qupath_feature_enhanced,nuclei_information] = compute_qupath_feature_enhanced(DAPI_mask_annotation,nuclei_Measurements, kit_name,threshold_list,save_qptiff,save_binary_tif,qptiff_name,path_to_qptiff,slideID_use,channel_index_list,channel_names);

            %         output_feature_mat_file_name = [path_to_qptiff slideID_use '_' annotation_name '_qupath_feature_enhanced_20191231.mat'];
            output_feature_mat_file_name = [path_to_qptiff slideID_use '_' annotation_name '_qupath_feature_enhanced_20200602.mat'];
            save(output_feature_mat_file_name, 'qupath_feature_enhanced','nuclei_information','channel_names','qptiff_name','kit_name','threshold_list','total_tissue_area_in_pixel','total_tissue_area_in_mm','channel_index_list','annotation_name','-v7.3');
            tEnd_compute_feature = toc(tStart_compute_qupath_feature);
            fprintf('Time taken to compute qupath feature enhanced is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_compute_feature/3600),floor(rem(tEnd_compute_feature,3600)/60), rem(tEnd_compute_feature,60));

        else
            fprintf('Empty Annotated DAPI mask. Skipping this annotation:%s\n',annotation_name);

        end
    end
    tEnd_write = toc(tStart_write);
end
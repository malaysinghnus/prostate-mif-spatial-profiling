% Function to save the panCK positive mask in QPTIFF format
% INPUT:
% DAPI_mask: Binary mask for Nuclei/Cell Segmentation by Qupath.
% nuclei_Measurements: measurements in all channels to be used for feature computation
% kit_name: Name of kit to defined the phenotype.
% threshold_list: Automated or manually define threshold in each channel for given kit.
% save_qptiff: Boolean flag to mention if qptiff is to be save for this image or not.
% qptiff_name: Name of input QPTIFF file
% path_to_qptiff: path to input QPTIFF file.
% slideID: Slide ID

%Output
%QPTIFF is saved in "output" folder inside the path_to_qptiff path

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function save_panCK_positive_mask_to_qptiff(DAPI_mask,nuclei_Measurements, kit_name,threshold_list,save_qptiff,qptiff_name,path_to_qptiff,slideID)

    channel_data_5 = [nuclei_Measurements{5}.MeanIntensity];


    switch kit_name
        case{'pd-l1','pdl1'}

            %             MarkerList ={'DNA', 'CD8', 'CD68', 'PD-L1','panCK-SOX10'};

            index_panCK = channel_data_5 >threshold_list(5);



        case{'pd-1','pd1'}
            %                MarkerList ={'DNA', 'CD45RO', 'PD-1', 'CD3','panCK-SOX10'};


            index_panCK = channel_data_5 >threshold_list(5);

        case{'t-act','tact'}

            %             MarkerList ={'DNA', 'Ki67', 'Granzyme_B', 'CD3','panCK-SOX10'};


            index_panCK = channel_data_5 >threshold_list(5);


        otherwise
            fprintf('Kit name not defined %s\n' ,kit_name);
            return;
    end

    if(save_qptiff)
        fprintf('Saving QPTIFF phenotype visualization...\n');
        tStart_write = tic;

        tStart_region_prop = tic;
        fprintf('Initiating  regionprops for PixelIdxList...\n');
        nuclei_Measurements_pixel_list_ID = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');
        tEnd_region_prop = toc(tStart_region_prop);
        fprintf('Time taken for region props for PixelIdxList %d hours %d minutes and %2.2f seconds \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));

        tStart_define_mask = tic;

        pixel_list_panCK = nuclei_Measurements_pixel_list_ID(index_panCK);

        phenotype_name{1} ='panCK/Sox10+';

        phenotype_name{2} ='All_Nuclei';

        phenotype_binary_mask{1} = false(size(DAPI_mask));
        phenotype_binary_mask{2} = DAPI_mask;




        for j=1:length(pixel_list_panCK)
            list_to_mark = pixel_list_panCK(j).PixelIdxList;
            phenotype_binary_mask{1}(list_to_mark) = true;
        end



        %Low resolution mask image in TIF
        MASK_low_res = imresize(  phenotype_binary_mask{1},0.25);
        imwrite(MASK_low_res,[path_to_qptiff filesep 'output' filesep slideID  '_qupath_panCK_positive_phenotype_low_res.tif']);



        tEnd_define_mask = toc(tStart_define_mask);
        fprintf('Time taken to define phenotype channels %d hours %d minutes and %2.2f seconds \n', floor(tEnd_define_mask/3600),floor(rem(tEnd_define_mask,3600)/60), rem(tEnd_define_mask,60));

        %         outputpathname = [path_to_qptiff filesep 'output' filesep slideID '_qupath_panCK_positive_phenotype.qptiff'];
        %         write_QPTIFF_with_phenotype(outputpathname, qptiff_name, phenotype_binary_mask, phenotype_name,kit_name);
        %         tEnd_write = toc(tStart_write);
        %         fprintf('Time taken to define panCK positive qptiff channels %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));


        tEnd_write = toc(tStart_write);
        fprintf('Time taken to define panCK positive into low resolution TIFF for visualization %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));


    end
end
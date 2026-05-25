%Function to save QPTIFF images for Longjie with phenotypes
% Read the original QPTIFF and corresponding binary images in different
% phenotype channesl
% Saves a new QPTIFF each phenotype in its separate channel for visualization.
%
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
% clear all;
% close all;
% clc;

% tStart = tic;
function run_to_save_nchannel_qptiff_DAPI_mask(index_list)
    tStart = tic;

    MagnificationIndex =1;

    folder_path = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask\';
    out_folder_path_watershed = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask_watershed';
    out_folder_path_combined = 'E:\codes\Multiplex_Ultivue\global_nuclei_mask_combined';

    path_list = dir(folder_path);
    
    for i=index_list%min_index:min(max_index,length(path_list))%length(path_list)
        infolder = strcat(path_list(i).folder,filesep,path_list(i).name);

        if(isfolder(infolder))
         
            tStart_iter = tic;

            outfolder = strcat(out_folder_path_watershed,filesep,path_list(i).name);
            outfolder_combined=strcat(out_folder_path_combined,filesep,path_list(i).name);

            fprintf('In Folder :  %s  index=%d/%d\n', infolder,i,length(path_list));
            fprintf('Out Watershed Folder :  %s \n',outfolder);
            fprintf('Out Combined Folder :  %s \n',outfolder_combined);



            if(contains(outfolder_combined,'PDL1'))
                kit_name = 'pd-l1';
                qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\';

            end
            if(contains(outfolder_combined,'PD1'))
                kit_name = 'pd-1';
                qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_PD1_July_2019\';
            end

            if(contains(outfolder_combined,'Tact'))
                kit_name = 't-act';
                qptiff_folder_path ='E:\codes\Multiplex_Ultivue\Prostate_Tact_July_2019\';
            end

            
            path_to_qptiff = strcat(qptiff_folder_path, path_list(i).name,filesep);
            slideID = path_list(i).name;
            tStart_watershed = tic;
            func_watershed(infolder,outfolder);
            
            tEnd_i = toc(tStart_watershed);
            fprintf('Watershed done for one image in  %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_i/3600),floor(rem(tEnd_i,3600)/60), rem(tEnd_i,60),infolder);
            
            %For logical output
            imgtype = 1; %: output image logical
            colormap = [1 1 1] ; %For logical
            
            
            tStart_iter2 = tic;
            [DAPI_mask, output_combined_file_name ] = combine_tile_to_image(outfolder,outfolder_combined,imgtype,colormap);
            tEnd_i = toc(tStart_iter2);
            fprintf('Tile combination done for one image in  %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_i/3600),floor(rem(tEnd_i,3600)/60), rem(tEnd_i,60),infolder);

            phenotype_name{1} = 'Nuclei_Mask';
            phenotype_binary_mask{1} = DAPI_mask;

            imds_q = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
            VPIO = VectraPolarisIO(imds_q.Files{1}) ;
            VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;

            qptiff_name =imds_q.Files{1};
            
            mkdir([path_to_qptiff  filesep  'output' filesep])
            
            outputpathname = [path_to_qptiff  filesep  'output' filesep path_list(i).name '_DAPI_mask.qptiff'];
            fprintf('Writing to   %s  i=%d\n', outputpathname,i);
            tStart_save_qpttiff = tic;
            write_QPTIFF_with_phenotype(outputpathname, qptiff_name, phenotype_binary_mask, phenotype_name,kit_name);

            tEnd_region_prop = toc(tStart_save_qpttiff);
            fprintf('Time taken to save QPTIFF with DAPI mask %d hours %d minutes and %2.2f seconds \n', floor(tEnd_region_prop/3600),floor(rem(tEnd_region_prop,3600)/60), rem(tEnd_region_prop,60));

            tEnd_iter_full = toc(tStart_iter);
            fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slides in %s \n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);

        end
    end
    tEnd = toc(tStart);
    fprintf('Qptiff saved for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

end
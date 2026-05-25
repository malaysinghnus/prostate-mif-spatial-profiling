%Function to do watershed and combination in tiles saved by QuPath
%segmentation
%INPUT:
%path_to_qptiff: path to qptiff
%slideID: slide ID
%infolder_from_qupath: Folder containing all the tiles saved by QuPath
%outfolder_watershed: Folder to save all the tiles after watershed
%outfolder_tile_combined: Folder to save the high resolution DAPI image
%OUTPUT:
%Files are saved into output folders

% All rights reserved, Malay Singh and Longjie Li, A*STAR, IMCB-CMPL 2020

function DAPI_mask =  watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined)

    
    output_low_less_filename = [path_to_qptiff filesep 'output' filesep slideID '_DAPI_mask_low_res.tif'];
    
    fprintf('\nPath to qptiff: %s \n',path_to_qptiff);
    fprintf('\nSlideID: %s',slideID);
    fprintf('\nWatershed and Tile combination...\n');
    fprintf('\nA low resolution tile combination mask will be saved (if it is not there.) into:\n%s\n',output_low_less_filename);
    
    
    if (~isfile(output_low_less_filename))
        fprintf('\nWatershed Input: %s \n',infolder_from_qupath);
        fprintf('Watershed Output: %s \n',outfolder_watershed);
        % We need to do watershed first    
        tStart_watershed = tic;
        func_watershed(infolder_from_qupath,outfolder_watershed);        
        tEnd_i = toc(tStart_watershed);
        fprintf('\nWatershed done for one image in  %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_i/3600),floor(rem(tEnd_i,3600)/60), rem(tEnd_i,60));
    end
        fprintf('\nCombination  Input: %s \n',outfolder_watershed);
        fprintf('Combination  Output: %s \n',outfolder_tile_combined);
    
        %For logical output
        imgtype = 1; %: output image logical
        colormap = [1 1 1] ; %For logical



        tStart_iter2 = tic;
        [DAPI_mask, output_combined_file_name ] = combine_tile_to_image(outfolder_watershed,outfolder_tile_combined,imgtype,colormap);
        
        DAPI_MASK_low_res = imresize(DAPI_mask,0.25);
        imwrite(DAPI_MASK_low_res,output_low_less_filename);
        tEnd_iter = toc(tStart_iter2);
        fprintf('\nTile combination for  DAPI mask took %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
end

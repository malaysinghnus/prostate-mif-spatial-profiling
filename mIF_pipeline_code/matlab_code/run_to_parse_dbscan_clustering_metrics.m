%Script to parse and plot dbscan clustering metrics for visualization

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
close all;  clear; clc;
batch_id=1;

% root_folder = 'D:\codes\Multiplex_Ultivue\';
min_index=3;
% max_index=1287; %1287


close all;

tStart = tic;

[root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);

path_list = dir(folder_path);
save_qptiff = false;
save_binary_tif = false;
slideID_done = [];

for index=min_index:max_index %index_list%min_index:max_index %length(path_list)
    infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);
    
    if(isfolder(infolder_from_qupath))
        
        tStart_iter = tic;
        
        outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
        outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);
        
        fprintf('In Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
        fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
        fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);
        
        [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);
        
        path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
        slideID = path_list(index).name;
        imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
        qptiff_name =imds.Files{1};
        clear imds;
        
        
        tStart_db =tic;
        
        
        flag =parse_plot_dbscan_statistics(path_to_qptiff,slideID);
        if(flag)
            slideID_done = [string(slideID);slideID_done];
        end
        tEnd_db = toc(tStart_db);
        fprintf('Total %d hours %d minutes and %2.2f seconds\n', floor(tEnd_db/3600),floor(rem(tEnd_db,3600)/60), rem(tEnd_db,60));
        
        tEnd_iter_full = toc(tStart_iter);
        fprintf('Time taken for one image is %d hours %d minutes and %2.2f seconds for slide %s\n\n', floor(tEnd_iter_full/3600),floor(rem(tEnd_iter_full,3600)/60), rem(tEnd_iter_full,60),qptiff_name);
        clear nuclei_Measurements DAPI_mask;
    end
end

for slideID = slideID_done
    fprintf('Done: %s\n', slideID);
end
fprintf('Total: %d\n', length(slideID_done));

tEnd = toc(tStart);
fprintf('Done for all images %d hours %d minutes and %2.2f seconds for slides.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

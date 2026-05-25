%Function to generate global mask and save it to drive in QPTIFF format.
%INPUT:
%folder_path: Path to all folder containing Ultivue kit's FL images in QPTIFF format
%kit_name: Name of the kit
%index_list: List of images to be processed
%OUTPUT:
%Output global mask is saved along with DAPI channel in QPTIFF format
%Steps:
% 1) Read the image at low magnification
% 2) use generate_global_mask() to compute the mask.
% #) use write_new_QPTIF() to save the global mask with DAPI channel

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function generate_global_mask_on_all_slides(qptiff_folder_path, kit_name,index_list)
    tStart = tic;
    path_list = dir(qptiff_folder_path);
    
    MagnificationIndex=3;
    channel_index =1;
    for index=3:length(path_list) %
        path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
        if(isfolder(path_to_qptiff))
    
            fprintf('Global masking of Prostate %s tissue in folder: index=%d/%d \n %s\n' ,kit_name,index,length(path_list), path_to_qptiff);
    
    
            tStart_iter = tic;
            %full_qptiff_path= [path_to_qptiff filesep 'output' filesep path_list(index).name '_with_global_mask.qptiff'];
            output_mask_tif_file_name = [path_to_qptiff filesep 'output' filesep path_list(index).name '_global_tissue_mask.tif'];
    
            %if(~isfile(full_qptiff_path)||~isfile(output_mask_tif_file_name))
            %we are not saving qptiff only the tiff file.
            if(~isfile(output_mask_tif_file_name))
    
                try
                    %Script by Laurent
                    imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
    
                    if (~isempty(imds.Files)) %Checks if QPTIFF are there
                        input_file_name =     imds.Files{1};
                        VPIO = VectraPolarisIO(input_file_name) ;
                        VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
    
                        qptiff_name =imds.Files{1};
                        fprintf('QPTIFF Name %s\n' , qptiff_name);
    
    
                        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex) ;
    
                        fprintf('Reading grayscale image at page index: %d\n', IDX);
    
    
                        img_DAPI_gray = VPIO.read(IDX);
    
                        try
                            %Works in case the images are ok,
                            MASK = generate_global_mask(img_DAPI_gray,kit_name);
    
                            MASKHR = imresize(MASK,VPIO.ImSize(1:2)) ;
    
                            tStart_write = tic;
                            %Saving masks, boundary data in mat and JSON formats
                            %MASK in QPTIFF and TIF formats
                            mkdir([path_to_qptiff filesep 'output']);
    
                            %Low resolution grayscale and mask images in TIF
                            img_DAPI_low_res = imadjust(imresize(img_DAPI_gray,0.25));
                            MASK_low_res = imresize(MASK,0.25);
    
                            imwrite(img_DAPI_low_res,[path_to_qptiff filesep 'output' filesep path_list(index).name '_DAPI_low_res.tif']);
                            imwrite(MASK_low_res,[path_to_qptiff filesep 'output' filesep path_list(index).name '_global_mask_low_res.tif']);
    
                            mask_w = logical(MASKHR);
                            fprintf('Writing to Binary TIF:\n %s\n',output_mask_tif_file_name);
                            mem = whos('mask_w');
                            if(mem.bytes>(2^31-1))
                                write_big_tiff(mask_w,output_mask_tif_file_name,1);
                            else
                                imwrite(mask_w, output_mask_tif_file_name) ;
                            end
                            clear mask_w;
    
                            %Saving boundary data  to mat and JSON. It will be used in QuPath
                            %MAT
                            clear Qupath boundary_data L json_text
                            [boundary_data,L] = bwboundaries(MASKHR);
                            output_mat_file_name = [path_to_qptiff filesep 'output' filesep path_list(index).name  '_boundary_data.mat'];
                            save(output_mat_file_name, 'boundary_data' ,'input_file_name','-v7.3');
    
                            %JSON
                            for k = 1:length(boundary_data)
                                Qupath{k}    =  struct('name',strcat('ROI ',num2str(k)),    'vertices', [boundary_data{k}(:,2),boundary_data{k}(:,1)]);
                            end
                            output_json_file_name = [path_to_qptiff filesep 'output' filesep path_list(index).name  '_boundary_data_qupath.json'];
                            json_text=savejson('QupathData',Qupath);
                            dlmwrite(output_json_file_name,json_text,'delimiter','');
    
                            fprintf('Writing TIF, MAT, and JSON formats done\n');
    
                            %QPTIFF saving is slow
                            %                 %QPTIFF the biggest file
                            %                 write_new_QPTIF(VPIO,2,full_qptiff_path,uint8(MASKHR),1,'Global_Mask');
                            %                 %Writing done
    
                            tEnd_write = toc(tStart_write);
                            fprintf('Writing one global image mask in QPTIFF, TIF, MAT, JSON formats done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));
                        catch
                            warning('Problem Defining the mask for this qptiff:\n %s\n .',qptiff_name);
                        end
    
                    else
                        fprintf('Image already processed.\n');
                    end
                catch
                    warning('Problem finding the qptiff. Skipping\n');
                end
                tEnd_iter = toc(tStart_iter);
                fprintf('Global masking for one image done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
            end
        end
    end
    tEnd = toc(tStart);
    fprintf('Global masking done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end

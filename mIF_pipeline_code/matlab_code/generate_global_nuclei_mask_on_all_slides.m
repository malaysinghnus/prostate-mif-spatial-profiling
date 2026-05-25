%Function to generate global nuclei mask and save it to drive in QPTIFF format.
%INPUT:
%folder_path: Path to all folder containing Ultivue kit's FL images in QPTIFF format
%kit_name: Name of the kit
%OUTPUT:
%Output global mask is saved along with DAPI channel in QPTIFF format
%Steps:
% 1) Read the image at low magnification
% 2) use generate_global_mask() to compute the mask.
% #) use write_new_QPTIF() to save the global mask with DAPI channel

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function generate_global_nuclei_mask_on_all_slides(folder_path, kit_name)

    tStart = tic;
    path_list = dir(folder_path);

    for i=3:length(path_list)
        path_prefix = strcat(folder_path, path_list(i).name,filesep);
        P = path_prefix;
        fprintf('Analysing Prostate %s all channels in folder:\n %s\n' , kit_name, path_prefix);

        %Script by Laurent
        imds = imageDatastore(P,'FileExtensions', {'.qptiff'}) ;
        VPIO = VectraPolarisIO(imds.Files{1}) ;

        fprintf('Reading images at page index: %d\n', VPIO.Indexes.Channels{1}(3));

        IDX = VPIO.Indexes.Channels{1}(3) ;

        D3 = VPIO.read(IDX);

        MASK=generate_global_mask(D3,kit_name);

        %MASKHR = imresize(MASK,VPIO.ImSize(1:2)) ;


        masked_image = uint8(MASK).*D3;
        
        masked_image_blur = imgaussfilt(masked_image,2);
        
        bw = imbinarize(masked_image_blur);

        bwHR = imresize(bw,VPIO.ImSize(1:2)) ;
        
        mkdir([P filesep 'output'])

        write_new_QPTIF(VPIO,2,[P filesep 'output' filesep path_list(i).name '_with_global_nuclei_mask_blurred.qptiff'],uint8(bwHR),1,'Nuclei_mask_blur')

    end

    tEnd = toc(tStart);
    fprintf('Global masking done in %d hours %d minutes and %f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end

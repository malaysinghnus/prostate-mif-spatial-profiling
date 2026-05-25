% Function to  process the tiles using watershed algorithm
%INPUT
%infolder: Input folder for the tiles.
%outfolder: Output folder for the tiles
%

% Steps:
% 1) Load the tiles in the folder
% 2) Process each tile using watershed
% 3) repeat 1 and 2 for all tile. 
% 4) Save to outfolder

% 
% All rights reserved, Longjie Li, A*STAR, IMCB-CMPL 2020

function func_watershed(infolder,outfolder)

    if ~strcmp(infolder(end),'\')
        infolder = [infolder '\'];
    end

    if ~strcmp(outfolder(end),'\')
        outfolder = [outfolder '\'];
    end
    
    if(~isfolder(outfolder))
        mkdir(outfolder);
    end
    files = dir(infolder);

    parfor i = 1:length(files)

        if files(i).isdir || strcmp(files(i).name(end-2:end),'txt')
            continue
        end
        RGB = imread([infolder files(i).name]);
        bw = RGB >0;
        D = -bwdist(~bw);
        Ld = watershed(D);
        bw2 = bw;
        bw2(Ld == 0) = 0;
        mask = imextendedmin(D,2);
        D2 = imimposemin(D,mask);
        Ld2 = watershed(D2);
        bw3 = bw;
        bw3(Ld2 == 0) = 0;
        imwrite(bw3,[outfolder strrep(files(i).name,'.png','_watershed.tif')]);
    end
end
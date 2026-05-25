%function to segment image at the given patch (block) location
%INPUT:
%bs: block structure of the blockproc function
%pathimage: path of image file
%Index: page index of the channel to process ( highResolution Pages only)
%OUTPUT:
%block: Binary segmentation mask

function block = patch_segmentator(bs,pathimage,Index)

    try
        block = imread(pathimage,'Index',Index,'PixelRegion',...
            {[bs.location(1) bs.location(1)+bs.blockSize(1)-1],...
            [bs.location(2) bs.location(2)+bs.blockSize(2)-1]}) ;

        if ( 100*sum(sum(bwareaopen(double(block).*(block>=6),10))) ./ numel(block) ) >= 10
            % figure(1);            % imagesc(block);
            block = uint8(DAPI_SEG_Classic(block,' ',false));
            % figure(2);            % imagesc(block);
        else
            block = uint8(zeros(bs.blockSize)) ;
        end
        % if (100*sum(sum(bwareaopen(double(block).*(block>=20),10))) ./ numel(block)) >= 10
        %   imwrite(block(1:OutputImSize(1),1:OutputImSize(2),:),[outputpath filesep slideID '_' num2str(bs.location) '.tif']) ;
        % end
    catch
        block = uint8(zeros(bs.blockSize)) ;
        disp('some error in reading due to patch size, just skip.')
    end
end
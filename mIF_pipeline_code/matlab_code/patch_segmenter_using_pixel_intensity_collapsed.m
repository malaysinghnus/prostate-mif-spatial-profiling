%function to threshold block using given intensity at the given location with collapsed
%channel
%INPUT
%image: Input image.
%parameters.location : block location
%parameters.path_to_save: path to save the mat files
%parameters.SlideID: slide id
%parameters.blockSize: blockSize
%parameters.threshold: threshold [0,255]
%
%OUTPUT
%block: Grayscale segmentation mask. Gray is foreground. Black is
%background. This is done such that the mask can be save easily visible color in QPTiff format
function block = patch_segmenter_using_pixel_intensity_collapsed(image, parameters)
    

     try
         Index_list = [1,2,3,4,5];      
%         Index_list = [1,2,3,5];      %Not using 4th channel i.e PDL1.
        block = uint8(zeros(parameters.blockSize)) ;
        for ImageFilterIndex=Index_list
            t_block{ImageFilterIndex} = imread(parameters.pathimage,'Index',ImageFilterIndex,'PixelRegion',...
                {[parameters.location(1) parameters.location(1)+parameters.blockSize(1)-1],...
                [parameters.location(2) parameters.location(2)+parameters.blockSize(2)-1]}) ;

            block = block + t_block{ImageFilterIndex};
        end
        
        %block = uint8(mat2gray(block)*255);   
        block = imgaussfilt(block, 2);
        block = uint8((block>parameters.threshold)*255);   
        block = uint8(255*imbinarize(block));
    catch
        block=  uint8(zeros(parameters.blockSize));
        disp('some error in reading due to patch size, just skip.')
    end
end
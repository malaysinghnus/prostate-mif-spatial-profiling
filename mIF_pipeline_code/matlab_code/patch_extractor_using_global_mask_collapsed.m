%function to threshold block using GMM at the given location with collapsed
%channel
%INPUT
%image: Input image.
%parameters.location : block location
%parameters.path_to_save: path to save the mat files
%parameters.SlideID: slide id
%parameters.GM_model_properties: GMM model to be used for segmentation
%parameters.blockSize: blockSize
%
%OUTPUT
%block: Grayscale segmentation mask. Gray is foreground. Black is
%background. This is done such that the mask can be save easily visible color in QPTiff format
function block = patch_extractor_using_global_mask_collapsed(image, parameters)

    try
        l_1 = parameters.location(1);
        l_2 = parameters.location(2);
        len = parameters.blockSize(2);

        row_start = l_1;
        row_end = l_1+len-1;

        col_start = l_2;
        col_end = l_2+len-1 ;

        block_edge_mask = parameters.global_edge_mask(row_start:row_end, col_start:col_end  ); %If out of bounds then the code will throw and catch the exception.
        block_mask = parameters.global_mask(row_start:row_end, col_start:col_end  ); %If out of bounds then the code will throw and catch the exception.
        block = uint8(zeros(parameters.blockSize)) ;
        block_dapi = uint8(zeros(parameters.blockSize)) ;

        if(  max(block_edge_mask(:))  >0 )% Save the mat file only where the global mask indicate blob location
            %Index_list = [1,2,3,4,5];
            for ImageFilterIndex=parameters.Index_list
                t_block{ImageFilterIndex} = imread(parameters.pathimage,'Index',ImageFilterIndex,'PixelRegion',...
                    {[parameters.location(1) parameters.location(1)+parameters.blockSize(1)-1],...
                    [parameters.location(2) parameters.location(2)+parameters.blockSize(2)-1]});

                block = block + t_block{ImageFilterIndex};
            end
            block_dapi =  t_block{parameters.Index_list(1)};
            %all_block = block.*uint8(block_mask);
            %masked_block = block.*uint8(block_edge_mask);

            all_block = block(block_mask);
            masked_block = block(block_edge_mask);
            dapi_block  = block_dapi(block_edge_mask);


            filename = strcat(parameters.path_to_save,'\',parameters.SlideID,'_L1_',num2str(l_1),'_L2_',num2str(l_2),'_masked_image.mat');
            save(filename, 'masked_block' ,'all_block','dapi_block','-v7.3');

            block = masked_block;
        end
    catch
        block = uint8(zeros(parameters.blockSize)) ;
        disp('some error in reading due to patch size, just skip.')
    end
end
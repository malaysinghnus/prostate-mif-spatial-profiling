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
function block = patch_segmenter_using_GMM_collapsed(image, parameters)

    try
        Index_list = [1,2,3,4,5];
        block = uint8(zeros(parameters.blockSize)) ;
        for ImageFilterIndex=Index_list
            t_block{ImageFilterIndex} = imread(parameters.pathimage,'Index',ImageFilterIndex,'PixelRegion',...
                {[parameters.location(1) parameters.location(1)+parameters.blockSize(1)-1],...
                [parameters.location(2) parameters.location(2)+parameters.blockSize(2)-1]}) ;

            block = block + t_block{ImageFilterIndex};
        end

%         block = uint8(mat2gray(block)*255);

        l_1 = parameters.location(1);
        l_2 = parameters.location(2);
        filename = strcat(parameters.path_to_save,'\',parameters.SlideID,'_L1_',num2str(l_1),'_L2_',num2str(l_2),'_GMM_prediction.tif');
        %             gray_image = imgaussfilt(image, 2);
        gray_image = imgaussfilt(block, 2);

        %Vectorize block
        image_vector=double(im2col(gray_image, [1 1],'distinct'));
        y1 = zeros(1,length(image_vector));
        y2 = zeros(1,length(image_vector));
        y3 = zeros(1,length(image_vector));

        %         %compute the pdf1, pdf2, pdf3 values for each pixel
       

        y1 = normpdf(image_vector,parameters.GM_model_properties.mu(1),parameters.GM_model_properties.Sigma(1));
        y2 = normpdf(image_vector,parameters.GM_model_properties.mu(2),parameters.GM_model_properties.Sigma(2));


        if(parameters.GM_model_properties.NumComponents==3)
            y3 = normpdf(image_vector,parameters.GM_model_properties.mu(3),parameters.GM_model_properties.Sigma(3));
        end

        %define the regions
        blue_index = zeros(1,length(image_vector));
        red_index = zeros(1,length(image_vector));
        green_index = zeros(1,length(image_vector));

        if(parameters.GM_model_properties.NumComponents==2)
            %Green: y1 is max
            green_index = (y1>=y2);
            %Red: y2 is max
            red_index = (y2>y1);
        end

        if(parameters.GM_model_properties.NumComponents==3)
            %Green: y1 is max
            green_index = and(y1>=y2,y1>=y3);
            %Red: y2 is max
            red_index = and(y2>=y1,y2>=y3);
            %Blue: y3 is max
            blue_index = and(y3>=y2,y3>=y1);
        end

        image_R = col2im(red_index,[1 1], size(image),'distinct');
        image_G = col2im(green_index,[1 1], size(image),'distinct');
        image_B = col2im(blue_index,[1 1], size(image),'distinct');

        block_3=zeros([size(image),3]);
        block_3(:,:,1)=image_R;
        block_3(:,:,2)=image_G;
        block_3(:,:,3)=image_B;

        imwrite(uint8(block_3),filename);

%         Binary mask. Put green as black, rest as gray
        block=ones(size(image));
        block =uint8(128* xor(block,image_G));



    catch
        block=  uint8(zeros(parameters.blockSize));
        disp('some error in reading due to patch size, just skip.')
    end
end

 %         y1 = normpdf(image_vector,parameters.GM_model_properties.mu(1),parameters.GM_model_properties.Sigma(1));
        %         y2 = normpdf(image_vector,parameters.GM_model_properties.mu(2),parameters.GM_model_properties.Sigma(2));
        %         y3 = normpdf(image_vector,parameters.GM_model_properties.mu(3),parameters.GM_model_properties.Sigma(3));
        %
        %
        %         %define the regions
        %         blue_index = zeros(1,length(image_vector));
        %         red_index = zeros(1,length(image_vector));
        %         green_index = zeros(1,length(image_vector));
        %
        %         %Green: y1 is max
        %         green_index = and(y1>=y2,y1>=y3);
        %         %Red: y2 is max
        %         red_index = and(y2>=y1,y2>=y3);
        %         %Blue: y3 is max
        %         blue_index = and(y3>=y2,y3>=y1);
        %
        %         image_B = col2im(blue_index,[1 1], size(image),'distinct');
        %
        %         block=ones(size(image));
        %         block =uint8(128* and(block,image_B));
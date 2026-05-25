%function to randomly sample pixels inside image block at the given  location
%INPUT
%image: Input image.
%parameters.location : block location
%parameters.path_to_save: path to save the mat files
%parameters.SlideID: slide id
%parameters.fraction: fraction of pixels to be sample in each block
%parameters.blockSize: blockSize
%
%OUTPUT
%block: Blank image.
%The sampled image is saved in mat file
function block = patch_sampler(image,parameters)

    try
        block = uint8(zeros(parameters.blockSize)) ;

        l_1 = parameters.location(1);
        l_2 = parameters.location(2);
        filename = strcat(parameters.path_to_save,'\',parameters.SlideID, '_L1_',num2str(l_1),'_L2_',num2str(l_2),'.mat');

        gray_image = imgaussfilt(image, 2);
        X = gray_image(:);

        rng('default') ;
        index=randperm(length(X));
        index = index([1:parameters.fraction*length(X)]);

        sampled_image = double(X(index));

        %imwrite(uint8(block),filename);
        save(filename, 'sampled_image' ,'-v7.3');
    catch
        block = uint8(zeros(parameters.blockSize)) ;
        disp('some error in reading due to patch size, just skip.')
    end
end
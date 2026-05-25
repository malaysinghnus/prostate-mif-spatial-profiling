% Function to compute PDF of top fraction percentage of pixels in cropped images
%INPUT
%kit_name: Name of kit to defined the phenotype.
%channel_name: Name of channels  according the kit
%path: Path to all the images in the given channel.
%channel_id: ID to access the given channel
%fraction: fraction to sample.
%path_to_save: path to save the plots.
%
%OUTPUT
%pixel_list:  sampled pixels.

% Steps:
% 1) Load the multiplex image. Access the channel according channel_id.
% 2) Save the grayscale image
% 3) repeat 1 and 2 for all image.
% 4) Sample the top fraction of pixels
% 5) Return sampled images

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function pdf_intensity =compute_mean_pixel_pdf(path)


    file_list = dir(path);

    pixel_list=[];
    for i=3:length(file_list)
        full_image_name= char(strcat(path,filesep,file_list(i).name));

        %         if(and(contains(full_image_name,'.tif'),~contains(full_image_name,'gray')))
        %             fprintf('File :  %s \n', full_image_name);
        %             reader = bfGetReader(full_image_name);
        %             image_gray = bfGetPlane(reader, channel_id);
        %             reader.close;
        %             gray_output_file_name = strcat(extractBefore(full_image_name,length(full_image_name)-3),'_',channel_name,'_gray.tif');
        %             imwrite(image_gray,gray_output_file_name);
        %             fprintf('Saved grayscale :  %s \n', gray_output_file_name);

        if(contains(full_image_name,'gray.tif'))
            image_gray=  imread(full_image_name);
            full_mask_name= char(strcat(path,filesep,file_list(i+1).name));

            fprintf('Gray: %s, Mask: %s \n',file_list(i).name,file_list(i+1).name);

            image_bw=  logical(imread(full_mask_name));

            %                     figure(1); imshow(imadjust(image_gray)); title('image');
            %                     figure(2); imshow(image_bw); title('mask');
            %                     close all;
            %         image_gray = imadjust(mat2gray(image_gray));
            image_gray_masked = image_gray(image_bw);
            X = double(sort(image_gray_masked(:)));

            pixel_list = [pixel_list;mean(X)];

        end
    end


    [pdf_intensity x_index ] = ksdensity(pixel_list,0:255);




end
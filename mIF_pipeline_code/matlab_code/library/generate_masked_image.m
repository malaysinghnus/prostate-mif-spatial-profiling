function rgb_masked=generate_masked_image(gray_image,binary_mask,dimmer)

    gray_masked =zeros(size(gray_image));
    BW=binary_mask;

    b=bwboundaries(BW);   % BW being your binary image
    mask=false(size(BW));
    for i = 1:length(b)
        for j = 1:length(b{i})
            ind = b{i}(j,:);
            mask(ind(1),ind(2))=1;
        end
    end
    se = strel('disk',10);

    mask = imdilate(mask,se);

    gray_masked(mask) = 255;
    
    gray_image = dimmer*gray_image;
    
    gray_image(mask) = 255;
    
  rgb_masked = cat(3, uint8(gray_masked), uint8(gray_masked), uint8(gray_image));
 
end

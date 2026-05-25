

function cellpatch = crop_cell_patch(rect,imgg,ch_indicator)

ch_color(1,:) = [0 0 1];
ch_color(2,:) = [0 1 0];
ch_color(3,:) = [1 1 0];
ch_color(4,:) = [1 0 0];
ch_color(5,:) = [0 1 1];

cellpatch = zeros([size(imcrop(imgg(:,:,1),rect)),3],'uint8');

for i = 1:length(ch_indicator)
    if ch_indicator(i)
        cropped_patch = imcrop(imgg(:,:,i),rect);
        for j = 1:3
            if ch_color(i,j)
                cellpatch(:,:,j) = cellpatch(:,:,j) + cropped_patch;
            end
        end
    end
end

end


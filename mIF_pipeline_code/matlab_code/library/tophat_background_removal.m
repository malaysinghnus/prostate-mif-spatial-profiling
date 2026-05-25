%Function to remove background  using tophat
%INPUT
%I: gray channel FL image
%disk_size: size of disk structuring element

%OUTPUT:
%J: gray channel FL image

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function J = tophat_background_removal(I,disk_size)


    se = strel('disk',disk_size);
    J = imtophat(I,se);

    
%     fig=figure(1);
%     subplot(2,1,1);
%     imshow(I); title('Input');  %colorbar ; colormap('jet');
%     colorbar ; colormap('jet');
%     
%     subplot(2,1,2);
%     imshow(J); title('Tophat I');  %colorbar ; colormap('jet');
%     colorbar ; colormap('jet');
%     close all;
end
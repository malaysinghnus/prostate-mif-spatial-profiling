%Function to enhance contrast using tophat and bothat filtering
%INPUT
%I: gray channel FL image
%disk_size: size of disk structuring element

%OUTPUT:
%J: gray channel FL image

% Ref: https://www.mathworks.com/help/images/ref/imbothat.html

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function J = enhance_contrast_tophat_bothat(I,disk_size)


    se = strel('disk',disk_size);
    imtophat_I = imtophat(I,se);
    imbothat_I=imbothat(I,se);
    J = imsubtract(imadd(I,imtophat_I),imbothat_I);

% 
%     fig=figure(1);
%     subplot(2,2,1);
%     imshow(I); title('Input');  %colorbar ; colormap('jet');
%     colorbar ; colormap('jet');
%     
%     subplot(2,2,2);
%     imshow(imtophat_I); title('Tophat I');  %colorbar ; colormap('jet');
%     colorbar ; colormap('jet');
%     
%     subplot(2,3,3);
%     imshow(imbothat_I); title('Bothat I');  %colorbar ; colormap('jet');
%     colorbar ; colormap('jet');
% 
%     subplot(2,3,4);
%     imshow(J);
%     colorbar ; colormap('jet');
%     title('Output');
% 
%     close all;
end
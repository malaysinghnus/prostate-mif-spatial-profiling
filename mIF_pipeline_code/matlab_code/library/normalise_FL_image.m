%Function to normalize FL
%INPUT
%I: gray channel FL image
%degreeOfSmoothing: degreeOfSmoothing for bilateral filter
%spatialSigma: sigma for bilateral filter

%OUTPUT:
%J: gray channel FL image

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function J = normalise_FL_image(I,degreeOfSmoothing,spatialSigma)


    
    J =imbilatfilt(I);
%     mean_J = mean(J(:));
%     min_J = min(J(:));
%     max_J = max(J(:));
%     J = J-min_J;
%     if(max_J>0)
%         J = J/(max_J-min_J);
%     end
     J  = uint8(255* mat2gray(J));
%         fig=figure(1);
%     subplot(2,1,1);
%     imshow(I); title('Input');  %colorbar ; colormap('jet');
%     colorbar ; colormap('jet');
%     
%     subplot(2,1,2);
%     imshow(J); title('Normalize');  %colorbar ; colormap('jet');
%     colorbar ; colormap('jet');
%     close all;
    
end
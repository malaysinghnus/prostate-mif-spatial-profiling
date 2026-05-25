%Function to remove bakground in FL channels
%INPUT
%gray_channel: gray channel FL image

%OUTPUT:
%gray_channel_out: gray channel FL image

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function gray_channel_out = remove_background(gray_channel,function_params)

    gray_channel_out = gray_channel;

    if(contains(function_params.type,'global'))
        BW = imbinarize(gray_channel,'global');
        gray_channel_out     =uint8(double(gray_channel).*double(BW));
    end

    if(contains(function_params.type,'adaptive'))
        gray_channel_blur = imgaussfilt(gray_channel,function_params.smooth);
        T = adaptthresh(gray_channel_blur,function_params.sensitivity);
        BW = imbinarize(gray_channel_blur,T);
        gray_channel_out     =uint8(double(gray_channel).*double(BW));
    end


    if(contains(function_params.type,'tophat'))
        if(function_params.smooth>0)
            gray_channel_blur = imgaussfilt(gray_channel,function_params.smooth);
            gray_channel_tophat = tophat_background_removal(gray_channel_blur,function_params.disk_radius);
        else
            gray_channel_tophat = tophat_background_removal(gray_channel,function_params.disk_radius);
        end
        BW=imbinarize(gray_channel_tophat);
        dilation_structuring_element = strel('disk',3);
        BW = imdilate(BW,dilation_structuring_element);

        gray_channel_out     =uint8(double(gray_channel).*double(BW));
    end


     if(contains(function_params.type,'gaussian'))
        gray_channel_blur = imgaussfilt(gray_channel,function_params.smooth);        
        gray_channel_out     =uint8(double(gray_channel_blur));
    end


%     fig=figure(1);
%     imshowpair(gray_channel,gray_channel_out,'montage');
%     colorbar ; colormap('jet');
%     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
%     close all;


%     if(contains(function_params.type,'rolling'))
%         % function_params.ballRadius =5; %Default
%         % function_params.smooth=2;
%
%         [bg_rolling,gray_channel_out,binary3D] = rollingBallBackgroundViaBinary3D(gray_channel,function_params.ballRadius,function_params.smooth);
%
%
%     end
%

end
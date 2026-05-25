%Function to get color name and RGB index for individual FL channel
%INPUT
% channel_index: Channel index in standard QPTIFF file
%OUTPUT
% channel_color: RGB values of channel color
% color_name: Name of color

% Steps:
% 1) Indentify color and color name according to channel index
% 2) Return the header_names.

% This function is useful in visualization  and plots

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function [channel_color,color_name] = get_channel_color(channel_index)
    % ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan

    channel_color=[1 1 1]; %White
    color_name="White";
    switch channel_index
        case 1
            channel_color=[0 0 1]; %Blue
            color_name="Blue";
        case 2
            channel_color=[0 1 0]; %Green
            color_name="Green";
        case 3

            channel_color=[1 1 0]; %Yellow
            color_name="Yellow";
        case 4
            channel_color=[1 0 0]; %Red
            color_name="Red";
        case 5
            channel_color=[0 1 1]; %Cyan
            color_name="Cyan";
        otherwise
            fprintf('Default color is white. Invalid Channel Index%d\n',channel_index);
    end
end
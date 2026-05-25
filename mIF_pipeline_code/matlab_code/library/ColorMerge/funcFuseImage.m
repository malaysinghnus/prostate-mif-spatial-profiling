%Function by ONG Kok Haur for fusing two color images for visualization purposes.
function out = funcFuseImage(imForeground, imBackground, iOpacityValue)

    Foreground = im2double(imForeground)*350-50;
    % Foreground = Foreground*10;
    Background = im2double(imBackground);
    % build alpha layer for Foreground
    alpha = bsxfun(@times, ones(size(Foreground,1), size(Foreground,2)), iOpacityValue);
    alpha(size(Foreground))=0;

    % % find a scale dynamically with some limit
    Foreground_min = min( min(Foreground(:)), -50 );
    Foreground_max = max( max(Foreground(:)), 300 );

    % overlay the image by blending
    Background_blending = bsxfun(@times, Background, bsxfun(@minus,1,alpha));
    Foreground_blending = bsxfun( @times, bsxfun( @rdivide, ...
        bsxfun(@minus, Foreground, Foreground_min), ... 
        Foreground_max-Foreground_min ), alpha );


    if  size(Background_blending, 3) == 1
        Background_blending = cat(3, Background_blending, Background_blending, Background_blending);
    end
    out = Background_blending + Foreground_blending;
end
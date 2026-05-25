function [Transformation] = registerImages_rigid_multimodal(Moving_Image,Reference_Image)
    %registerImages  Register grayscale images using multimodal intensity based
    %rigid transformation.

    fixedRef = imref2d(size(Reference_Image));
    movingRef = imref2d(size(Moving_Image));
    % Intensity-based registration
    [optimizer_multimodal, metric_multimodal] = imregconfig('multimodal'); %One-plus-one evolutionary optimizer configuration in case of Multimodal registration.
%     optimizer_multimodal.MaximumIterations =100;
    optimizer_multimodal.Epsilon = optimizer_multimodal.Epsilon*0.1;    
    optimizer_multimodal.InitialRadius = optimizer_multimodal.InitialRadius*0.1;
    
    % Align centers of image
    fixedCenterXWorld = mean(fixedRef.XWorldLimits);
    fixedCenterYWorld = mean(fixedRef.YWorldLimits);
    movingCenterXWorld = mean(movingRef.XWorldLimits);
    movingCenterYWorld = mean(movingRef.YWorldLimits);
    translationX = fixedCenterXWorld - movingCenterXWorld;
    translationY = fixedCenterYWorld - movingCenterYWorld;
    % Coarse alignment
    initTform = affine2d();
    initTform.T(3,1:2) = [translationX , translationY];

    % Apply Gaussian blur
    fixedInit = imgaussfilt(Reference_Image,1);
    movingInit = imgaussfilt(Moving_Image,1);
    % Normalize images
    movingInit = mat2gray(movingInit);
    fixedInit = mat2gray(fixedInit);

    % Apply transformation
    tform = imregtform(movingInit,movingRef,fixedInit,fixedRef,'rigid',optimizer_multimodal,metric_multimodal,'PyramidLevels',3,'InitialTransformation',initTform);
    Transformation = tform;
end
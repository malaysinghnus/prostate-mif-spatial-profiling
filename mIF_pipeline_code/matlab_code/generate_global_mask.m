%Function to generate global mask using Difference of Gaussians.
%INPUT:
%Input_Image: Input image. 
%ImageType: Name of the kit used: PDL1, PD1, Tact, HE.
%OUTPUT:
%MASK: Binary (logical) mask indicating foreground in white/1. 

%Steps:
% 1) Read the image at low magnification
% 2) use generate_global_mask() to compute the mask.
% #) use write_new_QPTIF() to save the global mask with DAPI channel

% All rights reserved, Laurent Gole and Malay Singh, A*STAR, IMCB-CMPL 2020
function MASK = generate_global_mask(Input_Image,ImageType)
        % CONVERT H& E images to Optical Density
        if strcmp(ImageType,'H&E')
            [x y z] = size(Input_Image) ;
            Image   = double(Input_Image)                    ;
            Image   = reshape(double(Image), [], 3) ;
            I0      = 255                           ;
            % calculate optical density image :
            OD      = -log((Image+1)/I0)            ;
            ODim    = reshape(OD,[x y z])           ;
            ODim    = uint8(255.*ODim)              ;
            ODg     = rgb2gray(ODim)                ;
            Input_Image = ODg ;
        else
            ODg     = (Input_Image)                ;
        end
        % auto enhancement adjust the intensity of the image.
        % if the image is already saturated it s not gonna change that.
        [countsR,~] = imhist(ODg)       ;
        CR          = countsR(2:end)          ;
        sumR        = cumsum(100*CR./sum(CR)) ;
        if strcmp(ImageType,'H&E')
            MAXR   = find(sumR>=99,1,'first')./255  ;
            MINR   = 1./255                         ;
            ODca = imadjust(ODg,[MINR MAXR],[]);
        else
            MAXR   = find(sumR>=90,1,'first')./255  ;
            MINR   = 1./255                         ;
            ODca = imadjust(ODg,[MINR MAXR],[]);
        end

        % GLOBAL MASK DETECTION H&E 20X:
        % Difference of Gaussian (DoG) filtering:_______
        K2 = imgaussfilt(ODca,17);
        K1 = imgaussfilt(ODca,20);
        J = imsubtract(K2,K1) ;
        % median filtering for slight noise removal.
        J = medfilt2(J);
        % otsu graythresh Thresholding:
%         J2Mask = J>=(0.5*max(graythresh(J),0.000001).*255) ; % by LG
        J2Mask = J>=(0.3*max(graythresh(J),0.000001).*255) ;
        [x,y,z] = size(ODg) ;
        pct = 0.1/100 ;
        closingparam = 20 ;
        J2 = imerode(imdilate(J2Mask(round(pct * x ):end-round(pct * x ),round(pct * y ):end-round(pct * y ),:),strel('disk',closingparam)),strel('disk',closingparam)) ;
        J2 = customfillholes(J2,'edges') ;


        % SOME SPECIAL EXTREME CASE OF FULL OR EMPTY MASK:
        if sum(J2(:)) >= 0.95*(size(J2,1)*size(J2,2))
            J = imfilter(J, fspecial('average',8)) ;
            J2Mask = J>=(0.55*max(graythresh(J),0.000001).*255) ;
            [x,y,z] = size(ODg) ;
            pct = 1.5/100 ;
            closingparam = 20 ;
            J2 = imerode(imdilate(J2Mask(round(pct * x ):end-round(pct * x ),round(pct * y ):end-round(pct * y ),:),strel('disk',closingparam)),strel('disk',closingparam)) ;
            J2 = customfillholes(J2,'edges') ;
        end
        % if mask is completely full or empty:
        if numel(unique(J2))==1
            % if mask is empty
            if sum(J2(:))==0
                incr = 0 ;
                while sum(J2(:)) == 0
                    incr = incr + 0.1;
                    J2Mask = J>=((0.5-incr)*max(graythresh(J),0.000001).*255) ;
                    [x,y,z] = size(ODg) ;
                    pct = 0.1/100 ;
                    closingparam = 20 ;
                    J2 = imerode(imdilate(J2Mask(round(pct * x ):end-round(pct * x ),round(pct * y ):end-round(pct * y ),:),strel('disk',closingparam)),strel('disk',closingparam)) ;
                    J2 = customfillholes(J2,'edges') ;
                end
                % elseif mask is full
            elseif sum(J2(:)) == (size(J2,1)*size(J2,2))
                incr = 0 ;
                while sum(J2(:)) == (size(J2,1)*size(J2,2))
                    [tx,ty] = size(J2) ;
                    cpct = (1+incr)/100 ;
                    cpx = round(cpct * tx );  cpy = round(cpct * ty ) ;
                    incr = incr + 1;
                    J2 = imerode(imdilate(J2Mask(round(pct * x ):end-round(pct * x ),round(pct * y ):end-round(pct * y ),:),strel('disk',closingparam)),strel('disk',closingparam)) ;
                    J2(1:cpx,:) = 0 ;
                    J2(:,1:cpy) = 0 ;
                    J2 (end-cpx:end,:) = 0 ;
                    J2 (:,end-cpy:end) = 0 ;
                    J2 = customfillholes(J2,'edges') ;
                end
            end
        end

        % more binary filtering based on size and eccentricity:
        J2Mask(round(pct * x ):end-round(pct * x ),round(pct * y ):end-round(pct * y ),:) = J2 ;
        A = regionprops(J2Mask,'Area');
        MaxArea = max([A.Area]) ;
        pct_max_size = 1/100 ;
        J2blurr = (imgaussfilt(double(J2Mask),30)) ;
        J2Mask = J2blurr>=quantile(J2blurr(:),0.90) ;
        J2 = bwareaopen(J2Mask,round(pct_max_size*MaxArea)) ;
        J2 = (imfill(J2,'holes')) ;
        J2 = imdilate(J2,strel('disk',10));
        MASK = repmat(J2,[1,1,z]) ;
        MASK = bwpropfilt(MASK,'Eccentricity',[0 0.99]) ;
        
% 
%         figure(1) ; imagesc(ODg); title('ODg'); colorbar;  colormap("jet");
%         figure(2) ; imagesc(J); title('J'); colorbar; colormap("jet");
%         figure(3) ; imagesc(J2); title('J2'); colorbar; colormap("jet");
%         figure(4) ; imagesc(J2Mask); title('J2Mask');colorbar; colormap("jet");
%         figure(5) ; imagesc(immultiply(ODca,MASK)); title('ODCa x MASK');colorbar; colormap("jet");
%         figure(6) ; imagesc(Input_Image); title('Input Image');colorbar; colormap("jet");
%         figure(7) ; imagesc(MASK); title('Final MASK');colorbar; colormap("jet");
%         figure(8) ; imshowpair(ODca,MASK);  title('ODCa and  MASK');
%         close all;
        
        
end

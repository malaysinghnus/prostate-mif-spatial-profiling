%Function to compute the thickness of the tissue boundary.
% Used VectraPolarisIO.collate_extracted_blocks_from_mat_collapsed()
% Steps:
% 1) Threshold using global mask
% 2) Dilate iteratively
% 3) compute foreground area at each iteration
% 4) plot the area w.r.t. erosion/dilation

% clc;clear;close all;
% INPUT:
% folder_path: path to individual slide scans sorted according to their ID
% % kit_name: Name of Kit.  kit_name is used to define the VectraPolaris Object
% OUTPUT:
% The plot for global edge mask w.r.t erosion/dilation and global tissue mask are saved along with the original qptiff files in the same folder. 
% The statistics are also saved to "xxx_c_masked_image_statistics.mat"

% All rights reserved, Laurent Gole and Malay Singh, A*STAR, IMCB-CMPL 2020

function run_to_analyse_tissue_thickness(folder_path, kit_name)

    tStart = tic;
    ImageType= 'Multiplex';
    %     kit_name = 'pd-l1';
    %     folder_path = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\';
    MagnificationIndex =3;
    path_list = dir(folder_path);
    %
    %
    %
    %     %
    %     % tic
    %     % P = 'D:\DATA\Vectggrapolaris\BLUR_DETECTION TEST\5369_15_S3_PD1_20x' ;
    %     P = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\384_18_S2_PDL1_20x';

    % path_prefix = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\384_18_S2_PDL1_20x\';

    for i=3:length(path_list)

        path_prefix = strcat(folder_path, path_list(i).name,filesep);
        slideID = path_list(i).name;
        %     path_prefix = 'D:\codes\Multiplex_Ultivue\Prostrate_PD1\prostate20x\Prostate_2\Scan1';

        P = path_prefix;

        fprintf('Analysing Prostate %s all channels in folder:\n %s\n' , kit_name, path_prefix);

        %Script by Laurent
        imds = imageDatastore(P,'FileExtensions', {'.qptiff'}) ;
        VPIO = VectraPolarisIO(imds.Files{1}) ;



        VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;

        IMPARAM =0;
        %     toc
        %     tic
        %% SCRIPT FOR WITING GLOBAL MASK ON IMAGE
        % read lower Resolution in memory:
        fprintf('Reading images at page index for global mask: %d\n', VPIO.Indexes.Channels{1}(MagnificationIndex));
        % Hnd E image
        %IDX = VPIO.Indexes.RresIndex(3);
        % or

        parameters.Index_list = [];
        for ImageFilterIndex=1:VPIO.Filters.Nchannel
            parameters.Index_list =   [parameters.Index_list, VPIO.Indexes.Channels{ImageFilterIndex}(MagnificationIndex)]  ;

        end
        fprintf('Reading images at page index for collapsed image:\n');
        parameters.Index_list
        %     for j=1:length(parameters.Index_list)
        %         fprintf(' %d\n', parameters.Index_list(j));
        %     end
        %



        IDX = VPIO.Indexes.Channels{1}(MagnificationIndex) ;



        D3 = VPIO.read(IDX);

        %     tmppath = VPIO.createTif(VPIO.ImSize) ;
        tmppath = VPIO.createTif(size(D3));

        % CONVERT H& E images to Optical Density
        if strcmp(ImageType,'H&E')
            [x y z] = size(D3) ;
            Image   = double(D3)                    ;
            Image   = reshape(double(Image), [], 3) ;
            I0      = 255                           ;
            % calculate optical density image :
            OD      = -log((Image+1)/I0)            ;
            ODim    = reshape(OD,[x y z])           ;
            ODim    = uint8(255.*ODim)              ;
            ODg     = rgb2gray(ODim)                ;
            D3 = ODg ;
        else
            ODg     = (D3)                ;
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
        J2Mask = J>=(0.5*max(graythresh(J),0.000001).*255) ;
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
        %         J2Mask = J2blurr>=1 ;
        J2Mask = J2blurr>=quantile(J2blurr(:),0.90) ;

        J2 = bwareaopen(J2Mask,round(pct_max_size*MaxArea)) ;
        J2 = (imfill(J2,'holes')) ;
        J2 = imdilate(J2,strel('disk',10));
        MASK = repmat(J2,[1,1,z]) ;
        MASK = bwpropfilt(MASK,'Eccentricity',[0 0.99]) ;

        MASKHR = imresize(MASK,VPIO.ImSize(1:2)) ;
        mkdir([P filesep 'output']);
        write_new_QPTIF(VPIO,2,[P filesep 'output' filesep path_list(i).name '_with_global_mask.qptiff'],uint8(MASKHR),1,'Global_Mask');

        %
        %             figure ; imagesc(ODg)
        %             figure ; imagesc(J)
        %             figure ; imagesc(J2)
        %             figure ; imagesc(J2Mask)
        %             figure ; imagesc(immultiply(ODca,MASK))
        %             figure ; imagesc(D3)
        %
        %             figure ; imshowpair(ODca,MASK)
        %
        %
        %
        %
        %

        %function to use the mask and correponding channels' data.
        %         x_index = [-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,1,2,3,4,5,6,7,8,9,10];
        x_index = [-15,-14,-13,-12,-11,-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,1,2,3,4,5];

        MASK_dilated = MASK;


        masked_pixel_count_list = [];
        masked_mean_val_list = [];
        masked_mode_val_list = [];
        masked_median_val_list = [];
        masked_std_dev_val_list = [];
        masked_std_err_val_list = [];

        dapi_pixel_count_list = [];
        dapi_mean_val_list = [];
        dapi_mode_val_list = [];
        dapi_median_val_list = [];
        dapi_std_dev_val_list = [];
        dapi_std_err_val_list = [];


        all_pixel_count_list = [];
        all_mean_val_list = [];
        all_mode_val_list = [];
        all_median_val_list = [];
        all_std_dev_val_list = [];
        all_std_err_val_list = [];
        path_index = 1;

        for dilation_steps = x_index

            tStart_iteration = tic;

            MASK_dilated = MASK; %Reset the mask for next data point.

            if (dilation_steps>0)
                for j =1:dilation_steps
                    MASK_next = imdilate(MASK_dilated,strel('disk',25));
                    MASK_previous = MASK_dilated;
                    MASK_dilated = MASK_next;
                end
            else
                for j =1:abs(dilation_steps)
                    MASK_next = imerode(MASK_dilated,strel('disk',25));
                    MASK_previous = MASK_dilated;
                    MASK_dilated = MASK_next;
                end
            end
            edge_mask = logical(MASK_next - MASK_previous);

            %         global_edge_mask = imresize(edge_mask,VPIO.ImSize(1:2)) ;
            global_edge_mask = edge_mask ;

            %
            %         ImSize(1:2)
            %
            parameters.type ='Global_Mask_Edge';
            parameters.dilation_steps = dilation_steps;
            parameters.global_edge_mask = global_edge_mask;
            parameters.global_mask = MASK_previous;


            tStart_extract = tic;
            [binary_patch_path,VPIO] = VPIO.patch_applyfunc_collapsed(tmppath,[256 256],@patch_extractor_using_global_mask_collapsed,parameters,strcat('Patch_extractor_using_global_mask_collapsed_',num2str(parameters.dilation_steps)));

            fprintf("\nProcessed mat files to \n%s\n",binary_patch_path);

            delete (binary_patch_path);

            tEnd_extract = toc(tStart_extract);
            fprintf('Mask based pixel extraction done in %d hours %d minutes and %f seconds\n', floor(tEnd_extract/3600),floor(rem(tEnd_extract,3600)/60), rem(tEnd_extract,60));

            tStart_merge = tic;
            [mat_file_path{path_index},VPIO] = VPIO.collate_extracted_blocks_from_mat_collapsed(tmppath,[256 256],parameters,strcat('Patch_extractor_using_global_mask_collapsed_',num2str(parameters.dilation_steps)));
            fprintf("\nSaved mat files to \n %s\n",mat_file_path{path_index});

            tEnd_merge = toc(tStart_merge);
            fprintf('Mat file merge done in %d hours %d minutes and %f seconds\n', floor(tEnd_merge/3600),floor(rem(tEnd_merge,3600)/60), rem(tEnd_merge,60));

            load(mat_file_path{path_index},'masked_mean_val','masked_mode_val','masked_median_val' , 'masked_std_dev_val','masked_std_err_val');
            masked_mean_val_list= [masked_mean_val_list; masked_mean_val];
            masked_mode_val_list= [masked_mode_val_list; masked_mode_val];
            masked_median_val_list= [masked_median_val_list; masked_median_val];
            masked_std_dev_val_list= [masked_std_dev_val_list; masked_std_dev_val];
            masked_std_err_val_list= [masked_std_err_val_list; masked_std_err_val];

            load(mat_file_path{path_index},'dapi_mean_val','dapi_mode_val','dapi_median_val' , 'dapi_std_dev_val','dapi_std_err_val');
            dapi_mean_val_list= [dapi_mean_val_list; dapi_mean_val];
            dapi_mode_val_list= [dapi_mode_val_list; dapi_mode_val];
            dapi_median_val_list= [dapi_median_val_list; dapi_median_val];
            dapi_std_dev_val_list= [dapi_std_dev_val_list; dapi_std_dev_val];
            dapi_std_err_val_list= [dapi_std_err_val_list; dapi_std_err_val];



            load(mat_file_path{path_index},'all_mean_val','all_mode_val','all_median_val' , 'all_std_dev_val','all_std_err_val');
            all_mean_val_list= [all_mean_val_list; all_mean_val];
            all_mode_val_list= [all_mode_val_list; all_mode_val];
            all_median_val_list= [all_median_val_list; all_median_val];
            all_std_dev_val_list= [all_std_dev_val_list; all_std_dev_val];
            all_std_err_val_list= [all_std_err_val_list; all_std_err_val];


            path_index = path_index+1;

            tEnd_iteration = toc(tStart_iteration);
            fprintf('One iteration is done in %d hours %d minutes and %f seconds\n', floor(tEnd_iteration/3600),floor(rem(tEnd_iteration,3600)/60), rem(tEnd_iteration,60));

        end

        close all;


        x_min = x_index(1)-1;
        x_max = max(x_index)*1.1;

        fig_mean=figure();
        y_min = 0.9*min([masked_mean_val_list(:);all_mean_val_list(:);dapi_mean_val_list(:)]);
        y_max = 1.1*max([masked_mean_val_list(:);all_mean_val_list(:);dapi_mean_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];

        %plot(x_index,mean_val_list,':k+','LineWidth',2,'MarkerSize',5); hold on;
        errorbar(x_index,masked_mean_val_list,masked_std_err_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        errorbar(x_index,all_mean_val_list,all_std_err_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        errorbar(x_index,dapi_mean_val_list,all_std_err_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Mean Pixel Intensity');
        title(strcat('Mean Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_mean, '-djpeg',strcat(path_prefix,filesep,slideID,'_mean_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;

        fig_median=figure();
        y_min = 0.9*min([masked_median_val_list(:);all_median_val_list(:);dapi_median_val_list(:)]);
        y_max = 1.1*max([masked_median_val_list(:);all_median_val_list(:);dapi_median_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];

        plot(x_index,masked_median_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_median_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_median_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Median Pixel Intensity');
        title(strcat('Median Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_median, '-djpeg',strcat(path_prefix,filesep,slideID,'_median_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;

        fig_mode=figure();

        y_min = 0.9*min([masked_mode_val_list(:);all_mode_val_list(:);dapi_mode_val_list(:)]);
        y_max = 1.1*max([masked_mode_val_list(:);all_mode_val_list(:);dapi_mode_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        plot(x_index,masked_mode_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_mode_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_mode_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Mode Pixel Intensity');
        title(strcat('Mode Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_mode, '-djpeg',strcat(path_prefix,filesep,slideID,'_mode_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;


        fig_std_dev=figure();

        y_min = 0.9*min([masked_std_dev_val_list(:);all_std_dev_val_list(:);dapi_std_dev_val_list(:)]);
        y_max = 1.1*max([masked_std_dev_val_list(:);all_std_dev_val_list(:);dapi_std_dev_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];

        plot(x_index,masked_std_dev_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_std_dev_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_std_dev_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Standard Deviation Pixel Intensity');
        title(strcat('Standard Deviation Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_std_dev, '-djpeg',strcat(path_prefix,filesep,slideID,'_std_dev_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;

        fig_std_err=figure();
        y_min = 0.9*min([masked_std_err_val_list(:);all_std_err_val_list(:);dapi_std_err_val_list(:)]);
        y_max = 1.1*max([masked_std_err_val_list(:);all_std_err_val_list(:);dapi_std_err_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        plot(x_index,masked_std_err_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_std_err_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_std_err_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Standard Error Pixel Intensity');
        title(strcat('Standard Error Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_std_err, '-djpeg',strcat(path_prefix,filesep,slideID,'_std_err_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;

        delete (tmppath);
    end
    tEnd = toc(tStart);
    fprintf('Edge Intensity analysis done in %d hours %d minutes and %f seconds for slides in %s \n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60),folder_path);
end

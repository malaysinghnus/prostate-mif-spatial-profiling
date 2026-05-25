%Function to plot Ultivue phenotype detection for individual slides.
% INPUT: output_fig_file_name: output file name slideID: slide ID
% DAPI_centroids: Nuclei centroid idx_ultivue: Ultivue groupings
% ultivue_color_map: Colors for gscatter nuclei_count: Total Nuclei count
% kit_name_print: Display name of Kit legend_char: Legend for plot
% inclusive_legend_char: Extra information to be addeded to the plot
% threshold_type: Thresholding Method

%OUTPUT: Plot is saved to output_fig_file_name

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function plot_ultivue_phenotypes_overlaid_prediction(output_fig_file_name,slideID,DAPI_centroids,idx_ultivue,ultivue_color_map,nuclei_count,kit_name_print,legend_char,inclusive_legend_char,threshold_type_header,path_to_qptiff,area_threshold_method,qptiff_name,kit_name,DAPI_mask,threshold_type)

    close all;
    
    
    fprintf('Overlaid prediction plots and crops in progress...\n');
    
    VPIO = VectraPolarisIO(qptiff_name) ;
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
    fprintf('\nQPTIFF Name:  %s\n' , qptiff_name);
    target_WSI_prediction_size= [VPIO.ImSize(1:2)];
    Ly = target_WSI_prediction_size(1);
    Lx = target_WSI_prediction_size(2);
    
    nuclei_Measurements_pixel_list_ID_DAPI = regionprops(DAPI_mask,DAPI_mask,'PixelIdxList');
    
    fprintf('Region prop done, now defining individual binary masks\n');
    
    poscellmaskcolor = [1 1 1];
    negcellmaskcolor = [0.3 0.3 0.3];
    
    phen_list = unique(idx_ultivue);
    clear index_vector_merged;
    for  phen_iterator = 1:length(phen_list)
        index_vector_merged{phen_iterator} = (idx_ultivue==phen_list(phen_iterator));
        if(phen_list(phen_iterator) ==1)
            color = negcellmaskcolor;
        else
            color= ultivue_color_map(phen_iterator,:);
        end
        count = sum(index_vector_merged{phen_iterator});
        fprintf('Phen id =%d, color = %1.2f  %1.2f %1.2f, count= %d, name = %s \n', phen_list(phen_iterator),color(1),color(2),color(3),count,legend_char{phen_iterator});
    
        if(count>0)
            nuclei_Measurements_pixel_list_ID = nuclei_Measurements_pixel_list_ID_DAPI(index_vector_merged{phen_iterator});
    
            if(~isempty(nuclei_Measurements_pixel_list_ID))
                sampled_binary = false([Ly,Lx]);
    
                for pixel_iterator=1:length(nuclei_Measurements_pixel_list_ID)
                    list_to_mark = nuclei_Measurements_pixel_list_ID(pixel_iterator).PixelIdxList;
                    sampled_binary(list_to_mark) = true;
                end
                phen_binary_mask{phen_iterator} = sampled_binary;
                phen_color{phen_iterator} = color;
            end
        end
    end
    
    %     close all;
    %     figure(1);
    %     subplot(2,2,1);
    %     imagesc(phen_binary_mask{1}); title('Phen 1');
    %     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
    %     subplot(2,2,2);
    %     imagesc(phen_binary_mask{2}); title('Phen 2');
    %     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
    %
    %     close all;
    
    
    className_threshold_header = class(threshold_type_header);
    slideID_print= extractBefore(slideID,'_20x');
    slideID_print= strrep(slideID_print,'_',' ');
    nf = java.text.DecimalFormat;
    
    str_count = char(nf.format(nuclei_count));
    
    marker_size=30;
    
    
    DAPI_centroids_appended =DAPI_centroids;
    idx_ultivue_appended = idx_ultivue;
    ultivue_color_map_appended=ultivue_color_map;
    
    next_index = max(unique(idx_ultivue));
    next_centroid = [NaN,NaN]; %NaN
    next_color = [1 1 1]; %white
    for index = 1:length(inclusive_legend_char)+1
    
        DAPI_centroids_appended = [DAPI_centroids_appended;next_centroid ];
        idx_ultivue_appended = [idx_ultivue_appended;next_index+index];
        ultivue_color_map_appended = [ultivue_color_map_appended;next_color];
    
    end
    %     ultivue_color_map_appended(1,:) = [0 0 1];
    ultivue_color_map_appended_blue = ultivue_color_map_appended;
    ultivue_color_map_appended_blue(1,:) = [0 0 1];
    ultivue_color_map_appended_gray = ultivue_color_map_appended;
    ultivue_color_map_appended_gray(1,:) = [0.3 0.3 0.3];
    %Find list of Predictions
    prediction_folder = [path_to_qptiff 'output' filesep];
    prediction_list = dir([prediction_folder '*_Prediction_*.tif']);
    %             tEnd_parse = toc(tStart_iter);
    
    
    disk_radius = 27;
    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;
    
    str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');
    
    
    %Loop over all Predictions
    for prediction_index =1:length(prediction_list)
        if(contains(prediction_list(prediction_index).name,'cleaned'))
            continue;
        end
    
        %         %Initialize grid xlim([-(0.01*Lx) Lx]); ylim([-(0.01*Ly)
        %         Ly]);
        prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
        prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');

        

    
        fprintf('Processing Prediction:- %s in file.\n%s\n',prediction_name,prediction_mask_file_name);
    
        output_mat_file_name_scale_bar = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data.mat');
    
        switch lower(threshold_type)
            case 'manual_gmm'
                switch lower(area_threshold_method)
                    case 'zero'
                        measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' prediction_name '_20200820_0.mat']; %With tophat background removal in all channels.
                    case 'adaptive'
                        measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' prediction_name '_20200820_adaptive.mat']; %With tophat background removal in all channels.
                end
    
            otherwise
                switch lower(area_threshold_method)
                    case 'zero'
                        measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_' prediction_name '_20201201_0.mat']; %With tophat background removal in all channels.
                    case 'adaptive'
                        measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name '_' prediction_name '_20201201_adaptive.mat']; %With tophat background removal in all channels.
                end
        end
    
        if(isfile(measurement_mat_file_name))
            %This region is viable
    
            if(~isfile(output_mat_file_name_scale_bar))
                %                 tStart_load =tic; prediction_mask =
                %                 logical(imread(prediction_mask_file_name)); tEnd_load =
                %                 toc(tStart_load);
                %
                %                 fprintf('\nPrediction mask loaded in %s, now parsing for
                %                 prediction DAPI mask and
                %                 measurements\n',convert_tic_to_time(tEnd_load));
                %
                %                 [prediction_mask,chosen_method,chosen_threshold_value,chosen_area_mm]
                %                 =
                %                 refine_prediction_mask(prediction_mask,area_threshold_method,);
                %
                %                 fprintf('Regions of %s thresholded using %s method at %d
                %                 (pixels) for region area of %1.2f
                %                 mm^2\n\n',prediction_name,chosen_method,chosen_threshold_value,chosen_area_mm);
                [pos_x, pos_y,w,h,color] = define_center_bounding_box(Lx,Ly,prediction_name,measurement_mat_file_name);
                %                 [pos_x, pos_y,w,h,color] =
                %                 define_center_bounding_box(prediction_mask,Lx,Ly,prediction_name,measurement_mat_file_name);
                box_data.pos_x = pos_x;
                box_data.pos_y = pos_y;
                box_data.w = w;
                box_data.h = h;
                box_data.color = color;
                save(output_mat_file_name_scale_bar,'box_data','-v7.3');
                fprintf('Centroid box data saved to:%s\n',output_mat_file_name_scale_bar);
            else
                %             load(output_mat_file_name_scale_bar,'box_data');
                fprintf('Centroid box data already saved to:%s\nLoading...\n',output_mat_file_name_scale_bar);
    
            end
        else
            fprintf('\nPrediction mask %s is not viable, hence skipping \n',prediction_name);
        end
    end
    
    
    %Load prediction information one by one and plot accordingly Loop over
    %all Predictions
    for prediction_index =1:length(prediction_list)
        if(contains(prediction_list(prediction_index).name,'cleaned'))
            continue;
        end
    
        prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
        prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');
    
        fprintf('Processing Prediction:- %s in file.\n%s\n',prediction_name,prediction_mask_file_name);
    
        output_mat_file_name_scale_bar = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data.mat');
        output_mat_file_name_scale_bar_list = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data_list_gray.mat');
    
        if(isfile(output_mat_file_name_scale_bar))
            close all;
            fig=     figure(1);
            ax = axes();
            % Create the plot
            %             ultivue_color_map_appended(1,:) = [0 0 1];
            %             gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended,'.',10); %Smaller marker size in plot to reducing clubbing together in low res.
            gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended_gray,'.',10); %Smaller marker size in plot to reducing clubbing together in low res.
            hold on;
            set(gca,'YDir','reverse');
            daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    
    
            xlim([-(0.01*Lx) Lx]);
            ylim([-(0.01*Ly) Ly]);
            fprintf('Centroid box data already saved to:%s\nLoading...\n',output_mat_file_name_scale_bar);
            load(output_mat_file_name_scale_bar,'box_data');
            rectangle('Position',[ box_data.pos_x box_data.pos_y box_data.w box_data.h],'EdgeColor',box_data.color,'LineWidth',3);
            xmin = box_data.pos_x -3;
            xmax =  box_data.pos_x +box_data.w+3;
            ymin =   box_data.pos_y -3;
            ymax =  box_data.pos_y+box_data.h+3;
            xlim([ xmin xmax]);
            ylim([ ymin ymax]);
    
            scalebar(ax, 'ScaleLength', (0.1*10000/4.9725),'Location','northeast','Unit','100um'); %100um = 0.1mm
            %scalebar(ax, 'ScaleLength',
            %(0.1*10000/4.9725),'Location','northeast','Unit','0.1mm');
            set(gca,'xticklabel',[]);
            set(gca,'xtick',[]);
            set(gca,'yticklabel',[]);
            set(gca,'ytick',[]);
            legend(gca,'off');
            output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg',strcat('_scalebar_',prediction_name,'_without_legend_zoom_gray.jpg'));
            F = getframe(gca);
            imwrite(F.cdata, output_fig_file_name_scale_bar);
            %             close all;
    
            xlist = DAPI_centroids_appended(:,1);
            ylist = DAPI_centroids_appended(:,2);
            x_index = and(xlist>box_data.pos_x, xlist<box_data.pos_x+box_data.w);
            y_index = and(ylist>box_data.pos_y, ylist<box_data.pos_y+box_data.h);
            merge_index  = and(x_index,y_index);
            idx_box = idx_ultivue_appended(merge_index);
            xlist_box = xlist(merge_index);
            ylist_box = ylist(merge_index);
            refined_xlist = xlist_box-ones(size(xlist_box))*double(box_data.pos_x);
            refined_ylist = ylist_box-ones(size(ylist_box))*double(box_data.pos_y);
    
            box_data_list = box_data;
            box_data_list.xlist = refined_xlist;
            box_data_list.ylist = refined_ylist;
            box_data_list.idx_box = idx_box;
            box_data_list.ultivue_color_map_appended = ultivue_color_map_appended_gray;
    
            save(output_mat_file_name_scale_bar_list,'box_data_list','-v7.3');
            close all;
        end
    end
    
    close all;
    %
    %     %WSI will all small boxes using default color map
    %     fig_ultivue=figure(1);
    %     ax = axes();
    %     % Create the plot
    %     h_scatter=gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended,'.',2); %Smaller marker size in plot to reducing clubbing together in low res.
    %     hold on;
    %     set(gca,'YDir','reverse');
    %     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
    %     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    %     xlim([-(0.01*Lx) Lx]);
    %     ylim([-(0.01*Ly) Ly]);
    %
    %     %Loop over all Predictions
    %     for prediction_index =1:length(prediction_list)
    %         prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
    %         prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');
    %         fprintf('Processing Prediction:- %s in file.\n%s\n',prediction_name,prediction_mask_file_name);
    %         output_mat_file_name_scale_bar = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data.mat');
    %         if(isfile(output_mat_file_name_scale_bar))
    %             fprintf('Centroid box data already saved to:%s\nLoading...\n',output_mat_file_name_scale_bar);
    %             load(output_mat_file_name_scale_bar,'box_data');
    %             rectangle('Position',[ box_data.pos_x box_data.pos_y box_data.w box_data.h],'EdgeColor',box_data.color,'LineWidth',3);
    %         end
    %     end
    %
    %     %Add scale bar and extract
    %
    %     xlim([-(0.01*Lx) Lx]);
    %     ylim([-(0.01*Ly) Ly]);
    %     scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm');
    %     set(gca,'xticklabel',[]);
    %     set(gca,'xtick',[]);
    %     set(gca,'yticklabel',[]);
    %     set(gca,'ytick',[]);
    %     %     axis off;
    %     switch className_threshold_header
    %         case 'char'
    %             threshold_type_header_updated={strcat(slideID_print,32, '#Nuclei:',str_count);threshold_type_header};
    %         case 'cell'
    %             threshold_type_header_updated{1} = strcat(slideID_print,32, '#Nuclei:',str_count);
    %             for index = 1:length(threshold_type_header)
    %                 threshold_type_header_updated{index+1} = threshold_type_header{index};
    %             end
    %     end
    %
    %     title(threshold_type_header_updated);
    %     legend_char_use = legend_char;
    %     legend_char_use{length(legend_char)+1} = ' '; %Empty Line
    %     for index = 1:length(inclusive_legend_char)
    %         legend_char_use{length(legend_char)+index+1} = inclusive_legend_char{index};
    %     end
    %     legend(legend_char_use,'Location','eastoutside','FontSize',10,'NumColumns',1);
    %     % copy the objects
    %     hCopy = copyobj(h_scatter, ax);
    %     % replace coordinates with NaN
    %     set(hCopy,'XData', NaN', 'YData', NaN)
    %     %Set Marker Size
    %     for legend_idx = 1:length(legend_char)
    %         hCopy(legend_idx).MarkerSize = marker_size;
    %     end
    %     legend(hCopy) % Create legend using copied objects
    %     hleg = legend(hCopy);
    %     switch className_threshold_header
    %         case 'char'
    %             threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
    %             threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header);
    %         case 'cell'
    %             threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
    %             threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header{1});
    %             for index = 2:length(threshold_type_header)
    %                 threshold_type_header_legend{index+1} = threshold_type_header{index};
    %             end
    %     end
    %     title(hleg, threshold_type_header_legend);
    %     axis on;
    %     output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_prediction_boxed.jpg');
    %     print(fig_ultivue, '-djpeg',output_fig_file_name_scale_bar, '-r400');
    %
    %     output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_prediction_boxed_without_legend.jpg');
    %     legend(gca,'off');
    %     set(gca,'color',[1 1 1]);
    %     axis on;
    %     F = getframe(gca);
    %     imwrite(F.cdata, output_fig_file_name_scale_bar);
    %     close all;
    %
    %     %WSI will all small boxes using blue -ve color map
    %     fig_ultivue=figure(1);
    %     ax = axes();
    %     % Create the plot
    %     h_scatter=gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended_blue,'.',2); %Smaller marker size in plot to reducing clubbing together in low res.
    %     hold on;
    %     set(gca,'color',[0 0 0]);
    %     set(gca,'YDir','reverse');
    %     daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
    %     set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    %     xlim([-(0.01*Lx) Lx]);
    %     ylim([-(0.01*Ly) Ly]);
    %     set(gca,'color',[0 0 0]);
    %     %Loop over all Predictions
    %     for prediction_index =1:length(prediction_list)
    %         prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
    %         prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');
    %         fprintf('Processing Prediction:- %s in file.\n%s\n',prediction_name,prediction_mask_file_name);
    %         output_mat_file_name_scale_bar = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data.mat');
    %         if(isfile(output_mat_file_name_scale_bar))
    %             fprintf('Centroid box data already saved to:%s\nLoading...\n',output_mat_file_name_scale_bar);
    %             load(output_mat_file_name_scale_bar,'box_data');
    %             rectangle('Position',[ box_data.pos_x box_data.pos_y box_data.w box_data.h],'EdgeColor',box_data.color,'LineWidth',3);
    %             set(gca,'color',[0 0 0]);
    %         end
    %     end
    %     set(gca,'color',[0 0 0]);
    %     %Add scale bar and extract
    %
    %     xlim([-(0.01*Lx) Lx]);
    %     ylim([-(0.01*Ly) Ly]);
    %     scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm','Colour',[1 1 1]);
    %     %     scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm');
    %     set(gca,'xticklabel',[]);
    %     set(gca,'xtick',[]);
    %     set(gca,'yticklabel',[]);
    %     set(gca,'ytick',[]);
    %     %     axis off;
    %     switch className_threshold_header
    %         case 'char'
    %             threshold_type_header_updated={strcat(slideID_print,32, '#Nuclei:',str_count);threshold_type_header};
    %         case 'cell'
    %             threshold_type_header_updated{1} = strcat(slideID_print,32, '#Nuclei:',str_count);
    %             for index = 1:length(threshold_type_header)
    %                 threshold_type_header_updated{index+1} = threshold_type_header{index};
    %             end
    %     end
    %
    %     title(threshold_type_header_updated);
    %     legend_char_use = legend_char;
    %     legend_char_use{length(legend_char)+1} = ' '; %Empty Line
    %     for index = 1:length(inclusive_legend_char)
    %         legend_char_use{length(legend_char)+index+1} = inclusive_legend_char{index};
    %     end
    %     legend(legend_char_use,'Location','eastoutside','FontSize',10,'NumColumns',1);
    %     % copy the objects
    %     hCopy = copyobj(h_scatter, ax);
    %     % replace coordinates with NaN
    %     set(hCopy,'XData', NaN', 'YData', NaN)
    %     %Set Marker Size
    %     for legend_idx = 1:length(legend_char)
    %         hCopy(legend_idx).MarkerSize = marker_size;
    %     end
    %     legend(hCopy) % Create legend using copied objects
    %     hleg = legend(hCopy);
    %     switch className_threshold_header
    %         case 'char'
    %             threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
    %             threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header);
    %         case 'cell'
    %             threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
    %             threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header{1});
    %             for index = 2:length(threshold_type_header)
    %                 threshold_type_header_legend{index+1} = threshold_type_header{index};
    %             end
    %     end
    %     title(hleg, threshold_type_header_legend);
    %     set(gca,'color',[0 0 0]);
    %     axis on;
    %     output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_prediction_boxed_blue.jpg');
    %     print(fig_ultivue, '-djpeg',output_fig_file_name_scale_bar, '-r400');
    %
    %     output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_prediction_boxed_blue_without_legend.jpg');
    %     legend(gca,'off');
    %     set(gca,'color',[0 0 0]);
    %     axis on;
    %
    %     F = getframe(gca);
    %     imwrite(F.cdata, output_fig_file_name_scale_bar);
    %     close all;
    
    
    
    
    %WSI will all small boxes using gray -ve color map
    fig_ultivue=figure(1);
    ax = axes();
    % Create the plot
    h_scatter=gscatter(DAPI_centroids_appended(:,1),DAPI_centroids_appended(:,2),idx_ultivue_appended,ultivue_color_map_appended_gray,'.',2); %Smaller marker size in plot to reducing clubbing together in low res.
    hold on;
    set(gca,'YDir','reverse');
    daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    xlim([-(0.01*Lx) Lx]);
    ylim([-(0.01*Ly) Ly]);
    %Loop over all Predictions
    for prediction_index =1:length(prediction_list)
        if(contains(prediction_list(prediction_index).name,'cleaned'))
            continue;
        end
        prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
        prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');
        fprintf('Processing Prediction:- %s in file.\n%s\n',prediction_name,prediction_mask_file_name);
        output_mat_file_name_scale_bar = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data.mat');
        if(isfile(output_mat_file_name_scale_bar))
            fprintf('Centroid box data already saved to:%s\nLoading...\n',output_mat_file_name_scale_bar);
            load(output_mat_file_name_scale_bar,'box_data');
            rectangle('Position',[ box_data.pos_x box_data.pos_y box_data.w box_data.h],'EdgeColor',box_data.color,'LineWidth',3);
        end
    end
    %Add scale bar and extract
    
    xlim([-(0.01*Lx) Lx]);
    ylim([-(0.01*Ly) Ly]);
    %     scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm','Colour',[1 1 1]);
    scalebar(ax, 'ScaleLength', (5*10000/4.9725),'Location','northeast','Unit','5mm');
    set(gca,'xticklabel',[]);
    set(gca,'xtick',[]);
    set(gca,'yticklabel',[]);
    set(gca,'ytick',[]);
    
    switch className_threshold_header
        case 'char'
            threshold_type_header_updated={strcat(slideID_print,32, '#Nuclei:',str_count);threshold_type_header};
        case 'cell'
            threshold_type_header_updated{1} = strcat(slideID_print,32, '#Nuclei:',str_count);
            for index = 1:length(threshold_type_header)
                threshold_type_header_updated{index+1} = threshold_type_header{index};
            end
    end
    
    title(threshold_type_header_updated);
    legend_char_use = legend_char;
    legend_char_use{length(legend_char)+1} = ' '; %Empty Line
    for index = 1:length(inclusive_legend_char)
        legend_char_use{length(legend_char)+index+1} = inclusive_legend_char{index};
    end
    legend(legend_char_use,'Location','eastoutside','FontSize',10,'NumColumns',1);
    % copy the objects
    hCopy = copyobj(h_scatter, ax);
    % replace coordinates with NaN
    set(hCopy,'XData', NaN', 'YData', NaN)
    %Set Marker Size
    for legend_idx = 1:length(legend_char)
        hCopy(legend_idx).MarkerSize = marker_size;
    end
    legend(hCopy) % Create legend using copied objects
    hleg = legend(hCopy);
    switch className_threshold_header
        case 'char'
            threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
            threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header);
        case 'cell'
            threshold_type_header_legend{1}=strcat(kit_name_print,32,'Phenotype Count; Percentage(%age); Cell Density (#cell/mm^2).');
            threshold_type_header_legend{2}=strcat(slideID_print,':',32,threshold_type_header{1});
            for index = 2:length(threshold_type_header)
                threshold_type_header_legend{index+1} = threshold_type_header{index};
            end
    end
    title(hleg, threshold_type_header_legend);
    axis on;
    output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_prediction_boxed_gray.jpg');
    print(fig_ultivue, '-djpeg',output_fig_file_name_scale_bar, '-r400');
    
    output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg','_scalebar_prediction_boxed_gray_without_legend.jpg');
    legend(gca,'off');
    axis on;
    F = getframe(gca);
    imwrite(F.cdata, output_fig_file_name_scale_bar);
    close all;
    
    
    %Now indivudual crops
    
    MagnificationIndex =1;
    VPIO = VectraPolarisIO(qptiff_name) ;
    VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
    clear gray_channel;
    for channel_index = 1:5
        IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
    
        channel_name = VPIO.Filters.Markers{channel_index};
    
        [channel_color,color_name]= get_channel_color(channel_index);
    
        fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s  Color: %d %d %d, %s \n' ,IDX, channel_index,channel_name,channel_color(1),channel_color(2),channel_color(3),color_name);
    
        gray_channel{channel_index} = VPIO.read(IDX);
    end
    
    
    %
    %     phen_list = unique(idx_ultivue);
    %     for  phen_iterator = 1:length(phen_list)
    %     index_vector_merged{phen_iterator} = (idx_ultivue==phen_list(phen_iterator));
    %     color= ultivue_color_map(phen_iterator);
    %     count = length(index_vector_merged{phen_iterator});
    %     fprintf('Phen id =%d, color = %d %d %d, count= %d\n', phen_list(phen_iterator),color(1),color(2),color(1),count);
    %     end
    
    
    
    %Loop over all Predictions
    for prediction_index =1:length(prediction_list)
         if(contains(prediction_list(prediction_index).name,'cleaned'))
            continue;
        end
    
        prediction_mask_file_name  = strcat(prediction_folder,prediction_list(prediction_index).name);
        prediction_name = extractBefore(extractAfter(prediction_list(prediction_index).name,'_Prediction_'),'.tif');
    
        fprintf('Processing Prediction:- %s in file.\n%s\n',prediction_name,prediction_mask_file_name);
        output_mat_file_name_scale_bar = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data.mat');
        output_mat_file_name_scale_bar_list = strcat(extractBefore(output_fig_file_name,'_plot_ultivue'),'_',prediction_name,'_box_data_list_gray.mat');
        if(and(isfile(output_mat_file_name_scale_bar_list),isfile(output_mat_file_name_scale_bar)))
            fprintf('Centroid box data already saved to:%s\nLoading...\n',output_mat_file_name_scale_bar);
            load(output_mat_file_name_scale_bar,'box_data');
            load(output_mat_file_name_scale_bar_list,'box_data_list');
    
    
    
            %             fig=     figure(3);
            %             ax = axes();
            %             % Create the plot
            %             %             ultivue_color_map_appended(1,:) = [0 0 1];
            %             gscatter(box_data_list.xlist,box_data_list.ylist,box_data_list.idx_box,box_data_list.ultivue_color_map_appended,'.',5); %Smaller marker size in plot to reducing clubbing together in low res.
            %             hold on;
            %             set(gca,'YDir','reverse');
            %             daspect([1 1 1 ]); %Maintain aspect ratio in X Y Z axes
            %             set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            %             xlim([ 0 box_data.w]);
            %             ylim([ 0 box_data.h]);
            %             F = getframe(gca);
            %             scatter_image = F.cdata;
            %             close all;
    
            %             rectangle('Position',[ box_data.pos_x
            %             box_data.pos_y box_data.w
            %             box_data.h],'EdgeColor',box_data.color,'LineWidth',3);
    
            x_min = max(box_data.pos_x -1,0);
            x_max =  min(box_data.pos_x +box_data.w-2,Lx);
            y_min =  max(box_data.pos_y -1,0);
            y_max =  min(box_data.pos_y+box_data.h-2, Ly);
            dapi_binary = DAPI_mask(y_min:y_max,x_min:x_max); %This is cropping in a way
            clear binary_block;
            for  phen_iterator = 1:length(phen_list)
                binary_temp = phen_binary_mask{phen_iterator};
                binary_block{phen_iterator}  = binary_temp (y_min:y_max,x_min:x_max); %This is cropping in a way
            end
    
    
            gray_temp = gray_channel{1} ;
            dapi_gray= gray_temp(y_min:y_max,x_min:x_max); %This is cropping in a way
            gray_temp = gray_channel{2} ;
            gray_block_1 = gray_temp(y_min:y_max,x_min:x_max); %This is cropping in a way
            gray_temp = gray_channel{3} ;
            gray_block_2 = gray_temp(y_min:y_max,x_min:x_max); %This is cropping in a way
            gray_temp = gray_channel{4} ;
            gray_block_3 = gray_temp(y_min:y_max,x_min:x_max); %This is cropping in a way
            gray_temp = gray_channel{5} ;
            gray_block_4 = gray_temp(y_min:y_max,x_min:x_max); %This is cropping in a way
            clear gray_temp;
            merged_channel_list =[2;3;4;5];
            size_block = size(dapi_gray);
    
            [DAPI_channel_color,DAPI_color_name]= get_channel_color(1);
            [channel_color_2,color_name_2]= get_channel_color(2);
            [channel_color_3,color_name_3]= get_channel_color(3);
            [channel_color_4,color_name_4]= get_channel_color(4);
            [channel_color_5,color_name_5]= get_channel_color(5);
    
            DAPI_channel_color = uint8(DAPI_channel_color);
            channel_color_2 = uint8(channel_color_2);
            channel_color_3 = uint8(channel_color_3);
            channel_color_4 = uint8(channel_color_4);
            channel_color_5 = uint8(channel_color_5);
    
    
            no_annotation_region_color = 0; %255,0
    
            % %             %adjust contrast: don't gives tile effect
            %
            %             gray_block_1 = imadjust(gray_block_1); gray_block_2 =
            %             imadjust(gray_block_2); gray_block_3 =
            %             imadjust(gray_block_3); gray_block_4 =
            %             imadjust(gray_block_4);
            %
            %DAPI
            index= dapi_gray>0;
            dapi_color_image_red = uint8(no_annotation_region_color*ones(size_block));
            dapi_color_image_green = uint8(no_annotation_region_color*ones(size_block));
            dapi_color_image_blue = uint8(no_annotation_region_color*ones(size_block));
            dapi_color_image_red(index)=uint8(DAPI_channel_color(1)*dapi_gray(index));
            dapi_color_image_green(index)=uint8(DAPI_channel_color(2)*dapi_gray(index));
            dapi_color_image_blue(index)=uint8(DAPI_channel_color(3)*dapi_gray(index));
    
    
            %CD8
            index= gray_block_1>0;
            channel_color_image_red_1 =uint8( no_annotation_region_color*ones(size_block));
            channel_color_image_green_1 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_blue_1 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_red_1(index)=uint8(channel_color_2(1)*gray_block_1(index));
            channel_color_image_green_1(index)=uint8(channel_color_2(2)*gray_block_1(index));
            channel_color_image_blue_1(index)=uint8(channel_color_2(3)*gray_block_1(index));
    
    
    
            %CD68
            index= gray_block_2>0;
            channel_color_image_red_2 =  uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_green_2 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_blue_2 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_red_2(index)=uint8(channel_color_3(1)*gray_block_2(index));
            channel_color_image_green_2(index)=uint8(channel_color_3(2)*gray_block_2(index));
            channel_color_image_blue_2(index)=uint8(channel_color_3(3)*gray_block_2(index));
    
    
    
            %PDL1
            index= gray_block_3>0;
            channel_color_image_red_3 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_green_3 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_blue_3 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_red_3(index)=uint8(channel_color_4(1)*gray_block_3(index));
            channel_color_image_green_3(index)=uint8(channel_color_4(2)*gray_block_3(index));
            channel_color_image_blue_3(index)=uint8(channel_color_4(3)*gray_block_3(index));
    
    
    
            %panCK
            index= gray_block_4>0;
            channel_color_image_red_4 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_green_4 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_blue_4 = uint8(no_annotation_region_color*ones(size_block));
            channel_color_image_red_4(index)=uint8(channel_color_5(1)*gray_block_4(index));
            channel_color_image_green_4(index)=uint8(channel_color_5(2)*gray_block_4(index));
            channel_color_image_blue_4(index)=uint8(channel_color_5(3)*gray_block_4(index));
    
            %RGB image
    
            merged_dapi_gray_red  =  dapi_color_image_red;
            merged_dapi_gray_blue  = dapi_color_image_blue;
            merged_dapi_gray_green  =dapi_color_image_green;
    
            for ch_index = 1:length(merged_channel_list)
    
                switch merged_channel_list(ch_index)
                    case 2
                        merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_1;
                        merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_1;
                        merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_1;
    
                    case 3
                        merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_2;
                        merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_2;
                        merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_2;
    
                    case 4
                        merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_3;
                        merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_3;
                        merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_3;
    
                    case 5
                        merged_dapi_gray_red  =merged_dapi_gray_red + channel_color_image_red_4;
                        merged_dapi_gray_blue  = merged_dapi_gray_blue+ channel_color_image_blue_4;
                        merged_dapi_gray_green  = merged_dapi_gray_green+channel_color_image_green_4;
                end
            end
    
            merged_color_image_RGB = cat(3,  uint8(merged_dapi_gray_red), uint8(merged_dapi_gray_green), uint8(merged_dapi_gray_blue));
            %Scale bar
            if (size_block(1) >300)
                merged_color_image_RGB_scalebar =  merged_color_image_RGB;
                merged_color_image_RGB_scalebar(((size_block(1)-20): (size_block(1)-15)),45:245,:) = 255;
                merged_color_image_RGB_scalebar = insertText(merged_color_image_RGB_scalebar,[135, (size_block(1)-40)],'100um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',30);
            end
    
    
            output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg',strcat('_scalebar_',prediction_name,'_without_legend_zoom_RGB.tif'));
            if(contains(output_fig_file_name,'rosin_non_zero'))
                imwrite(merged_color_image_RGB_scalebar, output_fig_file_name_scale_bar);
            end
    
    
    
            merged_color_image_RGB_pure= merged_color_image_RGB;
    
            poscellboundary = xor(dapi_binary,imerode(dapi_binary,strel('disk',2))); % All DAPI
    
            %             negcellmask = xor(dapi_binary,binary_block);
            %             negcellboundary = xor(negcellmask,imerode(negcellmask,strel('square',3)));
            %
    
    
            %             merged_color_image_RGB = imoverlay(merged_color_image_RGB,poscellboundary,negcellmaskcolor);
            merged_color_image_RGB = imoverlay(merged_color_image_RGB,poscellboundary,poscellmaskcolor);
            %             merged_color_image_RGB = imoverlay(merged_color_image_RGB,negcellboundary,negcellmaskcolor);
    
            %             scatter_image = imresize(scatter_image,'OutputSize',[box_data.w box_data.h]);
            %             F2  =              imfuse(merged_color_image_RGB,scatter_image,'blend');
            %             merged_color_image_RGB =
            %             imoverlay(boundoverlay,negcellboundary,negcellmaskcolor);
    
            if (size_block(1) >300)
                merged_color_image_RGB(((size_block(1)-20): (size_block(1)-15)),45:245,:) = 255;
                merged_color_image_RGB = insertText(merged_color_image_RGB,[135, (size_block(1)-40)],'100um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',30);
            end
    
    
            output_fig_file_name_scale_bar = strrep(output_fig_file_name,'.jpg',strcat('_scalebar_',prediction_name,'_without_legend_zoom_overlaid_RGB.tif'));
            if(contains(output_fig_file_name,'rosin_non_zero'))
                imwrite(merged_color_image_RGB, output_fig_file_name_scale_bar);
            end
    
            merged_color_image_RGB_t = merged_color_image_RGB_pure;
            clear binary_temp phen_cell_color   poscellboundary;
    
            for  phen_iterator = 1:length(phen_list)
                binary_temp = binary_block{phen_iterator} ;
                phen_cell_color = phen_color{phen_iterator};
                poscellboundary = xor(binary_temp,imerode(binary_temp,strel('disk',2))); % All Phenotype
                merged_color_image_RGB_t = imoverlay(merged_color_image_RGB_t,poscellboundary,phen_cell_color);
                clear binary_temp phen_cell_color   poscellboundary;
            end
    
            if (size_block(1) >300)
                merged_color_image_RGB_t(((size_block(1)-20): (size_block(1)-15)),45:245,:) = 255;
                merged_color_image_RGB_t = insertText(merged_color_image_RGB_t,[135, (size_block(1)-40)],'100um','AnchorPoint','center','boxopacity',0,'textcolor','white','FontSize',30);
            end
    
    
    
            close all;
            fig = figure(1);
            imshow(merged_color_image_RGB);
            title(strcat('RGB',32,prediction_name));
    
            %
            %             fig_scatter=     figure(2);
            %             imshow(merged_color_image_RGB); hold on;
            %             % Create the plot
            %             gscatter(box_data_list.xlist,box_data_list.ylist,box_data_list.idx_box,ultivue_color_map_appended,'.',5); %Smaller marker size in plot to reducing clubbing together in low res.
            %             hold on;
            %             set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            %             xlim([ 0 box_data.w]);
            %             ylim([ 0 box_data.h]);
            %             set(gca,'xticklabel',[]);
            %             set(gca,'xtick',[]);
            %             set(gca,'yticklabel',[]);
            %             set(gca,'ytick',[]);
            %             legend(gca,'off');
            %             print(fig_scatter, '-djpeg',strrep(output_fig_file_name_scale_bar,'.tif','_scatter.tif'), '-r400');
    
            %
            %             fig_scatter_blue=     figure(3);
            %
            %             imshow(merged_color_image_RGB); hold on;
            %             % Create the plot
            %             gscatter(box_data_list.xlist,box_data_list.ylist,box_data_list.idx_box,ultivue_color_map_appended_blue,'.',5); %Smaller marker size in plot to reducing clubbing together in low res.
            %             hold on;
            %             set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            %             xlim([ 0 box_data.w]);
            %             ylim([ 0 box_data.h]);
            %             set(gca,'xticklabel',[]);
            %             set(gca,'xtick',[]);
            %             set(gca,'yticklabel',[]);
            %             set(gca,'ytick',[]);
            %             legend(gca,'off');
            %             print(fig_scatter_blue, '-djpeg',strrep(output_fig_file_name_scale_bar,'.tif','_blue_scatter.tif'), '-r400');
            %
            %
            %             fig_scatter_gray=     figure(3);
            %
            %             imshow(merged_color_image_RGB); hold on;
            %             % Create the plot
            %             gscatter(box_data_list.xlist,box_data_list.ylist,box_data_list.idx_box,ultivue_color_map_appended_gray,'.',5); %Smaller marker size in plot to reducing clubbing together in low res.
            %             hold on;
            %             set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            %             xlim([ 0 box_data.w]);
            %             ylim([ 0 box_data.h]);
            %             set(gca,'xticklabel',[]);
            %             set(gca,'xtick',[]);
            %             set(gca,'yticklabel',[]);
            %             set(gca,'ytick',[]);
            %             legend(gca,'off');
            %             print(fig_scatter_gray, '-djpeg',strrep(output_fig_file_name_scale_bar,'.tif','_gray_scatter.tif'), '-r400');
    
    
            fig_boundary_scatter = figure(4);
    
            imshow(merged_color_image_RGB_t);
            %             title(strcat('RGB',32,prediction_name,'Color overlay'));
            hold on;
            % Create the plot
            ultivue_color_map_appended_gray= ultivue_color_map_appended;
            ultivue_color_map_appended_gray(1,:) =negcellmaskcolor;
            gscatter(box_data_list.xlist,box_data_list.ylist,box_data_list.idx_box,ultivue_color_map_appended_gray,'.',5); %Smaller marker size in plot to reducing clubbing together in low res.
            hold on;
            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            xlim([ 0 box_data.w]);
            ylim([ 0 box_data.h]);
            set(gca,'xticklabel',[]);
            set(gca,'xtick',[]);
            set(gca,'yticklabel',[]);
            set(gca,'ytick',[]);
            legend(gca,'off');
    
            print(fig_boundary_scatter, '-djpeg',strrep(output_fig_file_name_scale_bar,'.tif','_boundary_scatter.tif'), '-r400');
            close all;
            fprintf('RGB crop saved to:%s\n',output_mat_file_name_scale_bar);
        end
    end
end
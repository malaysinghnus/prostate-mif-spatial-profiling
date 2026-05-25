% Function to save FL histogram data
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% overwrite_flag: overwrite flag
%OUTPUT
% Plots and mat files are saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function save_plot_FL_histogram(batch_id,pattern,overwrite_flag)


    function_params.type='tophat';
    function_params.disk_radius=27;
    function_params.smooth=2;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);


    path_list = dir(folder_path);


    if(~isempty(pattern))
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));
        all_index = 1:length(path_list);
        index_list = all_index(contains(name_list(:),pattern));
        % ind = index_list >146;
        % index_list = index_list(ind);
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end
    
    
    WSI_names=["Slide_ID","kit_name", "channel_name",...
        "WSI_Otsu","WSI_Moments",    "WSI_N_peaks",...
        "WSI_N_peaks_less_eq_Otsu","WSI_N_peaks_less_eq_Moments",    "WSI_N_peaks_less_eq_30","WSI_N_peaks_less_eq_50","WSI_N_peaks_less_eq_100",...
        "WSI_Percentage_peaks_less_eq_Otsu","WSI_Percentage_peaks_less_eq_Moments",    "WSI_Percentage_peaks_less_eq_30","WSI_Percentage_peaks_less_eq_50","WSI_Percentage_peaks_less_eq_100",...
        "WSI_Cell_Otsu","WSI_Cell_Moments",    "WSI_Cell_N_peaks",...
        "WSI_Cell_N_peaks_less_eq_Otsu","WSI_Cell_N_peaks_less_eq_Moments",    "WSI_Cell_N_peaks_less_eq_30","WSI_Cell_N_peaks_less_eq_50","WSI_Cell_N_peaks_less_eq_100",...
        "WSI_Cell_Percentage_peaks_less_eq_Otsu","WSI_Cell_Percentage_peaks_less_eq_Moments",    "WSI_Cell_Percentage_peaks_less_eq_30","WSI_Cell_Percentage_peaks_less_eq_50","WSI_Cell_Percentage_peaks_less_eq_100",...%
        "Improved_WSI_Otsu","Improved_WSI_Moments",    "Improved_WSI_N_peaks",...
        "Improved_WSI_N_peaks_less_eq_Otsu","Improved_WSI_N_peaks_less_eq_Moments",    "Improved_WSI_N_peaks_less_eq_30","Improved_WSI_N_peaks_less_eq_50","Improved_WSI_N_peaks_less_eq_100",...
        "Improved_WSI_Percentage_peaks_less_eq_Otsu","Improved_WSI_Percentage_peaks_less_eq_Moments",    "Improved_WSI_Percentage_peaks_less_eq_30","Improved_WSI_Percentage_peaks_less_eq_50","Improved_WSI_Percentage_peaks_less_eq_100",...
        "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments",    "Improved_WSI_Cell_N_peaks",...
        "Improved_WSI_Cell_N_peaks_less_eq_Otsu","Improved_WSI_Cell_N_peaks_less_eq_Moments",    "Improved_WSI_Cell_N_peaks_less_eq_30","Improved_WSI_Cell_N_peaks_less_eq_50","Improved_WSI_Cell_N_peaks_less_eq_100",...
        "Improved_WSI_Cell_Percentage_peaks_less_eq_Otsu","Improved_WSI_Cell_Percentage_peaks_less_eq_Moments",...
        "Improved_WSI_Cell_Percentage_peaks_less_eq_30","Improved_WSI_Cell_Percentage_peaks_less_eq_50","Improved_WSI_Cell_Percentage_peaks_less_eq_100",...
        "WSI_min_width","WSI_max_width","WSI_mean_width","WSI_std_width",...
        "WSI_Cell_min_width","WSI_Cell_max_width","WSI_Cell_mean_width","WSI_Cell_std_width"...
        "Improved_WSI_min_width","Improved_WSI_max_width","Improved_WSI_mean_width","Improved_WSI_std_width"...
        "Improved_WSI_Cell_min_width","Improved_WSI_Cell_max_width","Improved_WSI_Cell_mean_width","Improved_WSI_Cell_std_width"];
    
    

    for channel_index =1:4        
        WSI_phenotype_table_PDL1{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_PD1{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_Tact{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
    
    end
    
    
    for index=index_list
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder_from_qupath))

            tStart_iter = tic;

            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('In Folder : %s index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder : %s \n',outfolder_watershed);
            fprintf('Out Combined Folder : %s \n',outfolder_tile_combined);



            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);

            if(~isfolder(qptiff_folder_path))
                fprintf("Batch ID not defined. Exiting\n");
            end

            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;


            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);
            %Save to MAT
            output_mat_file_name =[path_to_qptiff slideID '_' 'histogram_data.mat'];



            if(or( ~(isfile(output_mat_file_name)), overwrite_flag))

                DAPI_mask = watershed_and_combination(path_to_qptiff,slideID,infolder_from_qupath, outfolder_watershed, outfolder_tile_combined);


                MagnificationIndex =1;
                fprintf('Reading QPTIFF with %s kit in folder:\n%s\n' , kit_name, path_to_qptiff);
                imds = imageDatastore(path_to_qptiff,'FileExtensions', {'.qptiff'}) ;
                VPIO = VectraPolarisIO(imds.Files{1}) ;
                VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;
                channel_names{1} = VPIO.Filters.Markers{1};

                qptiff_name =imds.Files{1};
                % channel_index_list = 1:VPIO.Filters.Nchannel;
                fprintf('QPTIFF Name %s\n' , qptiff_name);

                tmppath = VPIO.createBigTif(VPIO.ImSize) ;
                block_patch_size = [1024 1024] ; %By LG

                for channel_index=2:VPIO.Filters.Nchannel

                    IDX = VPIO.Indexes.Channels{channel_index}(MagnificationIndex);
                    channel_names{channel_index} = VPIO.Filters.Markers{channel_index};

                    fprintf('Reading QPTIFF at index: %d for channel id: %d name: %s \n' ,IDX, channel_index,channel_names{channel_index});


                    channel_data = VPIO.read(IDX);

                    if(contains(function_params.type,'tophat'))
                        channel_data_improved = VPIO.patch_applyfunc_image(IDX,tmppath,block_patch_size,@remove_background,function_params,'Background_Removal_Top_Hat');
                    end


                    channel_data_masked = double(channel_data(DAPI_mask));
                    channel_data_improved_masked = double(channel_data_improved(DAPI_mask));


                    %Rescale channel to grayscale within [0,1]
                    channel_data_gray = double(channel_data)/255.0;
                    channel_data_gray_improved = double(channel_data_improved)/255.0;
                    channel_data_gray_masked = channel_data_masked/255.0;
                    channel_data_gray_improved_masked = channel_data_improved_masked/255.0;






                    %Original data
                    mean_data_vector =channel_data_gray(:);
                    pixel_count = length(mean_data_vector);
                    pixel_information.pixel_histogram{channel_index} =imhist(channel_data_gray);
                    pixel_information.pixel_mean{channel_index} = mean(mean_data_vector);
                    pixel_information.pixel_std{channel_index} = std(mean_data_vector);
                    pixel_information.pixel_std_err{channel_index} = std(mean_data_vector)/sqrt(pixel_count);
                    pixel_information.pixel_min{channel_index} = min(mean_data_vector);
                    pixel_information.pixel_max{channel_index} = max(mean_data_vector);
                    pixel_information.pixel_median{channel_index} = median(mean_data_vector);
                    fprintf('Original data histogram extracted\n');





                    %Improved data
                    mean_data_improved_vector =channel_data_gray_improved(:);
                    improved_pixel_count = length(mean_data_improved_vector);
                    pixel_information.improved_pixel_histogram{channel_index} =imhist(channel_data_gray_improved);
                    pixel_information.improved_pixel_mean{channel_index} = mean(mean_data_improved_vector);
                    pixel_information.improved_pixel_std{channel_index} = std(mean_data_improved_vector);
                    pixel_information.improved_pixel_std_err{channel_index} = std(mean_data_improved_vector)/sqrt(improved_pixel_count);
                    pixel_information.improved_pixel_min{channel_index} = min(mean_data_improved_vector);
                    pixel_information.improved_pixel_max{channel_index} = max(mean_data_improved_vector);
                    pixel_information.improved_pixel_median{channel_index} = median(mean_data_improved_vector);
                    fprintf('Improved data histogram extracted\n');


                    %Original data inside DAPI mask
                    mean_data_masked_vector =channel_data_gray_masked(:);
                    masked_pixel_count = length(mean_data_masked_vector);
                    pixel_information.masked_pixel_histogram{channel_index} =imhist(channel_data_gray_masked);
                    pixel_information.masked_pixel_mean{channel_index} = mean(mean_data_masked_vector);
                    pixel_information.masked_pixel_std{channel_index} = std(mean_data_masked_vector);
                    pixel_information.masked_pixel_std_err{channel_index} =std(mean_data_masked_vector)/sqrt(masked_pixel_count);
                    pixel_information.masked_pixel_min{channel_index} = min(mean_data_masked_vector);
                    pixel_information.masked_pixel_max{channel_index} = max(mean_data_masked_vector);
                    pixel_information.masked_pixel_median{channel_index} = median(mean_data_masked_vector);

                    fprintf('Original data inside DAPI mask histogram extracted\n');



                    %Improved data inside Cell Mask
                    mean_data_improved_masked_vector =channel_data_gray_improved_masked(:);
                    improved_masked_pixel_count = length(mean_data_improved_masked_vector);
                    pixel_information.improved_masked_pixel_histogram{channel_index} =imhist(channel_data_gray_improved_masked);
                    pixel_information.improved_masked_pixel_mean{channel_index} = mean(mean_data_improved_masked_vector);
                    pixel_information.improved_masked_pixel_std{channel_index} = std(mean_data_improved_masked_vector);
                    pixel_information.improved_masked_pixel_std_err{channel_index} = std(mean_data_improved_masked_vector)/sqrt(improved_masked_pixel_count);
                    pixel_information.improved_masked_pixel_min{channel_index} = min(mean_data_improved_masked_vector);
                    pixel_information.improved_masked_pixel_max{channel_index} = max(mean_data_improved_masked_vector);
                    pixel_information.improved_masked_pixel_median{channel_index} = median(mean_data_improved_masked_vector);

                    fprintf('Improved data inside DAPI mask histogram extracted\n');




                end

                fprintf('Saving histogram data %s \n' ,output_mat_file_name);
                save(output_mat_file_name,'pixel_information','channel_names','-v7.3');

            else
                fprintf('Loading histogram data %s \n' ,output_mat_file_name);
                load(output_mat_file_name,'pixel_information' ,'channel_names');
            end


            switch kit_name
                case{'pd-l1','pdl1'}
                    kit_name_print = 'PD-L1';

                case{'pd-1','pd1'}
                    kit_name_print = 'PD-1';

                case{'t-act','tact'}
                    kit_name_print = 'T-act';

            end

            fprintf('Plotting histograms...\n');

            %Plot data with all peaks and so on


            x_index = 0:255;
            close all;
            for channel_index=2:length(channel_names)


                output_plot_file_name =[path_to_qptiff slideID '_' 'histogram_' channel_names{channel_index} '_all_with_peaks'];                

                fig_line_plot = figure(1);

                saturatedData =pixel_information.pixel_histogram{channel_index};
                [pk_pixel_histogram,lk_pixel_histogram] = findpeaks(saturatedData,x_index);
                otsu_thres_pixel = 255*otsuthresh(saturatedData);
                moments_thres_pixel = compute_moments_threshold_from_histogram(saturatedData);
                

                plot(x_index,saturatedData,'-ko','LineWidth',2,'MarkerSize',2); hold on;
                plot(lk_pixel_histogram,pk_pixel_histogram,'kv');

                legend_char{1} = strcat('WSI, Otsu=',32,num2str(otsu_thres_pixel,'%d'),',',32,'Moments=',32,num2str(moments_thres_pixel,'%d'),',',32,'Mean Cell Threshold=',num2str(threshold_list(channel_index),'%d'));
                legend_char{2}= strcat('WSI Peaks, #=',num2str(length(lk_pixel_histogram),'%d'),',','#<=Otsu=',num2str(sum(lk_pixel_histogram<=otsu_thres_pixel),'%d'), ',',32,'#<=Moments=',num2str(sum(lk_pixel_histogram<=moments_thres_pixel),'%d'));

                saturatedData =pixel_information.masked_pixel_histogram{channel_index};
                [pk_masked_pixel_histogram,lk_masked_pixel_histogram] = findpeaks(saturatedData,x_index);
                otsu_thres_masked = 255*otsuthresh(saturatedData);
                moments_thres_masked = compute_moments_threshold_from_histogram(saturatedData);
                
                plot(x_index,saturatedData,':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                plot(lk_masked_pixel_histogram,pk_masked_pixel_histogram,'kv');
                legend_char{3} =strcat('Cell Masked, Otsu=',32,num2str(otsu_thres_masked,'%d'),',',32,'Moments=',32,num2str(moments_thres_masked,'%d'));
                legend_char{4}= strcat('Cell Masked Peaks, #=',num2str(length(lk_masked_pixel_histogram),'%d'),',','#<=Otsu=',num2str(sum(lk_masked_pixel_histogram<=otsu_thres_masked),'%d'), ',',32,'#<=Moments=',num2str(sum(lk_masked_pixel_histogram<=moments_thres_masked),'%d'));

                saturatedData =pixel_information.improved_pixel_histogram{channel_index};
                [pk_improved_pixel_histogram,lk_improved_pixel_histogram] = findpeaks(saturatedData,x_index);
                otsu_thres_improved = 255*otsuthresh(saturatedData);
                moments_thres_improved = compute_moments_threshold_from_histogram(saturatedData);

                plot(x_index,saturatedData,'-bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                plot(lk_improved_pixel_histogram,pk_improved_pixel_histogram,'bv');
                legend_char{5} =strcat('Improved WSI,Otsu=',32,num2str(otsu_thres_improved,'%d'),',',32,'Moments=',32,num2str(moments_thres_improved,'%d'));
                legend_char{6}= strcat('Improved WSI Peaks, #=',num2str(length(lk_improved_pixel_histogram),'%d'),',','#<=Otsu=',num2str(sum(lk_improved_pixel_histogram<=otsu_thres_improved),'%d'), ',',32,'#<=Moments=',num2str(sum(lk_improved_pixel_histogram<=moments_thres_improved),'%d'));


                saturatedData =pixel_information.improved_masked_pixel_histogram{channel_index};
                otsu_thres_improved_masked = 255*otsuthresh(saturatedData);
                moments_thres_improved_masked = compute_moments_threshold_from_histogram(saturatedData);
                
                [pk_improved_masked_pixel_histogram,lk_improved_masked_pixel_histogram] = findpeaks(saturatedData,x_index);
                plot(x_index,saturatedData,':bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                plot(lk_improved_masked_pixel_histogram,pk_improved_masked_pixel_histogram,'bv');
                legend_char{7} = strcat('Improved WSI Cell Masked, Otsu=',32,num2str(otsu_thres_improved_masked,'%d'),',',32,'Moments=',32,num2str(moments_thres_improved_masked,'%d'));
                legend_char{8}= strcat('Improved WSI Cell Masked Peaks, #=',num2str(length(lk_improved_masked_pixel_histogram),'%d'),',','#<=Otsu=',num2str(sum(lk_improved_masked_pixel_histogram<=otsu_thres_improved_masked),'%d'), ',',32,'#<=Moments=',num2str(sum(lk_improved_masked_pixel_histogram<=moments_thres_improved_masked),'%d'));

                hleg=legend(legend_char,'FontSize',8);
                title(hleg, 'Pixel Data Type,Otsu, Moments');

                title_plot = strcat(strrep(extractBefore(slideID,'_S'),'_',' '),',',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '),',',32, 'Histogram');
                title(title_plot);
                ylabel('Count','FontSize',12);
                xlabel('Pixel Intensity','FontSize',12);
                grid on;
                xlim([0 256]);
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'.jpg'), '-r400');
                xticks(0:10:256);
                set(gca,'XTickLabel',0:10:256,'FontSize',9);
                xlim([0 100]);

                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_zoomed_100.jpg'), '-r400');

                xlim([0 50]);
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_zoomed_50.jpg'), '-r400');
                
                close all;
                
                
                
                row_WSI = parse_histogram_data(slideID, kit_name, channel_names{channel_index},...
                    pixel_information.pixel_histogram{channel_index},pixel_information.masked_pixel_histogram{channel_index},...
                    pixel_information.improved_pixel_histogram{channel_index},pixel_information.improved_masked_pixel_histogram{channel_index},...
                    otsu_thres_pixel, moments_thres_pixel,...
                    otsu_thres_masked, moments_thres_masked,...
                    otsu_thres_improved, moments_thres_improved,...
                    otsu_thres_improved_masked,moments_thres_improved_masked,...
                    lk_pixel_histogram,...
                    lk_masked_pixel_histogram,...
                    lk_improved_pixel_histogram,...
                    lk_improved_masked_pixel_histogram);
                
                
                clear temp_table WSI_phenotype_table_temp
                temp_table =cell2table(row_WSI,'VariableNames',WSI_names);
               
                switch lower(kit_name)
                    case{'pd-l1','pdl1'}
                        WSI_phenotype_table_temp = WSI_phenotype_table_PDL1{channel_index-1};
                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table];
                        WSI_phenotype_table_PDL1{channel_index-1} =WSI_phenotype_table_temp;
                    case{'pd-1','pd1'}
                        
                        WSI_phenotype_table_temp = WSI_phenotype_table_PD1{channel_index-1};
                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table];
                        WSI_phenotype_table_PD1{channel_index-1} =WSI_phenotype_table_temp;
                    case{'t-act','tact'}                        
                        
                        WSI_phenotype_table_temp = WSI_phenotype_table_Tact{channel_index-1};
                        WSI_phenotype_table_temp = [WSI_phenotype_table_temp;temp_table];
                        WSI_phenotype_table_Tact{channel_index-1} =WSI_phenotype_table_temp;                     
                end
                clear temp_table WSI_phenotype_table_temp
                
                tt = [WSI_names', row_WSI']; % To check row data 
                

                %Replot without zero bin value.
                fig_line_plot = figure(2);
               
                saturatedData =pixel_information.pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),'-ko','LineWidth',2,'MarkerSize',2); hold on;
                plot(lk_pixel_histogram,pk_pixel_histogram,'kv');
                saturatedData =pixel_information.masked_pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                plot(lk_masked_pixel_histogram,pk_masked_pixel_histogram,'kv');
                saturatedData =pixel_information.improved_pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),'-bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                plot(lk_improved_pixel_histogram,pk_improved_pixel_histogram,'bv');
                saturatedData =pixel_information.improved_masked_pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),':bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                plot(lk_improved_masked_pixel_histogram,pk_improved_masked_pixel_histogram,'bv');

                hleg=legend(legend_char,'FontSize',6);
                title(hleg, 'Non Zero: Pixel Data Type,Otsu, Moments');

                title_plot = strcat('Non Zero',32,strrep(extractBefore(slideID,'_S'),'_',' '),',',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '),',',32, 'Histogram');
                title(title_plot);
                ylabel('Count','FontSize',12);
                xlabel('Pixel Intensity','FontSize',12);
                grid on;
                xlim([1 256]);
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_non_zero.jpg'), '-r400');
                xtick_list =[1,10:10:256];
                xtick_list=xtick_list(:);
                xticks(xtick_list);
                set(gca,'XTickLabel',xtick_list,'FontSize',9);
                xlim([1 100]);

                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_non_zero_zoomed_100.jpg'), '-r400');

                xlim([1 50]);
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_non_zero_zoomed_50.jpg'), '-r400');

                xlim([1 30]);
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_non_zero_zoomed_30.jpg'), '-r400');

                close all;



                %Replot original and improved data separately without zero bin value.
                %Replot original
                fig_line_plot = figure(3);
                
                saturatedData =pixel_information.pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),'-ko','LineWidth',2,'MarkerSize',2); hold on;
                plot(lk_pixel_histogram,pk_pixel_histogram,'kv');
                saturatedData =pixel_information.masked_pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                plot(lk_masked_pixel_histogram,pk_masked_pixel_histogram,'kv');


                hleg=legend(legend_char{1:4},'FontSize',6);
                title(hleg, 'Non Zero Original: Pixel Data Type,Otsu, Moments');

                title_plot = strcat('Non Zero Original',32,strrep(extractBefore(slideID,'_S'),'_',' '),',',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '),',',32, 'Histogram');
                title(title_plot);
                ylabel('Count','FontSize',12);
                xlabel('Pixel Intensity','FontSize',12);
                grid on;
                xlim([1 256]);
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_original_non_zero.jpg'), '-r400');
                xtick_list =[1,10:10:256];
                xtick_list=xtick_list(:);
                xticks(xtick_list);
                set(gca,'XTickLabel',xtick_list,'FontSize',9);
                xlim([1 100]);

                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_original_non_zero_zoomed_100.jpg'), '-r400');

                xlim([1 50]);
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_original_non_zero_zoomed_50.jpg'), '-r400');

                xlim([1 30]);
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_original_non_zero_zoomed_30.jpg'), '-r400');

                close all;




                %Replot original and improved data separately without zero bin value.
                %Replot improved
                fig_line_plot = figure(4);

                saturatedData =pixel_information.improved_pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),'-bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                plot(lk_improved_pixel_histogram,pk_improved_pixel_histogram,'bv');
                saturatedData =pixel_information.improved_masked_pixel_histogram{channel_index};
                plot(x_index(2:end),saturatedData(2:end),':bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                plot(lk_improved_masked_pixel_histogram,pk_improved_masked_pixel_histogram,'bv');

                hleg=legend(legend_char{5:8},'FontSize',6);
                title(hleg, 'Non Zero Improved: Pixel Data Type,Otsu, Moments');

                title_plot = strcat('Non Zero Improved',32,strrep(extractBefore(slideID,'_S'),'_',' '),',',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '),',',32, 'Histogram');
                title(title_plot);
                ylabel('Count','FontSize',12);
                xlabel('Pixel Intensity','FontSize',12);
                grid on;
                xlim([1 256]);
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_improved_non_zero.jpg'), '-r400');
                xtick_list =[1,10:10:256];
                xtick_list=xtick_list(:);
                xticks(xtick_list);
                set(gca,'XTickLabel',xtick_list,'FontSize',9);
                xlim([1 100]);

                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_improved_non_zero_zoomed_100.jpg'), '-r400');

                xlim([1 50]);
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_improved_non_zero_zoomed_50.jpg'), '-r400');

                xlim([1 30]);
                print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_improved_non_zero_zoomed_30.jpg'), '-r400');

                close all;

            end


            %Plot Individual data
            x_index = 0:255;
            close all;
            for channel_index=2:length(channel_names)
                output_plot_file_name =[path_to_qptiff slideID '_' 'histogram_' channel_names{channel_index} '.jpg'];

                fig_line_plot = figure(2);
                plot(x_index,pixel_information.pixel_histogram{channel_index},'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                title_plot = strcat(strrep(extractBefore(slideID,'_S'),'_',' '),',',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '),',',32, 'Histogram');
                title(title_plot);
                ylabel('Count');
                xlabel('Pixel Intensity');
                grid on;
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',output_plot_file_name, '-r400');              
                close all;
            end

            %Plot
            for channel_index=2:length(channel_names)
                output_plot_file_name =[path_to_qptiff slideID '_' 'histogram_' channel_names{channel_index} '_DAPI_masked.jpg'];

                fig_line_plot = figure(3);
                plot(x_index,pixel_information.masked_pixel_histogram{channel_index},'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                title_plot = strcat(strrep(extractBefore(slideID,'_S'),'_',' '),': Cell Masked Histogram:',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '));
                title(title_plot);
                ylabel('Count');
                xlabel('Pixel Intensity (Cell Masked)');
                grid on;
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',output_plot_file_name, '-r400');
                close all;
            end

            %Plot
            for channel_index=2:length(channel_names)
                output_plot_file_name =[path_to_qptiff slideID '_' 'histogram_' channel_names{channel_index} '_improved.jpg'];

                fig_line_plot = figure(4);
                plot(x_index,pixel_information.improved_pixel_histogram{channel_index},'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                title_plot = strcat(strrep(extractBefore(slideID,'_S'),'_',' '),': Improved Histogram:',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '));
                title(title_plot);
                ylabel('Count');
                xlabel('Pixel Intensity');
                grid on;
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',output_plot_file_name, '-r400');
                close all;
            end


            %Plot
            for channel_index=2:length(channel_names)
                output_plot_file_name =[path_to_qptiff slideID '_' 'histogram_' channel_names{channel_index} '_improved_DAPI_masked.jpg'];

                fig_line_plot = figure(5);
                plot(x_index,pixel_information.improved_masked_pixel_histogram{channel_index},'-ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                title_plot = strcat(strrep(extractBefore(slideID,'_S'),'_',' '),': Improved Cell Masked Histogram:',32,kit_name_print,'->',strrep(channel_names{channel_index},'_',' '));
                title(title_plot);
                ylabel('Count');
                xlabel('Pixel Intensity (Cell Masked)');
                grid on;
                % set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
                print(fig_line_plot, '-djpeg',output_plot_file_name, '-r400');
                close all;
            end


            %Saving CSV until now
            clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name 
            
            for channel_index =1:4
                
                [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pdl1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_histogram_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_PDL1{channel_index}, output_csv_file_name_PDL1);
                
                [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pd1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_histogram_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_PD1{channel_index}, output_csv_file_name_PD1);
                
                [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                phenotype_name = get_phenotype_name('tact');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_histogram_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_Tact{channel_index}, output_csv_file_name_Tact);
            end
            clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name 
    

            fprintf("Done\n");
            clear pixel_information

            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for saving and plotting %s is %s (hh:mm:ss).\n',slideID, convert_tic_to_time(tEnd_iter));
        end
    end
    
    
    %Saving complete CSV
    clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name
    
    for channel_index =1:4
        
        [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
        phenotype_name = get_phenotype_name('pdl1');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_histogram_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
        writetable(WSI_phenotype_table_PDL1{channel_index}, output_csv_file_name_PDL1);
        
        [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
        phenotype_name = get_phenotype_name('pd1');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_histogram_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
        writetable(WSI_phenotype_table_PD1{channel_index}, output_csv_file_name_PD1);
        
        [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
        phenotype_name = get_phenotype_name('tact');
        channel_name = extractBefore(phenotype_name{channel_index},'_');
        output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_histogram_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
        writetable(WSI_phenotype_table_Tact{channel_index}, output_csv_file_name_Tact);
    end

    
  
end

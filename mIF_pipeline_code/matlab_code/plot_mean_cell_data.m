%Function to plot the mean cell intensity statistics
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function plot_mean_cell_data(batch_id, pattern)

    disk_radius = 27;

    function_params.type='tophat';
    function_params.disk_radius=disk_radius;
    function_params.smooth=2;


    tStart = tic;

    min_index=3;

    [root_folder,folder_path,out_folder_path_watershed,out_folder_path_combined,max_index] = define_all_paths(batch_id);

    path_list = dir(folder_path);

    if(~isempty(pattern))

        %
        %Selecting the patients for analysis.
        path_list_table = struct2table(path_list);
        name_list = table2array(path_list_table(1:end,1));


        all_index = 1:length(path_list);
        index_list =  all_index(contains(name_list(:),pattern));
        % ind = index_list >146;
        % index_list = index_list(ind);
        max_index = max(index_list);
    else
        index_list =min_index:max_index;
    end

    WSI_names=["Slide_ID","kit_name", "channel_name",...
        "WSI_Cell_Manual",...
        "WSI_Cell_Otsu","WSI_Cell_Moments",    "WSI_Cell_N_peaks",...
        "WSI_Cell_N_peaks_less_eq_Manual",...
        "WSI_Cell_N_peaks_less_eq_Otsu","WSI_Cell_N_peaks_less_eq_Moments",    "WSI_Cell_N_peaks_less_eq_30","WSI_Cell_N_peaks_less_eq_50","WSI_Cell_N_peaks_less_eq_100",...
        "WSI_Cell_Percentage_signal_less_eq_Manual",...
        "WSI_Cell_Percentage_signal_less_eq_Otsu","WSI_Cell_Percentage_signal_less_eq_Moments",    "WSI_Cell_Percentage_signal_less_eq_30","WSI_Cell_Percentage_signal_less_eq_50","WSI_Cell_Percentage_signal_less_eq_100",...
        "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments",    "Improved_WSI_Cell_N_peaks",...
        "Improved_WSI_Cell_N_peaks_less_eq_Otsu","Improved_WSI_Cell_N_peaks_less_eq_Moments",    "Improved_WSI_Cell_N_peaks_less_eq_30","Improved_WSI_Cell_N_peaks_less_eq_50","Improved_WSI_Cell_N_peaks_less_eq_100",...
        "Improved_WSI_Cell_Percentage_signal_less_eq_Otsu","Improved_WSI_Cell_Percentage_signal_less_eq_Moments",    "Improved_WSI_Cell_Percentage_signal_less_eq_30","Improved_WSI_Cell_Percentage_signal_less_eq_50","Improved_WSI_Cell_Percentage_signal_less_eq_100",...
        "WSI_Cell_min_width","WSI_Cell_max_width","WSI_Cell_mean_width","WSI_Cell_std_width",...
        "Improved_WSI_Cell_min_width","Improved_WSI_Cell_max_width","Improved_WSI_Cell_mean_width","Improved_WSI_Cell_std_width"];

    for channel_index =1:4
        WSI_phenotype_table_PDL1{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_PD1{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);
        WSI_phenotype_table_Tact{channel_index} = cell2table(cell(0,length(WSI_names)), 'VariableNames', WSI_names);

    end





    threshold_s= "moments";
    threshold_type = char(threshold_s);
    for index= index_list
        infolder_from_qupath = strcat(path_list(index).folder,filesep,path_list(index).name);

        if(isfolder(infolder_from_qupath))

            tStart_iter = tic;

            outfolder_watershed = strcat(out_folder_path_watershed,filesep,path_list(index).name);
            outfolder_tile_combined=strcat(out_folder_path_combined,filesep,path_list(index).name);

            fprintf('\n\nIn Folder :  %s  index=%d/%d\n', infolder_from_qupath,index,min(max_index,length(path_list)));
            fprintf('Out Watershed Folder :  %s \n',outfolder_watershed);
            fprintf('Out Combined Folder :  %s \n',outfolder_tile_combined);

            [threshold_list,kit_name,qptiff_folder_path] = define_threshold_and_path(outfolder_tile_combined,root_folder,batch_id);



            path_to_qptiff = strcat(qptiff_folder_path, path_list(index).name,filesep);
            slideID = path_list(index).name;

            fprintf("QPTIFF: %s\nSlide: %s\n",path_to_qptiff,slideID);

            %Background removal with tophat =27 and  sigma 2
            %Mutually exclusive and exhaustive phenotypes with spatial distance matrix of Exclusive panCK with each Ultivue Phenotypes




            str_name = strrep(strcat('top_hat_',num2str(function_params.disk_radius,'%d')),'.','_');
            %             output_feature_mat_file_name = [path_to_qptiff slideID '_qupath_feature_enhanced_20201201.mat']; % Moments and tophat background removal.
            original_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_20191231.mat']; %original nuclei measurements
            improved_measurement_mat_file_name = [path_to_qptiff slideID '_nuclei_measurements_' str_name  '_20201201.mat']; %With tophat background removal in all channels.

            if( and(isfile(original_measurement_mat_file_name), isfile(improved_measurement_mat_file_name)))
                tStart_load = tic;
                fprintf('Loading Nuclei Measurements from:\n%s\nand\n%s\n',original_measurement_mat_file_name,improved_measurement_mat_file_name);


                load(original_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');

                nuclei_Measurements_original = nuclei_Measurements;

                load(improved_measurement_mat_file_name, 'nuclei_Measurements','channel_names','qptiff_name','kit_name','channel_index_list');

                nuclei_Measurements_improved = nuclei_Measurements;

                tEnd_load= toc(tStart_load);

                clear nuclei_Measurements;

                fprintf('Time taken to load nuclei measurements  %d hours %d minutes and %2.2f seconds\n', floor(tEnd_load/3600),floor(rem(tEnd_load,3600)/60), rem(tEnd_load,60));



                for channel_index= 2:5



                    %Parsing and preparing data

                    mean_data_vector_original = [nuclei_Measurements_original{channel_index}.MeanIntensity];

                    mean_data_vector_improved = [nuclei_Measurements_improved{channel_index}.MeanIntensity];

                    mean_data_vector_original_gray = mean_data_vector_original/255;
                    mean_data_vector_improved_gray = mean_data_vector_improved/255;

                    histogram_original=   imhist(mean_data_vector_original_gray);
                    histogram_improved=  imhist(mean_data_vector_improved_gray);


                    otsu_thres_original = 255*otsuthresh(histogram_original);
                    moments_thres_original = compute_moments_threshold_from_histogram(histogram_original);

                    otsu_thres_improved = 255*otsuthresh(histogram_improved);
                    moments_thres_improved = compute_moments_threshold_from_histogram(histogram_improved);

                    [pk_original,lk_original] = findpeaks(histogram_original,0:255);

                    [pk_improved,lk_improved] = findpeaks(histogram_improved,0:255);



                    %                     00. original all
                    h=histogram(mean_data_vector_original,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    original_hist_pdf =h.Values;
                    %                     01. improved all
                    h=histogram(mean_data_vector_improved,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    improved_hist_pdf =h.Values;

                    %                     1. original manual

                    positive_manual_index  = mean_data_vector_original >threshold_list(channel_index);
                    negative_manual_index  = ~( positive_manual_index);
                    positive_manual_vector = mean_data_vector_original(positive_manual_index);
                    negative_manual_vector = mean_data_vector_original(negative_manual_index);
                    h=histogram(positive_manual_vector,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    positive_manual_hist_pdf =h.Values;
                    h=histogram(negative_manual_vector,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    negative_manual_hist_pdf =h.Values;

                    %                     2. original moments
                    positive_moments_original_index  = mean_data_vector_original >moments_thres_original;
                    negative_moments_original_index  = ~( positive_moments_original_index);
                    positive_moments_original_vector = mean_data_vector_original(positive_moments_original_index);
                    negative_moments_original_vector = mean_data_vector_original(negative_moments_original_index);
                    h=histogram(positive_moments_original_vector,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    positive_moments_original_hist_pdf =h.Values;
                    h=histogram(negative_moments_original_vector,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    negative_moments_original_hist_pdf =h.Values;
                    %                     3. improved moments

                    positive_moments_improved_index  = mean_data_vector_improved >moments_thres_improved;
                    negative_moments_improved_index  = ~( positive_moments_improved_index);
                    positive_moments_improved_vector = mean_data_vector_improved(positive_moments_improved_index);
                    negative_moments_improved_vector = mean_data_vector_improved(negative_moments_improved_index);
                    h=histogram(positive_moments_improved_vector,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    positive_moments_improved_hist_pdf =h.Values;
                    h=histogram(negative_moments_improved_vector,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
                    negative_moments_improved_hist_pdf =h.Values;



                    [pk_positive_moments_improved,lk_positive_moments_improved] = findpeaks(positive_moments_improved_hist_pdf,0:255);
                    [pk_positive_moments_original,lk_positive_moments_original] = findpeaks(positive_moments_original_hist_pdf,0:255);


                    close all;
                    %Saving to table for CSV format.

                    row_WSI = parse_mean_histogram_data(slideID, kit_name, channel_names{channel_index},...
                        histogram_original,histogram_improved,...
                        otsu_thres_original,otsu_thres_improved,...
                        moments_thres_original,moments_thres_improved,...
                        threshold_list(channel_index),...
                        lk_original,lk_improved);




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
                    t1 = sum(histogram_original(:));
                    t2 = sum(histogram_improved(:));
                    close all;


                    %All plots

                    output_plot_file_name =[path_to_qptiff slideID '_mean_cell_histogram_' channel_names{channel_index} '_pos_neg_pdf'];


                    fig_line_plot= figure(1);
                    plot(0:255,original_hist_pdf,':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(0:255,positive_manual_hist_pdf,'-ro','LineWidth',2,'MarkerSize',2); hold on; %Red
                    plot(0:255,negative_manual_hist_pdf,'-bo','LineWidth',2,'MarkerSize',2); hold on; %Blue






                    title({strrep(extractBefore(slideID,'_20x'),'_',' ');strcat('Histograms for Mean Cell Intensity ',32, strrep(channel_names{channel_index},'_',''))});

                    legend_char{1} = 'Original';

                    legend_char{2} = strcat('Manual Threshold',32,num2str(threshold_list(channel_index),'%d'),32,': Positive');

                    legend_char{3} = strcat('Manual Threshold',32,num2str(threshold_list(channel_index),'%d'),32,': Negative');



                    xlabel('Mean Cell Intensity');

                    ylabel('Normalized Count');


                    hleg=legend(legend_char,'FontSize',6);
                    title(hleg, 'Original Mean Cell Data Type. Manual  Threshold');
                    grid on;

                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_manual_original.jpg'), '-r400');
                    xlim([0 50]);
                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_manual_original_zoomed_50.jpg'), '-r400');

                    clear legend_char;
                    close all;

                    fig_line_plot= figure(2);
                    plot(0:255,original_hist_pdf,':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(0:255,positive_moments_original_hist_pdf,'-ro','LineWidth',2,'MarkerSize',2); hold on; %Red
                    plot(0:255,negative_moments_original_hist_pdf,'-bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                    plot(lk_positive_moments_original,pk_positive_moments_original,'rv');

                    title({strrep(extractBefore(slideID,'_20x'),'_',' ');strcat('Histograms for Mean Cell Intensity ',32, strrep(channel_names{channel_index},'_',''))});

                    legend_char{1} = 'Original';

                    legend_char{2} = strcat('Moments Threshold',32,num2str(moments_thres_original,'%d'),32,': Positive');

                    legend_char{3} = strcat('Moments Threshold',32,num2str(moments_thres_original,'%d'),32,': Negative');
                    legend_char{4} = strcat('Peaks in Positive Histogram');

                    xlabel('Mean Cell Intensity');

                    ylabel('Normalized Count');


                    hleg=legend(legend_char,'FontSize',6);
                    title(hleg, 'Original Mean Cell Data Type. Moments Threshold');
                    grid on;

                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_moments_original.jpg'), '-r400');
                    xlim([0 50]);
                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_moments_original_zoomed_50.jpg'), '-r400');

                    clear legend_char;
                    close all;
                    fig_line_plot= figure(3);
                    plot(0:255,improved_hist_pdf,':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(0:255,positive_moments_improved_hist_pdf,'-ro','LineWidth',2,'MarkerSize',2); hold on; %Red
                    plot(0:255,negative_moments_improved_hist_pdf,'-bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                    plot(lk_positive_moments_improved,pk_positive_moments_improved,'rv');
                    title({strrep(extractBefore(slideID,'_20x'),'_',' ');strcat('Histograms for Mean Cell Intensity ',32, strrep(channel_names{channel_index},'_',''))});

                    legend_char{1} = 'Improved';


                    legend_char{2} = strcat('Moments Threshold',32,num2str(moments_thres_improved,'%d'),32,': Positive');

                    legend_char{3} = strcat('Moments Threshold',32,num2str(moments_thres_improved,'%d'),32,': Negative');
                    legend_char{4} = strcat('Peaks in Positive Histogram');

                    xlabel('Mean Cell Intensity');

                    ylabel('Normalized Count');


                    hleg=legend(legend_char,'FontSize',6);
                    title(hleg, 'Improved Mean Cell Data Type. Moments Threshold');
                    grid on;

                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_moments_improved.jpg'), '-r400');
                    xlim([0 50]);
                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_moments_improved_zoomed_50.jpg'), '-r400');
                    clear legend_char;
                    close all;

                    %Non Zero

                    fig_line_plot= figure(4);
                    plot(1:255,improved_hist_pdf(2:end),':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(1:255,positive_moments_improved_hist_pdf(2:end),'-ro','LineWidth',2,'MarkerSize',2); hold on; %Red
                    plot(1:255,negative_moments_improved_hist_pdf(2:end),'-bo','LineWidth',2,'MarkerSize',2); hold on; %Blue

                    title({strrep(extractBefore(slideID,'_20x'),'_',' ');strcat('Histograms for Mean Cell Intensity ',32, strrep(channel_names{channel_index},'_',''))});

                    legend_char{1} = 'Improved';


                    legend_char{2} = strcat('Moments Threshold',32,num2str(moments_thres_improved,'%d'),32,': Positive');

                    legend_char{3} = strcat('Moments Threshold',32,num2str(moments_thres_improved,'%d'),32,': Negative');

                    xlabel('Mean Cell Intensity');

                    ylabel('Normalized Count');


                    hleg=legend(legend_char,'FontSize',6);
                    title(hleg, 'Improved Mean Cell Data Type. Moments Threshold');
                    grid on;

                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_moments_improved_non_zero.jpg'), '-r400');
                    xlim([1 50]);
                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_moments_improved_non_zero_zoomed_50.jpg'), '-r400');
                    clear legend_char;
                    close all;



                    output_plot_file_name =[path_to_qptiff slideID '_mean_cell_histogram_' channel_names{channel_index} '_all_with_peaks'];

                    fig_line_plot= figure(5);


                    plot(0:255,histogram_original,':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(lk_original,pk_original,'kv');

                    plot(0:255,histogram_improved,':bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                    plot(lk_improved,pk_improved,'bv');

                    title({strrep(extractBefore(slideID,'_20x'),'_',' ');strcat('Histograms and Peaks for Mean Cell Intensity ',32, strrep(channel_names{channel_index},'_',''))});

                    legend_char{1} = strcat('Original, Otsu=',num2str(otsu_thres_original,'%d'),',',32,'Moments=',num2str(moments_thres_original,'%d'));

                    legend_char{2} = strcat('Original, Peaks',32,'#=', num2str(length(lk_original),'%d'),',',32,'#<=Otsu=',num2str(sum(lk_original<=otsu_thres_original),'%d'),32,'#<=Moments=',num2str(sum(lk_original<=moments_thres_original),'%d'));

                    legend_char{3} = strcat('Improved,  Otsu=',num2str(otsu_thres_improved,'%d'),',',32,'Moments=',num2str(moments_thres_improved,'%d'));

                    legend_char{4} = strcat('Improved, Peaks',32,'#=',num2str(length(lk_improved),'%d'),',',32,'#<=Otsu=',num2str(sum(lk_improved<=otsu_thres_improved),'%d'),32,'#<=Moments=',num2str(sum(lk_improved<=moments_thres_improved),'%d'));

                    xlabel('Mean Cell Intensity');

                    ylabel('Count');


                    hleg=legend(legend_char,'FontSize',6);
                    title(hleg, 'Mean Cell Data Type,Otsu, Moments');
                    grid on;

                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'.jpg'), '-r400');
                    xlim([0 30]);
                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_zoomed_30.jpg'), '-r400');

%                     clear legend_char;
                    close all;

                    %non zero

                    fig_line_plot = figure(6);
                    plot(1:255,histogram_original(2:end),':ko','LineWidth',2,'MarkerSize',2); hold on; %Black
                    plot(lk_original,pk_original,'kv');

                    plot(1:255,histogram_improved(2:end),':bo','LineWidth',2,'MarkerSize',2); hold on; %Blue
                    plot(lk_improved,pk_improved,'bv');

                    title({strrep(extractBefore(slideID,'_20x'),'_',' '); strcat('Non Zero Histograms and Peaks for Mean Cell Intensity ',32, strrep(channel_names{channel_index},'_',''))});
                    xlabel('Mean Cell Intensity');

                    ylabel('Count');
                    hleg=legend(legend_char,'FontSize',6);
                    title(hleg, 'Non Zero Mean Cell Data Type,Otsu, Moments')

                    grid on;




                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_non_zero.jpg'), '-r400');
                    xtick_list =[1,10:10:256];
                    xtick_list=xtick_list(:);
                    xticks(xtick_list);
                    set(gca,'XTickLabel',xtick_list,'FontSize',9);

                    xlim([1 30]);
                    print(fig_line_plot, '-djpeg',strcat(output_plot_file_name,'_non_zero_zoomed_30.jpg'), '-r400');

                    clear legend_char;
                    close all;


                end

            end



            %Saving CSV until now
            clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name

            for channel_index =1:4

                [threshold_list,kit_name,qptiff_folder_path_PDL1] = define_threshold_and_path('PDL1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pdl1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PDL1 = [qptiff_folder_path_PDL1 'Consolidated_mean_cell_histogram_data_PDL1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_PDL1{channel_index}, output_csv_file_name_PDL1);

                [threshold_list,kit_name,qptiff_folder_path_PD1] = define_threshold_and_path('PD1',root_folder,batch_id);
                phenotype_name = get_phenotype_name('pd1');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_PD1 = [qptiff_folder_path_PD1 'Consolidated_mean_cell_histogram_data_PD1_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_PD1{channel_index}, output_csv_file_name_PD1);

                [threshold_list,kit_name,qptiff_folder_path_Tact] = define_threshold_and_path('Tact',root_folder,batch_id);
                phenotype_name = get_phenotype_name('tact');
                channel_name = extractBefore(phenotype_name{channel_index},'_');
                output_csv_file_name_Tact = [qptiff_folder_path_Tact 'Consolidated_mean_cell_histogram_data_Tact_',channel_name '_batch_' num2str(batch_id,'%d') '.csv'];
                writetable(WSI_phenotype_table_Tact{channel_index}, output_csv_file_name_Tact);
            end
            clear threshold_list qptiff_folder_path_Tact phenotype_name output_csv_file_name_PDL1 output_csv_file_name_PD1 output_csv_file_name_Tact channel_name



            tEnd_iter = toc(tStart_iter);
            fprintf('Time taken for one slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd_iter/3600),floor(rem(tEnd_iter,3600)/60), rem(tEnd_iter,60));
        end
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
%Function to save qupath features using various threshold methods
%Tophat 27 sigma 2 images are processed.
% Ultivue and spatial features are computed.
%INPUT
%batch_id: Batch ID for the data
% pattern: slideID of slides to process
% threshold type: automated thresholding method, the methods are as defined
% on 11 Feb 2021.
% MagnificationIndex: Index to identify the magnification at which the
% predictions were aligned
% area_threshold: Region area to be ignored

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function run_to_analyse_prediction_stats_rosin(input_folder_path)

    % output_folder_path='D:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
    % %     output_folder_path='Y:\Malay_Analysis_Prostate\HE_prediction_merging_data_20210311\';
    %     times = 2^(MagnificationIndex-1);
    %     output_folder_path_mag = strcat(output_folder_path, 'By_',num2str(times,'%d'),filesep);
    %     times = 2^(MagnificationIndex-1);
    %     table_header_names=["slide_ID","Times","Magnification_Index","Kit","Threshold_type","Prediction","parse_time","feature_time","Total_Time"];
    %
    %     Time_stamp_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);

    tStart =tic;
    csv_list = dir([input_folder_path '*.csv']);

    filename_slide ='G:\Malay_Analysis_Prostate\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';  %Permanent link batch 1 to 3
    if(~isfile(filename_slide))
        filename_slide ='D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
    end

    if(~isfile(filename_slide))
        filename_slide ='Y:\Malay_Analysis_Prostate\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv'; %Permanent link batch 1 to 3
    end

    phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);


    const_thres = 15*300*300 ;
    nf = java.text.DecimalFormat;


    output_folder_path = strcat(input_folder_path,filesep,'merged',filesep);
    table_header_names=["slide_ID","Kit","Grading","Prediction_name","Total_Area","Max_Area","Const_Threshold","Rosin_threshold","top_10_percent_Threshold",...
        "Chosen_Threshold","mm_Area_all","mm_Area_const_thres","mm_Area_rosin","mm_Area_max_10_percent","mm_Area_chosen","chosen_method"];

    all_data_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);

    for csv_index = 1:length(csv_list)

        tStart_load = tic;
        filename_csv = strcat(input_folder_path,filesep,csv_list(csv_index).name);
        out_filename_csv = strcat(output_folder_path,filesep,csv_list(csv_index).name);

        csv_name = csv_list(csv_index).name;

        prediction_data = readtable(filename_csv,'PreserveVariableNames',true);
        slideID_list  = unique(prediction_data.slide_ID);
        kit_name = extractBefore(csv_name,'_');
        batch_id = str2num(extractBefore(extractAfter(csv_name,'_batch_'),'.csv'));
        prediction_name = extractBefore(extractAfter(csv_name,'_Prediction_area_4_'),'_batch');

        fprintf('File:%s , kit:%s, batch: %d, prediction: %s, Num Slides:%d. \n',csv_name,kit_name,batch_id,prediction_name,length(slideID_list));

        area_all  = [prediction_data.Area];
        max_area = max(area_all(:));
        
        imhist_2_non_zero = imhist(area_all/max_area);

        rosin = max_area*compute_threshold_from_histogram(imhist_2_non_zero,'Rosin')/255;
        
        total_tissue_area_in_mm  =  (sum(area_all(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.
        
        sort_data= sort(area_all,'descend');
        index = ceil(0.1*length(area_all));
        top_10_percent = sort_data(index);

        chosen = const_thres;
        if(const_thres>max_area)
            chosen = const_thres;
            chosen_method='const_thres';
        else
            if(rosin>max_area)
                chosen = max(top_10_percent,const_thres);
                if(chosen==const_thres)
                    chosen_method='const_thres';
                else
                    chosen_method='top_10_percent';
                end
            else
                chosen = max(rosin,const_thres);
                if(chosen==const_thres)
                    chosen_method='const_thres';
                else
                    chosen_method='Rosin';
                end
            end
        end
        
        chosen = ceil(chosen);
        area_chosen = area_all(area_all>chosen);
        chosen_area_mm  =  (sum(area_chosen(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.



        close all;
        fig_all = figure(1);
        h=histogram(area_all,'BinWidth',const_thres);hold on;
        plot(NaN,NaN); hold on;
        title(strcat(strrep(prediction_name,'_',' '),32,'All Region all #',32,num2str(length(area_all),'%d'),',',32,'Area:',32,num2str(total_tissue_area_in_mm,'%1.2f'),32,'mm^2'),'FontSize',8);
        xlabel('Region Area');
        ylabel('Region Count');


        legend_char{1} = strcat('Rosin:',32,char(nf.format(rosin)));
        legend_char{2} = strcat('Top 10 percent :',32, char(nf.format(0.01*max_area)));

        legend(legend_char);

        output_fig_file_name_all = strrep(out_filename_csv,'.csv','_histo_plot.jpg');
        print(fig_all, '-djpeg',output_fig_file_name_all, '-r400');





        fig_all2 = figure(2);
        h=histogram(area_chosen,'BinWidth',const_thres);hold on;
        plot(NaN,NaN); hold on;

        plot(NaN,NaN); hold on;
        title(strcat(strrep(prediction_name,'_',' '),32, 'All Region all>chosen #',32,num2str(length(area_chosen),'%d'),',',32,'Area:',32,num2str(chosen_area_mm,'%1.2f'),32,'mm^2'),'FontSize',8);
        xlabel('Region Area');
        ylabel('Region Count');

        legend_char{1} = strcat('Rosin:',32,char(nf.format(rosin)));
        legend_char{2} = strcat('Top 10 percent :',32, char(nf.format(0.01*max_area)));
        legend_char{3} =strcat('Chosen method:',32,strrep(chosen_method,'_',' '));

        legend(legend_char);
        output_fig_file_name_all = strrep(out_filename_csv,'.csv','_histo_plot_zoom.jpg');
        print(fig_all2, '-djpeg',output_fig_file_name_all, '-r400');

        close all;

        for slideID_index  = 1:length(slideID_list)

            slideID = slideID_list{slideID_index};
            row_index = (contains(prediction_data.slide_ID,slideID));
            patient_regions = prediction_data(row_index,:);
            patient_areas = [patient_regions.Area];

            max_area_slide = max(patient_areas(:));




            imhist_2_non_zero = imhist(patient_areas/max_area_slide);

            rosin_slide = max_area_slide*compute_threshold_from_histogram(imhist_2_non_zero,'Rosin')/255;

            sort_data= sort(patient_areas,'descend');
            index = ceil(0.1*length(patient_areas));
            top_10_percent = sort_data(index);


            total_tissue_area_in_mm_slide  =  (sum(patient_areas(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.
            area_rosin_slide = patient_areas(patient_areas>rosin_slide);
            total_tissue_area_in_mm_rosin_slide  =  (sum(area_rosin_slide(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.


            area_const_thres_slide = patient_areas(patient_areas>const_thres);
            total_tissue_area_in_mm_const_thres_slide  =  (sum(area_const_thres_slide(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.


            area_top_10_percent_slide = patient_areas(patient_areas>top_10_percent);
            total_tissue_area_in_mm_top_10_percent_slide  =  (sum(area_top_10_percent_slide(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.


            chosen = const_thres;
            if(const_thres>max_area_slide)
                chosen = const_thres;
                chosen_method='const_thres';
            else
                if(rosin_slide>max_area_slide)
                    chosen = max(top_10_percent,const_thres);
                    if(chosen==const_thres)
                        chosen_method='const_thres';
                    else
                        chosen_method='top_10_percent';
                    end
                else
                    chosen = max(rosin_slide,const_thres);

                    if(chosen==const_thres)
                        chosen_method='const_thres';
                    else
                        chosen_method='Rosin';
                    end
                end
            end
            
            chosen = ceil(chosen);
            area_chosen = patient_areas(patient_areas>chosen);
            chosen_area_mm  =  (sum(area_chosen(:)) * (497.25*497.25))/1e12; % Pixel to mm^2 conversion.
            close all;

            fig_slide = figure(3);
            h2=histogram(patient_areas,'BinWidth',const_thres);
            hold on;
            plot(NaN,NaN); hold on;
            plot(NaN,NaN); hold on;
            title(strcat(strrep(slideID,'_',' '), 32, strrep(prediction_name,'_',' '),32,'Regions #',32,num2str(length(patient_areas) ),',',32,'Area:',32,num2str(total_tissue_area_in_mm_slide,'%1.2f'),32,'mm^2'),'FontSize',8);
            xlabel('Region Area');
            ylabel('Region Count');
            legend_char{1} = strcat('Rosin:',32,char(nf.format(rosin_slide)));
            legend_char{2} = strcat('Top 10 percent :',32, char(nf.format(0.01*max_area_slide)));
            legend_char{3} =strcat('Chosen method:',32,strrep(chosen_method,'_',' '));

            legend(legend_char);
            output_fig_file_name_slide = strrep(out_filename_csv,'.csv',strcat('_',slideID,'_histo_plot.jpg'));
            print(fig_slide, '-djpeg',output_fig_file_name_slide, '-r400');

            fig_slide2 = figure(4);
            h2=histogram(area_chosen,'BinWidth',const_thres); hold on;
            plot(NaN,NaN); hold on;
            plot(NaN,NaN); hold on;
            title(strcat(strrep(slideID,'_',' '), 32,strrep(prediction_name,'_',' '),32,'Regions > chosen #',32,num2str(length(area_chosen),'%d'),',',32,'Area:',32,num2str(chosen_area_mm,'%1.2f'),32,'mm^2'),'FontSize',8);
            xlabel('Region Area');
            ylabel('Region Count');
            legend_char{1} = strcat('Rosin:',32,char(nf.format(rosin_slide)));
            legend_char{2} = strcat('Top 10 percent :',32, char(nf.format(0.01*max_area_slide)));
            legend_char{3} =strcat('Chosen method:',32,strrep(chosen_method,'_',' '));
            legend(legend_char);
            output_fig_file_name_slide = strrep(out_filename_csv,'.csv',strcat('_',slideID,'_histo_plot_zoom.jpg'));
            print(fig_slide2, '-djpeg',output_fig_file_name_slide, '-r400');
            close all;


            row_index = (string(phenotype_table_slide.Slide_ID) == string(extractBefore(slideID,'_S')));
            if(sum(row_index(:)== 1))
                grading = string(cell2mat(phenotype_table_slide.Grading(row_index)));

            end
            %
            %
            %     table_header_names=["slide_ID","Kit","Grading","Prediction_name","Total_Area","Max_Area","Const_Threshold","Rosin_threshold","top_10_percent_Threshold",...
            %         "Chosen_Threshold","mm_Area_all","mm_Area_const_thres","mm_Area_rosin","mm_Area_max_10_percent","mm_Area_chosen","chosen_method"];

            %Add entry to table
            row_time{1} = slideID;
            row_time{2} = kit_name;
            row_time{3} = grading;
            row_time{4} = prediction_name;
            row_time{5} = sum(patient_areas(:));
            row_time{6} = max_area_slide ;
            row_time{7} = const_thres ;
            row_time{8}=  rosin_slide;
            row_time{9}= top_10_percent;
            row_time{10}=  chosen;
            row_time{11}= total_tissue_area_in_mm_slide;
            row_time{12}= total_tissue_area_in_mm_const_thres_slide;
            row_time{13}= total_tissue_area_in_mm_rosin_slide;
            row_time{14}=total_tissue_area_in_mm_top_10_percent_slide;
            row_time{15}= chosen_area_mm;
            row_time{16}= chosen_method;

            temp_table  = cell2table(row_time,'VariableNames',table_header_names);
            all_data_table = [all_data_table;temp_table];

            %Saving such that we have partial results while
            %code runs
            output_csv_file_name =strcat(output_folder_path,'Area_thresholds_rosin.csv');
            writetable(all_data_table, output_csv_file_name);
            close all;
        end
        tEnd_load = toc(tStart_load);
        fprintf('\n CSV plotted in %s\n',convert_tic_to_time(tEnd_load));
    end
    tEnd = toc(tStart);
    fprintf('Time taken for all slide is %d hours %d minutes and %2.2f seconds.\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));
end
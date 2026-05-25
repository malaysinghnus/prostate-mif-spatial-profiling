%Function to parse top cell pixel  histogram data and return row vector for table.
%Thresholds have  been decided using manual, otsu and moments approaches
%INPUT
% slideID: slide ID
% kit_name: name of kit
% channel_name: channel name
% parsed_metric_original_all: histogram of original data
% parsed_metric_improved_all: histogram of improved data
% output_fig_file_name: path to save peak plots
% metric_type: mean/media/entropy of pixels


%OUTPUT
% row_WSI as defined in WSI_names vector

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function   row_WSI_mean_info = parse_cell_top_histogram_data_via_mean(slideID, kit_name, channel_name,percent,...
    output_fig_file_name,metric_type,...
    parsed_metric_moments_original_positive,parsed_metric_moments_original_negative,...
    parsed_metric_moments_improved_positive,parsed_metric_moments_improved_negative,...
    parsed_metric_otsu_original_positive,parsed_metric_otsu_original_negative,...
    parsed_metric_otsu_improved_positive,parsed_metric_otsu_improved_negative,...
    parsed_metric_manual_original_positive,parsed_metric_manual_original_negative,...
    moments_thres_original, moments_thres_improved,...
    otsu_thres_original, otsu_thres_improved,manual_thres)

    %
    % WSI_names_info=["Slide_ID","kit_name", "channel_name",...
    %     "Top_percentage", "Metric_type",...
    %     "WSI_Cell_Mean_Manual", "WSI_Cell_Mean_Otsu","WSI_Cell_Mean_Moments",    ...
    %     "WSI_Cell_mu_1_Manual","WSI_Cell_mu_2_Manual","WSI_Cell_s1_Manual","WSI_Cell_s2_Manual", "WSI_Cell_Intersection_Manual",...
    %     "WSI_Cell_mu_1_Otsu","WSI_Cell_mu_2_Otsu","WSI_Cell_s1_Otsu","WSI_Cell_s2_Otsu", "WSI_Cell_Intersection_Otsu",...
    %     "WSI_Cell_mu_1_Moments","WSI_Cell_mu_2_Moments","WSI_Cell_s1_Moments","WSI_Cell_s2_Moments", "WSI_Cell_Intersection_Moments",...
    %     "Improved_WSI_Cell_Mean_Otsu","Improved_WSI_Cell_Mean_Moments",    ...
    %     "Improved_WSI_Cell_mu_1_Otsu","Improved_WSI_Cell_mu_2_Otsu","Improved_WSI_Cell_s1_Otsu","Improved_WSI_Cell_s2_Otsu", "Improved_WSI_Cell_Intersection_Otsu",...
    %     "Improved_WSI_Cell_mu_1_Moments","Improved_WSI_Cell_mu_2_Moments","Improved_WSI_Cell_s1_Moments","Improved_WSI_Cell_s2_Moments", "Improved_WSI_Cell_Intersection_Moments"];

    row_WSI_mean_info{1} = slideID;
    row_WSI_mean_info{2} = kit_name;
    row_WSI_mean_info{3} = channel_name;
    row_WSI_mean_info{4}= 100*percent;
    row_WSI_mean_info{5} = metric_type;
    row_WSI_mean_info{6} = manual_thres;
    row_WSI_mean_info{7} = otsu_thres_original;
    row_WSI_mean_info{8} = moments_thres_original;





    close all;

    switch metric_type
        case 'mean'

            %Manual Original
            %Mean
            mu_1 = parsed_metric_manual_original_positive.mean_cell_mean;
            mu_2 = parsed_metric_manual_original_negative.mean_cell_mean;
            s1 = parsed_metric_manual_original_positive.mean_cell_std;
            s2 = parsed_metric_manual_original_negative.mean_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_manual_original_positive.mean_cell_pdf,parsed_metric_manual_original_negative.mean_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{9} =mu_1;
            row_WSI_mean_info{10} =mu_2;
            row_WSI_mean_info{11} =s1;
            row_WSI_mean_info{12} =s2;
            row_WSI_mean_info{13} =overlap;

            figure_cell_pdf_13 =   figure(13);
            plot(parsed_metric_manual_original_positive.mean_median_x,parsed_metric_manual_original_positive.mean_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_manual_original_negative.mean_median_x,parsed_metric_manual_original_negative.mean_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Manual at',32,num2str(manual_thres,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Manual at',32,num2str(manual_thres,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Mean with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Mean of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Mean of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_13, '-djpeg',strcat(output_fig_file_name,'_manual_original_mean_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_13, '-djpeg',strcat(output_fig_file_name,'_manual_original_mean_plot_zoomed_50.jpg'), '-r400');



            %Otsu  Original
            %Mean



            mu_1 = parsed_metric_otsu_original_positive.mean_cell_mean;
            mu_2 = parsed_metric_otsu_original_negative.mean_cell_mean;
            s1 = parsed_metric_otsu_original_positive.mean_cell_std;
            s2 = parsed_metric_otsu_original_negative.mean_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_otsu_original_positive.mean_cell_pdf,parsed_metric_otsu_original_negative.mean_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{14} =mu_1;
            row_WSI_mean_info{15} =mu_2;
            row_WSI_mean_info{16} =s1;
            row_WSI_mean_info{17} =s2;
            row_WSI_mean_info{18} =overlap;


            figure_cell_pdf_7 =   figure(7);
            plot(parsed_metric_otsu_original_positive.mean_median_x,parsed_metric_otsu_original_positive.mean_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_otsu_original_negative.mean_median_x,parsed_metric_otsu_original_negative.mean_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Otsu at',32,num2str(otsu_thres_original,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Otsu at',32,num2str(otsu_thres_original,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Mean with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Mean of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Mean of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_7, '-djpeg',strcat(output_fig_file_name,'_otsu_original_mean_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_7, '-djpeg',strcat(output_fig_file_name,'_otsu_original_mean_plot_zoomed_50.jpg'), '-r400');








            %Moments  Original
            %Mean



            mu_1 = parsed_metric_moments_original_positive.mean_cell_mean;
            mu_2 = parsed_metric_moments_original_negative.mean_cell_mean;
            s1 = parsed_metric_moments_original_positive.mean_cell_std;
            s2 = parsed_metric_moments_original_negative.mean_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_moments_original_positive.mean_cell_pdf,parsed_metric_moments_original_negative.mean_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;

            row_WSI_mean_info{19} =mu_1;
            row_WSI_mean_info{20} =mu_2;
            row_WSI_mean_info{21} =s1;
            row_WSI_mean_info{22} =s2;
            row_WSI_mean_info{23} =overlap;

            figure_cell_pdf_1 =   figure(1);
            plot(parsed_metric_moments_original_positive.mean_median_x,parsed_metric_moments_original_positive.mean_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_moments_original_negative.mean_median_x,parsed_metric_moments_original_negative.mean_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Moments at',32,num2str(moments_thres_original,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Moments at',32,num2str(moments_thres_original,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Mean with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Mean of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Mean of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_1, '-djpeg',strcat(output_fig_file_name,'_moments_original_mean_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_1, '-djpeg',strcat(output_fig_file_name,'_moments_original_mean_plot_zoomed_50.jpg'), '-r400');



            row_WSI_mean_info{24} =otsu_thres_improved;
            row_WSI_mean_info{25} =moments_thres_improved;


            %Otsu  Improved
            %Mean



            mu_1 = parsed_metric_otsu_improved_positive.mean_cell_mean;
            mu_2 = parsed_metric_otsu_improved_negative.mean_cell_mean;
            s1 = parsed_metric_otsu_improved_positive.mean_cell_std;
            s2 = parsed_metric_otsu_improved_negative.mean_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_otsu_improved_positive.mean_cell_pdf,parsed_metric_otsu_improved_negative.mean_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;

            row_WSI_mean_info{26} =mu_1;
            row_WSI_mean_info{27} =mu_2;
            row_WSI_mean_info{28} =s1;
            row_WSI_mean_info{29} =s2;
            row_WSI_mean_info{30} =overlap;


            figure_cell_pdf_10 =   figure(10);
            plot(parsed_metric_otsu_improved_positive.mean_median_x(2:end),parsed_metric_otsu_improved_positive.mean_cell_pdf(2:end),'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_otsu_improved_negative.mean_median_x(2:end),parsed_metric_otsu_improved_negative.mean_cell_pdf(2:end),'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Improved Otsu at',32,num2str(otsu_thres_improved,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Improved Otsu at',32,num2str(otsu_thres_improved,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'Non Zero: Mean with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Mean of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Mean of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_10, '-djpeg',strcat(output_fig_file_name,'_otsu_improved_mean_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_10, '-djpeg',strcat(output_fig_file_name,'_otsu_improved_mean_plot_zoomed_50.jpg'), '-r400');



            %Moments  Improved
            %Mean



            mu_1 = parsed_metric_moments_improved_positive.mean_cell_mean;
            mu_2 = parsed_metric_moments_improved_negative.mean_cell_mean;
            s1 = parsed_metric_moments_improved_positive.mean_cell_std;
            s2 = parsed_metric_moments_improved_negative.mean_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_moments_improved_positive.mean_cell_pdf,parsed_metric_moments_improved_negative.mean_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{31} =mu_1;
            row_WSI_mean_info{32} =mu_2;
            row_WSI_mean_info{33} =s1;
            row_WSI_mean_info{34} =s2;
            row_WSI_mean_info{35} =overlap;

            figure_cell_pdf_4 =   figure(4);
            plot(parsed_metric_moments_improved_positive.mean_median_x(2:end),parsed_metric_moments_improved_positive.mean_cell_pdf(2:end),'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_moments_improved_negative.mean_median_x(2:end),parsed_metric_moments_improved_negative.mean_cell_pdf(2:end),'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Improved Moments at',32,num2str(moments_thres_improved,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Improved Moments at',32,num2str(moments_thres_improved,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'Non Zero: Mean with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Mean of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Mean of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_4, '-djpeg',strcat(output_fig_file_name,'_moments_improved_mean_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_4, '-djpeg',strcat(output_fig_file_name,'_moments_improved_mean_plot_zoomed_50.jpg'), '-r400');








        case 'median'



            %Manual Original
            %Median
            mu_1 = parsed_metric_manual_original_positive.median_cell_mean;
            mu_2 = parsed_metric_manual_original_negative.median_cell_mean;
            s1 = parsed_metric_manual_original_positive.median_cell_std;
            s2 = parsed_metric_manual_original_negative.median_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_manual_original_positive.median_cell_pdf,parsed_metric_manual_original_negative.median_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{9} =mu_1;
            row_WSI_mean_info{10} =mu_2;
            row_WSI_mean_info{11} =s1;
            row_WSI_mean_info{12} =s2;
            row_WSI_mean_info{13} =overlap;

            figure_cell_pdf_13 =   figure(13);
            plot(parsed_metric_manual_original_positive.mean_median_x,parsed_metric_manual_original_positive.median_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_manual_original_negative.mean_median_x,parsed_metric_manual_original_negative.median_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Manual at',32,num2str(manual_thres,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Manual at',32,num2str(manual_thres,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Median with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Median of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Median of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_13, '-djpeg',strcat(output_fig_file_name,'_manual_original_median_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_13, '-djpeg',strcat(output_fig_file_name,'_manual_original_median_plot_zoomed_50.jpg'), '-r400');



            %Otsu  Original
            %Median



            mu_1 = parsed_metric_otsu_original_positive.median_cell_mean;
            mu_2 = parsed_metric_otsu_original_negative.median_cell_mean;
            s1 = parsed_metric_otsu_original_positive.median_cell_std;
            s2 = parsed_metric_otsu_original_negative.median_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_otsu_original_positive.median_cell_pdf,parsed_metric_otsu_original_negative.median_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{14} =mu_1;
            row_WSI_mean_info{15} =mu_2;
            row_WSI_mean_info{16} =s1;
            row_WSI_mean_info{17} =s2;
            row_WSI_mean_info{18} =overlap;


            figure_cell_pdf_7 =   figure(7);
            plot(parsed_metric_otsu_original_positive.mean_median_x,parsed_metric_otsu_original_positive.median_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_otsu_original_negative.mean_median_x,parsed_metric_otsu_original_negative.median_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Otsu at',32,num2str(otsu_thres_original,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Otsu at',32,num2str(otsu_thres_original,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Median with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Median of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Median of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_7, '-djpeg',strcat(output_fig_file_name,'_otsu_original_median_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_7, '-djpeg',strcat(output_fig_file_name,'_otsu_original_median_plot_zoomed_50.jpg'), '-r400');








            %Moments  Original
            %Median



            mu_1 = parsed_metric_moments_original_positive.median_cell_mean;
            mu_2 = parsed_metric_moments_original_negative.median_cell_mean;
            s1 = parsed_metric_moments_original_positive.median_cell_std;
            s2 = parsed_metric_moments_original_negative.median_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_moments_original_positive.median_cell_pdf,parsed_metric_moments_original_negative.median_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;

            row_WSI_mean_info{19} =mu_1;
            row_WSI_mean_info{20} =mu_2;
            row_WSI_mean_info{21} =s1;
            row_WSI_mean_info{22} =s2;
            row_WSI_mean_info{23} =overlap;

            figure_cell_pdf_1 =   figure(1);
            plot(parsed_metric_moments_original_positive.mean_median_x,parsed_metric_moments_original_positive.median_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_moments_original_negative.mean_median_x,parsed_metric_moments_original_negative.median_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Moments at',32,num2str(moments_thres_original,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Moments at',32,num2str(moments_thres_original,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Median with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Median of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Median of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_1, '-djpeg',strcat(output_fig_file_name,'_moments_original_median_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_1, '-djpeg',strcat(output_fig_file_name,'_moments_original_median_plot_zoomed_50.jpg'), '-r400');


            row_WSI_mean_info{24} =otsu_thres_improved;
            row_WSI_mean_info{25} =moments_thres_improved;


            %Otsu  Improved
            %Median



            mu_1 = parsed_metric_otsu_improved_positive.median_cell_mean;
            mu_2 = parsed_metric_otsu_improved_negative.median_cell_mean;
            s1 = parsed_metric_otsu_improved_positive.median_cell_std;
            s2 = parsed_metric_otsu_improved_negative.median_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_otsu_improved_positive.median_cell_pdf,parsed_metric_otsu_improved_negative.median_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;

            row_WSI_mean_info{26} =mu_1;
            row_WSI_mean_info{27} =mu_2;
            row_WSI_mean_info{28} =s1;
            row_WSI_mean_info{29} =s2;
            row_WSI_mean_info{30} =overlap;


            figure_cell_pdf_10 =   figure(10);
            plot(parsed_metric_otsu_improved_positive.mean_median_x(2:end),parsed_metric_otsu_improved_positive.median_cell_pdf(2:end),'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_otsu_improved_negative.mean_median_x(2:end),parsed_metric_otsu_improved_negative.median_cell_pdf(2:end),'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Improved Otsu at',32,num2str(otsu_thres_improved,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Improved Otsu at',32,num2str(otsu_thres_improved,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'Non Zero: Median with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Median of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Median of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_10, '-djpeg',strcat(output_fig_file_name,'_otsu_improved_median_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_10, '-djpeg',strcat(output_fig_file_name,'_otsu_improved_median_plot_zoomed_50.jpg'), '-r400');



            %Moments  Improved
            %Median



            mu_1 = parsed_metric_moments_improved_positive.median_cell_mean;
            mu_2 = parsed_metric_moments_improved_negative.median_cell_mean;
            s1 = parsed_metric_moments_improved_positive.median_cell_std;
            s2 = parsed_metric_moments_improved_negative.median_cell_std;

            bin_width = 1;
            min_vec = min(parsed_metric_moments_improved_positive.median_cell_pdf,parsed_metric_moments_improved_negative.median_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{31} =mu_1;
            row_WSI_mean_info{32} =mu_2;
            row_WSI_mean_info{33} =s1;
            row_WSI_mean_info{34} =s2;
            row_WSI_mean_info{35} =overlap;

            figure_cell_pdf_4 =   figure(4);
            plot(parsed_metric_moments_improved_positive.mean_median_x(2:end),parsed_metric_moments_improved_positive.median_cell_pdf(2:end),'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_moments_improved_negative.mean_median_x(2:end),parsed_metric_moments_improved_negative.median_cell_pdf(2:end),'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Improved Moments at',32,num2str(moments_thres_improved,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Improved Moments at',32,num2str(moments_thres_improved,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'Non Zero: Median with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Median of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Median of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_4, '-djpeg',strcat(output_fig_file_name,'_moments_improved_median_plot.jpg'), '-r400');
            xlim([0 50]);
            print(figure_cell_pdf_4, '-djpeg',strcat(output_fig_file_name,'_moments_improved_median_plot_zoomed_50.jpg'), '-r400');





        case 'entropy'


            %Manual Original
            %Entropy
            mu_1 = parsed_metric_manual_original_positive.entropy_cell_mean;
            mu_2 = parsed_metric_manual_original_negative.entropy_cell_mean;
            s1 = parsed_metric_manual_original_positive.entropy_cell_std;
            s2 = parsed_metric_manual_original_negative.entropy_cell_std;

            bin_width = 8/255;
            min_vec = min(parsed_metric_manual_original_positive.entropy_cell_pdf,parsed_metric_manual_original_negative.entropy_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{9} =mu_1;
            row_WSI_mean_info{10} =mu_2;
            row_WSI_mean_info{11} =s1;
            row_WSI_mean_info{12} =s2;
            row_WSI_mean_info{13} =overlap;

            figure_cell_pdf_13 =   figure(13);
            plot(parsed_metric_manual_original_positive.mean_median_x,parsed_metric_manual_original_positive.entropy_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_manual_original_negative.mean_median_x,parsed_metric_manual_original_negative.entropy_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Manual at',32,num2str(manual_thres,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Manual at',32,num2str(manual_thres,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Entropy with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Entropy of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Entropy of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_13, '-djpeg',strcat(output_fig_file_name,'_manual_original_entropy_plot.jpg'), '-r400');



            %Otsu  Original
            %Entropy



            mu_1 = parsed_metric_otsu_original_positive.entropy_cell_mean;
            mu_2 = parsed_metric_otsu_original_negative.entropy_cell_mean;
            s1 = parsed_metric_otsu_original_positive.entropy_cell_std;
            s2 = parsed_metric_otsu_original_negative.entropy_cell_std;

            bin_width = 8/255;
            min_vec = min(parsed_metric_otsu_original_positive.entropy_cell_pdf,parsed_metric_otsu_original_negative.entropy_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{14} =mu_1;
            row_WSI_mean_info{15} =mu_2;
            row_WSI_mean_info{16} =s1;
            row_WSI_mean_info{17} =s2;
            row_WSI_mean_info{18} =overlap;


            figure_cell_pdf_7 =   figure(7);
            plot(parsed_metric_otsu_original_positive.mean_median_x,parsed_metric_otsu_original_positive.entropy_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_otsu_original_negative.mean_median_x,parsed_metric_otsu_original_negative.entropy_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Otsu at',32,num2str(otsu_thres_original,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Otsu at',32,num2str(otsu_thres_original,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Entropy with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Entropy of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Entropy of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_7, '-djpeg',strcat(output_fig_file_name,'_otsu_original_entropy_plot.jpg'), '-r400');







            %Moments  Original
            %Entropy



            mu_1 = parsed_metric_moments_original_positive.entropy_cell_mean;
            mu_2 = parsed_metric_moments_original_negative.entropy_cell_mean;
            s1 = parsed_metric_moments_original_positive.entropy_cell_std;
            s2 = parsed_metric_moments_original_negative.entropy_cell_std;

            bin_width = 8/255;
            min_vec = min(parsed_metric_moments_original_positive.entropy_cell_pdf,parsed_metric_moments_original_negative.entropy_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;

            row_WSI_mean_info{19} =mu_1;
            row_WSI_mean_info{20} =mu_2;
            row_WSI_mean_info{21} =s1;
            row_WSI_mean_info{22} =s2;
            row_WSI_mean_info{23} =overlap;

            figure_cell_pdf_1 =   figure(1);
            plot(parsed_metric_moments_original_positive.mean_median_x,parsed_metric_moments_original_positive.entropy_cell_pdf,'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_moments_original_negative.mean_median_x,parsed_metric_moments_original_negative.entropy_cell_pdf,'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Original Moments at',32,num2str(moments_thres_original,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Original Moments at',32,num2str(moments_thres_original,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'All: Entropy with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Entropy of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Entropy of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_1, '-djpeg',strcat(output_fig_file_name,'_moments_original_entropy_plot.jpg'), '-r400');

            row_WSI_mean_info{24} =otsu_thres_improved;
            row_WSI_mean_info{25} =moments_thres_improved;
            %Otsu  Improved
            %Entropy



            mu_1 = parsed_metric_otsu_improved_positive.entropy_cell_mean;
            mu_2 = parsed_metric_otsu_improved_negative.entropy_cell_mean;
            s1 = parsed_metric_otsu_improved_positive.entropy_cell_std;
            s2 = parsed_metric_otsu_improved_negative.entropy_cell_std;

            bin_width = 8/255;
            min_vec = min(parsed_metric_otsu_improved_positive.entropy_cell_pdf,parsed_metric_otsu_improved_negative.entropy_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;

            row_WSI_mean_info{26} =mu_1;
            row_WSI_mean_info{27} =mu_2;
            row_WSI_mean_info{28} =s1;
            row_WSI_mean_info{29} =s2;
            row_WSI_mean_info{30} =overlap;


            figure_cell_pdf_10 =   figure(10);
            plot(parsed_metric_otsu_improved_positive.mean_median_x(2:end),parsed_metric_otsu_improved_positive.entropy_cell_pdf(2:end),'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_otsu_improved_negative.mean_median_x(2:end),parsed_metric_otsu_improved_negative.entropy_cell_pdf(2:end),'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Improved Otsu at',32,num2str(otsu_thres_improved,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Improved Otsu at',32,num2str(otsu_thres_improved,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'Non Zero: Entropy with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Entropy of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Entropy of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_10, '-djpeg',strcat(output_fig_file_name,'_otsu_improved_entropy_plot.jpg'), '-r400');


            %Moments  Improved
            %Entropy



            mu_1 = parsed_metric_moments_improved_positive.entropy_cell_mean;
            mu_2 = parsed_metric_moments_improved_negative.entropy_cell_mean;
            s1 = parsed_metric_moments_improved_positive.entropy_cell_std;
            s2 = parsed_metric_moments_improved_negative.entropy_cell_std;

            bin_width = 8/255;
            min_vec = min(parsed_metric_moments_improved_positive.entropy_cell_pdf,parsed_metric_moments_improved_negative.entropy_cell_pdf);
            overlap = sum(min_vec(:))*bin_width;


            row_WSI_mean_info{31} =mu_1;
            row_WSI_mean_info{32} =mu_2;
            row_WSI_mean_info{33} =s1;
            row_WSI_mean_info{34} =s2;
            row_WSI_mean_info{35} =overlap;

            figure_cell_pdf_4 =   figure(4);
            plot(parsed_metric_moments_improved_positive.mean_median_x(2:end),parsed_metric_moments_improved_positive.entropy_cell_pdf(2:end),'-bv','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(parsed_metric_moments_improved_negative.mean_median_x(2:end),parsed_metric_moments_improved_negative.entropy_cell_pdf(2:end),'-ro','LineWidth',1,'MarkerSize',2); hold on; %Blue
            legend_char{1} = strcat('Improved Moments at',32,num2str(moments_thres_improved,'%d'),32,': Positive (\mu_1,\sigma_1)= (',num2str(mu_1,'%1.2f'),',',num2str(s1,'%1.2f'),')');
            legend_char{2} = strcat('Improved Moments at',32,num2str(moments_thres_improved,'%d'),32,': Negative (\mu_2,\sigma_2)= (',num2str(mu_2,'%1.2f'),',',num2str(s2,'%1.2f'),')');

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, {'Non Zero: Entropy with (\mu,\sigma)';strcat('Mean Cell Intensity Thresholds:',32, channel_name);strcat('Intersection:',num2str(overlap,'%1.2f'))});
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Entropy of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Entropy of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_cell_pdf_4, '-djpeg',strcat(output_fig_file_name,'_moments_improved_entropy_plot.jpg'), '-r400');        
            close all;
    end
end

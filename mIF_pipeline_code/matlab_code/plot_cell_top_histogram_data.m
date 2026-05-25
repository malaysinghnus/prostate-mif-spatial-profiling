%Function to parse top cell pixel  histogram data and return row vector for table.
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

function   row_WSI = plot_cell_top_histogram_data(slideID, kit_name, channel_name,percent,...
    parsed_metric_original_all,parsed_metric_improved_all,output_fig_file_name,metric_type)


% 
% 
% WSI_names=["Slide_ID","kit_name", "channel_name",...
%     "Top_percentage", "Metric_type",...
%     "WSI_Cell_Otsu","WSI_Cell_Moments",    ...
%     "WSI_Cell_N_peaks",...
%     "WSI_Cell_N_peaks_less_eq_Otsu","WSI_Cell_N_peaks_less_eq_Moments",...
%     "WSI_Cell_PDF_Intersection_Otsu","WSI_Cell_PDF_Intersection_Moments",    ...
%     "WSI_Cell_Percentage_signal_less_eq_Otsu","WSI_Cell_Percentage_signal_less_eq_Moments", ...
%     "Improved_WSI_Cell_Otsu","Improved_WSI_Cell_Moments",    ...
%     "Improved_WSI_Cell_N_peaks",...
%     "Improved_WSI_Cell_N_peaks_less_eq_Otsu","Improved_WSI_Cell_N_peaks_less_eq_Moments",...
%     "Improved_WSI_Cell_PDF_Intersection_Otsu","Improved_WSI_Cell_PDF_Intersection_Moments",    ...
%     "Improved_WSI_Cell_Percentage_signal_less_eq_Otsu","Improved_WSI_Cell_Percentage_signal_less_eq_Moments", ...
%     "WSI_Cell_mu_1_GMM","WSI_Cell_mu_2_GMM","WSI_Cell_s1_GMM","WSI_Cell_s2_GMM", "WSI_Cell_Intersection_GMM",...
%     "Improved_WSI_Cell_mu_1_GMM","Improved_WSI_Cell_mu_2_GMM","Improved_WSI_Cell_s1_GMM","Improved_WSI_Cell_s2_GMM", "Improved_WSI_Cell_Intersection_GMM",...
%     "WSI_Cell_proportion_1_GMM","WSI_Cell_proportion_2_GMM","WSI_Cell_converged_GMM","WSI_Cell_AIC","WSI_Cell_BIC",...
%     "Improved_WSI_Cell_proportion_1_GMM","Improved_WSI_Cell_proportion_2_GMM","Improved_WSI_Cell_converged_GMM","Improved_WSI_Cell_AIC","Improved_WSI_Cell_BIC",...
%     ];



    row_WSI{1} = slideID;
    row_WSI{2} = kit_name;
    row_WSI{3} = channel_name;
    row_WSI{4}= 100*percent;
    row_WSI{5} = metric_type;

    switch metric_type
        case 'mean'
            %Original
            row_WSI{6} = parsed_metric_original_all.mean_cell_otsu_thres;
            row_WSI{7} = parsed_metric_original_all.mean_cell_moments_thres;


            [pk_y_original,lk_x_original] = findpeaks(parsed_metric_original_all.mean_cell_hist,parsed_metric_original_all.mean_median_x);
            row_WSI{8}=length(lk_x_original);
            row_WSI{9}=sum(lk_x_original<=parsed_metric_original_all.mean_cell_otsu_thres);
            row_WSI{10}=sum(lk_x_original<=parsed_metric_original_all.mean_cell_moments_thres);

            bin_width=1;
            min_vec = min(parsed_metric_original_all.mean_cell_measurements_otsu_positive_pdf,parsed_metric_original_all.mean_cell_measurements_otsu_negative_pdf);
            row_WSI{11} = sum(min_vec(:))*bin_width;

            min_vec = min(parsed_metric_original_all.mean_cell_measurements_moments_positive_pdf,parsed_metric_original_all.mean_cell_measurements_moments_negative_pdf);
            row_WSI{12} = sum(min_vec(:))*bin_width;
            row_WSI{13} = 100*(parsed_metric_original_all.mean_cell_measurements_otsu_negative_count)/parsed_metric_original_all.count;
            row_WSI{14} = 100*(parsed_metric_original_all.mean_cell_measurements_moments_negative_count)/parsed_metric_original_all.count;





            %Improved

            row_WSI{15} = parsed_metric_improved_all.mean_cell_otsu_thres;
            row_WSI{16} = parsed_metric_improved_all.mean_cell_moments_thres;


            [pk_y_improved,lk_x_improved] = findpeaks(parsed_metric_improved_all.mean_cell_hist,parsed_metric_improved_all.mean_median_x);
            row_WSI{17}=length(lk_x_improved);
            row_WSI{18}=sum(lk_x_improved<=parsed_metric_improved_all.mean_cell_otsu_thres);
            row_WSI{19}=sum(lk_x_improved<=parsed_metric_improved_all.mean_cell_moments_thres);

            bin_width=1;
            min_vec = min(parsed_metric_improved_all.mean_cell_measurements_otsu_positive_pdf,parsed_metric_improved_all.mean_cell_measurements_otsu_negative_pdf);
            row_WSI{20} = sum(min_vec(:))*bin_width;

            min_vec = min(parsed_metric_improved_all.mean_cell_measurements_moments_positive_pdf,parsed_metric_improved_all.mean_cell_measurements_moments_negative_pdf);
            row_WSI{21} = sum(min_vec(:))*bin_width;
            row_WSI{22} = 100*(parsed_metric_improved_all.mean_cell_measurements_otsu_negative_count)/parsed_metric_improved_all.count;
            row_WSI{23} = 100*(parsed_metric_improved_all.mean_cell_measurements_moments_negative_count)/parsed_metric_improved_all.count;



            close all;

            xstart = 0;
            xend = 255;
            xinterval = 1;

            s1 = parsed_metric_original_all.GMM_mean.Sigma(2);
            s2 = parsed_metric_original_all.GMM_mean.Sigma(1);
            mu1 = parsed_metric_original_all.GMM_mean.mu(2);
            mu2 = parsed_metric_original_all.GMM_mean.mu(1);



            row_WSI{24}  =mu1;
            row_WSI{25}  = mu2;
            row_WSI{26}  = s1;
            row_WSI{27}  = s2;
            row_WSI{28}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart,xend,xinterval);


            s1 = parsed_metric_improved_all.GMM_mean.Sigma(2);
            s2 = parsed_metric_improved_all.GMM_mean.Sigma(1);
            mu1 = parsed_metric_improved_all.GMM_mean.mu(2);
            mu2 = parsed_metric_improved_all.GMM_mean.mu(1);



            row_WSI{29}  =mu1;
            row_WSI{30}  = mu2;
            row_WSI{31}  = s1;
            row_WSI{32}  = s2;
            row_WSI{33}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart,xend,xinterval);

            row_WSI{34}=parsed_metric_original_all.GMM_mean.ComponentProportion(2);
            row_WSI{35}=parsed_metric_original_all.GMM_mean.ComponentProportion(1);
            row_WSI{36}=parsed_metric_original_all.GMM_mean.Converged;
            row_WSI{37}=parsed_metric_original_all.GMM_mean.AIC;
            row_WSI{38}=parsed_metric_original_all.GMM_mean.BIC;
            
            row_WSI{39}=parsed_metric_improved_all.GMM_mean.ComponentProportion(2);
            row_WSI{40}=parsed_metric_improved_all.GMM_mean.ComponentProportion(1);
            row_WSI{41}=parsed_metric_improved_all.GMM_mean.Converged;
            row_WSI{42}=parsed_metric_improved_all.GMM_mean.AIC;
            row_WSI{43}=parsed_metric_improved_all.GMM_mean.BIC;
            
            

            
            
            
            close all;
            figure_1 = figure(1);
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.mean_cell_hist,'-bo','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(lk_x_original,pk_y_original,'rv'); hold on; %Red

            legend_char{1}=strcat('Original, Otsu=',num2str(row_WSI{6},'%d'),',',32,'Moments=',num2str(row_WSI{7},'%d'));
            legend_char{2}=strcat('Original, Peaks',32,'#=', num2str(row_WSI{8},'%d'),',',32,'#<=Otsu=',num2str(row_WSI{9},'%d'),32,'#<=Moments=',num2str(row_WSI{10},'%d'));
            hleg=legend(legend_char,'FontSize',8);
            title(hleg, 'All Original: Mean');
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Mean of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Mean of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_1, '-djpeg',strcat(output_fig_file_name,'_automated_mean_original.jpg'), '-r400');



            figure_2=figure(2);

            subplot(3,1,1);
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.pdf_all_mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            ylabel('PDF');
            xlabel(strcat('Mean of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            title({'Original, cells with 2 components';strcat(' AIC:',32,num2str(parsed_metric_original_all.GMM_mean.AIC),32,'Intersection:',32,num2str(row_WSI{28} ,'%1.2f'))},'FontSize',6);
            grid on;

            subplot(3,1,2);
            plot(parsed_metric_original_all.mean_median_x ,parsed_metric_original_all.pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 1 (-ve): \mu=',num2str(parsed_metric_original_all.GMM_mean.mu(1),'%2.2f'),' , \sigma=',num2str(parsed_metric_original_all.GMM_mean.Sigma(1),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Mean of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            grid on;

            subplot(3,1,3);
            plot(parsed_metric_original_all.mean_median_x ,parsed_metric_original_all.pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 2  (+ve): \mu=',num2str(parsed_metric_original_all.GMM_mean.mu(2),'%2.2f'),' , \sigma=',num2str(parsed_metric_original_all.GMM_mean.Sigma(2),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Mean of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            grid on;
            
            print(figure_2, '-djpeg',strcat(output_fig_file_name,'_automated_mean_original_GMM.jpg'), '-r400');

            figure_3 = figure(3);
            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.mean_cell_hist,'-bo','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(lk_x_improved,pk_y_improved,'rv'); hold on; %Red

            legend_char{1}=strcat('Improved, Otsu=',num2str(row_WSI{15},'%d'),',',32,'Moments=',num2str(row_WSI{16},'%d'));
            legend_char{2}=strcat('Improved, Peaks',32,'#=', num2str(row_WSI{17},'%d'),',',32,'#<=Otsu=',num2str(row_WSI{18},'%d'),32,'#<=Moments=',num2str(row_WSI{19},'%d'));

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, 'All Improved: Mean');
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Mean of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Mean of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_3, '-djpeg',strcat(output_fig_file_name,'_automated_mean_improved.jpg'), '-r400');

            figure_4=figure(4);

            subplot(3,1,1);
            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.pdf_all_mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            ylabel('PDF');
            xlabel(strcat('Mean of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            title({'Improved, cells with 2 components';strcat(' AIC:',32,num2str(parsed_metric_improved_all.GMM_mean.AIC),32,'Intersection:',32,num2str(row_WSI{33} ,'%1.2f'))},'FontSize',6);
            grid on;

            subplot(3,1,2);
            plot(parsed_metric_improved_all.mean_median_x ,parsed_metric_improved_all.pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 1 (-ve): \mu=',num2str(parsed_metric_improved_all.GMM_mean.mu(1),'%2.2f'),' , \sigma=',num2str(parsed_metric_improved_all.GMM_mean.Sigma(1),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Mean of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            grid on;

            subplot(3,1,3);
            plot(parsed_metric_improved_all.mean_median_x ,parsed_metric_improved_all.pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 2  (+ve): \mu=',num2str(parsed_metric_improved_all.GMM_mean.mu(2),'%2.2f'),' , \sigma=',num2str(parsed_metric_improved_all.GMM_mean.Sigma(2),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Mean of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            grid on;
            print(figure_4, '-djpeg',strcat(output_fig_file_name,'_automated_mean_improved_GMM.jpg'), '-r400');

            close all;

        case 'median'
            %Original

            row_WSI{6} = parsed_metric_original_all.median_cell_otsu_thres;
            row_WSI{7} = parsed_metric_original_all.median_cell_moments_thres;


            [pk_y_original,lk_x_original] = findpeaks(parsed_metric_original_all.median_cell_hist,parsed_metric_original_all.mean_median_x);
            row_WSI{8}=length(lk_x_original);
            row_WSI{9}=sum(lk_x_original<=parsed_metric_original_all.median_cell_otsu_thres);
            row_WSI{10}=sum(lk_x_original<=parsed_metric_original_all.median_cell_moments_thres);

            bin_width=1;
            min_vec = min(parsed_metric_original_all.median_cell_measurements_otsu_positive_pdf,parsed_metric_original_all.median_cell_measurements_otsu_negative_pdf);
            row_WSI{11} = sum(min_vec(:))*bin_width;

            min_vec = min(parsed_metric_original_all.median_cell_measurements_moments_positive_pdf,parsed_metric_original_all.median_cell_measurements_moments_negative_pdf);
            row_WSI{12} = sum(min_vec(:))*bin_width;
            row_WSI{13} = 100*(parsed_metric_original_all.median_cell_measurements_otsu_negative_count)/parsed_metric_original_all.count;
            row_WSI{14} = 100*(parsed_metric_original_all.median_cell_measurements_moments_negative_count)/parsed_metric_original_all.count;


            %Improved

            row_WSI{15} = parsed_metric_improved_all.median_cell_otsu_thres;
            row_WSI{16} = parsed_metric_improved_all.median_cell_moments_thres;


            [pk_y_improved,lk_x_improved] = findpeaks(parsed_metric_improved_all.median_cell_hist,parsed_metric_improved_all.mean_median_x);
            row_WSI{17}=length(lk_x_improved);
            row_WSI{18}=sum(lk_x_improved<=parsed_metric_improved_all.median_cell_otsu_thres);
            row_WSI{19}=sum(lk_x_improved<=parsed_metric_improved_all.median_cell_moments_thres);

            bin_width=1;
            min_vec = min(parsed_metric_improved_all.median_cell_measurements_otsu_positive_pdf,parsed_metric_improved_all.median_cell_measurements_otsu_negative_pdf);
            row_WSI{20} = sum(min_vec(:))*bin_width;

            min_vec = min(parsed_metric_improved_all.median_cell_measurements_moments_positive_pdf,parsed_metric_improved_all.median_cell_measurements_moments_negative_pdf);
            row_WSI{21} = sum(min_vec(:))*bin_width;
            row_WSI{22} = 100*(parsed_metric_improved_all.median_cell_measurements_otsu_negative_count)/parsed_metric_improved_all.count;
            row_WSI{23} = 100*(parsed_metric_improved_all.median_cell_measurements_moments_negative_count)/parsed_metric_improved_all.count;
            
            close all;

            xstart = 0;
            xend = 255;
            xinterval = 1;

            s1 = parsed_metric_original_all.GMM_median.Sigma(2);
            s2 = parsed_metric_original_all.GMM_median.Sigma(1);
            mu1 = parsed_metric_original_all.GMM_median.mu(2);
            mu2 = parsed_metric_original_all.GMM_median.mu(1);

            row_WSI{24}  =mu1;
            row_WSI{25}  = mu2;
            row_WSI{26}  = s1;
            row_WSI{27}  = s2;
            row_WSI{28}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart,xend,xinterval);

            s1 = parsed_metric_improved_all.GMM_median.Sigma(2);
            s2 = parsed_metric_improved_all.GMM_median.Sigma(1);
            mu1 = parsed_metric_improved_all.GMM_median.mu(2);
            mu2 = parsed_metric_improved_all.GMM_median.mu(1);
            
            row_WSI{29}  =mu1;
            row_WSI{30}  = mu2;
            row_WSI{31}  = s1;
            row_WSI{32}  = s2;
            row_WSI{33}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart,xend,xinterval);

            
            row_WSI{34}=parsed_metric_original_all.GMM_median.ComponentProportion(2);
            row_WSI{35}=parsed_metric_original_all.GMM_median.ComponentProportion(1);
            row_WSI{36}=parsed_metric_original_all.GMM_median.Converged;
            row_WSI{37}=parsed_metric_original_all.GMM_median.AIC;
            row_WSI{38}=parsed_metric_original_all.GMM_median.BIC;
            
            row_WSI{39}=parsed_metric_improved_all.GMM_median.ComponentProportion(2);
            row_WSI{40}=parsed_metric_improved_all.GMM_median.ComponentProportion(1);
            row_WSI{41}=parsed_metric_improved_all.GMM_median.Converged;
            row_WSI{42}=parsed_metric_improved_all.GMM_median.AIC;
            row_WSI{43}=parsed_metric_improved_all.GMM_median.BIC;
            close all;

            figure_1 = figure(1);
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.median_cell_hist,'-bo','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(lk_x_original,pk_y_original,'rv'); hold on; %Red

            legend_char{1}=strcat('Original, Otsu=',num2str(row_WSI{6},'%d'),',',32,'Moments=',num2str(row_WSI{7},'%d'));
            legend_char{2}=strcat('Original, Peaks',32,'#=', num2str(row_WSI{8},'%d'),',',32,'#<=Otsu=',num2str(row_WSI{9},'%d'),32,'#<=Moments=',num2str(row_WSI{10},'%d'));
            hleg=legend(legend_char,'FontSize',8);
            title(hleg, 'All Original: Median');
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Median of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Median of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_1, '-djpeg',strcat(output_fig_file_name,'_automated_median_original.jpg'), '-r400');


            figure_2=figure(2);

            subplot(3,1,1);
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.pdf_all_median,':k+','LineWidth',2,'MarkerSize',2); hold on;
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
            plot(parsed_metric_original_all.mean_median_x,parsed_metric_original_all.pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            ylabel('PDF');
            xlabel(strcat('Median of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            title({'Original, cells with 2 components';strcat(' AIC:',32,num2str(parsed_metric_original_all.GMM_median.AIC),32,'Intersection:',32,num2str(row_WSI{28} ,'%1.2f'))},'FontSize',6);
            grid on;

            subplot(3,1,2);
            plot(parsed_metric_original_all.mean_median_x ,parsed_metric_original_all.pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 1 (-ve): \mu=',num2str(parsed_metric_original_all.GMM_median.mu(1),'%2.2f'),' , \sigma=',num2str(parsed_metric_original_all.GMM_median.Sigma(1),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Median of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            grid on;

            subplot(3,1,3);
            plot(parsed_metric_original_all.mean_median_x ,parsed_metric_original_all.pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 2  (+ve): \mu=',num2str(parsed_metric_original_all.GMM_median.mu(2),'%2.2f'),' , \sigma=',num2str(parsed_metric_original_all.GMM_median.Sigma(2),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Median of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            grid on;

            print(figure_2, '-djpeg',strcat(output_fig_file_name,'_automated_median_original_GMM.jpg'), '-r400');






            figure_3 = figure(3);
            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.median_cell_hist,'-bo','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(lk_x_improved,pk_y_improved,'rv'); hold on; %Red

            legend_char{1}=strcat('Improved, Otsu=',num2str(row_WSI{15},'%d'),',',32,'Moments=',num2str(row_WSI{16},'%d'));
            legend_char{2}=strcat('Improved, Peaks',32,'#=', num2str(row_WSI{17},'%d'),',',32,'#<=Otsu=',num2str(row_WSI{18},'%d'),32,'#<=Moments=',num2str(row_WSI{19},'%d'));

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, 'All Improved: Median');
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Median of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Median of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_3, '-djpeg',strcat(output_fig_file_name,'_automated_median_improved.jpg'), '-r400');


            figure_4=figure(4);


            subplot(3,1,1);

            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.pdf_all_median,':k+','LineWidth',2,'MarkerSize',2); hold on;
            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
            plot(parsed_metric_improved_all.mean_median_x,parsed_metric_improved_all.pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            ylabel('PDF');
            xlabel(strcat('Median of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            title({'Improved, cells with 2 components';strcat(' AIC:',32,num2str(parsed_metric_improved_all.GMM_median.AIC),32,'Intersection:',32,num2str(row_WSI{33} ,'%1.2f'))},'FontSize',6);

            grid on;

            subplot(3,1,2);
            plot(parsed_metric_improved_all.mean_median_x ,parsed_metric_improved_all.pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 1 (-ve): \mu=',num2str(parsed_metric_improved_all.GMM_median.mu(1),'%2.2f'),' , \sigma=',num2str(parsed_metric_improved_all.GMM_median.Sigma(1),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Median of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));

            grid on;

            subplot(3,1,3);
            plot(parsed_metric_improved_all.mean_median_x ,parsed_metric_improved_all.pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 2  (+ve): \mu=',num2str(parsed_metric_improved_all.GMM_median.mu(2),'%2.2f'),' , \sigma=',num2str(parsed_metric_improved_all.GMM_median.Sigma(2),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Median of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));

            grid on;

            print(figure_4, '-djpeg',strcat(output_fig_file_name,'_automated_median_improved_GMM.jpg'), '-r400');

            close all;


        case 'entropy'

            %Original
            row_WSI{6} = parsed_metric_original_all.entropy_cell_otsu_thres;
            row_WSI{7} = parsed_metric_original_all.entropy_cell_moments_thres;


            [pk_y_original,lk_x_original] = findpeaks(parsed_metric_original_all.entropy_cell_hist,parsed_metric_original_all.entropy_x);
            row_WSI{8}=length(lk_x_original);
            row_WSI{9}=sum(lk_x_original<=parsed_metric_original_all.entropy_cell_otsu_thres);
            row_WSI{10}=sum(lk_x_original<=parsed_metric_original_all.entropy_cell_moments_thres);

            bin_width=1;
            min_vec = min(parsed_metric_original_all.entropy_cell_measurements_otsu_positive_pdf,parsed_metric_original_all.entropy_cell_measurements_otsu_negative_pdf);
            row_WSI{11} = sum(min_vec(:))*bin_width;

            min_vec = min(parsed_metric_original_all.entropy_cell_measurements_moments_positive_pdf,parsed_metric_original_all.entropy_cell_measurements_moments_negative_pdf);
            row_WSI{12} = sum(min_vec(:))*bin_width;
            row_WSI{13} = 100*(parsed_metric_original_all.entropy_cell_measurements_otsu_negative_count)/parsed_metric_original_all.count;
            row_WSI{14} = 100*(parsed_metric_original_all.entropy_cell_measurements_moments_negative_count)/parsed_metric_original_all.count;






            %Improved

            row_WSI{15} = parsed_metric_improved_all.entropy_cell_otsu_thres;
            row_WSI{16} = parsed_metric_improved_all.entropy_cell_moments_thres;


            [pk_y_improved,lk_x_improved] = findpeaks(parsed_metric_improved_all.entropy_cell_hist,parsed_metric_improved_all.entropy_x);
            row_WSI{17}=length(lk_x_improved);
            row_WSI{18}=sum(lk_x_improved<=parsed_metric_improved_all.entropy_cell_otsu_thres);
            row_WSI{19}=sum(lk_x_improved<=parsed_metric_improved_all.entropy_cell_moments_thres);

            bin_width=1;
            min_vec = min(parsed_metric_improved_all.entropy_cell_measurements_otsu_positive_pdf,parsed_metric_improved_all.entropy_cell_measurements_otsu_negative_pdf);
            row_WSI{20} = sum(min_vec(:))*bin_width;

            min_vec = min(parsed_metric_improved_all.entropy_cell_measurements_moments_positive_pdf,parsed_metric_improved_all.entropy_cell_measurements_moments_negative_pdf);
            row_WSI{21} = sum(min_vec(:))*bin_width;
            row_WSI{22} = 100*(parsed_metric_improved_all.entropy_cell_measurements_otsu_negative_count)/parsed_metric_improved_all.count;
            row_WSI{23} = 100*(parsed_metric_improved_all.entropy_cell_measurements_moments_negative_count)/parsed_metric_improved_all.count;


            close all;
            xstart = 0;
            xend = 255;
            xinterval = 8/255;

            s1 = parsed_metric_original_all.GMM_entropy.Sigma(2);
            s2 = parsed_metric_original_all.GMM_entropy.Sigma(1);
            mu1 = parsed_metric_original_all.GMM_entropy.mu(2);
            mu2 = parsed_metric_original_all.GMM_entropy.mu(1);



            row_WSI{24}  =mu1;
            row_WSI{25}  = mu2;
            row_WSI{26}  = s1;
            row_WSI{27}  = s2;
            row_WSI{28}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart,xend,xinterval);


            s1 = parsed_metric_improved_all.GMM_entropy.Sigma(2);
            s2 = parsed_metric_improved_all.GMM_entropy.Sigma(1);
            mu1 = parsed_metric_improved_all.GMM_entropy.mu(2);
            mu2 = parsed_metric_improved_all.GMM_entropy.mu(1);



            row_WSI{29}  =mu1;
            row_WSI{30}  = mu2;
            row_WSI{31}  = s1;
            row_WSI{32}  = s2;
            row_WSI{33}  = calc_overlap_twonormal(s1,s2,mu1,mu2,xstart,xend,xinterval);

            
            row_WSI{34}=parsed_metric_original_all.GMM_entropy.ComponentProportion(2);
            row_WSI{35}=parsed_metric_original_all.GMM_entropy.ComponentProportion(1);
            row_WSI{36}=parsed_metric_original_all.GMM_entropy.Converged;
            row_WSI{37}=parsed_metric_original_all.GMM_entropy.AIC;
            row_WSI{38}=parsed_metric_original_all.GMM_entropy.BIC;
            
            row_WSI{39}=parsed_metric_improved_all.GMM_entropy.ComponentProportion(2);
            row_WSI{40}=parsed_metric_improved_all.GMM_entropy.ComponentProportion(1);
            row_WSI{41}=parsed_metric_improved_all.GMM_entropy.Converged;
            row_WSI{42}=parsed_metric_improved_all.GMM_entropy.AIC;
            row_WSI{43}=parsed_metric_improved_all.GMM_entropy.BIC;

            close all;
            figure_1 = figure(1);
            plot(parsed_metric_original_all.entropy_x,parsed_metric_original_all.entropy_cell_hist,'-bo','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(lk_x_original,pk_y_original,'rv'); hold on; %Red

            legend_char{1}=strcat('Original, Otsu=',num2str(row_WSI{6},'%1.2f'),',',32,'Moments=',num2str(row_WSI{7},'%1.2f'));
            legend_char{2}=strcat('Original, Peaks',32,'#=', num2str(row_WSI{8},'%d'),',',32,'#<=Otsu=',num2str(row_WSI{9},'%d'),32,'#<=Moments=',num2str(row_WSI{10},'%d'));
            hleg=legend(legend_char,'FontSize',8);
            title(hleg, 'All Original: Entropy');
            title({strcat('Original:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Entropy of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Entropy of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_1, '-djpeg',strcat(output_fig_file_name,'_automated_entropy_original.jpg'), '-r400');

            figure_2=figure(2);


            subplot(3,1,1);

            plot(parsed_metric_original_all.entropy_x,parsed_metric_original_all.pdf_all_entropy,':k+','LineWidth',2,'MarkerSize',2); hold on;
            plot(parsed_metric_original_all.entropy_x,parsed_metric_original_all.pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
            plot(parsed_metric_original_all.entropy_x,parsed_metric_original_all.pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            ylabel('PDF');
            xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            title({'Original, cells with 2 components';strcat(' AIC:',32,num2str(parsed_metric_original_all.GMM_entropy.AIC),32,'Intersection:',32,num2str(row_WSI{28} ,'%1.2f'))},'FontSize',6);

            grid on;

            subplot(3,1,2);
            plot(parsed_metric_original_all.entropy_x ,parsed_metric_original_all.pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 1 (-ve): \mu=',num2str(parsed_metric_original_all.GMM_entropy.mu(1),'%2.2f'),' , \sigma=',num2str(parsed_metric_original_all.GMM_entropy.Sigma(1),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));

            grid on;

            subplot(3,1,3);
            plot(parsed_metric_original_all.entropy_x ,parsed_metric_original_all.pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 2  (+ve): \mu=',num2str(parsed_metric_original_all.GMM_entropy.mu(2),'%2.2f'),' , \sigma=',num2str(parsed_metric_original_all.GMM_entropy.Sigma(2),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));

            grid on;
            print(figure_2, '-djpeg',strcat(output_fig_file_name,'_automated_entropy_original_GMM.jpg'), '-r400');


            figure_3 = figure(3);
            plot(parsed_metric_improved_all.entropy_x,parsed_metric_improved_all.entropy_cell_hist,'-bo','LineWidth',1,'MarkerSize',2); hold on; %Blue
            plot(lk_x_improved,pk_y_improved,'rv'); hold on; %Red

            legend_char{1}=strcat('Improved, Otsu=',num2str(row_WSI{15},'%1.2f'),',',32,'Moments=',num2str(row_WSI{16},'%1.2f'));
            legend_char{2}=strcat('Improved, Peaks',32,'#=', num2str(row_WSI{17},'%d'),',',32,'#<=Otsu=',num2str(row_WSI{18},'%d'),32,'#<=Moments=',num2str(row_WSI{19},'%d'));

            hleg=legend(legend_char,'FontSize',8);
            title(hleg, 'All Improved: Entropy');
            title({strcat('Improved:',32,strrep(extractBefore(slideID,'_20x'),'_',' '),':',32,'Normalized Count (PDF)');strcat('Entropy of Top',32,num2str(percent*100,'%d'),'% Pixels',32, strrep(channel_name,'_',''))});
            ylabel('Normalized Count (PDF)','FontSize',12);
            xlabel(strcat('Entropy of Top ',32,num2str(percent*100,'%d'),'% Pixels'),'FontSize',12);
            grid on;
            print(figure_3, '-djpeg',strcat(output_fig_file_name,'_automated_entropy_improved.jpg'), '-r400');



            figure_4=figure(4);


            subplot(3,1,1);

            plot(parsed_metric_improved_all.entropy_x,parsed_metric_improved_all.pdf_all_entropy,':k+','LineWidth',2,'MarkerSize',2); hold on;
            plot(parsed_metric_improved_all.entropy_x,parsed_metric_improved_all.pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
            plot(parsed_metric_improved_all.entropy_x,parsed_metric_improved_all.pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            ylabel('PDF');
            xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));
            title({'Improved, cells with 2 components';strcat(' AIC:',32,num2str(parsed_metric_improved_all.GMM_entropy.AIC),32,'Intersection:',32,num2str(row_WSI{33} ,'%1.2f'))},'FontSize',6);

            grid on;

            subplot(3,1,2);
            plot(parsed_metric_improved_all.entropy_x ,parsed_metric_improved_all.pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 1 (-ve): \mu=',num2str(parsed_metric_improved_all.GMM_entropy.mu(1),'%2.2f'),' , \sigma=',num2str(parsed_metric_improved_all.GMM_entropy.Sigma(1),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));

            grid on;

            subplot(3,1,3);
            plot(parsed_metric_improved_all.entropy_x ,parsed_metric_improved_all.pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
            title(strcat('PDF 2  (+ve): \mu=',num2str(parsed_metric_improved_all.GMM_entropy.mu(2),'%2.2f'),' , \sigma=',num2str(parsed_metric_improved_all.GMM_entropy.Sigma(2),'%2.2f')));
            ylabel('PDF');
            xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%d'),32,'% Pixels'));

            grid on;
            print(figure_4, '-djpeg',strcat(output_fig_file_name,'_automated_entropy_improved_GMM.jpg'), '-r400');
            close all;
    end
end
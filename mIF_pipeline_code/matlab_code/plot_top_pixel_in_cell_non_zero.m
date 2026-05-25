%Function to compute top percentage of pixels metrics.
%Data is Pixel Level
%INPUT
% cell_measurements: positive cell measurements
% cell_measurements_negative: negative cell measurements
% percent: percentage of pixels to use
%OUTPUT
% parsed_metric: all metrics are saved here in this struct

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parsed_metric = plot_top_pixel_in_cell_non_zero(cell_measurements,percent)

    parsed_metric.count = length(cell_measurements);

    parsed_metric.mean_median_x =  0:1:255;
    parsed_metric.entropy_x =  0:8/255:8;
    parsed_metric.detection_done=true;


    mean_cell_measurements = zeros(parsed_metric.count,1);
%     median_cell_measurements = zeros(parsed_metric.count,1);
%     entropy_cell_measurements = zeros(parsed_metric.count,1);


    parfor index =1:length(cell_measurements)
        all_pixels =  cell_measurements(index);
        b = sort(all_pixels.PixelValues,'descend');
        b_index = 1:(percent*length(b));
        top_b = b(b_index);
        if(~isempty(top_b))
            mean_cell_measurements(index) = mean(top_b);
%             median_cell_measurements(index) = median(top_b);
%             entropy_cell_measurements(index) = entropy(top_b);
        end
    end
    
    
    
    mean_index_non_zero = (mean_cell_measurements>0);
%     median_index_non_zero = (median_cell_measurements>0);
%     entropy_index_non_zero = (entropy_cell_measurements>0);
    
    mean_cell_measurements= mean_cell_measurements(mean_index_non_zero);
%     median_cell_measurements= median_cell_measurements(median_index_non_zero);
%     entropy_cell_measurements= entropy_cell_measurements(entropy_index_non_zero);
    
    


    %Mean metric
    parsed_metric.mean_cell_mean = mean(mean_cell_measurements);
    parsed_metric.mean_cell_std = std(mean_cell_measurements);
    parsed_metric.mean_cell_median = median(mean_cell_measurements);

%     %Median metric
% 
%     parsed_metric.median_cell_mean = mean(median_cell_measurements);
%     parsed_metric.median_cell_std = std(median_cell_measurements);
%     parsed_metric.median_cell_median = median(median_cell_measurements);
% 
% 
%     %Entropy metric
%     parsed_metric.entropy_cell_mean = mean(entropy_cell_measurements);
%     parsed_metric.entropy_cell_std = std(entropy_cell_measurements);
%     parsed_metric.entropy_cell_median = median(entropy_cell_measurements);


    %Normalised Histogram  is PDF

    close all;


    h=histogram(mean_cell_measurements,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric.mean_cell_pdf= h.Values;
    close all;
%     h=histogram(median_cell_measurements,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%     parsed_metric.median_cell_pdf= h.Values;
%     close all;
%     h=histogram(entropy_cell_measurements,'BinWidth',8/255,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%     parsed_metric.entropy_cell_pdf = h.Values;
%     close all;

    %Histogram
    h=histogram(mean_cell_measurements,'BinWidth',1,'BinLimits',[0 256]);
    parsed_metric.mean_cell_hist= h.Values;
    close all;
%     h=histogram(median_cell_measurements,'BinWidth',1,'BinLimits',[0 256]);
%     parsed_metric.median_cell_hist= h.Values;
%     close all;
%     h=histogram(entropy_cell_measurements,'BinWidth',8/255,'BinLimits',[0 (8+8/255)]);
%     parsed_metric.entropy_cell_hist = h.Values;
%     close all;
% 


    parsed_metric.mean_cell_otsu_thres = int8(255*otsuthresh(parsed_metric.mean_cell_hist)); %[0 1] to [0 255]
    parsed_metric.mean_cell_moments_thres = compute_moments_threshold_from_histogram(parsed_metric.mean_cell_hist);

%     parsed_metric.median_cell_otsu_thres = int8(255*otsuthresh(parsed_metric.median_cell_hist)); %[0 1] to [0 255]
%     parsed_metric.median_cell_moments_thres = compute_moments_threshold_from_histogram(parsed_metric.median_cell_hist);
% 
%     parsed_metric.entropy_cell_otsu_thres = 8*otsuthresh(parsed_metric.entropy_cell_hist); %[0 1] to [0 255]
%     parsed_metric.entropy_cell_moments_thres = (8/255)*compute_moments_threshold_from_histogram(parsed_metric.entropy_cell_hist); %[0 1] to [0 8]
% 

    
        t_mean_cell_otsu_positive_index  = mean_cell_measurements >parsed_metric.mean_cell_otsu_thres;
        t_mean_cell_moments_positive_index  = mean_cell_measurements >parsed_metric.mean_cell_moments_thres;

%         t_median_cell_otsu_positive_index  = median_cell_measurements >parsed_metric.median_cell_otsu_thres;
%         t_median_cell_moments_positive_index  = median_cell_measurements >parsed_metric.median_cell_moments_thres;
% 
%         t_entropy_cell_otsu_positive_index  = entropy_cell_measurements >parsed_metric.entropy_cell_otsu_thres;
%         t_entropy_cell_moments_positive_index  = entropy_cell_measurements >parsed_metric.entropy_cell_moments_thres;

        mean_cell_measurements_otsu_positive = mean_cell_measurements(t_mean_cell_otsu_positive_index);
        mean_cell_measurements_otsu_negative =mean_cell_measurements(~t_mean_cell_otsu_positive_index);
        mean_cell_measurements_moments_positive = mean_cell_measurements(t_mean_cell_moments_positive_index);
        mean_cell_measurements_moments_negative =mean_cell_measurements(~t_mean_cell_moments_positive_index);

%         median_cell_measurements_otsu_positive = median_cell_measurements(t_median_cell_otsu_positive_index);
%         median_cell_measurements_otsu_negative =median_cell_measurements(~t_median_cell_otsu_positive_index);
%         median_cell_measurements_moments_positive = median_cell_measurements(t_median_cell_moments_positive_index);
%         median_cell_measurements_moments_negative =median_cell_measurements(~t_median_cell_moments_positive_index);
% 
%         entropy_cell_measurements_otsu_positive = entropy_cell_measurements(t_entropy_cell_otsu_positive_index);
%         entropy_cell_measurements_otsu_negative =entropy_cell_measurements(~t_entropy_cell_otsu_positive_index);
%         entropy_cell_measurements_moments_positive = entropy_cell_measurements(t_entropy_cell_moments_positive_index);
%         entropy_cell_measurements_moments_negative =entropy_cell_measurements(~t_entropy_cell_moments_positive_index);

        
        close all;        
        h=histogram(mean_cell_measurements_otsu_positive,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
        parsed_metric.mean_cell_measurements_otsu_positive_pdf= h.Values;
        parsed_metric.mean_cell_measurements_otsu_positive_count= length(mean_cell_measurements_otsu_positive(:));
        parsed_metric.mean_cell_measurements_otsu_positive_mean= mean(mean_cell_measurements_otsu_positive(:));
        parsed_metric.mean_cell_measurements_otsu_positive_std= std(mean_cell_measurements_otsu_positive(:));
        close all;
%         
%         
%         h=histogram(median_cell_measurements_otsu_positive,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.median_cell_measurements_otsu_positive_pdf= h.Values;
%         parsed_metric.median_cell_measurements_otsu_positive_count= length(median_cell_measurements_otsu_positive(:));
%         parsed_metric.median_cell_measurements_otsu_positive_mean= mean(median_cell_measurements_otsu_positive(:));
%         parsed_metric.median_cell_measurements_otsu_positive_std= std(median_cell_measurements_otsu_positive(:));
%         close all;
%         
%         h=histogram(entropy_cell_measurements_otsu_positive,'BinWidth',8/255,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%         parsed_metric.entropy_cell_measurements_otsu_positive_pdf = h.Values;
%         parsed_metric.entropy_cell_measurements_otsu_positive_count = length(entropy_cell_measurements_otsu_positive(:));
%         parsed_metric.entropy_cell_measurements_otsu_positive_mean = mean(entropy_cell_measurements_otsu_positive(:));
%         parsed_metric.entropy_cell_measurements_otsu_positive_std = std(entropy_cell_measurements_otsu_positive(:));
%         close all;
        
        h=histogram(mean_cell_measurements_moments_positive,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
        parsed_metric.mean_cell_measurements_moments_positive_pdf= h.Values;
        parsed_metric.mean_cell_measurements_moments_positive_count=length(mean_cell_measurements_moments_positive(:));
        parsed_metric.mean_cell_measurements_moments_positive_mean=mean(mean_cell_measurements_moments_positive(:));
        parsed_metric.mean_cell_measurements_moments_positive_std=std(mean_cell_measurements_moments_positive(:));
        close all;
        
%         h=histogram(median_cell_measurements_moments_positive,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.median_cell_measurements_moments_positive_pdf= h.Values;
%         parsed_metric.median_cell_measurements_moments_positive_count =length(median_cell_measurements_moments_positive(:));
%         parsed_metric.median_cell_measurements_moments_positive_mean =mean(median_cell_measurements_moments_positive(:));
%         parsed_metric.median_cell_measurements_moments_positive_std =std(median_cell_measurements_moments_positive(:));
%         
%         
%         close all;
%         h=histogram(entropy_cell_measurements_moments_positive,'BinWidth',8/255,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%         parsed_metric.entropy_cell_measurements_moments_positive_pdf = h.Values;
%         parsed_metric.entropy_cell_measurements_moments_positive_count =length(entropy_cell_measurements_moments_positive(:));
%         parsed_metric.entropy_cell_measurements_moments_positive_mean =mean(entropy_cell_measurements_moments_positive(:));
%         parsed_metric.entropy_cell_measurements_moments_positive_std =std(entropy_cell_measurements_moments_positive(:));
%         close all;
        
        h=histogram(mean_cell_measurements_otsu_negative,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
        parsed_metric.mean_cell_measurements_otsu_negative_pdf= h.Values;
        parsed_metric.mean_cell_measurements_otsu_negative_count= length(mean_cell_measurements_otsu_negative(:));
        parsed_metric.mean_cell_measurements_otsu_negative_mean= mean(mean_cell_measurements_otsu_negative(:));
        parsed_metric.mean_cell_measurements_otsu_negative_std= std(mean_cell_measurements_otsu_negative(:));
        close all;
        
%         h=histogram(median_cell_measurements_otsu_negative,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.median_cell_measurements_otsu_negative_pdf= h.Values;
%         parsed_metric.median_cell_measurements_otsu_negative_count=length(median_cell_measurements_otsu_negative(:));
%         parsed_metric.median_cell_measurements_otsu_negative_mean=mean(median_cell_measurements_otsu_negative(:));
%         parsed_metric.median_cell_measurements_otsu_negative_std=std(median_cell_measurements_otsu_negative(:));
%         close all;
%         
%         h=histogram(entropy_cell_measurements_otsu_negative,'BinWidth',8/255,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%         parsed_metric.entropy_cell_measurements_otsu_negative_pdf = h.Values;
%         parsed_metric.entropy_cell_measurements_otsu_negative_count = length(entropy_cell_measurements_otsu_negative(:));
%         parsed_metric.entropy_cell_measurements_otsu_negative_mean = mean(entropy_cell_measurements_otsu_negative(:));
%         parsed_metric.entropy_cell_measurements_otsu_negative_std = std(entropy_cell_measurements_otsu_negative(:));
%         close all;
        
        h=histogram(mean_cell_measurements_moments_negative,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
        parsed_metric.mean_cell_measurements_moments_negative_pdf= h.Values;
        parsed_metric.mean_cell_measurements_moments_negative_count = length(mean_cell_measurements_moments_negative(:));
        parsed_metric.mean_cell_measurements_moments_negative_mean = mean(mean_cell_measurements_moments_negative(:));
        parsed_metric.mean_cell_measurements_moments_negative_std = std(mean_cell_measurements_moments_negative(:));
        close all;
        
%         h=histogram(median_cell_measurements_moments_negative,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.median_cell_measurements_moments_negative_pdf= h.Values;
%         parsed_metric.median_cell_measurements_moments_negative_count = length(median_cell_measurements_moments_negative(:));
%         parsed_metric.median_cell_measurements_moments_negative_mean = mean(median_cell_measurements_moments_negative(:));
%         parsed_metric.median_cell_measurements_moments_negative_std = std(median_cell_measurements_moments_negative(:));
%         
%         close all;
%         h=histogram(entropy_cell_measurements_moments_negative,'BinWidth',8/255,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%         parsed_metric.entropy_cell_measurements_moments_negative_pdf = h.Values;
%         parsed_metric.entropy_cell_measurements_moments_negative_count = length(entropy_cell_measurements_moments_negative(:));
%         parsed_metric.entropy_cell_measurements_moments_negative_mean = mean(entropy_cell_measurements_moments_negative(:));
%         parsed_metric.entropy_cell_measurements_moments_negative_std = std(entropy_cell_measurements_moments_negative(:));
%         
%         
%         close all;
%         % GMM based separation
%         tStart =tic;
%         
%         rng(1);
%         GMModel_mean  = fitgmdist(mean_cell_measurements,2,'RegularizationValue',0.1);
%         tEnd= toc(tStart);
%         fprintf('Time taken for mean GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));
% 
%         tStart =tic;
%         rng(1);
%         GMModel_median  = fitgmdist(median_cell_measurements,2,'RegularizationValue',0.1);
%         tEnd= toc(tStart);
%         fprintf('Time taken for median GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));
% 
%         tStart =tic;
%         rng(1);
%         GMModel_entropy  = fitgmdist(entropy_cell_measurements,2,'RegularizationValue',0.1);
%         tEnd= toc(tStart);
%         fprintf('Time taken for entropy GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));
% 
%         GMM_mean = sort_distributions(GMModel_mean);
%         GMM_median = sort_distributions(GMModel_median);
%         GMM_entropy = sort_distributions(GMModel_entropy);
% 
%         parsed_metric.GMM_entropy =GMM_entropy;
%         parsed_metric.GMM_mean =GMM_mean;
%         parsed_metric.GMM_median =GMM_median;
% 
% 
% 
%         y1_mean = normpdf(mean_cell_measurements,GMM_mean.mu(1),GMM_mean.Sigma(1));
%         y2_mean = normpdf(mean_cell_measurements,GMM_mean.mu(2),GMM_mean.Sigma(2));
%         t_mean_cell_GMM_positive_index = y2_mean>y1_mean;
%         mean_cell_measurements_GMM_positive = mean_cell_measurements(t_mean_cell_GMM_positive_index);
%         mean_cell_measurements_GMM_negative =mean_cell_measurements(~t_mean_cell_GMM_positive_index);
% 
% 
%         y1_median = normpdf(median_cell_measurements,GMM_median.mu(1),GMM_median.Sigma(1));
%         y2_median = normpdf(median_cell_measurements,GMM_median.mu(2),GMM_median.Sigma(2));
%         t_median_cell_GMM_positive_index = y2_median>y1_median;
%         median_cell_measurements_GMM_positive = median_cell_measurements(t_median_cell_GMM_positive_index);
%         median_cell_measurements_GMM_negative =mean_cell_measurements(~t_median_cell_GMM_positive_index);
% 
% 
% 
% 
%         y1_entropy = normpdf(entropy_cell_measurements,GMM_entropy.mu(1),GMM_entropy.Sigma(1));
%         y2_entropy = normpdf(entropy_cell_measurements,GMM_entropy.mu(2),GMM_entropy.Sigma(2));
%         t_entropy_cell_GMM_positive_index = y2_entropy>y1_entropy;
%         entropy_cell_measurements_GMM_positive = entropy_cell_measurements(t_entropy_cell_GMM_positive_index);
%         entropy_cell_measurements_GMM_negative =mean_cell_measurements(~t_entropy_cell_GMM_positive_index);
% 
% 
%         close all;
%         h=histogram(mean_cell_measurements_GMM_positive,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.mean_cell_measurements_GMM_positive_pdf= h.Values;
%         parsed_metric.mean_cell_measurements_GMM_positive_count= length(mean_cell_measurements_GMM_positive(:));
%         close all;
% 
% 
%         h=histogram(mean_cell_measurements_GMM_negative,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.mean_cell_measurements_GMM_negative_pdf= h.Values;
%         parsed_metric.mean_cell_measurements_GMM_negative_count= length(mean_cell_measurements_GMM_negative(:));
%         close all;
% 
% 
%         h=histogram(median_cell_measurements_GMM_positive,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.median_cell_measurements_GMM_positive_pdf= h.Values;
%         parsed_metric.median_cell_measurements_GMM_positive_count= length(median_cell_measurements_GMM_positive(:));
%         close all;
% 
% 
%         h=histogram(median_cell_measurements_GMM_negative,'BinWidth',1,'BinLimits',[0 256],'Normalization','pdf');
%         parsed_metric.median_cell_measurements_GMM_negative_pdf= h.Values;
%         parsed_metric.median_cell_measurements_GMM_negative_count= length(median_cell_measurements_GMM_negative(:));
%         close all;
% 
% 
%         h=histogram(entropy_cell_measurements_GMM_positive,'BinWidth',8/255,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%         parsed_metric.entropy_cell_measurements_GMM_positive_pdf= h.Values;
%         parsed_metric.entropy_cell_measurements_GMM_positive_count= length(entropy_cell_measurements_GMM_positive(:));
%         close all;
% 
% 
%         h=histogram(entropy_cell_measurements_GMM_negative,'BinWidth',8/255,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%         parsed_metric.entropy_cell_measurements_GMM_negative_pdf= h.Values;
%         parsed_metric.entropy_cell_measurements_GMM_negative_count= length(entropy_cell_measurements_GMM_negative(:));
%         close all;
%         
% 
%         random_stream_generator = RandStream('mlfg6331_64');
%         sample_count=1000;
%         if(length(mean_cell_measurements)>sample_count)
%             sampled_mean_cell_measurements =datasample(random_stream_generator,mean_cell_measurements ,sample_count,'Replace',false);
%             sampled_median_cell_measurements =datasample(random_stream_generator,median_cell_measurements ,sample_count,'Replace',false);
%             sampled_entropy_cell_measurements =datasample(random_stream_generator,entropy_cell_measurements ,sample_count,'Replace',false);
%         end
% 
% 
%         %PDF plots
% 
% 
%         close all;
% 
%         pdfs_mean=zeros(2,length(parsed_metric.mean_median_x));
%         for id = 1:2
%             pdfs_mean(id,:)= pdf('Normal',parsed_metric.mean_median_x,GMM_mean.mu(id),GMM_mean.Sigma(id));
%         end
%         [pdf_all_mean parsed_metric.mean_median_x ] = ksdensity(sampled_mean_cell_measurements,parsed_metric.mean_median_x);
% 
% %         fig_histogram_1=figure(1);
% % 
% % 
% %         subplot(3,1,1);
% % 
% %         plot(parsed_metric.mean_median_x,pdf_all_mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
% %         plot(parsed_metric.mean_median_x,pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
% %         plot(parsed_metric.mean_median_x,pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);
% %         ylabel('PDF');
% %         xlabel(strcat('Mean of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% %         title({'All pixels with 2 components';strcat(' AIC:',32,num2str(GMM_mean.AIC))},'FontSize',6);
% % 
% %         grid on;
% % 
% %         subplot(3,1,2);
% %         plot(parsed_metric.mean_median_x ,pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
% %         title(strcat('pdf 1 (-ve): \mu=',num2str(GMM_mean.mu(1),'%2.2f'),' , \sigma=',num2str(GMM_mean.Sigma(1),'%2.2f')));
% %         ylabel('PDF');
% %         xlabel(strcat('Mean of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% % 
% %         grid on;
% % 
% %         subplot(3,1,3);
% %         plot(parsed_metric.mean_median_x ,pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);
% %         title(strcat('pdf 2 (+ve): \mu=',num2str(GMM_mean.mu(2),'%2.2f'),' , \sigma=',num2str(GMM_mean.Sigma(2),'%2.2f')));
% %         ylabel('PDF');
% %         xlabel(strcat('Mean of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% % 
% %         grid on;
% 
% 
%         pdfs_median=zeros(2,length(parsed_metric.mean_median_x));
%         for id = 1:2
%             pdfs_median(id,:)= pdf('Normal',parsed_metric.mean_median_x,GMM_median.mu(id),GMM_median.Sigma(id));
%         end
%         [pdf_all_median parsed_metric.mean_median_x ] = ksdensity(sampled_median_cell_measurements,parsed_metric.mean_median_x);
% 
% %         fig_histogram_2=figure(2);
% % 
% % 
% %         subplot(3,1,1);
% % 
% %         plot(parsed_metric.mean_median_x,pdf_all_median,':k+','LineWidth',2,'MarkerSize',2); hold on;
% %         plot(parsed_metric.mean_median_x,pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
% %         plot(parsed_metric.mean_median_x,pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
% %         ylabel('PDF');
% %         xlabel(strcat('Median of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% %         title({'All pixels with 2 components';strcat(' AIC:',32,num2str(GMM_median.AIC))},'FontSize',6);
% % 
% %         grid on;
% % 
% %         subplot(3,1,2);
% %         plot(parsed_metric.mean_median_x ,pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
% %         title(strcat('pdf 1 (-ve): \mu=',num2str(GMM_median.mu(1),'%2.2f'),' , \sigma=',num2str(GMM_median.Sigma(1),'%2.2f')));
% %         ylabel('PDF');
% %         xlabel(strcat('Median of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% % 
% %         grid on;
% % 
% %         subplot(3,1,3);
% %         plot(parsed_metric.mean_median_x ,pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
% %         title(strcat('pdf 2 (+ve): \mu=',num2str(GMM_median.mu(2),'%2.2f'),' , \sigma=',num2str(GMM_median.Sigma(2),'%2.2f')));
% %         ylabel('PDF');
% %         xlabel(strcat('Median of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% % 
% %         grid on;
% % 
% 
% 
%         pdfs_entropy=zeros(2,length(parsed_metric.entropy_x));
%         for id = 1:2
%             pdfs_entropy(id,:)= pdf('Normal',parsed_metric.entropy_x,GMM_entropy.mu(id),GMM_entropy.Sigma(id));
%         end
%         [pdf_all_entropy parsed_metric.entropy_x ] = ksdensity(sampled_entropy_cell_measurements,parsed_metric.entropy_x);
% 
% %         fig_histogram_3=figure(3);
% % 
% % 
% %         subplot(3,1,1);
% % 
% %         plot(parsed_metric.entropy_x,pdf_all_entropy,':k+','LineWidth',2,'MarkerSize',2); hold on;
% %         plot(parsed_metric.entropy_x,pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
% %         plot(parsed_metric.entropy_x,pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
% %         ylabel('PDF');
% %         xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% %         title({'All pixels with 2 components';strcat(' AIC:',32,num2str(GMM_entropy.AIC))},'FontSize',6);
% % 
% %         grid on;
% % 
% %         subplot(3,1,2);
% %         plot(parsed_metric.entropy_x ,pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
% %         title(strcat('pdf 1 (-ve): \mu=',num2str(GMM_entropy.mu(1),'%2.2f'),' , \sigma=',num2str(GMM_entropy.Sigma(1),'%2.2f')));
% %         ylabel('PDF');
% %         xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% % 
% %         grid on;
% % 
% %         subplot(3,1,3);
% %         plot(parsed_metric.entropy_x ,pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
% %         title(strcat('pdf 2 (+ve): \mu=',num2str(GMM_entropy.mu(2),'%2.2f'),' , \sigma=',num2str(GMM_entropy.Sigma(2),'%2.2f')));
% %         ylabel('PDF');
% %         xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
% % 
% %         grid on;
% %         
%         
%         
%         parsed_metric.pdf_all_mean = pdf_all_mean;
%         parsed_metric.pdfs_mean = pdfs_mean;
% 
%         parsed_metric.pdf_all_median = pdf_all_median;
%         parsed_metric.pdfs_median = pdfs_median;
% 
% 
%         parsed_metric.pdf_all_entropy = pdf_all_entropy;
%         parsed_metric.pdfs_entropy =  pdfs_entropy;
%         
%         parsed_metric.percent =  percent;
% 
        close all;


end
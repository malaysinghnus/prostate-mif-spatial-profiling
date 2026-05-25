%Function to compute top percentage of pixels metrics.
%Data is Pixel Level
%INPUT
% cell_measurements: positive cell measurements
% cell_measurements_negative: negative cell measurements
% percent: percentage of pixels to use
%OUTPUT
% parsed_metric: all metrics are saved here in this struct

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function parsed_metric = plot_top_pixel_in_cell_GMM_non_zero(cell_measurements,percent)

    parsed_metric.count = length(cell_measurements);
    parsed_metric.non_zero = true;
    parsed_metric.percent =  percent;
    
    parsed_metric.mean_median_x =  0:1:255;
    parsed_metric.entropy_x =  0:8/255:8;
    parsed_metric.detection_done=true;
    parsed_metric.bin_width_entropy = 8/255;
    parsed_metric.bin_width_mean_median = 1;
    
    
    xstart_entropy = 0;
    xend_entropy= 8;
    bin_width_entropy = 8/255;
    
    xstart_mean_median = 0;
    xend_mean_median = 255;
    bin_width_mean_median = 1;
    
    
    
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


    %Histogram
    h=histogram(mean_cell_measurements,'BinWidth',bin_width_mean_median,'BinLimits',[0 256]);
    parsed_metric.mean_cell_hist= h.Values;
    close all;
%     h=histogram(median_cell_measurements,'BinWidth',bin_width_mean_median,'BinLimits',[0 256]);
%     parsed_metric.median_cell_hist= h.Values;
%     close all;
%     h=histogram(entropy_cell_measurements,'BinWidth',bin_width_entropy,'BinLimits',[0 (8+8/255)]);
%     parsed_metric.entropy_cell_hist = h.Values;
%     close all;




    parsed_metric.mean_cell_moments_thres = compute_moments_threshold_from_histogram(parsed_metric.mean_cell_hist);

% 
%     parsed_metric.median_cell_moments_thres = compute_moments_threshold_from_histogram(parsed_metric.median_cell_hist);
% 
% 
%     parsed_metric.entropy_cell_moments_thres = (8/255)*compute_moments_threshold_from_histogram(parsed_metric.entropy_cell_hist); %[0 1] to [0 8]

    random_stream_generator = RandStream('mlfg6331_64');
    sample_count=1000;
    if(length(mean_cell_measurements)>sample_count)
        sampled_mean_cell_measurements =datasample(random_stream_generator,mean_cell_measurements ,sample_count,'Replace',false);
%         sampled_median_cell_measurements =datasample(random_stream_generator,median_cell_measurements ,sample_count,'Replace',false);
%         sampled_entropy_cell_measurements =datasample(random_stream_generator,entropy_cell_measurements ,sample_count,'Replace',false);
    end


    t_mean_cell_moments_positive_index  = mean_cell_measurements >parsed_metric.mean_cell_moments_thres;

% 
%     t_median_cell_moments_positive_index  = median_cell_measurements >parsed_metric.median_cell_moments_thres;
% 
% 
%     t_entropy_cell_moments_positive_index  = entropy_cell_measurements >parsed_metric.entropy_cell_moments_thres;


    %         mean_cell_measurements_moments_positive = mean_cell_measurements(t_mean_cell_moments_positive_index);
    %         mean_cell_measurements_moments_negative =mean_cell_measurements(~t_mean_cell_moments_positive_index);
    %
    %         median_cell_measurements_moments_positive = median_cell_measurements(t_median_cell_moments_positive_index);
    %         median_cell_measurements_moments_negative =median_cell_measurements(~t_median_cell_moments_positive_index);
    %
    %         entropy_cell_measurements_moments_positive = entropy_cell_measurements(t_entropy_cell_moments_positive_index);
    %         entropy_cell_measurements_moments_negative =entropy_cell_measurements(~t_entropy_cell_moments_positive_index);
    %
    %
    %
    %         proportion_1 =length(mean_cell_measurements_moments_positive(:))/length(cell_measurements);
    %         mean_1 =mean(mean_cell_measurements_moments_positive(:));
    %         std_1 =std(mean_cell_measurements_moments_positive(:));
    %
    %         proportion_2 =length(mean_cell_measurements_moments_negative(:))/length(cell_measurements);
    %         mean_2 =mean(mean_cell_measurements_moments_negative(:));
    %         std_2 =std(mean_cell_measurements_moments_negative(:));

    %
    %     Mu = [mean_1 mean_1; mean_2 mean_2;];
    %     Sigma(:,:,1) = [1 1; 1 2];
    %     Sigma(:,:,2) = 2*[1 1; 1 2];
    %     PComponents = [proportion_1,proportion_2];
    %     S_mean = struct('mu',Mu,'Sigma',Sigma,'ComponentProportion',PComponents);

    S_mean = ones(size(mean_cell_measurements,1),1);
    S_mean(t_mean_cell_moments_positive_index) =2;
% 
% 
%     S_median = ones(size(median_cell_measurements,1),1);
%     S_median(t_median_cell_moments_positive_index) =2;
% 
% 
% 
%     S_entropy = ones(size(entropy_cell_measurements,1),1);
%     S_entropy(t_entropy_cell_moments_positive_index) =2;


    %Positive = 1;
    %Negative  = 2;
    close all;
    % GMM based separation




    %     tStart =tic;
    %     rng(1);
    %     GMModel_mean  = fitgmdist(mean_cell_measurements,2,'RegularizationValue',0.1,'Start',S_mean);
    %     tEnd= toc(tStart);
    %     fprintf('Time taken for mean GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));


    %
    %     tStart =tic;
    %     rng(1);
    %     GMModel_median  = fitgmdist(median_cell_measurements,2,'RegularizationValue',0.1,'Start',S_median);
    %     tEnd= toc(tStart);
    %     fprintf('Time taken for median GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));
    %
    %     tStart =tic;
    %     rng(1);
    %     GMModel_entropy  = fitgmdist(entropy_cell_measurements,2,'RegularizationValue',0.1,'Start',S_entropy);
    %     tEnd= toc(tStart);
    %     fprintf('Time taken for entropy GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));

    %     GMM_mean = sort_distributions(GMModel_mean);
    %     GMM_median = sort_distributions(GMModel_median);
    %     GMM_entropy = sort_distributions(GMModel_entropy);





    tStart =tic;
    r = [0.001];
    %r = [0.001,0.005, 0.01,0.05,0.1,0.15,0.2];
    Num_Iterations=500;
    AIC = zeros(1,length(r));
    GMModels_mean = cell(1,length(r));


    for k = 1:length(r)
        options_mean = statset('MaxIter',Num_Iterations);
        rng(1);
        GMModels_mean{k} = fitgmdist(mean_cell_measurements,2,'Options',options_mean,'RegularizationValue',r(k),'Start',S_mean);
        AIC(k)= GMModels_mean{k}.AIC;
    end

    [minAIC,k] = min(AIC);

    GMModel_mean =GMModels_mean{k};

    %post processing of GMM
    GMM_mean = sort_distributions(GMModel_mean);
    %crossing and intersection
   
    s1 = GMM_mean.Sigma(2);
    s2 = GMM_mean.Sigma(1);
    mu1 = GMM_mean.mu(2);
    mu2 = GMM_mean.mu(1);

    y_negative_mean = normpdf(parsed_metric.mean_median_x,mu2,s2);
    y_positive_mean = normpdf(parsed_metric.mean_median_x,mu1,s1);
    t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

    GMM_mean.crossing =parsed_metric.mean_median_x(end);
    GMM_mean.crossing_flag =0;
    x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
    if(~isempty(x_index_pos))
        GMM_mean.crossing=parsed_metric.mean_median_x(x_index_pos);
        GMM_mean.crossing_flag=1;
    end

    GMM_mean.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);

    r_val = GMM_mean.RegularizationValue;

    tEnd= toc(tStart);
    fprintf('Time taken for mean GMM with minAIC %1.2f and regularization %1.4f is %s (hh:mm:ss).\n', minAIC,r_val,convert_tic_to_time(tEnd));

% 
%     tStart =tic;
% 
%     AIC = zeros(1,length(r));
%     GMModels_median = cell(1,length(r));
%     for k = 1:length(r)
%         options_median = statset('MaxIter',Num_Iterations);
%         rng(1);
%         GMModels_median{k} = fitgmdist(median_cell_measurements,2,'Options',options_median,'RegularizationValue',r(k),'Start',S_median);
%         AIC(k)= GMModels_median{k}.AIC;
%     end
% 
%     [minAIC,k] = min(AIC);
%     GMModel_median =GMModels_median{k};
% 
%     %post processing of GMM
%     GMM_median = sort_distributions(GMModel_median);
%     %crossing and intersection
%     xstart_mean_median = 0;
%     xend_mean_median = 255;
%     bin_width_mean_median = 1;
% 
%     s1 = GMM_median.Sigma(2);
%     s2 = GMM_median.Sigma(1);
%     mu1 = GMM_median.mu(2);
%     mu2 = GMM_median.mu(1);
% 
%     y_negative_median = normpdf(parsed_metric.mean_median_x,mu2,s2);
%     y_positive_median = normpdf(parsed_metric.mean_median_x,mu1,s1);
%     t_median_cell_GMM_positive_index = y_positive_median>y_negative_median;
% 
%     GMM_median.crossing =parsed_metric.mean_median_x(end);
%     GMM_median.crossing_flag =0;
%     x_index_pos = find(t_median_cell_GMM_positive_index==1,1);
%     if(~isempty(x_index_pos))
%         GMM_median.crossing=parsed_metric.mean_median_x(x_index_pos);
%         GMM_median.crossing_flag=1;
%     end
% 
%     GMM_median.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
%     r_val = GMM_median.RegularizationValue;
% 
%     tEnd= toc(tStart);
%     fprintf('Time taken for median GMM with minAIC %1.2f and regularization %1.4f is %s (hh:mm:ss).\n', minAIC,r_val,convert_tic_to_time(tEnd));
% 
% 
%     tStart =tic;
% 
% 
%     AIC = zeros(1,length(r));
%     GMModels_entropy = cell(1,length(r));
%     for k = 1:length(r)
%         options_entropy = statset('MaxIter',Num_Iterations);
%         rng(1);
%         GMModels_entropy{k} = fitgmdist(entropy_cell_measurements,2,'Options',options_entropy,'RegularizationValue',r(k),'Start',S_entropy);
%         AIC(k)= GMModels_entropy{k}.AIC;
%     end
% 
%     [minAIC,k] = min(AIC);
%     GMModel_entropy =GMModels_entropy{k};
% 
%     %post processing of GMM
%     GMM_entropy = sort_distributions(GMModel_entropy);
%     %crossing and intersection
%  
%     s1 = GMM_entropy.Sigma(2);
%     s2 = GMM_entropy.Sigma(1);
%     mu1 = GMM_entropy.mu(2);
%     mu2 = GMM_entropy.mu(1);
% 
%     y_negative_entropy = normpdf(parsed_metric.entropy_x,mu2,s2);
%     y_positive_entropy = normpdf(parsed_metric.entropy_x,mu1,s1);
%     t_entropy_cell_GMM_positive_index = y_positive_entropy>y_negative_entropy;
% 
%     GMM_entropy.crossing =parsed_metric.entropy_x(end);
%     GMM_entropy.crossing_flag =0;
%     x_index_pos = find(t_entropy_cell_GMM_positive_index==1,1);
%     if(~isempty(x_index_pos))
%         GMM_entropy.crossing=parsed_metric.entropy_x(x_index_pos);
%         GMM_entropy.crossing_flag=1;
%     end
%     GMM_entropy.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);
% 
%     r_val = GMM_entropy.RegularizationValue;
% 
%     tEnd= toc(tStart);
%     fprintf('Time taken for entropy GMM with minAIC %1.2f and regularization %1.4f is %s (hh:mm:ss).\n', minAIC,r_val,convert_tic_to_time(tEnd));
% 





    y1_mean = normpdf(mean_cell_measurements,GMM_mean.mu(1),GMM_mean.Sigma(1));
    y2_mean = normpdf(mean_cell_measurements,GMM_mean.mu(2),GMM_mean.Sigma(2));
    t_mean_cell_GMM_positive_index = y2_mean>y1_mean;
    mean_cell_measurements_GMM_positive = mean_cell_measurements(t_mean_cell_GMM_positive_index);
    mean_cell_measurements_GMM_negative =mean_cell_measurements(~t_mean_cell_GMM_positive_index);

% 
% 
%     y1_median = normpdf(median_cell_measurements,GMM_median.mu(1),GMM_median.Sigma(1));
%     y2_median = normpdf(median_cell_measurements,GMM_median.mu(2),GMM_median.Sigma(2));
%     t_median_cell_GMM_positive_index = y2_median>y1_median;
%     median_cell_measurements_GMM_positive = median_cell_measurements(t_median_cell_GMM_positive_index);
%     median_cell_measurements_GMM_negative =median_cell_measurements(~t_median_cell_GMM_positive_index);
% 
% 
% 
% 
%     y1_entropy = normpdf(entropy_cell_measurements,GMM_entropy.mu(1),GMM_entropy.Sigma(1));
%     y2_entropy = normpdf(entropy_cell_measurements,GMM_entropy.mu(2),GMM_entropy.Sigma(2));
%     t_entropy_cell_GMM_positive_index = y2_entropy>y1_entropy;
%     entropy_cell_measurements_GMM_positive = entropy_cell_measurements(t_entropy_cell_GMM_positive_index);
%     entropy_cell_measurements_GMM_negative =entropy_cell_measurements(~t_entropy_cell_GMM_positive_index);
% 
% 


    parsed_metric.GMM_mean =GMM_mean;
%     parsed_metric.GMM_median =GMM_median;
%     parsed_metric.GMM_entropy =GMM_entropy;

    close all;
    h=histogram(mean_cell_measurements_GMM_positive,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric.mean_cell_measurements_GMM_positive_pdf= h.Values;
    parsed_metric.mean_cell_measurements_GMM_positive_count= length(mean_cell_measurements_GMM_positive(:));
    close all;


    h=histogram(mean_cell_measurements_GMM_negative,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric.mean_cell_measurements_GMM_negative_pdf= h.Values;
    parsed_metric.mean_cell_measurements_GMM_negative_count= length(mean_cell_measurements_GMM_negative(:));
    close all;
% 
% 
%     h=histogram(median_cell_measurements_GMM_positive,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
%     parsed_metric.median_cell_measurements_GMM_positive_pdf= h.Values;
%     parsed_metric.median_cell_measurements_GMM_positive_count= length(median_cell_measurements_GMM_positive(:));
%     close all;
% 
% 
%     h=histogram(median_cell_measurements_GMM_negative,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
%     parsed_metric.median_cell_measurements_GMM_negative_pdf= h.Values;
%     parsed_metric.median_cell_measurements_GMM_negative_count= length(median_cell_measurements_GMM_negative(:));
%     close all;
% 
% 
%     h=histogram(entropy_cell_measurements_GMM_positive,'BinWidth',bin_width_entropy,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%     parsed_metric.entropy_cell_measurements_GMM_positive_pdf= h.Values;
%     parsed_metric.entropy_cell_measurements_GMM_positive_count= length(entropy_cell_measurements_GMM_positive(:));
%     close all;
% 
% 
%     h=histogram(entropy_cell_measurements_GMM_negative,'BinWidth',bin_width_entropy,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%     parsed_metric.entropy_cell_measurements_GMM_negative_pdf= h.Values;
%     parsed_metric.entropy_cell_measurements_GMM_negative_count= length(entropy_cell_measurements_GMM_negative(:));
%     close all;
% 



    %PDF plots


    close all;

    pdfs_mean=zeros(2,length(parsed_metric.mean_median_x));
    for id = 1:2
        pdfs_mean(id,:)= pdf('Normal',parsed_metric.mean_median_x,GMM_mean.mu(id),GMM_mean.Sigma(id));
    end
    [pdf_all_mean parsed_metric.mean_median_x ] = ksdensity(sampled_mean_cell_measurements,parsed_metric.mean_median_x);

    %         fig_histogram_1=figure(1);
    %
    %
    %         subplot(3,1,1);
    %
    %         plot(parsed_metric.mean_median_x,pdf_all_mean,':k+','LineWidth',2,'MarkerSize',2); hold on;
    %         plot(parsed_metric.mean_median_x,pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
    %         plot(parsed_metric.mean_median_x,pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);
    %         ylabel('PDF');
    %         xlabel(strcat('Mean of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %         title({'All pixels with 2 components';strcat(' AIC:',32,num2str(GMM_mean.AIC))},'FontSize',6);
    %
    %         grid on;
    %
    %         subplot(3,1,2);
    %         plot(parsed_metric.mean_median_x ,pdfs_mean(1,:),':gv','LineWidth',2,'MarkerSize',2);
    %         title(strcat('pdf 1 (-ve): \mu=',num2str(GMM_mean.mu(1),'%2.2f'),' , \sigma=',num2str(GMM_mean.Sigma(1),'%2.2f')));
    %         ylabel('PDF');
    %         xlabel(strcat('Mean of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %
    %         grid on;
    %
    %         subplot(3,1,3);
    %         plot(parsed_metric.mean_median_x ,pdfs_mean(2,:),'-rd','LineWidth',2,'MarkerSize',2);    %         title(strcat('pdf 2 (+ve): \mu=',num2str(GMM_mean.mu(2),'%2.2f'),' , \sigma=',num2str(GMM_mean.Sigma(2),'%2.2f')));
    %         ylabel('PDF');
    %         xlabel(strcat('Mean of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %
    %         grid on;

% 
%     pdfs_median=zeros(2,length(parsed_metric.mean_median_x));
%     for id = 1:2
%         pdfs_median(id,:)= pdf('Normal',parsed_metric.mean_median_x,GMM_median.mu(id),GMM_median.Sigma(id));
%     end
%     [pdf_all_median parsed_metric.mean_median_x ] = ksdensity(sampled_median_cell_measurements,parsed_metric.mean_median_x);

    %         fig_histogram_2=figure(2);
    %
    %
    %         subplot(3,1,1);
    %
    %         plot(parsed_metric.mean_median_x,pdf_all_median,':k+','LineWidth',2,'MarkerSize',2); hold on;
    %         plot(parsed_metric.mean_median_x,pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
    %         plot(parsed_metric.mean_median_x,pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
    %         ylabel('PDF');
    %         xlabel(strcat('Median of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %         title({'All pixels with 2 components';strcat(' AIC:',32,num2str(GMM_median.AIC))},'FontSize',6);
    %
    %         grid on;
    %
    %         subplot(3,1,2);
    %         plot(parsed_metric.mean_median_x ,pdfs_median(1,:),':gv','LineWidth',2,'MarkerSize',2);
    %         title(strcat('pdf 1 (-ve): \mu=',num2str(GMM_median.mu(1),'%2.2f'),' , \sigma=',num2str(GMM_median.Sigma(1),'%2.2f')));
    %         ylabel('PDF');
    %         xlabel(strcat('Median of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %
    %         grid on;
    %
    %         subplot(3,1,3);
    %         plot(parsed_metric.mean_median_x ,pdfs_median(2,:),'-rd','LineWidth',2,'MarkerSize',2);
    %         title(strcat('pdf 2 (+ve): \mu=',num2str(GMM_median.mu(2),'%2.2f'),' , \sigma=',num2str(GMM_median.Sigma(2),'%2.2f')));
    %         ylabel('PDF');
    %         xlabel(strcat('Median of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %
    %         grid on;
    %
% 
% 
%     pdfs_entropy=zeros(2,length(parsed_metric.entropy_x));
%     for id = 1:2
%         pdfs_entropy(id,:)= pdf('Normal',parsed_metric.entropy_x,GMM_entropy.mu(id),GMM_entropy.Sigma(id));
%     end
%     [pdf_all_entropy parsed_metric.entropy_x ] = ksdensity(sampled_entropy_cell_measurements,parsed_metric.entropy_x);

    %         fig_histogram_3=figure(3);
    %
    %
    %         subplot(3,1,1);
    %
    %         plot(parsed_metric.entropy_x,pdf_all_entropy,':k+','LineWidth',2,'MarkerSize',2); hold on;
    %         plot(parsed_metric.entropy_x,pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
    %         plot(parsed_metric.entropy_x,pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
    %         ylabel('PDF');
    %         xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %         title({'All pixels with 2 components';strcat(' AIC:',32,num2str(GMM_entropy.AIC))},'FontSize',6);
    %
    %         grid on;
    %
    %         subplot(3,1,2);
    %         plot(parsed_metric.entropy_x ,pdfs_entropy(1,:),':gv','LineWidth',2,'MarkerSize',2);
    %         title(strcat('pdf 1 (-ve): \mu=',num2str(GMM_entropy.mu(1),'%2.2f'),' , \sigma=',num2str(GMM_entropy.Sigma(1),'%2.2f')));
    %         ylabel('PDF');
    %         xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %
    %         grid on;
    %
    %         subplot(3,1,3);
    %         plot(parsed_metric.entropy_x ,pdfs_entropy(2,:),'-rd','LineWidth',2,'MarkerSize',2);
    %         title(strcat('pdf 2 (+ve): \mu=',num2str(GMM_entropy.mu(2),'%2.2f'),' , \sigma=',num2str(GMM_entropy.Sigma(2),'%2.2f')));
    %         ylabel('PDF');
    %         xlabel(strcat('Entropy of Top',32,num2str(percent*100,'%1.2f'),32,'Pixel Intensity'));
    %
    %         grid on;
    %


    parsed_metric.pdf_all_mean = pdf_all_mean;
    parsed_metric.pdfs_mean = pdfs_mean;
% 
%     parsed_metric.pdf_all_median = pdf_all_median;
%     parsed_metric.pdfs_median = pdfs_median;
% 
% 
%     parsed_metric.pdf_all_entropy = pdf_all_entropy;
%     parsed_metric.pdfs_entropy =  pdfs_entropy;



    close all;

    %Default values for GMM separation




    close all;

    %     r_default = 0.1;
    %     % GMM based separation using default parameters and regularization at 0.1
    %
    %     tStart =tic;
    %     rng(1);
    %     default_GMModel_mean  = fitgmdist(mean_cell_measurements,2,'RegularizationValue',r_default,'Start','plus');
    %     tEnd= toc(tStart);
    %     fprintf('Time taken for mean GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));
    %
    %     tStart =tic;
    %     rng(1);
    %     default_GMModel_median  = fitgmdist(median_cell_measurements,2,'RegularizationValue',r_default,'Start','plus');
    %     tEnd= toc(tStart);
    %     fprintf('Time taken for median GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));
    %
    %     tStart =tic;
    %     rng(1);
    %     default_GMModel_entropy  = fitgmdist(entropy_cell_measurements,2,'RegularizationValue',r_default,'Start','plus');
    %     tEnd= toc(tStart);
    %     fprintf('Time taken for entropy GMM %s (hh:mm:ss).\n', convert_tic_to_time(tEnd));
    %
    %     default_GMM_mean = sort_distributions(default_GMModel_mean);
    %     default_GMM_median = sort_distributions(default_GMModel_median);
    %     default_GMM_entropy = sort_distributions(default_GMModel_entropy);





    tStart =tic;


    default_AIC = zeros(1,length(r));
    default_GMModels_mean = cell(1,length(r));


    for k = 1:length(r)
        options_mean = statset('MaxIter',Num_Iterations);
        rng(1);
        default_GMModels_mean{k} = fitgmdist(mean_cell_measurements,2,'Options',options_mean,'RegularizationValue',r(k),'Start','plus','Replicates',10);
        default_AIC(k)= default_GMModels_mean{k}.AIC;
    end

    [minAIC,k] = min(default_AIC);
    default_GMModel_mean =default_GMModels_mean{k};

    %post processing of GMM
    default_GMM_mean = sort_distributions(default_GMModel_mean);
    %crossing and intersection
    xstart_mean_median = 0;
    xend_mean_median = 255;
    bin_width_mean_median = 1;

    s1 = default_GMM_mean.Sigma(2);
    s2 = default_GMM_mean.Sigma(1);
    mu1 = default_GMM_mean.mu(2);
    mu2 = default_GMM_mean.mu(1);

    y_negative_mean = normpdf(parsed_metric.mean_median_x,mu2,s2);
    y_positive_mean = normpdf(parsed_metric.mean_median_x,mu1,s1);
    t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

    default_GMM_mean.crossing =parsed_metric.mean_median_x(end);
    default_GMM_mean.crossing_flag =0;
    x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
    if(~isempty(x_index_pos))
        default_GMM_mean.crossing=parsed_metric.mean_median_x(x_index_pos);
        default_GMM_mean.crossing_flag=1;
    end

    default_GMM_mean.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);


    r_val = default_GMM_mean.RegularizationValue;

    tEnd= toc(tStart);
    fprintf('Time taken for default mean GMM  (10 replicates) with minAIC %1.2f and regularization %1.4f is %s (hh:mm:ss).\n', minAIC,r_val,convert_tic_to_time(tEnd));


% 
%     tStart =tic;
% 
%     default_AIC = zeros(1,length(r));
%     default_GMModels_median = cell(1,length(r));
%     for k = 1:length(r)
%         options_median = statset('MaxIter',Num_Iterations);
%         rng(1);
%         default_GMModels_median{k} = fitgmdist(median_cell_measurements,2,'Options',options_median,'RegularizationValue',r(k),'Start','plus','Replicates',10);
%         default_AIC(k)= default_GMModels_median{k}.AIC;
%     end
% 
%     [minAIC,k] = min(default_AIC);
%     default_GMModel_median =GMModels_median{k};
% 
%     %post processing of GMM
%     default_GMM_median = sort_distributions(default_GMModel_median);
%     %crossing and intersection
% 
%     s1 = default_GMM_median.Sigma(2);
%     s2 = default_GMM_median.Sigma(1);
%     mu1 = default_GMM_median.mu(2);
%     mu2 = default_GMM_median.mu(1);
% 
%     y_negative_median = normpdf(parsed_metric.mean_median_x,mu2,s2);
%     y_positive_median = normpdf(parsed_metric.mean_median_x,mu1,s1);
%     t_median_cell_GMM_positive_index = y_positive_median>y_negative_median;
% 
%     default_GMM_median.crossing =parsed_metric.mean_median_x(end);
%     default_GMM_median.crossing_flag =0;
%     x_index_pos = find(t_median_cell_GMM_positive_index==1,1);
%     if(~isempty(x_index_pos))
%         default_GMM_median.crossing=parsed_metric.mean_median_x(x_index_pos);
%         default_GMM_median.crossing_flag=1;
%     end
% 
%     default_GMM_median.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
% 
% 
% 
%     r_val = default_GMM_median.RegularizationValue;
% 
%     tEnd= toc(tStart);
%     fprintf('Time taken for default median GMM  (10 replicates) with minAIC %1.2f and regularization %1.4f is %s (hh:mm:ss).\n', minAIC,r_val,convert_tic_to_time(tEnd));
% 
% 
% 
%     tStart =tic;
% 
% 
%     default_AIC = zeros(1,length(r));
%     default_GMModels_entropy = cell(1,length(r));
%     for k = 1:length(r)
%         options_entropy = statset('MaxIter',Num_Iterations);
%         rng(1);
%         default_GMModels_entropy{k} = fitgmdist(entropy_cell_measurements,2,'Options',options_entropy,'RegularizationValue',r(k),'Start','plus','Replicates',10);
%         default_AIC(k)= GMModels_entropy{k}.AIC;
%     end
% 
%     [minAIC,k] = min(default_AIC);
%     default_GMModel_entropy =default_GMModels_entropy{k};
% 
%     %post processing of GMM
%     default_GMM_entropy = sort_distributions(default_GMModel_entropy);
%     %crossing and intersection
% 
%     s1 = default_GMM_entropy.Sigma(2);
%     s2 = default_GMM_entropy.Sigma(1);
%     mu1 = default_GMM_entropy.mu(2);
%     mu2 = default_GMM_entropy.mu(1);
% 
%     y_negative_entropy = normpdf(parsed_metric.entropy_x,mu2,s2);
%     y_positive_entropy = normpdf(parsed_metric.entropy_x,mu1,s1);
%     t_entropy_cell_GMM_positive_index = y_positive_entropy>y_negative_entropy;
% 
%     default_GMM_entropy.crossing =parsed_metric.entropy_x(end);
%     default_GMM_entropy.crossing_flag =0;
%     x_index_pos = find(t_entropy_cell_GMM_positive_index==1,1);
%     if(~isempty(x_index_pos))
%         default_GMM_entropy.crossing=parsed_metric.entropy_x(x_index_pos);
%         default_GMM_entropy.crossing_flag=1;
%     end
%     default_GMM_entropy.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_entropy,xend_entropy,bin_width_entropy);
%     
%     r_val = default_GMM_entropy.RegularizationValue;
%     
% 
%     tEnd= toc(tStart);
%     fprintf('Time taken for default entropy GMM  (10 replicates) with minAIC %1.2f and regularization %1.4f is %s (hh:mm:ss).\n', minAIC,r_val,convert_tic_to_time(tEnd));


    default_y1_mean = normpdf(mean_cell_measurements,default_GMM_mean.mu(1),default_GMM_mean.Sigma(1));
    default_y2_mean = normpdf(mean_cell_measurements,default_GMM_mean.mu(2),default_GMM_mean.Sigma(2));
    t_mean_cell_GMM_positive_index = default_y2_mean>default_y1_mean;
    default_mean_cell_measurements_GMM_positive = mean_cell_measurements(t_mean_cell_GMM_positive_index);
    default_mean_cell_measurements_GMM_negative =mean_cell_measurements(~t_mean_cell_GMM_positive_index);


% 
% 
%     default_y1_median = normpdf(median_cell_measurements,default_GMM_median.mu(1),default_GMM_median.Sigma(1));
%     default_y2_median = normpdf(median_cell_measurements,default_GMM_median.mu(2),default_GMM_median.Sigma(2));
%     t_median_cell_GMM_positive_index = default_y2_median>default_y1_median;
%     default_median_cell_measurements_GMM_positive = median_cell_measurements(t_median_cell_GMM_positive_index);
%     default_median_cell_measurements_GMM_negative =median_cell_measurements(~t_median_cell_GMM_positive_index);
% 
% 
% 
% 
%     default_y1_entropy = normpdf(entropy_cell_measurements,default_GMM_entropy.mu(1),default_GMM_entropy.Sigma(1));
%     default_y2_entropy = normpdf(entropy_cell_measurements,default_GMM_entropy.mu(2),default_GMM_entropy.Sigma(2));
%     t_entropy_cell_GMM_positive_index = default_y2_entropy>default_y1_entropy;
%     default_entropy_cell_measurements_GMM_positive = entropy_cell_measurements(t_entropy_cell_GMM_positive_index);
%     default_entropy_cell_measurements_GMM_negative =entropy_cell_measurements(~t_entropy_cell_GMM_positive_index);
% 
% 
% 

    
     parsed_metric.default_GMM_mean =default_GMM_mean;
%      parsed_metric.default_GMM_median =default_GMM_median;
%      parsed_metric.default_GMM_entropy =default_GMM_entropy;



    close all;
    h=histogram(default_mean_cell_measurements_GMM_positive,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric.default_mean_cell_measurements_GMM_positive_pdf= h.Values;
    parsed_metric.default_mean_cell_measurements_GMM_positive_count= length(default_mean_cell_measurements_GMM_positive(:));
    close all;


    h=histogram(default_mean_cell_measurements_GMM_negative,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric.default_mean_cell_measurements_GMM_negative_pdf= h.Values;
    parsed_metric.default_mean_cell_measurements_GMM_negative_count= length(default_mean_cell_measurements_GMM_negative(:));
    close all;
% 
% 
%     h=histogram(default_median_cell_measurements_GMM_positive,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
%     parsed_metric.default_median_cell_measurements_GMM_positive_pdf= h.Values;
%     parsed_metric.default_median_cell_measurements_GMM_positive_count= length(default_median_cell_measurements_GMM_positive(:));
%     close all;
% 
% 
%     h=histogram(default_median_cell_measurements_GMM_negative,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
%     parsed_metric.default_median_cell_measurements_GMM_negative_pdf= h.Values;
%     parsed_metric.default_median_cell_measurements_GMM_negative_count= length(default_median_cell_measurements_GMM_negative(:));
%     close all;
% 
% 
%     h=histogram(default_entropy_cell_measurements_GMM_positive,'BinWidth',bin_width_entropy,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%     parsed_metric.default_entropy_cell_measurements_GMM_positive_pdf= h.Values;
%     parsed_metric.default_entropy_cell_measurements_GMM_positive_count= length(default_entropy_cell_measurements_GMM_positive(:));
%     close all;
% 
% 
%     h=histogram(default_entropy_cell_measurements_GMM_negative,'BinWidth',bin_width_entropy,'BinLimits',[0 (8+8/255)],'Normalization','pdf');
%     parsed_metric.default_entropy_cell_measurements_GMM_negative_pdf= h.Values;
%     parsed_metric.default_entropy_cell_measurements_GMM_negative_count= length(default_entropy_cell_measurements_GMM_negative(:));
%     close all;
% 

    %PDF plots

    close all;
    default_pdfs_mean=zeros(2,length(parsed_metric.mean_median_x));
    for id = 1:2
        default_pdfs_mean(id,:)= pdf('Normal',parsed_metric.mean_median_x,default_GMM_mean.mu(id),default_GMM_mean.Sigma(id));
    end

%     default_pdfs_median=zeros(2,length(parsed_metric.mean_median_x));
%     for id = 1:2
%         default_pdfs_median(id,:)= pdf('Normal',parsed_metric.mean_median_x,default_GMM_median.mu(id),default_GMM_median.Sigma(id));
%     end
% 
%     default_pdfs_entropy=zeros(2,length(parsed_metric.entropy_x));
%     for id = 1:2
%         default_pdfs_entropy(id,:)= pdf('Normal',parsed_metric.entropy_x,default_GMM_entropy.mu(id),default_GMM_entropy.Sigma(id));
%     end


    parsed_metric.default_pdfs_mean = default_pdfs_mean;
%     parsed_metric.default_pdfs_median = default_pdfs_median;
%     parsed_metric.default_pdfs_entropy =  default_pdfs_entropy;

    close all;

end
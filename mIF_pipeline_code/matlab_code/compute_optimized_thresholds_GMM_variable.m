%Function to compute optimized thresholds for a given set of mean cell
%measurements
%Data is Object Level
%INPUT
% mean_cell_measurements: cell measurements
% output_gmm_file_name: output figure file name
%OUTPUT
% parsed_metric_info: all metrics are saved here in this struct

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020



function parsed_metric_info = compute_optimized_thresholds_GMM_variable(mean_cell_measurements,output_gmm_file_name,num_components)

    xstart_mean_median = 0;
    bin_width_mean_median = 1;
    xend_mean_median = 255;

    parsed_metric_info.mean_median_x = xstart_mean_median:bin_width_mean_median:xend_mean_median;


    parsed_metric_info.count = length(mean_cell_measurements);

    %     %Histogram
    %     h=histogram(mean_cell_measurements,'BinWidth',bin_width_mean_median,'BinLimits',[0 256]);
    %     parsed_metric.mean_cell_hist= h.Values;
    %     close all;

    mean_cell_measurements_gray = mean_cell_measurements/255.0;

    parsed_metric_info.mean_cell_hist = imhist(mean_cell_measurements_gray);


    parsed_metric_info.mean_cell_thres_moments = int8(compute_moments_threshold_from_histogram(parsed_metric_info.mean_cell_hist));
    [th1,th2] =  compute_moments_th_trilevel(parsed_metric_info.mean_cell_hist);
    parsed_metric_info.th1 = int8(th1);
    parsed_metric_info.th2 = int8(th2);


    random_stream_generator = RandStream('mlfg6331_64');
    sample_count=1000;
    if(length(mean_cell_measurements)>sample_count)
        sampled_mean_cell_measurements =datasample(random_stream_generator,mean_cell_measurements ,sample_count,'Replace',false);
    end

    S_mean = ones(size(mean_cell_measurements,1),1);
    if(num_components==2)
        t_mean_cell_moments_positive_index  = mean_cell_measurements >parsed_metric_info.mean_cell_thres_moments;
        S_mean(t_mean_cell_moments_positive_index) =2;
    end


    if(num_components==3)
        t_mean_cell_moments_positive_index  = and(mean_cell_measurements >parsed_metric_info.th1,mean_cell_measurements <=parsed_metric_info.th2);
        t_mean_cell_moments_positive_3_index  = mean_cell_measurements >parsed_metric_info.th2;
        S_mean(t_mean_cell_moments_positive_index) =2;
        S_mean(t_mean_cell_moments_positive_3_index) =3;
    end


    %Positive = 1;
    %Negative  = 2;
    close all;

    % GMM based separation using moments
    %     r = [0, 1e-6,1e-5,1e-4,1e-3,1e-2,1e-1,1,10,100];
    r = [0,1e-6];
    Num_Iterations=500;
    options_mean = statset('MaxIter',Num_Iterations);
    nR = numel(r);
    Sigma = {'diagonal','full'};
    nSigma = numel(Sigma);

    SharedCovariance = {true,false};
    nSC = numel(SharedCovariance);

    legend_char= {'Diagonal-shared','Full-shared','Diagonal-unshared','Full-unshared'};


    tStart_gmm_moments =tic;

    % Preallocation
    gm_moments = cell(nR,nSigma,nSC);
    aic_moments = zeros(nR,nSigma,nSC);

    bic_moments = zeros(nR,nSigma,nSC);
    iterations_moments = zeros(nR,nSigma,nSC);
    converged_moments = false(nR,nSigma,nSC);
    min_aic_moments =realmax('double');
    RegularizationValue_min_moments = r(1);
    CovarianceType_min_moments=Sigma{1};
    SharedCovariance_min_moments = SharedCovariance(1);
    i_min_moments = 1;
    j_min_moments =1;
    m_min_moments =1;
    converged_min_moments=0;


    % Fit all models
    for m = 1:nSC
        for j = 1:nSigma
            for i = 1:nR
                rng(1); % For reproducibility
                fprintf('\nGMM running for: \n CovarianceType %s, SharedCovariance %d, and RegularizationValue  %1.6f\n',Sigma{j},SharedCovariance{m},r(i));
                try



                    gm_moments{i,j,m} = fitgmdist(mean_cell_measurements,num_components,...
                        'CovarianceType',Sigma{j},...
                        'SharedCovariance',SharedCovariance{m},...
                        'RegularizationValue',r(i),...
                        'Options',options_mean,'Start',S_mean);

                    aic_moments(i,j,m) = gm_moments{i,j,m}.AIC;
                    bic_moments(i,j,m) = gm_moments{i,j,m}.BIC;
                    iterations_moments(i,j,m) = gm_moments{i,j,m}.NumIterations;
                    converged_moments(i,j,m) = gm_moments{i,j,m}.Converged;

                    if(aic_moments(i,j,m)<min_aic_moments)
                        i_min_moments = i;
                        j_min_moments = j;
                        m_min_moments = m;
                        RegularizationValue_min_moments = r(i);
                        CovarianceType_min_moments=Sigma{j};
                        SharedCovariance_min_moments = SharedCovariance(m);
                        converged_min_moments = converged_moments(i,j,m);
                        min_aic_moments = aic_moments(i,j,m);
                    end
                catch
                    fprintf('\nGMM gave an error for: \n CovarianceType %s, SharedCovariance %d, and RegularizationValue  %1.6f\n',Sigma{j},SharedCovariance{m},r(i));
                end
            end
        end
    end

    switch CovarianceType_min_moments
        case 'full'
            CovarianceType_min_moments= 'Full';
        case 'diagonal'
            CovarianceType_min_moments= 'Diagonal';
    end

    if(cell2mat(SharedCovariance_min_moments))
        if(RegularizationValue_min_moments>0)
            title_str_moments = strcat('Best GMM with RegularizationValue=',  num2str(RegularizationValue_min_moments,'%1.2f'),',',32,CovarianceType_min_moments,32,'Shared');
        else
            title_str_moments = strcat('Best GMM with no regularization,',32,CovarianceType_min_moments,32,'Shared');
        end
    else
        if(RegularizationValue_min_moments>0)
            title_str_moments = strcat('Best GMM with RegularizationValue=',  num2str(RegularizationValue_min_moments,'%1.2f'),',',32,CovarianceType_min_moments,32,'Unshared');
        else
            title_str_moments = strcat('Best GMM with no regularization,',32,CovarianceType_min_moments,32,'Unshared');
        end
    end
    title_str_moments=strcat(title_str_moments,32,'Covariance with AIC=',num2str(min_aic_moments,'%1.2f'),' and ',32,'#Iterations=',num2str(iterations_moments(i_min_moments,j_min_moments,m_min_moments),'%d'));
    if(converged_min_moments)
        title_str_moments=strcat(title_str_moments,' with convergence');
    else
        title_str_moments=strcat(title_str_moments,' with no convergence');
    end

    GMModel_mean =gm_moments{i_min_moments,j_min_moments,m_min_moments};

    %post processing of GMM
    GMM_mean = sort_distributions(GMModel_mean);
    r_val = GMM_mean.RegularizationValue;
    %crossing and intersection

    s1 = GMM_mean.Sigma(2);
    s2 = GMM_mean.Sigma(1);
    mu1 = GMM_mean.mu(2);
    mu2 = GMM_mean.mu(1);

    y_negative_mean = normpdf(parsed_metric_info.mean_median_x,mu2,s2);
    y_positive_mean = normpdf(parsed_metric_info.mean_median_x,mu1,s1);
    t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

    GMM_mean.crossing =parsed_metric_info.mean_median_x(end);
    GMM_mean.crossing_flag =0;
    x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
    if(~isempty(x_index_pos))
        GMM_mean.crossing=parsed_metric_info.mean_median_x(x_index_pos)-1;
        GMM_mean.crossing_flag=1;
    end

    GMM_mean.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
    GMM_mean.count = length(mean_cell_measurements(:));

    parsed_metric_info.GMM_mean =GMM_mean;
    parsed_metric_info.mean_cell_thres_moments_GMM_mean =int8(parsed_metric_info.GMM_mean.crossing);


    tEnd= toc(tStart_gmm_moments);
    fprintf('\nTime taken for mean GMM Moments with minAIC %1.2f and regularization %1.6f is %s (hh:mm:ss).\n', min_aic_moments,r_val,convert_tic_to_time(tEnd));


    y1_mean = normpdf(mean_cell_measurements,GMM_mean.mu(1),GMM_mean.Sigma(1));
    y2_mean = normpdf(mean_cell_measurements,GMM_mean.mu(2),GMM_mean.Sigma(2));
    t_mean_cell_GMM_positive_index = y2_mean>y1_mean;
    mean_cell_measurements_GMM_positive = mean_cell_measurements(t_mean_cell_GMM_positive_index);
    mean_cell_measurements_GMM_negative =mean_cell_measurements(~t_mean_cell_GMM_positive_index);

    close all;
    h=histogram(mean_cell_measurements_GMM_positive,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric_info.mean_cell_measurements_GMM_positive_pdf= h.Values;
    parsed_metric_info.mean_cell_measurements_GMM_positive_count= length(mean_cell_measurements_GMM_positive(:));
    close all;


    h=histogram(mean_cell_measurements_GMM_negative,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric_info.mean_cell_measurements_GMM_negative_pdf= h.Values;
    parsed_metric_info.mean_cell_measurements_GMM_negative_count= length(mean_cell_measurements_GMM_negative(:));
    close all;



    %PDF plots
    close all;

    pdfs_mean=zeros(2,length(parsed_metric_info.mean_median_x));
    for id = 1:2
        pdfs_mean(id,:)= pdf('Normal',parsed_metric_info.mean_median_x,GMM_mean.mu(id),GMM_mean.Sigma(id));
    end
    [pdf_all_mean parsed_metric_info.mean_median_x ] = ksdensity(sampled_mean_cell_measurements,parsed_metric_info.mean_median_x);


    parsed_metric_info.pdf_all_mean = pdf_all_mean;
    parsed_metric_info.pdfs_mean = pdfs_mean;



    %Default values for GMM separation
    %GMM based separation using random initializations
    tStart_gmm_default =tic;

    % Preallocation
    gm_default = cell(nR,nSigma,nSC);
    aic_default = zeros(nR,nSigma,nSC);

    bic_default = zeros(nR,nSigma,nSC);
    iterations_default = zeros(nR,nSigma,nSC);
    converged_default = false(nR,nSigma,nSC);
    min_aic_default =realmax('double');
    RegularizationValue_min_default = r(1);
    CovarianceType_min_default=Sigma{1};
    SharedCovariance_min_default = SharedCovariance(1);
    i_min_default = 1;
    j_min_default =1;
    m_min_default =1;
    converged_min_default=0;

    % Fit all models
    for m = 1:nSC
        for j = 1:nSigma
            for i = 1:nR
                rng(1); % For reproducibility
                fprintf('\nGMM running for: \n CovarianceType %s, SharedCovariance %d, and RegularizationValue %1.6f\n',Sigma{j},SharedCovariance{m},r(i));
                try


                    gm_default{i,j,m} = fitgmdist(mean_cell_measurements,num_components,...
                        'CovarianceType',Sigma{j},...
                        'SharedCovariance',SharedCovariance{m},...
                        'Options',options_mean,'Replicates',10,'Start','plus');

                    aic_default(i,j,m) = gm_default{i,j,m}.AIC;
                    bic_default(i,j,m) = gm_default{i,j,m}.BIC;
                    iterations_default(i,j,m) = gm_default{i,j,m}.NumIterations;
                    converged_default(i,j,m) = gm_default{i,j,m}.Converged;

                    if(aic_default(i,j,m)<min_aic_default)
                        i_min_default = i;
                        j_min_default = j;
                        m_min_default = m;
                        RegularizationValue_min_default = r(i);
                        CovarianceType_min_default=Sigma{j};
                        SharedCovariance_min_default = SharedCovariance(m);
                        converged_min_default = converged_default(i,j,m);
                        min_aic_default = aic_default(i,j,m);
                    end
                catch
                    fprintf('\nGMM gave an error for: \n CovarianceType %s, SharedCovariance %d, and RegularizationValue %1.6f\n',Sigma{j},SharedCovariance{m},r(i));
                end
            end
        end
    end

    switch CovarianceType_min_default
        case 'full'
            CovarianceType_min_default= 'Full';
        case 'diagonal'
            CovarianceType_min_default= 'Diagonal';
    end

    if(cell2mat(SharedCovariance_min_default))
        if(RegularizationValue_min_default>0)
            title_str_default = strcat('Best GMM with RegularizationValue=',  num2str(RegularizationValue_min_default,'%1.2f'),',',32,CovarianceType_min_default,32,'Shared');
        else
            title_str_default = strcat('Best GMM with no regularization,',32,CovarianceType_min_default,32,'Shared');
        end
    else
        if(RegularizationValue_min_default>0)
            title_str_default = strcat('Best GMM with RegularizationValue=',  num2str(RegularizationValue_min_default,'%1.2f'),',',32,CovarianceType_min_default,32,'Unshared');
        else
            title_str_default = strcat('Best GMM with no regularization,',32,CovarianceType_min_default,32,'Unshared');
        end
    end
    title_str_default=strcat(title_str_default,32,'Covariance with AIC=',num2str(min_aic_default,'%1.2f'),' and ',32,'#Iterations=',num2str(iterations_default(i_min_default,j_min_default,m_min_default),'%d'));
    if(converged_min_default)
        title_str_default=strcat(title_str_default,' with convergence');
    else
        title_str_default=strcat(title_str_default,' with no convergence');
    end

    GMModel_mean =gm_default{i_min_default,j_min_default,m_min_default};

    %post processing of GMM
    default_GMM_mean = sort_distributions(GMModel_mean);
    r_val = default_GMM_mean.RegularizationValue;
    %crossing and intersection

    s1 = default_GMM_mean.Sigma(2);
    s2 = default_GMM_mean.Sigma(1);
    mu1 = default_GMM_mean.mu(2);
    mu2 = default_GMM_mean.mu(1);

    y_negative_mean = normpdf(parsed_metric_info.mean_median_x,mu2,s2);
    y_positive_mean = normpdf(parsed_metric_info.mean_median_x,mu1,s1);
    t_mean_cell_GMM_positive_index = y_positive_mean>y_negative_mean;

    default_GMM_mean.crossing =parsed_metric_info.mean_median_x(end);
    default_GMM_mean.crossing_flag =0;
    x_index_pos = find(t_mean_cell_GMM_positive_index==1,1);
    if(~isempty(x_index_pos))
        default_GMM_mean.crossing=parsed_metric_info.mean_median_x(x_index_pos)-1;
        default_GMM_mean.crossing_flag=1;
    end

    default_GMM_mean.intersection= calc_overlap_twonormal(s1,s2,mu1,mu2,xstart_mean_median,xend_mean_median,bin_width_mean_median);
    default_GMM_mean.count = length(mean_cell_measurements(:));

    parsed_metric_info.default_GMM_mean =default_GMM_mean;
    parsed_metric_info.mean_cell_thres_default_GMM_mean =int8(parsed_metric_info.default_GMM_mean.crossing);

    tEnd= toc(tStart_gmm_default);
    fprintf('\nTime taken for mean GMM Default with minAIC %1.2f and regularization %1.6f is %s (hh:mm:ss).\n', min_aic_default,r_val,convert_tic_to_time(tEnd));

    default_y1_mean = normpdf(mean_cell_measurements,default_GMM_mean.mu(1),default_GMM_mean.Sigma(1));
    default_y2_mean = normpdf(mean_cell_measurements,default_GMM_mean.mu(2),default_GMM_mean.Sigma(2));
    t_mean_cell_GMM_positive_index = default_y2_mean>default_y1_mean;
    default_mean_cell_measurements_GMM_positive = mean_cell_measurements(t_mean_cell_GMM_positive_index);
    default_mean_cell_measurements_GMM_negative =mean_cell_measurements(~t_mean_cell_GMM_positive_index);


    h=histogram(default_mean_cell_measurements_GMM_positive,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric_info.default_mean_cell_measurements_GMM_positive_pdf= h.Values;
    parsed_metric_info.default_mean_cell_measurements_GMM_positive_count= length(default_mean_cell_measurements_GMM_positive(:));
    close all;


    h=histogram(default_mean_cell_measurements_GMM_negative,'BinWidth',bin_width_mean_median,'BinLimits',[0 256],'Normalization','pdf');
    parsed_metric_info.default_mean_cell_measurements_GMM_negative_pdf= h.Values;
    parsed_metric_info.default_mean_cell_measurements_GMM_negative_count= length(default_mean_cell_measurements_GMM_negative(:));
    close all;

    %PDF plots

    close all;
    default_pdfs_mean=zeros(2,length(parsed_metric_info.mean_median_x));
    for id = 1:2
        default_pdfs_mean(id,:)= pdf('Normal',parsed_metric_info.mean_median_x,default_GMM_mean.mu(id),default_GMM_mean.Sigma(id));
    end
    parsed_metric_info.default_pdfs_mean = default_pdfs_mean;

    parsed_metric_info.gm_moments =gm_moments;
    parsed_metric_info.gm_default =gm_default;

    close all;

    %All figures
    fig1_moments=figure(1);
    bar(reshape(aic_moments,nR,nSigma*nSC));

    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Moments',32,num2str(num_components),32, 'components');'AIC For Various r and \Sigma Choices';title_str_moments});
    else
        title({strcat('All data: GMM Moments',32,num2str(num_components),32, 'components');'AIC For Various r and \Sigma Choices';title_str_moments});
    end

    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('AIC');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig1_moments, '-djpeg',strcat(output_gmm_file_name,'_AIC_moments','_',num2str(num_components,'%d'),'.jpg'), '-r400')

    fig2_moments=figure(2);
    bar(reshape(bic_moments,nR,nSigma*nSC));
    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Moments',32,num2str(num_components),32, 'components');'BIC For Various r and \Sigma Choices';title_str_moments});
    else
        title({strcat('All data: GMM Moments',32,num2str(num_components),32, 'components');'BIC For Various r and \Sigma Choices';title_str_moments});
    end

    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('BIC');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig2_moments, '-djpeg',strcat(output_gmm_file_name,'_BIC_moments','_',num2str(num_components,'%d'),'.jpg'), '-r400');


    fig3_moments=figure(3);
    bar(reshape(iterations_moments,nR,nSigma*nSC));
    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Moments',32,num2str(num_components),32, 'components');'Iterations For Various r and \Sigma Choices';title_str_moments});
    else
        title({strcat('All data: GMM Moments',32,num2str(num_components),32, 'components');'Iterations For Various r and \Sigma Choices';title_str_moments});
    end

    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('Number of Iterations');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig3_moments, '-djpeg',strcat(output_gmm_file_name,'_iterations_moments','_',num2str(num_components,'%d'),'.jpg'), '-r400');

    fig4_moments=figure(4);
    bar(reshape(converged_moments,nR,nSigma*nSC));
    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Moments',32,num2str(num_components),32, 'components');'Convergence For Various r and \Sigma Choices';title_str_moments});
    else
        title({strcat('All data: GMM Moments',32,num2str(num_components),32, 'components');'Convergence For Various r and \Sigma Choices';title_str_moments});
    end
    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('Convergence');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig4_moments, '-djpeg',strcat(output_gmm_file_name,'_convergence_moments','_',num2str(num_components,'%d'),'.jpg'), '-r400');

    fig1_default=figure(5);
    bar(reshape(aic_default,nR,nSigma*nSC));

    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Default',32,num2str(num_components),32, 'components');'AIC For Various r and \Sigma Choices';title_str_default});
    else
        title({strcat('All data: GMM Default',32,num2str(num_components),32, 'components');'AIC For Various r and \Sigma Choices';title_str_default});
    end

    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('AIC');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig1_default, '-djpeg',strcat(output_gmm_file_name,'_AIC_default','_',num2str(num_components,'%d'),'.jpg'), '-r400')

    fig2_default=figure(6);
    bar(reshape(bic_default,nR,nSigma*nSC));
    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Default',32,num2str(num_components),32, 'components');'BIC For Various r and \Sigma Choices';title_str_default});
    else
        title({strcat('All data: GMM Default',32,num2str(num_components),32, 'components');'BIC For Various r and \Sigma Choices';title_str_default});
    end

    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('BIC');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig2_default, '-djpeg',strcat(output_gmm_file_name,'_BIC_default','_',num2str(num_components,'%d'),'.jpg'), '-r400');


    fig3_default=figure(7);
    bar(reshape(iterations_default,nR,nSigma*nSC));
    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Default',32,num2str(num_components),32, 'components');'Iterations For Various r and \Sigma Choices';title_str_default});
    else
        title({strcat('All data: GMM Default',32,num2str(num_components),32, 'components');'Iterations For Various r and \Sigma Choices';title_str_default});
    end
    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('Number of Iterations');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig3_default, '-djpeg',strcat(output_gmm_file_name,'_iterations_default','_',num2str(num_components,'%d'),'.jpg'), '-r400');

    fig4_default=figure(8);
    bar(reshape(converged_default,nR,nSigma*nSC));
    if(contains(output_gmm_file_name,'_non_zero'))
        title({strcat('Non Zero: GMM Default',32,num2str(num_components),32, 'components');'Convergence For Various r and \Sigma Choices';title_str_default});
    else
        title({strcat('All data: GMM Default',32,num2str(num_components),32, 'components');'Convergence For Various r and \Sigma Choices';title_str_default});
    end
    xlabel('Regularization Value $(r)$','Interpreter','Latex');
    ylabel('Convergence');
    xticks(1:nR);
    set(gca,'XTickLabel',r,'FontSize',14);
    legend(legend_char);
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig4_default, '-djpeg',strcat(output_gmm_file_name,'_convergence_default','_',num2str(num_components,'%d'),'.jpg'), '-r400');
    close all;
end
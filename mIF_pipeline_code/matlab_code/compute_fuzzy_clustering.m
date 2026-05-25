% GMM Outlier detection package is the application use for multiplex positive cell detection, classification and quantification.
%
% Copyright (C) 2020 Institute of Molecular and Cell Biology (IMCB) :
%   Dr. ONG KokHaur
%   61 Biopolis Drive
%   Proteos
%   Singapore 138673
%   Email: khong@imcb.a-star.edu.sg


function parsed_metric_all_fuzzy_info= compute_fuzzy_clustering(mean_cell_measurements,output_fuzzy_file_name)


    NumModel= 2;
    NumCluster = 3;
    outlier=0;
    close all;
    %     if(zero_flag)
    %Please input your mean intensity cells in vector format
    % inputGMM = data{iter};
    [mu,sigma,proba, maxX]=funcEMGMM(mean_cell_measurements,NumModel);
    close all;
    outlier = (mu(1)+3*sigma(1));

    labelfontsize = 20;
    fig1 = figure(1);
    legend('Original histogram', 'Predicted gaussian 1','Predicted gaussian 2' , 'Sum of predicted gaussian.');
    title(['Mean = ' num2str(mu(1)) ', Sigma = ' num2str(sigma(1)), ',  mu+3sigma, Thr = ' num2str((mu(1)+3*sigma(1)))],'fontsize',18);
    custom_y_label_name = ylabel('Probability');
    custom_x_label_name = xlabel('Intensity level') ;
    set(custom_x_label_name, 'FontSize', labelfontsize);
    set(custom_y_label_name, 'FontSize', labelfontsize);
    set(gca,'FontSize',20)
    set(gcf,'position',get(0,'screensize'));
    set(gcf,'PaperPositionMode','auto');
    grid on;
    %change the saving path and file name here
    % print([OutputFolder filesep fileName(1:strfind(fileName,'.')-1) '_' sqName{iter}], '-dpng', '-r130');
    print(fig1, '-djpeg',strcat(output_fuzzy_file_name,'_mu_3sigma_outlier.jpg'), '-r400');
    %     end


    close all;


    inputFuzziness = mean_cell_measurements(mean_cell_measurements > outlier);
    if(~isempty(inputFuzziness))
        [C,u,lut,H,R]=FastFCMeans(uint16(inputFuzziness),NumCluster); % perform Fuzzy membership computation



        [I,J] = find(lut == 1);

        parsed_metric_all_fuzzy_info.thrWeak1 = outlier;
        try
            parsed_metric_all_fuzzy_info.thrWeak2 = R(I(end));
        catch
            parsed_metric_all_fuzzy_info.thrWeak2 = outlier;
        end

        [I,J] = find(lut == 2);
        try
            parsed_metric_all_fuzzy_info.thrModerate1 = R(I(1));
        catch
            parsed_metric_all_fuzzy_info.thrModerate1 = outlier;
        end
        try
            parsed_metric_all_fuzzy_info.thrModerate2 = R(I(end));
        catch
            parsed_metric_all_fuzzy_info.thrModerate2 = outlier;
        end
        
        
        [I,J] = find(lut == 3);
        try
            parsed_metric_all_fuzzy_info.thrStrong1 = R(I(1));
        catch
            parsed_metric_all_fuzzy_info.thrStrong1 = outlier;
        end
        
        try
            parsed_metric_all_fuzzy_info.thrStrong2 = R(I(end));
        catch
            parsed_metric_all_fuzzy_info.thrStrong2 = outlier;
        end


        % Visualize the fuzzy membership functions
        fig2 = figure(2);
        subplot(2,1,1)
        I=R;
        U = u(1:length(I),:);
        c={'-r' '-g' '-b'};
        for i=1:3
            h(i)=plot(I(:),U(:,i),c{i},'LineWidth',2);
            if i==1, hold on; end
            plot(C(i)*ones(1,2),[0 1],'--k');
        end

        xlabel('Intensity Value','FontSize',30);
        ylabel('Class Memberships','FontSize',30);
        legend([h(1) h(2) h(3)],{['Weak cell+, I=' num2str(round(C(1)))], ['Moderate cell+, I=' num2str(round(C(2)))], ['Strong cell+, I=' num2str(round(C(3)))]});

        set(gca,'XLim',[min(R) max(R)],'XTick',[min(R) : 20 : max(R)],'FontSize',20);

        subplot(2,1,2)
        LUT = lut(1:length(I));
        plot(I(:),LUT(:),'-k','LineWidth',2);
        xlabel('Intensity Value','FontSize',30);
        ylabel('Class Assignment','FontSize',30);
        set(gca,'XLim',[min(R) max(R)],'Ylim',[0 3.1],'YTick',1:3,'XTick',[min(R) : 20 : max(R)],'FontSize',20);

        set(gcf,'position',get(0,'screensize'));
        set(gcf,'PaperPositionMode','auto');
        grid on;
        %change the saving path and file name here
        % print([OutputFolder filesep fileName(1:strfind(fileName,'.')-1) '_' sqName{iter} '_FuzzinessMap'], '-dpng', '-r130');
        print(fig2, '-djpeg',strcat(output_fuzzy_file_name,'_fuzziness_map.jpg'), '-r400');

    else
        fprintf('Empty  input after mu+3sigma operations\n');

        parsed_metric_all_fuzzy_info.thrWeak1 = outlier;
        parsed_metric_all_fuzzy_info.thrWeak2 = outlier;


        parsed_metric_all_fuzzy_info.thrModerate1 = outlier;
        parsed_metric_all_fuzzy_info.thrModerate2 = outlier;

        parsed_metric_all_fuzzy_info.thrStrong1 = outlier;
        parsed_metric_all_fuzzy_info.thrStrong2 = outlier;
    end
    close all;

end
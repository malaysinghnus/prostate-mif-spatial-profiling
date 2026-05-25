%Function to parse the input vectors  and do correlation analysis
%INPUT:
% data_1: First phenotype
% data_2: Second phenotype
% name_1: name of phenotype 1
% name_2: name of phenotype 2
% filename_scatter_plot: output fillename
% fit_with_multiplier: true then use y=ax+b  else use y=x+b for fitting.

%OUTPUT
%All analysis files are saved in input_folder  according to kit name and
%phenotype into filename_scatter_plot/xxx

%Steps
% 1) Extract phenotype columns and define output file name
% 2) Do correlation analysis using MATLAB libraries and save the correlation analysis.
% 3)Plot the scatter plot with the fitted straight line.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function analyse_correlation(data_1,data_2, name_1, name_2, filename_scatter_plot,fit_with_multiplier)
    
    close all;
    T = table(data_1,data_2,'VariableNames',{name_1,name_2});

    T_data= rmmissing(T);

    T_data=sortrows(T_data,name_1,'ascend');

    t_1= table2array(T_data(:,1));

    t_2=table2array(T_data(:,2));

    R = corrcoef(t_1,t_2,'Rows','pairwise');
    if(height(T_data)==1)

        fprintf('Pearson Correlation Coefficient between %s and %s  is: %2.3f\nSkipping\n',name_1,name_2, R);
        return;
    end
    if(isnan(R(2,1)))

        fprintf('Pearson Correlation Coefficient between %s and %s  is: %2.3f\nSkipping\n',name_1,name_2, R(2,1));

    else
        fprintf('Pearson Correlation Coefficient between %s and %s  is: %2.3f\n',name_1,name_2, R(2,1));


        if(fit_with_multiplier)

            f = fittype('(a*x)+b');
            [fit1,gof,fitinfo] = fit(t_1,t_2,f,'StartPoint',[1 1]);
        else
            f = fittype('x+b');
            [fit1,gof,fitinfo] = fit(t_1,t_2,f,'StartPoint',[1]);
        end
        if(height(T_data)==1)
            legend_data = strcat('Correlation in data with N=',num2str(length(t_2),'%d'),' points is  R=',num2str( R,'%2.3f'));

        else
            legend_data = strcat('Correlation in data with N=',num2str(length(t_2),'%d'),' points is  R=',num2str( R(2,1),'%2.3f'));
        end
        fig_scatter_plot = figure(1);
        plot(t_1,t_2,'bo','MarkerSize',4); hold on
        plot(fit1,'-k');
        title({legend_data;strcat( name_1, 32, 'vs', 32, name_2)},'FontSize',8);
        xlabel(name_1);
        ylabel(name_2);
        x_min = 0.4*min(t_1);
        x_max = 1.05*max(t_1) ;
        y_min = 0.4*min(t_2);
        y_max = 1.05*max(t_2);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);
        grid on ;


        %     legend_data = strcat('Scatter Data, R=',num2str( R(2,1),'%2.3f'),', N=',num2str(length(t_2),'%d'));
        legend_data = strcat('Data (N=',num2str(length(t_2),'%d'),'),  R=',num2str( R(2,1),'%2.3f'));
        if(fit_with_multiplier)

            legend ({legend_data,'Fitted Line (y = ax+b)'},'Location','southoutside','NumColumns',2);
        else
            legend ({legend_data,'Fitted Line (y = x+b)'},'Location','southoutside','NumColumns',2);
        end


%         saveas(fig_scatter_plot, strcat(filename_scatter_plot,'.fig'));
        print(fig_scatter_plot, '-djpeg',strcat(filename_scatter_plot,'.jpg'), '-r400');
        close all;
    end
end

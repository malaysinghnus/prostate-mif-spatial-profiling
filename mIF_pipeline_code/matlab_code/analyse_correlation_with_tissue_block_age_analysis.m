%Function to parse the input vectors  and analyze the distribution of phenotypes with respect to tissue block age and batch.
%INPUT:
% data_1: First phenotype
% data_2: Second phenotype
% date_of_diagnosis: Date of diagnosis
% dob: date of birth
% batch: batch ID. 1 is July 2019. 2 is November 2019
% block_age_year: age of block in years i.e 1 Jan 2020- date of diagnois .
% patient_age_year: age of patient in  year
% name_1: name of phenotype 1
% name_2: name of phenotype 2
% filename_scatter_plot: output fillename
% fit_with_multiplier: true then use y=ax+b  else use y=x+b for fitting.

%OUTPUT
%All analysis files are saved in input_folder  according to kit name and
%phenotype into filename_scatter_plot/xxx

%Steps
% 1) Extract phenotype columns from the table and define output file name
% 2) Do correlation analysis using MATLAB libraries and save the correlation analysis.
% 3) Plot the scatter plot with the fitted straight line.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function analyse_correlation_with_tissue_block_age_analysis(data_1,data_2, date_of_diagnosis,dob,batch,block_age_year, patient_age_year,name_1, name_2, filename_scatter_plot, fit_with_multiplier)
    close all;

    T = table(data_1,data_2,date_of_diagnosis,dob,batch,block_age_year,patient_age_year,'VariableNames',{name_1,name_2,'date_of_diagnosis','dob','batch','block_age_year','patient_age_year'});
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

        if(fit_with_multiplier)

            f = fittype('(a*x)+b');
            [fit1,gof,fitinfo] = fit(t_1,t_2,f,'StartPoint',[1 1]);
        else
            f = fittype('x+b');
            [fit1,gof,fitinfo] = fit(t_1,t_2,f,'StartPoint',[1]);
        end

        legend_name = strcat('Correlation in data with N=',num2str(length(t_2),'%d'),' points is  R=',num2str( R(2,1),'%2.3f'));

        year_list=unique(T_data.block_age_year);
        colors_map = jet(length(year_list)); %red at highest value. blue at lowest value.

        fig_scatter_plot = figure(1);
        %plot(t_1,t_2,'bo','MarkerSize',4); hold on
        gscatter(t_1,t_2,T_data.block_age_year,colors_map); hold on
        plot(fit1,'-k');
        title({legend_name;strcat( name_1, 32, 'vs', 32, name_2)},'FontSize',8);
        xlabel(name_1);
        ylabel(name_2);
        x_min = 0.4*min(t_1);
        x_max = 1.05*max(t_1) ;
        y_min = 0.4*min(t_2);
        y_max = 1.05*max(t_2);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);
        grid on ;

        %     legend_title = strcat('Scatter Data, R=',num2str( R(2,1),'%2.3f'),', N=',num2str(length(t_2),'%d'));
        %     legend_title = strcat('Data (N=',num2str(length(t_2),'%d'),'),  R=',num2str( R(2,1),'%2.3f'));

        legend_title_list =(string((strcat(num2str(year_list),32,'years'))))';
        if(legend_title_list(1)== " 1 years" )
            legend_title_list(1)= " 1 year";
        end

        if(legend_title_list(1)== " 0 years" )
            legend_title_list(1)= " 0 year";
        end

        if(fit_with_multiplier)
            legend_title_list =[legend_title_list, strcat('Fitted Line (y = ax+b), R=',num2str( R(2,1),'%2.3f'))];

        else
            legend_title_list =[legend_title_list, strcat('Fitted Line (y = x+b), R=',num2str( R(2,1),'%2.3f'))];

        end
        legend (legend_title_list,'Location','southoutside','NumColumns',4);

%         saveas(fig_scatter_plot, strcat(filename_scatter_plot,'_with_block_age.fig'));
        print(fig_scatter_plot, '-djpeg',strcat(filename_scatter_plot,'_with_block_age.jpg'), '-r400');



        
        batch_list=unique(T_data.batch);
        switch(length(batch_list))
            case 2                
                colors_map = [0 0 1; 1 0 0]; %blue and red.
            case 1
                colors_map = [1 0 0]; %red.
            otherwise
                colors_map = jet(length(batch_list)); %red at highest value. blue at lowest value.
        end


        fig_scatter_plot = figure(2);
        %plot(t_1,t_2,'bo','MarkerSize',4); hold on
        gscatter(t_1,t_2,T_data.batch,colors_map); hold on
        plot(fit1,'-k');
        title({legend_name;strcat( name_1, 32, 'vs', 32, name_2)},'FontSize',8);
        xlabel(name_1);
        ylabel(name_2);
        x_min = 0.4*min(t_1);
        x_max = 1.05*max(t_1) ;
        y_min = 0.4*min(t_2);
        y_max = 1.05*max(t_2);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);
        grid on ;

        %     legend_title = strcat('Scatter Data, R=',num2str( R(2,1),'%2.3f'),', N=',num2str(length(t_2),'%d'));
        %     legend_title = strcat('Data (N=',num2str(length(t_2),'%d'),'),  R=',num2str( R(2,1),'%2.3f'));

        legend_title_list =(string((strcat('Batch ',32,num2str(batch_list)))))';
        if(fit_with_multiplier)
            legend_title_list =[legend_title_list, strcat('Fitted Line (y = ax+b), R=',num2str( R(2,1),'%2.3f'))];            
        else
            legend_title_list =[legend_title_list, strcat('Fitted Line (y = x+b), R=',num2str( R(2,1),'%2.3f'))];
        end
        legend (legend_title_list,'Location','southoutside','NumColumns',4);

%         saveas(fig_scatter_plot, strcat(filename_scatter_plot,'_with_block_batch.fig'));
        print(fig_scatter_plot, '-djpeg',strcat(filename_scatter_plot,'_with_block_batch.jpg'), '-r400');

    end
    close all;
end

%Function to parse the input vectors  and analyze the distribution of phenotypes with respect to patient age
%INPUT:
% grading: Patient grading in Gleason score
% patient_age_year: age of patient in  year
% filename_scatter_plot: output fillename


%OUTPUT
%All analysis files are saved in input_folder  according to kit name and
%phenotype into filename_scatter_plot/xxx

%Steps
% 1) Extract phenotype columns and define output file name
% 2) Use gscatter to show age and grading distribution.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function analyse_grading_with_patient_age(grading,patient_age_year, filename_scatter_plot)
    
    T = table(grading,patient_age_year,'VariableNames',{'Grading','patient_age_year'});
    T_data= rmmissing(T);
    T_data=sortrows(T_data,'Grading','ascend');    
    
    T_data.patient_index = (1:height(T_data))';


    t_1= table2array(T_data(:,3));
    t_2=table2array(T_data(:,2));

%     grading_list=unique(T_data.Grading);
%     colors_map = jet(length(grading_list)); %red at highest value. blue at lowest value.
    


    grading_list=unique(T_data.Grading);
    if(length(grading_list)==2)
        colors_map = [0 0 1; 1 0 0]; %blue and red.
    else 
         colors_map = jet(length(grading_list)); %red at highest value. blue at lowest value.
    end
    
    
    
    fig_scatter_plot = figure(1);
    %plot(t_1,t_2,'bo','MarkerSize',4); hold on
    gscatter(t_1,t_2,T_data.Grading,colors_map); hold on
    
    title('Age Distribution with Grading','FontSize',8);
    xlabel('Patient Index');
    ylabel('Patient Age');
    x_min = 0.4*min(t_1);
    x_max = 1.05*max(t_1) ;
    y_min = 0.7*min(t_2);
    y_max = 1.05*max(t_2);
    axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
    axis(axes_lim);
    grid on ;

%     legend (legend_title_list,'Location','southoutside','NumColumns',4);

%     saveas(fig_scatter_plot, strcat(filename_scatter_plot,'_with_patient_age.fig'));
    print(fig_scatter_plot, '-djpeg',strcat(filename_scatter_plot,'_with_patient_age.jpg'), '-r400');
    
    
    

    close all;
    
    
end

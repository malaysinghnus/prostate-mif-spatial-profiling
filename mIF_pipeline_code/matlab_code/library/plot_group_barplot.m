function plot_group_barplot (plot_file_name,model_series,model_error,group_list_char,x_tick_list,xaxisname,yaxisname,title_string,phen_name,newDefaultColors)
    close all;
    
    fig_bar_chart=figure();
    b=bar(model_series, 'grouped');
    for color_index = 1:length(newDefaultColors)
        b(color_index).FaceColor = newDefaultColors(color_index,:);
    end
    xticks(1:length(x_tick_list));
    set(gca,'XTickLabel',x_tick_list,'FontSize',8);
    hold on
    % Find the number of groups and the number of bars in each group
    ngroups = size(model_series, 1);
    nbars = size(model_series, 2);
    % Calculate the width for each bar group
    groupwidth = min(0.8, nbars/(nbars + 1.5));
    % Set the position of each error bar in the centre of the main bar
    % Based on barweb.m by Bolu Ajiboye from MATLAB File Exchange
    for i = 1:nbars
        % Calculate center of each bar
        x = (1:ngroups) - groupwidth/2 + (2*i-1) * groupwidth / (2*nbars);
        errorbar(x, model_series(:,i), zeros(size(model_error(:,i))), model_error(:,i), 'k', 'linestyle', 'none');
        %         errorbar(x, model_series(:,i),model_error(:,i), 'k', 'linestyle', 'none');
    end
    
    ylabel(yaxisname);
    xlabel(xaxisname);
    if(length(phen_name)>75)
        title(title_string ,'FontSize',6);
    else
        title(title_string);
    end
     
    hleg=legend(group_list_char,'Location','southoutside','NumColumns',5,'FontSize',9);
    title(hleg, 'Patient Groups');
    print(fig_bar_chart, '-djpeg',plot_file_name, '-r400');
    close  all;

end
%Function  to do cleaner barplots
%INPUT
%csv_name: Batch ID for the data
% phenotype_table_slide: slideID of slides to process

%OUTPUT
% Saved to location same as original qptiff.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function [unit,phen_count,all_count, class_name_1, class_name_2] = plot_barplot_ttest(csv_name,pvalue_phenotype_table,detection_method_name)

    name_list_all=pvalue_phenotype_table.Properties.VariableNames;
    class_name_1 = char(extractAfter(name_list_all(4),'N_'));
    class_name_2 = char(extractAfter(name_list_all(8),'N_'));
    
    for phen_index = 1:1


        noofpat = [table2array(pvalue_phenotype_table(phen_index,4)) table2array(pvalue_phenotype_table(phen_index,8))];
        column_name = char(table2array(pvalue_phenotype_table(phen_index,1)));
        p = table2array(pvalue_phenotype_table(phen_index,2));
        meanval = diag([table2array(pvalue_phenotype_table(phen_index,5)) table2array(pvalue_phenotype_table(phen_index,9))]); %% diff color for diff bar
        stderr = [table2array(pvalue_phenotype_table(phen_index,7)) table2array(pvalue_phenotype_table(phen_index,11))];
%         is_significant = table2array(pvalue_phenotype_table(phen_index,3));
        phen_count = sum([pvalue_phenotype_table.Significance(:)]);
        all_count = height(pvalue_phenotype_table);
        %Parsing done

        close all;
        fig_bar_chart = figure(1);

        bar_plot = bar(meanval,'stack','LineWidth',1);
%         set(bar_plot(1),'FaceColor','w','EdgeColor','k');
%         set(bar_plot(2),'FaceColor',[0.5 0.5 0.5],'EdgeColor','k');        
%         
        set(gca,'XTickLabel',strrep({class_name_1 class_name_2},'_',' '),'FontSize',12);
        
%         set(gca,'XTickLabel',strrep({tt tt2},'_',' '),'FontSize',12);
        
        %     xlabel(detection_method_name,'FontSize',10);
        %     xtickangle(45);
        for j = 1:length(meanval)
            text(j,meanval(j,j)*0.9,sprintf('N=%d,\n(%.2f,%.2f)',noofpat(j),...
                meanval(j,j),stderr(j)),'VerticalAlignment','middle',...
                'HorizontalAlignment','center','FontSize',12);
        end
        title_string = strrep(column_name,'_',' ');
        %     yaxisname = check_pair_name(title_string);

        if(contains(lower(title_string),'distance'))
            unit = 'Micron';
        end
        if(contains(lower(title_string),'density'))
            unit = '#cells/mm^2';
        end
        %     yaxisname = strcat(title_string,32,'(',unit,')');

        if(contains(title_string,'Mean of'))
            title_string1 = extractBefore(title_string,'Mean of');
            title_string2 = extractAfter(title_string,title_string1);
            title_string = title_string1;
            unit = strcat(title_string2,32,'(',unit,')');
        else
            unit = strcat('Cell Density',32,'(',unit,')');
        end

        ylabel(unit,'FontSize',12);

        if(length(title_string)<50)
            title({detection_method_name;title_string; sprintf('%s, P=%.6f',unit,p)},'FontSize',12);
            %         ylabel(yaxisname,'FontSize',8);

        else
            if(length(title_string)>90)
                title({detection_method_name;title_string; sprintf('%s, P=%.6f',unit,p)},'FontSize',6);
                %             ylabel(yaxisname,'FontSize',8);
            else
                title({detection_method_name;title_string; sprintf('%s, P=%.6f',unit,p)},'FontSize',9);
                %             ylabel(yaxisname,'FontSize',8);
            end
        end

        hold on;
        errorbar([1,2],diag(meanval),zeros(size(stderr)),stderr,'k','linestyle','none');
        y_val = diag(meanval);
        y_val = y_val(:)';
        y_val_max = y_val + stderr;
        y_val_min = y_val - stderr;
        x_min = 0;
        x_max = 3;
        y_min = 0.6*min(y_val_min);
        y_max = 1.05*max(y_val_max);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        axis(axes_lim);
        if(column_name(end) == '_')
            print(fig_bar_chart, '-djpeg',strcat(extractBefore(strrep(csv_name,'Phenotype_p_value_table_',''),'.csv'),'_',column_name(1:end-1),'.jpg'), '-r400');
        else
            print(fig_bar_chart, '-djpeg',strcat(extractBefore(strrep(csv_name,'Phenotype_p_value_table_',''),'.csv'),'_',column_name,'.jpg'), '-r400');
        end
        close all;
    end
end
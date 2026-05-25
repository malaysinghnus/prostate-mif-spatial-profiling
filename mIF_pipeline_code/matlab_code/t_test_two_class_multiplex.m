%Function to do t-test for two class across the features indicated by  column_index_list
%INPUT:
%input_folder: Path to csv file
%phenotype_table: Already loaded table from the csv file.
%column_index_list: Column index  list on which the t-test is to be done
% folder_root_plot: Path to save plots
% folder_root: poath to save the csv of p-values
% features_table_1: Table containing data for class 1
% features_table_2: Table containing data for class 2
% class_name_1: Name of class 1 to be put in table
% class_name_2: Name of class 2 to be put in table
% class_filename_1: Name of class 1 to be used for filenames
% class_filename_2: Name of class 2 to be used for filenames
% data_type: Kind of data of we are parsing
%OUTPUT
%All analysis files are saved in folder_root_plot and folder_root


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function  t_test_two_class_multiplex(folder_root_plot,folder_root,features_table_1,features_table_2,class_name_1,class_name_2,column_index_list,class_filename_1,class_filename_2,data_type)

    tStart =tic;

    folder_root_sig_plot = strcat(folder_root, filesep, 'significant_plots');


    if(~isfolder(folder_root))
        mkdir(folder_root);
    end

    if(~isfolder(folder_root_plot))
        mkdir(folder_root_plot);
    end

    if(~isfolder(folder_root_sig_plot))
        mkdir(folder_root_sig_plot);
    end

    fprintf('Feature analysis  %s vs %s\n',class_name_1,class_name_2);
    p_value_names=["Phenotype","p_value","Significance",...
        strcat("N_",strrep(class_name_1,' ','_')),        strcat("Mean_",strrep(class_name_1,' ','_')),        strcat("Standard_Deviation_",strrep(class_name_1,' ','_')),...
        strcat("Standard_Error_",strrep(class_name_1,' ','_')),        strcat("N_",strrep(class_name_2,' ','_')),        strcat("Mean_",strrep(class_name_2,' ','_')),...
        strcat("Standard_Deviation_",strrep(class_name_2,' ','_')),        strcat("Standard_Error_",strrep(class_name_2,' ','_'))];

    Phenotype_p_value_table = cell2table(cell(0,length(p_value_names)), 'VariableNames', p_value_names);


    for index=column_index_list

        column_name = char(features_table_1.Properties.VariableNames(index));

        if(contains(column_name,'pair'))
            kit_name2 = extractBefore(column_name,'_phenotype_pair_id_');
            stat_name = extractAfter(extractAfter(column_name,'_phenotype_pair_id_'),'_');
            string_search = extractBefore(column_name,stat_name);
            string_search = string_search(1:end-1);
            [phenotype_pair_name_clist, phenotype_pair_placeholder_list] = get_phenotype_pair_names(kit_name2);
            spatial_pair_index = find(phenotype_pair_placeholder_list == string_search);
            column_name = strcat(kit_name2,'_',phenotype_pair_name_clist(spatial_pair_index),'_',stat_name);
            column_name = strrep(column_name,'_positive','');
        end



        fprintf('Column is  %s \n', column_name);

        fig_bar_chart=figure();

        cls_one =  table2array(rmmissing(features_table_1(:,index)));
        cls_two =  table2array(rmmissing(features_table_2(:,index)));
        noofpat = [length(cls_one) length(cls_two)];
        meanval = diag([mean(cls_one) mean(cls_two)]); %% diff color for diff bar
        stdval = [std(cls_one) std(cls_two)];
        stderr = [std(cls_one)/sqrt(length(cls_one)) std(cls_two)/sqrt(length(cls_two))];

        [~,p] = ttest2(cls_one,cls_two);%,'Vartype','unequal'

        %Saving  T-test data to table
        if(contains(column_name,'from'))
            row_phenotype_p_value{1} = strrep(strrep(strrep(check_pair_name(strrep(column_name,'_',' ')),' (#cells/mm^2)',''),'(Micron)','')    ,' ','_');%column_name;
        else
            row_phenotype_p_value{1} = column_name;
        end


        row_phenotype_p_value{2} = p;
        row_phenotype_p_value{3}= and(and((length(cls_one)>=5),(length(cls_two)>=5)),(p<0.05)); %Significance: P<0.05 with N1 and N2 >=5. It is 1 for significance and 0 for not.
        row_phenotype_p_value{4}=length(cls_one);
        row_phenotype_p_value{5}= mean(cls_one);
        row_phenotype_p_value{6}=std(cls_one) ;
        row_phenotype_p_value{7}=std(cls_one)/sqrt(length(cls_one));
        row_phenotype_p_value{8}=length(cls_two) ;
        row_phenotype_p_value{9}= mean(cls_two) ;
        row_phenotype_p_value{10}= std(cls_two) ;
        row_phenotype_p_value{11}= std(cls_two)/sqrt(length(cls_two));

        temp_table =cell2table(row_phenotype_p_value,'VariableNames',p_value_names);
        Phenotype_p_value_table = [Phenotype_p_value_table;temp_table];

        if(isnan(p) || row_phenotype_p_value{4} <5 || row_phenotype_p_value{8}<5)
            fprintf('Skipping barplot as p=%0.6f OR N<5 in one or both classes. N1=%d, N2=%d \n',p,row_phenotype_p_value{4},row_phenotype_p_value{8});
        else

            %Plotting bar plots for both classes
            %     set(0,'DefaultFigureVisible','Off'); %% default setting to not show
            %     the plots during processing. helps when we do many plots.
            bar_plot = bar(meanval,'stack','LineWidth',1);
            set(bar_plot(1),'FaceColor','w','EdgeColor','k');
            set(bar_plot(2),'FaceColor',[0.5 0.5 0.5],'EdgeColor','k');


            set(gca,'XTickLabel',strrep({class_name_1 class_name_2},'_',' '),'FontSize',8);
            xtickangle(45);


            for j = 1:length(meanval)
                text(j,meanval(j,j)*0.9,sprintf('N=%d,\n(%.2f,%.2f)',noofpat(j),...
                    meanval(j,j),stderr(j)),'VerticalAlignment','middle',...
                    'HorizontalAlignment','center','FontSize',12);
                %             text(j,meanval(j,j)*0.9,sprintf('N=%d',noofpat(j)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',15);
            end

            yaxisname = strrep(column_name,'_',' ');
            yaxisname = check_pair_name(yaxisname);
            ylabel(yaxisname);

            %     xlabel('Gleason Grading');

            title(sprintf('%s, P=%.6f',yaxisname,p),'FontSize',11);
            hold on
            errorbar([1,2],diag(meanval),zeros(size(stderr)),stderr,'k','linestyle','none');

            y_val = diag(meanval);
            y_val = y_val(:)';
            y_val_max = y_val + stderr;
            y_val_min = y_val - stderr;
            x_min = 0;
            x_max = 3;
            y_min = 0.7*min(y_val_min);
            y_max = 1.05*max(y_val_max);
            axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
            axis(axes_lim);

            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.

            %             saveas(fig_bar_chart, strcat(folder_root_plot,'\Barplot_',class_filename_1,'_vs_',class_filename_2,'_phenotype_',column_name,'.fig'));
            print(fig_bar_chart, '-djpeg',strcat(folder_root_plot,'\Barplot_',class_filename_1,'_vs_',class_filename_2,'_phenotype_',column_name,'.jpg'), '-r400');
            %Save significant plots separately
            if(row_phenotype_p_value{3}>0) %Significance is tested prior with p<0.05 and both N1 and N2 >=5
                print(fig_bar_chart, '-djpeg',strcat(folder_root_sig_plot,'\Barplot_',class_filename_1,'_vs_',class_filename_2,'_phenotype_',column_name,'.jpg'), '-r400');
            end
            close all;
        end
    end

    Phenotype_p_value_table=sortrows(Phenotype_p_value_table,'p_value','ascend');


    %     output_mat_file_name =strcat(folder_root,'\Phenotype_p_value_table_', data_type,'_',class_filename_1,'_vs_',class_filename_2 ,'.mat');
    %     output_csv_file_name =strcat(folder_root,'\Phenotype_p_value_table_', data_type,'_',class_filename_1,'_vs_',class_filename_2 ,'.csv');
    %     output_csv_file_name_1 =strcat(folder_root,'\Phenotype_table_', data_type,'_', class_filename_1,'.csv');
    %     output_csv_file_name_2 =strcat(folder_root,'\Phenotype_table_', data_type,'_',class_filename_2,'.csv');
    %     output_pvalue_plot_file_name =strcat(folder_root,'\Plot_phenotype_p_value_', data_type,'_',class_filename_1,'_vs_',class_filename_2);

    output_mat_file_name =strcat(folder_root,'\Phenotype_p_value_table_',class_filename_1,'_vs_',class_filename_2 ,'.mat');
    output_csv_file_name =strcat(folder_root,'\Phenotype_p_value_table_',class_filename_1,'_vs_',class_filename_2 ,'.csv');
    output_csv_file_name_1 =strcat(folder_root,'\Phenotype_table_', class_filename_1,'.csv');
    output_csv_file_name_2 =strcat(folder_root,'\Phenotype_table_',class_filename_2,'.csv');
    output_pvalue_plot_file_name =strcat(folder_root,'\Plot_phenotype_p_value_',class_filename_1,'_vs_',class_filename_2);



    output_mat_file_name=strrep(output_mat_file_name,'__','_');
    output_csv_file_name=strrep(output_csv_file_name,'__','_');
    output_csv_file_name_1=strrep(output_csv_file_name_1,'__','_');
    output_csv_file_name_2=strrep(output_csv_file_name_2,'__','_');
    output_pvalue_plot_file_name=strrep(output_pvalue_plot_file_name,'__','_');


    %Plot the p-value based signature plot:
    %Mean and std error based barplot
    plot_pvalue_based_graph (Phenotype_p_value_table,output_pvalue_plot_file_name);


    %Save data to CSVs and MATs
    writetable(features_table_1, output_csv_file_name_1);
    writetable(features_table_2, output_csv_file_name_2);
    writetable(Phenotype_p_value_table, output_csv_file_name);

%     save(output_mat_file_name, 'Phenotype_p_value_table','class_name_1','class_name_2','folder_root','folder_root_plot','class_filename_1','class_filename_2','features_table_1','features_table_2','data_type','-v7.3');

    tEnd = toc(tStart);
    fprintf('Feature analysis done for all images %s vs %s %d hours %d minutes and %2.2f seconds for slides.\n', class_name_1, class_name_2,floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));


end
%Function to plot trend plots  for all phenotypes in various detection method
%and grading groups.

% All rights reserved, Malay Singh, A*STAR, BII, CVPD, 2022

function parse_saved_patient_trend_mat(folder_name,mat_list,group_8_and_9)
    close all;
    Table_header = ["Slide_ID","HE_Stroma","HE_Normal","HE_G3","HE_G4","HE_G5","Gleason_Score","Phenotype_Name","Grading"];
    Tissue_phenotype_table_all = cell2table(cell(0,length(Table_header)), 'VariableNames', Table_header);
    
    
    filename_slide = 'D:\codes\Multiplex_Ultivue\_docs\Slide_ID_with_date_batch_recurrence_metastasis_1_3.csv';
    phenotype_table_slide = readtable(filename_slide,'PreserveVariableNames',true);
    
    for mat_index = 1:length(mat_list)
        if(and(contains(mat_list(mat_index).name,'.mat'),and(and(~contains(mat_list(mat_index).name,'_metastasis.mat'),~contains(mat_list(mat_index).name,'_recurrence.mat')),~contains(mat_list(mat_index).name,'_bar.mat'))))
    
    
            mat_name = strcat(folder_name,filesep, mat_list(mat_index).name);
            fprintf('\nReading file:%s\n\n',mat_name);
            clear Tissue_phenotype_table class_name_t full_phenotype_name;
            load(mat_name,'Tissue_phenotype_table','class_name_t','full_phenotype_name');
    
            %             switch class_name_t
            %                 case {'6(3+3)','7(3+4)','7(4+3)'}
            %                     class_name_num = string(class_name_t);
            %                 otherwise
            %                     class_name_num = string('8 to 9');
            %             end
    
            switch class_name_t
                case {'6(3+3)','7(3+4)','7(4+3)'}
                    class_name_num = string(class_name_t);
                otherwise
                    if(~group_8_and_9)
                        class_name_num = string(extractBefore(class_name_t,'('));
                    else
                        class_name_num = string('8 to 9');
                    end
            end
    
            class_vector = repmat(class_name_num, size(Tissue_phenotype_table,1), 1);  % Create1D Vector class_name
            Tissue_phenotype_table = [ table(class_vector, 'VariableNames', {'Gleason_Score'}) Tissue_phenotype_table];
    
            phenotype_vector = repmat(string(full_phenotype_name), size(Tissue_phenotype_table,1), 1); % Create1D Vector full_phenotype_name
            Tissue_phenotype_table = [ table(phenotype_vector, 'VariableNames', {'Phenotype_Name'}) Tissue_phenotype_table];
    
            class_vector = repmat(string(class_name_t), size(Tissue_phenotype_table,1), 1);  % Create1D Vector class_name
            Tissue_phenotype_table = [ table(class_vector, 'VariableNames', {'Grading'}) Tissue_phenotype_table];
    
            Tissue_phenotype_table=movevars(Tissue_phenotype_table,{'Gleason_Score';'Phenotype_Name';'Grading'},'After','HE_G5');
    
            Tissue_phenotype_table_all = [Tissue_phenotype_table_all;Tissue_phenotype_table];
        end
    end
    
    Tissue_phenotype_table_all =sortrows(Tissue_phenotype_table_all,'Slide_ID','ascend');
    
    Tissue_phenotype_table_all = innerjoin(Tissue_phenotype_table_all,phenotype_table_slide(:,[1,4,5]),'Keys','Slide_ID');
    
    Tissue_phenotype_table_all =sortrows(Tissue_phenotype_table_all,'Slide_ID','ascend');
    
    
    output_csv_path = strcat(folder_name,filesep,'All_patient_trends.csv');
    if(group_8_and_9)
        output_csv_path = strcat(folder_name,filesep,'All_patient_trends_grouped_8_9.csv');
    end
    
    writetable(Tissue_phenotype_table_all,output_csv_path);
    
    phenotype_list = sort(unique(Tissue_phenotype_table_all.Phenotype_Name));
    
    load(mat_name);
    yaxisname =unit;
    xaxisname= 'Tissue Types';
    for phenotype_id = 1:length(phenotype_list)
    
        phen_name =phenotype_list{phenotype_id};
    
        rows_index = (string(Tissue_phenotype_table_all.Phenotype_Name) == string(phen_name));
        features_table = Tissue_phenotype_table_all(rows_index,:);

        features_table =sortrows(features_table,'Gleason_Score','ascend');
    
        output_csv_path = strcat(folder_name,filesep,char(phen_name),'.csv');
        output_plot_path = strcat(folder_name,filesep,char(phen_name),'.jpg');
    
        if(group_8_and_9)
            output_csv_path = strcat(folder_name,filesep,char(phen_name),'_grouped_8_9.csv');
            output_plot_path = strcat(folder_name,filesep,char(phen_name),'_grouped_8_9.jpg');
        end
        writetable(features_table,output_csv_path);
    
    
    
        X = table2array(features_table(:,[2:end-5]));
    
        tStrart_Grade = tic;
        GS_list = sort(unique(features_table.Gleason_Score));
        if(group_8_and_9)
            [newDefaultColors,~]=colorGradient([0 1 1 ],[0 0 1],length(GS_list)-2);
            newDefaultColors = [0 1 0 ; newDefaultColors;[1 0 0]]; %Adding Green as top most color and Red as the bottom color
        else
            [newDefaultColors,~]=colorGradient([0 1 1 ],[0 0 1],length(GS_list)-3);
            newDefaultColors = [0 1 0 ; newDefaultColors;[1 0 0];[0 0 0]]; %Adding Green as top most color and Red,black as the bottom color
        end
    
        group_list = table2array(features_table(:,7));
    
        close all;
    
        figure_parallel=figure(1);
        set(gca, 'ColorOrder', newDefaultColors, 'NextPlot', 'replacechildren');
        parallelcoords(X,'group',group_list,'LineWidth',1,'labels',x_tic_list);
        yaxisname =unit;
        ylabel(yaxisname);
        xlabel(xaxisname);
        title_string = {strcat(detection_method_name); strcat(char(phen_name)); strcat('[',unit,']')};
        if(length(phen_name)>75)
            title(title_string ,'FontSize',6);
        else
            title(title_string);
        end
        grid on;
        hleg =legend('Location','southoutside','FontSize',9,'NumColumns',5);
        title(hleg, 'Patient Groups');
        %         set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
        print(figure_parallel, '-djpeg',output_plot_path, '-r400');
    
        plot_file_name = strcat(folder_name,filesep,char(phen_name),'_bar.jpg');
        if(group_8_and_9)
            plot_file_name = strcat(folder_name,filesep,char(phen_name),'_grouped_8_9_bar.jpg');
        end
    
    
        model_series = zeros(length(x_tic_list),length(GS_list));
        model_error =zeros(length(x_tic_list),length(GS_list));
        model_std =zeros(length(x_tic_list),length(GS_list));
        model_median =zeros(length(x_tic_list),length(GS_list));
        model_num_instances =zeros(length(x_tic_list),length(GS_list));
        for GS_index = 1:length(GS_list)
    
            GS_temp = GS_list(GS_index);
            rows_index2 = (string(features_table.Gleason_Score) == string(GS_temp));
            features_table2 = features_table(rows_index2,:);
    
            for tissue_index = 1:length(x_tic_list)
                vector  = table2array(rmmissing(features_table2(:,tissue_index+1)));
    
                num_instances = length(vector);
                meanval = mean(vector);
                stdval =std(vector);
                stderr=std(vector)/sqrt(num_instances);
                medianval = median(vector);
    
                model_series(tissue_index,GS_index) = meanval;
                model_std(tissue_index,GS_index) = stdval;
                model_error(tissue_index,GS_index) = stderr;
                model_median(tissue_index,GS_index) = medianval;
                model_num_instances(tissue_index,GS_index) = num_instances;
            end
        end
        output_mat_file = strrep(plot_file_name,'.jpg','.mat');
        save(output_mat_file,'model_series','model_std', 'model_error','model_median','model_num_instances');
    
        yaxisname = strcat(unit,32,'(\mu,\sigma_M)');
        title_string = {strcat(detection_method_name); strcat(char(phen_name)); strcat(unit,32,'(\mu,\sigma_M)')};
        plot_group_barplot (plot_file_name,model_series,model_error,GS_list,x_tic_list,xaxisname,yaxisname,title_string,phen_name,newDefaultColors)
        tEnd_grade = toc(tStrart_Grade);
        fprintf('Done for one phenotype group %s, Grading time taken (hh:mm::ss) %s.\n', phen_name,convert_tic_to_time(tEnd_grade));
    
    
        if(~group_8_and_9)
    
            features_table.Local_recurrence = strrep(features_table.Local_recurrence,'Y','Local Recurrence');
            features_table.Local_recurrence = strrep(features_table.Local_recurrence,'N','No Local Recurrence');
            features_table =sortrows(features_table,'Local_recurrence','ascend');
    
            tStrart_recurrence = tic;
    
            rows_index2 = (string(features_table.Local_recurrence) == "X");
            features_table2 = features_table(~rows_index2,:);
    
            group_list = table2array(features_table2(:,10));
            recurrence_list = sort(unique(features_table2.Local_recurrence));
            newDefaultColors =[ [1 0 0 ]; [0 1 0]]; %Green and Red
    
            X = table2array(features_table2(:,[2:end-5]));
            close all;
    
            figure_parallel=figure(1);
            set(gca, 'ColorOrder', newDefaultColors, 'NextPlot', 'replacechildren');
            parallelcoords(X,'group',group_list,'LineWidth',1,'labels',x_tic_list);
            yaxisname =unit;
            ylabel(yaxisname);
            xlabel(xaxisname);
            title_string = {strcat(detection_method_name); strcat(char(phen_name)); strcat('[',unit,']')};
            if(length(phen_name)>75)
                title(title_string ,'FontSize',6);
            else
                title(title_string);
            end
            grid on;
            hleg =legend('Location','southoutside','FontSize',9,'NumColumns',5);
            title(hleg, 'Patient Groups');
    
            output_plot_path = strrep(output_plot_path,'.jpg','_recurrence.jpg');
            print(figure_parallel, '-djpeg',output_plot_path, '-r400');
    
            plot_file_name = strcat(folder_name,filesep,char(phen_name),'_recurrence_bar.jpg');
    
            model_series = zeros(length(x_tic_list),length(recurrence_list));
            model_error =zeros(length(x_tic_list),length(recurrence_list));
            model_std =zeros(length(x_tic_list),length(recurrence_list));
            model_median =zeros(length(x_tic_list),length(recurrence_list));
            model_num_instances =zeros(length(x_tic_list),length(recurrence_list));
            for GS_index = 1:length(recurrence_list)
    
                GS_temp = recurrence_list(GS_index);
                rows_index2 = (string(features_table.Local_recurrence) == string(GS_temp));
                features_table2 = features_table(rows_index2,:);
    
                for tissue_index = 1:length(x_tic_list)
                    vector  = table2array(rmmissing(features_table2(:,tissue_index+1)));
    
                    num_instances = length(vector);
                    meanval = mean(vector);
                    stdval =std(vector);
                    stderr=std(vector)/sqrt(num_instances);
                    medianval = median(vector);
    
                    model_series(tissue_index,GS_index) = meanval;
                    model_std(tissue_index,GS_index) = stdval;
                    model_error(tissue_index,GS_index) = stderr;
                    model_median(tissue_index,GS_index) = medianval;
                    model_num_instances(tissue_index,GS_index) = num_instances;
                end
            end
            output_mat_file = strrep(plot_file_name,'.jpg','_recurrence.mat');
            save(output_mat_file,'model_series','model_std', 'model_error','model_median','model_num_instances');
    
            yaxisname = strcat(unit,32,'(\mu,\sigma_M)');
            title_string = {strcat(detection_method_name); strcat(char(phen_name)); strcat(unit,32,'(\mu,\sigma_M)')};
            plot_group_barplot (plot_file_name,model_series,model_error,recurrence_list,x_tic_list,xaxisname,yaxisname,title_string,phen_name,newDefaultColors)
            tEnd_recurrence = toc(tStrart_recurrence);
            fprintf('Done for one phenotype group %s, Local Recurrence time taken (hh:mm::ss) %s.\n', phen_name,convert_tic_to_time(tEnd_recurrence));
    
    
    
            features_table.Metastasis = strrep(features_table.Metastasis,'Y','Metastasis');
            features_table.Metastasis = strrep(features_table.Metastasis,'N','No Metastasis');
            features_table =sortrows(features_table,'Metastasis','ascend');
    
            tStrart_metastasis = tic;
    
            rows_index2 = (string(features_table.Metastasis) == "X");
            features_table2 = features_table(~rows_index2,:);
    
    
            group_list = table2array(features_table2(:,11));
            metastasis_list = sort(unique(features_table2.Metastasis));
            newDefaultColors =[ [1 0 0 ]; [0 1 0]]; %Green and Red
    
    
            X = table2array(features_table2(:,[2:end-5]));
    
            close all;
    
            figure_parallel=figure(1);
            set(gca, 'ColorOrder', newDefaultColors, 'NextPlot', 'replacechildren');
            parallelcoords(X,'group',group_list,'LineWidth',1,'labels',x_tic_list);
            yaxisname =unit;
            ylabel(yaxisname);
            xlabel(xaxisname);
            title_string = {strcat(detection_method_name); strcat(char(phen_name)); strcat('[',unit,']')};
            if(length(phen_name)>75)
                title(title_string ,'FontSize',6);
            else
                title(title_string);
            end
            grid on;
            hleg =legend('Location','southoutside','FontSize',9,'NumColumns',5);
            title(hleg, 'Patient Groups');
    
            output_plot_path = strrep(output_plot_path,'.jpg','_metastasis.jpg');
            print(figure_parallel, '-djpeg',output_plot_path, '-r400');
    
            plot_file_name = strcat(folder_name,filesep,char(phen_name),'_metastasis_bar.jpg');
    
            model_series = zeros(length(x_tic_list),length(metastasis_list));
            model_error =zeros(length(x_tic_list),length(metastasis_list));
            model_std =zeros(length(x_tic_list),length(metastasis_list));
            model_median =zeros(length(x_tic_list),length(metastasis_list));
            model_num_instances =zeros(length(x_tic_list),length(metastasis_list));
            for GS_index = 1:length(metastasis_list)
    
                GS_temp = metastasis_list(GS_index);
                rows_index2 = (string(features_table.Metastasis) == string(GS_temp));
                features_table2 = features_table(rows_index2,:);
    
                for tissue_index = 1:length(x_tic_list)
                    vector  = table2array(rmmissing(features_table2(:,tissue_index+1)));
    
                    num_instances = length(vector);
                    meanval = mean(vector);
                    stdval =std(vector);
                    stderr=std(vector)/sqrt(num_instances);
                    medianval = median(vector);
    
                    model_series(tissue_index,GS_index) = meanval;
                    model_std(tissue_index,GS_index) = stdval;
                    model_error(tissue_index,GS_index) = stderr;
                    model_median(tissue_index,GS_index) = medianval;
                    model_num_instances(tissue_index,GS_index) = num_instances;
                end
            end
            output_mat_file = strrep(plot_file_name,'.jpg','_metastasis.mat');
            save(output_mat_file,'model_series','model_std', 'model_error','model_median','model_num_instances');
    
            yaxisname = strcat(unit,32,'(\mu,\sigma_M)');
            title_string = {strcat(detection_method_name); strcat(char(phen_name)); strcat(unit,32,'(\mu,\sigma_M)')};
            plot_group_barplot (plot_file_name,model_series,model_error,metastasis_list,x_tic_list,xaxisname,yaxisname,title_string,phen_name,newDefaultColors)
            tEnd_metastasis = toc(tStrart_metastasis);
            fprintf('Done for one phenotype group %s,  Metastasis time taken (hh:mm::ss) %s.\n', phen_name,convert_tic_to_time(tEnd_metastasis));
        end
    end
end
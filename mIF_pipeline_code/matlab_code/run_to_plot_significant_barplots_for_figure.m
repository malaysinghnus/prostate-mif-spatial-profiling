%Script to plot barplot for significant t-test in various detection method
%and grading groups.
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

clear all; close all; clc;


tStart = tic;

in_path= 'F:\OneDrive\tem\figure_plots\';
output_csv_file_name_consolidated_all =strcat(in_path,'All_significant_count_consolidated.csv');

if(~isfile(output_csv_file_name_consolidated_all))
    function_params.type='tophat';
    function_params.disk_radius=27;
    function_params.smooth=2;
    table_header_names=["CSV","Class_1","Class_2","Significant_Phenotype_Count","Total_Phenotype_Count","Type","Pair"];
    table_header_names_consolidated=["Pair","Class_1","Class_2","Significant_Phenotype_Count","Total_Phenotype_Count","Type"];
    
    Time_stamp_table_consolidated_all = cell2table(cell(0,length(table_header_names_consolidated)), 'VariableNames', table_header_names_consolidated);
    in_folder_list= dir(in_path);
    for in_folder_index =3:length(in_folder_list)
        
        path = strcat(in_path,filesep, in_folder_list(in_folder_index).name,filesep);
        if(isfolder(path))
            
            
            switch in_folder_list(in_folder_index).name
                case 'Manual_GMM'
                    detection_method_name = 'Original QPTIFF and Manual GMM: WSI';
                case 'TopHat_moments'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: WSI');
                case 'TopHat_moments_tri_first_non_zero'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: WSI');
                case 'TopHat_mu_3sigma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: WSI');
                case 'TopHat_mu_3sigma_moderate'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: WSI');
                case 'TopHat_mu_3sigma_strong'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: WSI');
                case 'TopHat_rosin_non_zero'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: WSI');
                    
                case 'TopHat_mu_3sigma_moderate_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE G3');
                case 'TopHat_mu_3sigma_strong_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE G3');
                case 'TopHat_rosin_non_zero_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE G3');
                case 'TopHat_moments_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE G3');
                case 'TopHat_moments_tri_first_non_zero_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE G3');
                case 'TopHat_mu_3sigma_HE_G3'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE G3');
                case 'Manual_GMM_HE_G3'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE G3';
                    
                    
                case 'TopHat_mu_3sigma_moderate_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE G4');
                case 'TopHat_mu_3sigma_strong_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE G4');
                case 'TopHat_rosin_non_zero_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE G4');
                case 'TopHat_moments_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE G4');
                case 'TopHat_moments_tri_first_non_zero_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE G4');
                case 'TopHat_mu_3sigma_HE_G4'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE G4');
                case 'Manual_GMM_HE_G4'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE G4';
                    
                case 'TopHat_mu_3sigma_moderate_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE G5');
                case 'TopHat_mu_3sigma_strong_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE G5');
                case 'TopHat_rosin_non_zero_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE G5');
                case 'TopHat_moments_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE G5');
                case 'TopHat_moments_tri_first_non_zero_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE G5');
                case 'TopHat_mu_3sigma_HE_G5'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE G5');
                case 'Manual_GMM_HE_G5'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE G5';
                    
                case 'TopHat_mu_3sigma_moderate_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE Stroma');
                case 'TopHat_mu_3sigma_strong_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE Stroma');
                case 'TopHat_rosin_non_zero_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE Stroma');
                case 'TopHat_moments_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE Stroma');
                case 'TopHat_moments_tri_first_non_zero_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE Stroma');
                case 'TopHat_mu_3sigma_HE_Stroma'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE Stroma');
                case 'Manual_GMM_HE_Stroma'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE Stroma';
                    
                case 'TopHat_mu_3sigma_moderate_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Moderate: HE Normal');
                case 'TopHat_mu_3sigma_strong_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma Strong: HE Normal');
                case 'TopHat_rosin_non_zero_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Rosin Non Zero: HE Normal');
                case 'TopHat_moments_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments: HE Normal');
                case 'TopHat_moments_tri_first_non_zero_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'Moments Tri First Non Zero: HE Normal');
                case 'TopHat_mu_3sigma_HE_Normal'
                    detection_method_name = strcat('Blur TopHat(\sigma,r): (',num2str(function_params.smooth,'%1.2f') ,',',num2str(function_params.disk_radius,'%d'),')',32,'and',32,'\mu + 3\sigma: HE Normal');
                case 'Manual_GMM_HE_Normal'
                    detection_method_name = 'Original QPTIFF and Manual GMM: HE Normal';
            end
            
            output_csv_file_name =strcat(path,'Significant_count.csv');
            output_csv_file_name_consolidated =strcat(path,'Significant_count_consolidated.csv');
            
            if(~isfile(output_csv_file_name))
                Time_stamp_table = cell2table(cell(0,length(table_header_names)), 'VariableNames', table_header_names);
                
                folder_list= dir(path);
                for folder_index = 3:length(folder_list)
                    folder_name = strcat(path,filesep, folder_list(folder_index).name,filesep);
                    if(isfolder(folder_name))
                        csv_list= dir(folder_name);
                        for csv_index = 3:length(csv_list)
                            if(contains(csv_list(csv_index).name,'.csv'))
                                csv_name = strcat(folder_name,filesep, csv_list(csv_index).name);
                                fprintf('Reading file:%s\n',csv_name);
                                pvalue_phenotype_table = readtable(csv_name,'PreserveVariableNames',true);
                                [unit,phen_count,all_count, class_name_1, class_name_2] =plot_barplot_ttest(csv_name,pvalue_phenotype_table,detection_method_name);
                                row_time{1} = csv_name; %csv_list(csv_index).name;
                                row_time{2} = class_name_1;
                                row_time{3} = class_name_2;
                                row_time{4} = phen_count;
                                row_time{5} = all_count;
                                row_time{6} = unit;
                                row_time{7} = strcat(class_name_1,'_',class_name_2);
                                
                                temp_table = cell2table(row_time,'VariableNames',table_header_names);
                                Time_stamp_table = [Time_stamp_table;temp_table];
                                clear temp_table row_time
                            end
                        end
                    end
                end
                
                Time_stamp_table =sortrows(Time_stamp_table,"Pair",'ascend');
                writetable(Time_stamp_table, output_csv_file_name);
            else
                Time_stamp_table = readtable(output_csv_file_name,'PreserveVariableNames',true);
            end
            
            fprintf('Done: %s\n',output_csv_file_name);
            
            if(~isfile(output_csv_file_name_consolidated))
                
                pair_list = unique([Time_stamp_table.Pair]);
                
                
                
                Time_stamp_table_consolidated = cell2table(cell(0,length(table_header_names_consolidated)), 'VariableNames', table_header_names_consolidated);
                
                
                for pair_index = 1:length(pair_list)
                    row_index = (string(Time_stamp_table.Pair) == string(pair_list(pair_index)));
                    
                    if(sum(row_index(:)== 1))
                        temp_table = Time_stamp_table(row_index,:);
                        
                        % class_name_1 = strrep(char(temp_table.Class_1(1)),'_',' ');
                        % class_name_2 = strrep(char(temp_table.Class_2(1)),'_',' ');
                        %
                        class_name_1 = char(temp_table.Class_1(1));
                        class_name_2 = char(temp_table.Class_2(1));
                        
                        close all;
                        
                        
                        fig= figure(1);
                        
                        meanval = diag([temp_table.Significant_Phenotype_Count]);
                        all_pos_count = sum(temp_table.Significant_Phenotype_Count(:));
                        all_count = sum(temp_table.Total_Phenotype_Count(:));
                        noofpat = [temp_table.Total_Phenotype_Count];
                        
                        num_phenotype_type = height(temp_table);
                        x_index_methods = 1:num_phenotype_type;
                        bar_color_map = jet(num_phenotype_type);
                        
                        figure_improved_binary_thresholds= figure(1);
                        
                        % bar_plot = bar(meanval,'stack','LineWidth',1);
                        
                        for bar_index = 1 : num_phenotype_type
                            handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), meanval(bar_index,bar_index), 'BarWidth', 0.8);
                            set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                            text(bar_index,meanval(bar_index,bar_index)*0.9,sprintf('S=%d',meanval(bar_index,bar_index)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
                            xtick_list{bar_index} = strcat(char(temp_table.Type(bar_index)),':',32,sprintf('(S,N)=(%d,%d)',meanval(bar_index,bar_index),noofpat(bar_index)));
                            hold on;
                        end
                        
                        
                        % for bar_index = 1:length(meanval)
                        % text(bar_index,meanval(bar_index,bar_index)*0.9,sprintf('S=%d',meanval(bar_index,bar_index)),'VerticalAlignment','middle',...
                        % 'HorizontalAlignment','center','FontSize',12);
                        % xtick_list{bar_index} = strcat(char(temp_table.Type(bar_index)),':',32,sprintf('(S,N)=(%d,%d)',meanval(bar_index,bar_index),noofpat(bar_index)));
                        % end
                        %
                        xlabel('Type of Phenotypes');
                        ylabel('Significant Phenotype Count');
                        
                        title({strcat('Significant Phenotype Count Distribution: ',32,strrep(class_name_1,'_',' '),32,'vs',32,strrep(class_name_2,'_',' '));detection_method_name;strcat('S=',32,num2str(all_pos_count,'%d'),32,'out of N=',32,num2str(all_count,'%d'))},'FontSize',10);
                        y_val = diag(meanval);
                        y_val = y_val(:)';
                        x_min = 0;
                        x_max = num_phenotype_type+1;
                        y_min = 0.7*min(y_val);
                        y_max = 1.05*max(y_val);
                        if(y_max>0)
                            ylim([y_min y_max]);
                        end
                        xlim([x_min x_max]);
                        % axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
                        % axis(axes_lim);
                        % set(gca,'XTickLabel',strrep(xtick_list,'_',' '),'FontSize',12);
                        set(gca,'xticklabel',[]);
                        % xtickangle(45);
                        hleg=legend(strrep(xtick_list,'_',' '),'Location','southoutside');
                        output_plot_file_name = strrep(strcat(path,'Significant_plot_',class_name_1,'_vs_',class_name_2,'.jpg'),'+','_plus_');
                        output_plot_file_name = strrep(output_plot_file_name,')','');
                        output_plot_file_name =strrep(output_plot_file_name,'(','_');
                        title(hleg,{'Significant Phenotype Count Distribution';strcat(strrep(class_name_1,'_',' '),32,'vs',32,strrep(class_name_2,'_',' '))});
                        print(fig, '-djpeg',output_plot_file_name, '-r400');
                        close all;
                        
                        row_consolidate{1} = strcat(class_name_1,'_vs_',class_name_2);
                        row_consolidate{2} = class_name_1;
                        row_consolidate{3} = class_name_2;
                        row_consolidate{4} = all_pos_count;
                        row_consolidate{5} = all_count;
                        row_consolidate{6} = strcat('Consolidated_',char(in_folder_list(in_folder_index).name));
                        
                        
                        temp_table_c = cell2table(row_consolidate,'VariableNames',table_header_names_consolidated);
                        Time_stamp_table_consolidated = [Time_stamp_table_consolidated;temp_table_c];
                        clear temp_table_c temp_table row_consolidate xtick_list
                    end
                end
                writetable(Time_stamp_table_consolidated, output_csv_file_name_consolidated);
            else
                Time_stamp_table_consolidated = readtable(output_csv_file_name_consolidated,'PreserveVariableNames',true);
                %                 Time_stamp_table_consolidated = readtable(output_csv_file_name_consolidated);
            end
            fprintf('Appending: %s\n',output_csv_file_name_consolidated);
            Time_stamp_table_consolidated_all = [Time_stamp_table_consolidated_all;Time_stamp_table_consolidated];
            fprintf('Appended: %s\n',output_csv_file_name_consolidated);
            close all;
        end
    end
    %         clear Time_stamp_table;
    %     end
    Time_stamp_table_consolidated_all =sortrows(Time_stamp_table_consolidated_all,"Pair",'ascend');
    writetable(Time_stamp_table_consolidated_all, output_csv_file_name_consolidated_all);
else
    
    Time_stamp_table_consolidated_all = readtable(output_csv_file_name_consolidated_all,'PreserveVariableNames',true);
    %     writetable(Time_stamp_table_consolidated_all, output_csv_file_name_consolidated_all);
    %     Time_stamp_table_consolidated_all =sortrows(Time_stamp_table_consolidated_all,"Significant_Phenotype_Count",'descend');
    close all;
    pair_list = unique([Time_stamp_table_consolidated_all.Pair]);
    
    for pair_index = 1:length(pair_list)
        row_index = (string(Time_stamp_table_consolidated_all.Pair) == string(pair_list(pair_index)));
        if(sum(row_index(:)== 1))
            temp_table = Time_stamp_table_consolidated_all(row_index,:);
            %             temp_table =sortrows(temp_table,"Significant_Phenotype_Count",'descend');
            class_name_1 = char(temp_table.Class_1(1));
            class_name_2 = char(temp_table.Class_2(1));
            
            close all;
            fig= figure(1);
            meanval = diag([temp_table.Significant_Phenotype_Count]);
            all_pos_count = sum(temp_table.Significant_Phenotype_Count(:));
            all_count = sum(temp_table.Total_Phenotype_Count(:));
            noofpat = [temp_table.Total_Phenotype_Count];
            
            num_phenotype_type = height(temp_table);
            x_index_methods = 1:num_phenotype_type;
            bar_color_map = lines(num_phenotype_type);
            
            figure_improved_binary_thresholds= figure(1);
            
            for bar_index = 1 : num_phenotype_type
                handleToThisBarSeries(bar_index) = bar(x_index_methods(bar_index), meanval(bar_index,bar_index), 'BarWidth', 0.8);
                set(handleToThisBarSeries(bar_index),'FaceColor', bar_color_map(bar_index,:));
                text(bar_index,meanval(bar_index,bar_index)*0.9,sprintf('S=%d',meanval(bar_index,bar_index)),'VerticalAlignment','middle','HorizontalAlignment','center','FontSize',12);
                xtick_list{bar_index} = strcat(char(temp_table.Type(bar_index)),':',32,sprintf('(S,N)=(%d,%d)',meanval(bar_index,bar_index),noofpat(bar_index)));
                hold on;
            end
            
            xlabel('Type of Detection Method');
            ylabel('Significant Phenotype Count');
            title({strcat('Significant Phenotype Count Distribution:',32,strrep(class_name_1,'_',' '),32,'vs',32,strrep(class_name_2,'_',' '));strcat('S=',32,num2str(all_pos_count,'%d'),32,'out of N=',32,num2str(all_count,'%d'))},'FontSize',10);
            
            y_val = diag(meanval);
            y_val = y_val(:)';
            x_min = 0;
            x_max = num_phenotype_type+1;
            y_min = 0.6*min(y_val);
            y_max = 1.05*max(y_val);
            if(y_max>0)
                ylim([y_min y_max]);
            end
            xlim([x_min x_max]);
            set(gca,'xticklabel',[]);
            hleg=legend(strrep(strrep(xtick_list,'_',' '),'Consolidated ',''));
            output_plot_file_name = strrep(strcat(in_path,'Significant_plot_',class_name_1,'_vs_',class_name_2,'.jpg'),'+','_plus_');
            
            output_plot_file_name = strrep(output_plot_file_name,')','');
            output_plot_file_name =strrep(output_plot_file_name,'(','_');
            title(hleg,{'Significant Phenotype Count Distribution';strcat(strrep(class_name_1,'_',' '),32,'vs',32,strrep(class_name_2,'_',' '))});
            set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
            print(fig, '-djpeg',output_plot_file_name, '-r400');
            close all;
            clear xtick_list
        end
    end
end
tEnd = toc(tStart);
fprintf('Done for all images, time taken (hh:mm::ss) %s.\n', convert_tic_to_time(tEnd));
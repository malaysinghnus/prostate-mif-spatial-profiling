% All rights reserved, Malay Singh, A*STAR, BII CVPD 2022
function plot_threshold_curves(tissue_Measurements,channel_names,title_plot,output_file,output_csv_file)

    channel_names{1}='DAPI';
    channel_index =1;
    T1 = tissue_Measurements{channel_index};
    channel_index =2;
    T2 = tissue_Measurements{channel_index};
    channel_index =3;
    T3 = tissue_Measurements{channel_index};
    channel_index =4;
    T4 = tissue_Measurements{channel_index};
    channel_index =5;
    T5 = tissue_Measurements{channel_index};
    
    threshold_table = table(T1.Threshold, T1.Tissue_Pixel_Count,T2.Tissue_Pixel_Count,T3.Tissue_Pixel_Count,T4.Tissue_Pixel_Count,T5.Tissue_Pixel_Count);
    
    newNames = ["Threshold",...
        strcat("Tissue_Pixel_Count_",channel_names{1}),...
        strcat("Tissue_Pixel_Count_",channel_names{2}),...
        strcat("Tissue_Pixel_Count_",channel_names{3}),...
        strcat("Tissue_Pixel_Count_",channel_names{4}),...
        strcat("Tissue_Pixel_Count_",channel_names{5})];
    threshold_table = renamevars(threshold_table,1:width(threshold_table),newNames);
    output_csv_file_name =strrep(output_file,'.jpg','.csv');
    writetable(threshold_table, output_csv_file_name);
    writetable(threshold_table, output_csv_file);
    
    
    threshold_table_diff = table(T1.Threshold(1:end-1), diff(T1.Tissue_Pixel_Count),diff(T2.Tissue_Pixel_Count),diff(T3.Tissue_Pixel_Count),diff(T4.Tissue_Pixel_Count),diff(T5.Tissue_Pixel_Count));
    
    newNames = ["Threshold",...
        strcat("d_Tissue_Pixel_Count_",channel_names{1}),...
        strcat("d_Tissue_Pixel_Count_",channel_names{2}),...
        strcat("d_Tissue_Pixel_Count_",channel_names{3}),...
        strcat("d_Tissue_Pixel_Count_",channel_names{4}),...
        strcat("d_Tissue_Pixel_Count_",channel_names{5})];
    threshold_table_diff = renamevars(threshold_table_diff,1:width(threshold_table_diff),newNames);
    
    writetable(threshold_table_diff, strrep(output_csv_file_name,'.csv','_diff.csv'));
    writetable(threshold_table_diff, strrep(output_csv_file,'.csv','_diff.csv'));
    
    
    
    
    threshold_table_diff2 = table(T1.Threshold(1:end-2), ...
        diff(diff(T1.Tissue_Pixel_Count)), ...
        diff(diff(T2.Tissue_Pixel_Count)), ...
        diff(diff(T3.Tissue_Pixel_Count)), ...
        diff(diff(T4.Tissue_Pixel_Count)), ...
        diff(diff(T5.Tissue_Pixel_Count)));
    
    newNames = ["Threshold",...
        strcat("d2_Tissue_Pixel_Count_",channel_names{1}),...
        strcat("d2_Tissue_Pixel_Count_",channel_names{2}),...
        strcat("d2_Tissue_Pixel_Count_",channel_names{3}),...
        strcat("d2_Tissue_Pixel_Count_",channel_names{4}),...
        strcat("d2_Tissue_Pixel_Count_",channel_names{5})];
    threshold_table_diff2 = renamevars(threshold_table_diff2,1:width(threshold_table_diff),newNames);
    
    writetable(threshold_table_diff, strrep(output_csv_file_name,'.csv','_diff.csv'));
    writetable(threshold_table_diff, strrep(output_csv_file,'.csv','_diff.csv'));
    
    writetable(threshold_table_diff2, strrep(output_csv_file_name,'.csv','_diff2.csv'));
    writetable(threshold_table_diff2, strrep(output_csv_file,'.csv','_diff2.csv'));
    
    
    
    close all;
    fig_threshold_curve = figure(1);
    plot(T1.Threshold,T1.Tissue_Pixel_Count,'-bo','LineWidth',1,'MarkerSize',6); hold on; %Blue
    plot(T2.Threshold,T2.Tissue_Pixel_Count,'-g^','LineWidth',1,'MarkerSize',6); hold on; %Green
    plot(T3.Threshold,T3.Tissue_Pixel_Count,'-y*','LineWidth',1,'MarkerSize',6); hold on; %Yellow
    plot(T4.Threshold,T4.Tissue_Pixel_Count,'-r+','LineWidth',1,'MarkerSize',6); hold on; %Red
    plot(T5.Threshold,T5.Tissue_Pixel_Count,'-cx','LineWidth',1,'MarkerSize',6); hold on; %Cyan
    xlim([0 260])
    set(gca, 'YScale', 'log')
    grid on;
    hleg=legend(strrep(channel_names,'_',' '),'FontSize',10);
    title(hleg, 'mIF Image Channels');
    title(title_plot);
    ylabel('Tissue Area (#pixels) in Logscale');
    xlabel('Pixel Intensity For Threshold');
    
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_threshold_curve, '-djpeg',output_file, '-r400');
    print(fig_threshold_curve, '-djpeg',strrep(output_csv_file,'csv','jpg'), '-r400');
    
    xlim([0 50])
    print(fig_threshold_curve, '-djpeg',strrep(output_file,'.jpg','_zoom.jpg'), '-r400');
    print(fig_threshold_curve, '-djpeg',strrep(output_csv_file,'.csv','_zoom.jpg'), '-r400');
    
    
    fig_threshold_curve2 = figure(2);
    plot(T1.Threshold(1:end-1),diff(T1.Tissue_Pixel_Count),'-bo','LineWidth',1,'MarkerSize',6); hold on; %Blue
    plot(T2.Threshold(1:end-1),diff(T2.Tissue_Pixel_Count),'-g^','LineWidth',1,'MarkerSize',6); hold on; %Green
    plot(T3.Threshold(1:end-1),diff(T3.Tissue_Pixel_Count),'-y*','LineWidth',1,'MarkerSize',6); hold on; %Yellow
    plot(T4.Threshold(1:end-1),diff(T4.Tissue_Pixel_Count),'-r+','LineWidth',1,'MarkerSize',6); hold on; %Red
    plot(T5.Threshold(1:end-1),diff(T5.Tissue_Pixel_Count),'-cx','LineWidth',1,'MarkerSize',6); hold on; %Cyan
    xlim([0 260])
    set(gca, 'YScale', 'log')
    grid on;
    hleg=legend(strrep(channel_names,'_',' '),'FontSize',10,'Location','southeast');
    title(hleg, 'mIF Image Channels: 1st Derivative');
    title(strcat(title_plot,32,'-- First Derivative'));
    ylabel('First Derivate: Tissue Area (#pixels) in Logscale');
    xlabel('Pixel Intensity For Threshold');
    
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_threshold_curve2, '-djpeg',strrep(output_file,'.jpg','_diff.jpg'), '-r400');
    print(fig_threshold_curve2, '-djpeg',strrep(output_csv_file,'.csv','_diff.jpg'), '-r400');
    
    
    xlim([0 50])
    print(fig_threshold_curve2, '-djpeg',strrep(output_file,'.jpg','_diff_zoom.jpg'), '-r400');
    print(fig_threshold_curve2, '-djpeg',strrep(output_csv_file,'.csv','_diff_zoom.jpg'), '-r400');
    
    
    
    
    fig_threshold_curve3 = figure(3);
    plot(T1.Threshold(1:end-2),diff(diff(T1.Tissue_Pixel_Count)),'-bo','LineWidth',1,'MarkerSize',6); hold on; %Blue
    plot(T2.Threshold(1:end-2),diff(diff(T2.Tissue_Pixel_Count)),'-g^','LineWidth',1,'MarkerSize',6); hold on; %Green
    plot(T3.Threshold(1:end-2),diff(diff(T3.Tissue_Pixel_Count)),'-y*','LineWidth',1,'MarkerSize',6); hold on; %Yellow
    plot(T4.Threshold(1:end-2),diff(diff(T4.Tissue_Pixel_Count)),'-r+','LineWidth',1,'MarkerSize',6); hold on; %Red
    plot(T5.Threshold(1:end-2),diff(diff(T5.Tissue_Pixel_Count)),'-cx','LineWidth',1,'MarkerSize',6); hold on; %Cyan
    xlim([0 260])
    set(gca, 'YScale', 'log')
    grid on;
    hleg=legend(strrep(channel_names,'_',' '),'FontSize',10);
    title(hleg, 'mIF Image Channels: 2nd Derivative');
    title(strcat(title_plot,32,'-- Second Derivative'));
    ylabel('Second Derivate: Tissue Area (#pixels) in Logscale');
    xlabel('Pixel Intensity For Threshold');
    
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    print(fig_threshold_curve3, '-djpeg',strrep(output_file,'.jpg','_diff2.jpg'), '-r400');
    print(fig_threshold_curve3, '-djpeg',strrep(output_csv_file,'.csv','_diff2.jpg'), '-r400');
       
    xlim([0 50])
    print(fig_threshold_curve3, '-djpeg',strrep(output_file,'.jpg','_diff2_zoom.jpg'), '-r400');
    print(fig_threshold_curve3, '-djpeg',strrep(output_csv_file,'.csv','_diff2_zoom.jpg'), '-r400');
       
    close all;

end
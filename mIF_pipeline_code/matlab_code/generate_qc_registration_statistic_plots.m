%Function to do plot qc registration statistic plots
% Batch 4 : Biopsy dataset
%INPUT
%OUTPUT
% Data is saved to output_path folder = C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\

% All rights reserved, Malay Singh, A*STAR, BII-CVPD 2024
function generate_qc_registration_statistic_plots()
    tStart = tic;
    
    filename_slide_PDL1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S2_PDL1_4_paired_alignment_QC_Longjie_parsed.csv';  %Permanent link batch 4
    filename_slide_PD1 ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S3_PD1_4_paired_alignment_QC_Longjie_parsed.csv';  %Permanent link batch 4
    filename_slide_Tact ='C:\Users\malays_bii\Desktop\biopsy_results_20240320\_docs\Slide_ID_S4_Tact_4_paired_alignment_QC_Longjie_parsed.csv';  %Permanent link batch 4
    % note:0 bad;1 good;2 bad but can save

    
    
    output_fig_file_name_PDL1 = strrep(filename_slide_PDL1,'.csv','_plot.jpg');
    phenotype_table_qc_PDL1 = readtable(filename_slide_PDL1,'PreserveVariableNames',true);

    fig_PDL1 = figure(1);
    histogram(phenotype_table_qc_PDL1.Alignment_Quality)
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    xticks([0,1,2]);
    xticklabels({'Bad','Good(Used)','Bad(but can be used)'});
    title("Biopsy Set: Batch 4, QC stats for PDL1 kit");
    print(fig_PDL1, '-djpeg',output_fig_file_name_PDL1, '-r400');
    close all;


    output_fig_file_name_PD1 = strrep(filename_slide_PD1,'.csv','_plot.jpg');
    phenotype_table_qc_PD1 = readtable(filename_slide_PD1,'PreserveVariableNames',true);

    fig_PD1 = figure(1);
    histogram(phenotype_table_qc_PD1.Alignment_Quality)
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    xticks([0,1,2]);
    xticklabels({'Bad','Good(Used)','Bad(but can be used)'});
    title("Biopsy Set: Batch 4, QC stats for PD1 kit");
    print(fig_PD1, '-djpeg',output_fig_file_name_PD1, '-r400');
    close all;


    output_fig_file_name_Tact = strrep(filename_slide_Tact,'.csv','_plot.jpg');
    phenotype_table_qc_Tact = readtable(filename_slide_Tact,'PreserveVariableNames',true);

    fig_Tact = figure(1);
    histogram(phenotype_table_qc_Tact.Alignment_Quality)
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
    xticks([0,1,2]);
    xticklabels({'Bad','Good(Used)','Bad(but can be used)'});
    title("Biopsy Set: Batch 4, QC stats for Tact kit");
    print(fig_Tact, '-djpeg',output_fig_file_name_Tact, '-r400');
    close all;

    
    tend = toc(tStart);
    fprintf('Processed. Time taken : %s\n',convert_tic_to_time(tend));

end
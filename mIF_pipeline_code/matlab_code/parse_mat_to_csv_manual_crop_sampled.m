%Function to parse manual crop sampled data
% All rights reserved, Malay Singh, A*STAR, BII, CVPD 2022
%INPUT
%OUTPUT
function parse_mat_to_csv_manual_crop_sampled(folder_name,mat_list)
    
    if(~isempty(mat_list))
        crossing = zeros(length(mat_list),1);
        clear mat_list_name
        for mat_index = 1:length(mat_list)
            mat_name = strcat(folder_name,filesep, mat_list(mat_index).name);
            load(mat_name,'x_index','pdf_manual','pdf_all');
    
            mat_list_name{mat_index}=mat_list(mat_index).name;   
    
            [~,peak_all] = max(pdf_all);
            [~,peak_manual] = max(pdf_manual);
    
            interval_range = sort([peak_all peak_manual]);
    
            if(peak_all>peak_manual)
                interval_range = [0 255];
            end    
    
            equalPDF = fnzeros(spline(x_index,pdf_all-pdf_manual),interval_range);
    
            equalPDF = equalPDF(:);
            if(isempty(equalPDF))
                interval_range = [0 255];
                equalPDF = fnzeros(spline(x_index,pdf_all-pdf_manual),interval_range);
                equalPDF = equalPDF(:);
            end    
            if(isempty(equalPDF))
                equalPDF_point = uint8(255);
            else
                equalPDF_point = uint8(equalPDF(1));
            end
            crossing(mat_index) = equalPDF_point;
%             fprintf('Crossing for %s: at\n%d\n',32,mat_name, equalPDF_point);
%             close all;
        end   
    
        csv_path = strcat(folder_name,filesep,'Minibatch_stats.csv');
        channel_list = extractBefore(mat_list_name,'_');
        phenotype_table_temp=  table(mat_list_name',channel_list',crossing, 'VariableNames', {'Mat_file','Channel','Crossing'});    
        writetable(phenotype_table_temp,csv_path);    
    end
end
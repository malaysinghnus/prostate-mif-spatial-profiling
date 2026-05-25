%Function to parse and analyse kit CSV data  for single channel phenotype detections
% INPUT
% flag_type: Inclusive or Exclusive type
% phenotype_table_slide: Grading and slide ID data
% filename_out: Output CSV file name
% kit_phenotype_table: Table containing patient wise phenotype data
% kit_name: Name of Kit
% OUTPUT
% marked: number of Patients marked
% total:Total number of Patients in kit_phenotype_table

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020
function  [marked,total]= parse_to_analyse_kit_data_single_detections(flag_type,phenotype_table_slide,filename_out,kit_phenotype_table,kit_name)

marked=0;
total=0;
switch lower(kit_name)
    case{'pd-l1','pdl1'}
        kit_name_print = 'PDL1';
        
    case{'pd-1','pd1'}
        kit_name_print = 'PD1';
        
    case{'t-act','tact'}
        kit_name_print = 'Tact';
        
end

k=3;

fprintf('Kit:%s \n',kit_name_print);

kit_phenotype_table_checked = outerjoin(kit_phenotype_table,phenotype_table_slide, 'Keys',{'Slide_ID'},'MergeKeys',true);

kit_phenotype_table_checked =sortrows(kit_phenotype_table_checked,'Grading','ascend');

kit_phenotype_table_checked.Marker  = zeros(height(kit_phenotype_table_checked),1);
kit_phenotype_table_checked.Mean_metric  = zeros(height(kit_phenotype_table_checked),1);
kit_phenotype_table_checked.Standard_Deviation_metric  = zeros(height(kit_phenotype_table_checked),1);
        

name_list_all=kit_phenotype_table_checked.Properties.VariableNames';
index_list = 1:length(name_list_all);

inclusive_phenotype_count_index_list = [43,44,45,46];
inclusive_phenotype_density_index_list = [73,74,75,76];
inclusive_phenotype_percentage_index_list = [103,104,105,106];

negative_count_index = [72];
negative_density_index = [102];
negative_percentage_index = [132];




exclusive_phenotype_count_index_list = [58,59,60,61];
exclusive_phenotype_density_index_list = [88,89,90,91];
exclusive_phenotype_percentage_index_list = [118,119,120,121];



% phenotype_name = name_list_all(inclusive_phenotype_percentage_index_list);

for row_index = 1:height(kit_phenotype_table_checked)
    Slide_ID = cell2mat(kit_phenotype_table_checked.Slide_ID(row_index));
    fprintf('%s, Checking: %s  -->',kit_name_print,Slide_ID);
    %         column_index=[inclusive_phenotype_percentage_index_list,negative_percentage_index];
    if(flag_type)
             column_index=inclusive_phenotype_percentage_index_list;
    else 
    column_index=exclusive_phenotype_percentage_index_list;
    end
    percentage_values =kit_phenotype_table_checked( row_index, column_index);
    percentage_values_vector = table2array(percentage_values);
    
    if(~isnan(percentage_values_vector))
        total=total+1;
        mean_val=mean(percentage_values_vector);
        std_val=std(percentage_values_vector);
        fprintf('Mean : %2.2f, std: %2.2f -> ',mean_val,std_val);
        
        index_40=(or(percentage_values_vector>(mean_val+k*std_val),percentage_values_vector<(mean_val-k*std_val)));        %if values are outside 3 sigma range
        frac = std_val/mean_val >0.5;         %if standard deviation is relatively bigger when compared to mean.
        
        
        kit_phenotype_table_checked.Mean_metric(row_index)=mean_val;
        kit_phenotype_table_checked.Standard_Deviation_metric(row_index)=std_val;
        
        if(or(sum(index_40(:))>0,frac))
            kit_phenotype_table_checked.Marker(row_index)=1;
            fprintf('Marked: %s \n',Slide_ID);
            marked = marked+1;
        else
            fprintf('Ok.\n');
        end
    else
        fprintf('Ok.\n');
    end
    
    
end


%     fprintf('Kit:%s \n',kit_name_print);

%Keep only relevant columns in the checked table
%Rearrange columns

column_index =sort([1,2,3,4,5,column_index,length(name_list_all)-6, length(name_list_all)-3:length(name_list_all)]);
kit_phenotype_table_checked= kit_phenotype_table_checked(:,column_index);

kit_phenotype_table_checked =sortrows(kit_phenotype_table_checked,'Marker','descend');
kit_phenotype_table_checked=movevars(kit_phenotype_table_checked,{'Grading'; 'batch'; 'Marker';},'After','Slide_ID');
% {'Slide_ID','Marker'},'After','biopsy_resection_number');
writetable(kit_phenotype_table_checked, filename_out);
end

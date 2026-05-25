%Function to consolidate minibatch sampled data
% All rights reserved, Malay Singh, A*STAR, BII, CVPD 2022
%INPUT
%OUTPUT
function run_to_consolidate_minibatch_information(batch_id,base_path,kit_name)

    Table_header = ["Channel","HE_Stroma","HE_Normal","HE_G3","HE_G4","HE_G5","Gleason_Score","Phenotype_Name","Grading"];
    


    switch kit_name
        case 'pd-l1'
            output_csv_path= strcat(base_path,filesep, 'PDL1_minibatch_n_10000.csv');
            Table_header = ["batch_id","minibatch_id","path","CD8","CD68","PD-L1","panCK-SoX10"];
        case 'pd-1'
            output_csv_path= strcat(base_path,filesep, 'PD1_minibatch_n_10000.csv');
            Table_header = ["batch_id","minibatch_id","path","CD45RO","PD-1","CD3","panCK-SoX10"];
        case 't-act'
            output_csv_path= strcat(base_path,filesep, 'Tact_minibatch_n_10000.csv');
            Table_header = ["batch_id","minibatch_id","path","Ki67","GranzymeB","CD3","panCK-SoX10"];
    end
    
    minibatch_threshold_all = cell2table(cell(0,length(Table_header)), 'VariableNames', Table_header);
    
    
    minibatch_list= dir([base_path '*n_10000_minibatch*']);
    for index = 1:length(minibatch_list)
    
        switch kit_name
            case 'pd-l1'
                infolder = strcat(minibatch_list(index).folder,filesep,minibatch_list(index).name,filesep,'PDL1');
            case 'pd-1'
                infolder = strcat(minibatch_list(index).folder,filesep,minibatch_list(index).name,filesep,'PD1');
            case 't-act'
                infolder = strcat(minibatch_list(index).folder,filesep,minibatch_list(index).name,filesep,'Tact');
        end
    
    
    
    
        if(isfolder(infolder))
            csv_file =  strcat(infolder,filesep,'Minibatch_stats.csv');
            if(isfile(csv_file))
                temp_minibatch_table = readtable(csv_file,'PreserveVariableNames',true, 'Delimiter',',');
    
                row_data{1}=batch_id;
                row_data{2}=str2num(extractAfter(minibatch_list(index).name,'n_10000_minibatch_'));
                row_data{3}=csv_file;
    
    
                switch kit_name
                    case 'pd-l1'
                        row_data{4}=table2array(temp_minibatch_table(2,3));
                        row_data{5}=table2array(temp_minibatch_table(1,3));
                        row_data{6}=table2array(temp_minibatch_table(3,3));
                        row_data{7}=table2array(temp_minibatch_table(4,3));
    
                    case 'pd-1'
                        row_data{4}=table2array(temp_minibatch_table(2,3));
                        row_data{5}=table2array(temp_minibatch_table(3,3));
                        row_data{6}=table2array(temp_minibatch_table(1,3));
                        row_data{7}=table2array(temp_minibatch_table(4,3));
                    case 't-act'
                        row_data{4}=table2array(temp_minibatch_table(3,3));
                        row_data{5}=table2array(temp_minibatch_table(2,3));
                        row_data{6}=table2array(temp_minibatch_table(1,3));
                        row_data{7}=table2array(temp_minibatch_table(4,3));
                end
    
                clear minibatch_threshold_table
                minibatch_threshold_table =cell2table(row_data,'VariableNames',Table_header);
    
    
                minibatch_threshold_all = [minibatch_threshold_all;minibatch_threshold_table];
            end
        end
    
    
    
        minibatch_threshold_all =sortrows(minibatch_threshold_all,'minibatch_id','ascend');
    
    
        writetable(minibatch_threshold_all,output_csv_path);
    end

end

